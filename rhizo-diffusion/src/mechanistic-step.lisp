(in-package :rhizo-diffusion)

;;; Advancing a MECHANISTIC-WORLD by one tick, via Strang (operator)
;;; splitting: a half-step of local reaction kinetics, a full step of
;;; diffusive transport, then another reaction half-step. Reaction (a system
;;; of local nonlinear ODEs, no neighbor reads) and diffusion (a spatial
;;; linear flux, no reaction terms) are different numerical processes;
;;; splitting them this way is the standard way to combine the two without
;;; either one degrading the other's accuracy, and it keeps each half's own
;;; parallel structure clean (see REACTION-SUBSTEP!/DIFFUSION-SUBSTEP!).

(defun stable-timestep (tessellation species &key (safety-factor 0.9d0))
  "A conservative CFL-style bound on the explicit diffusion timestep: for
every cell and every mobile species, the classic explicit-diffusion
stability condition

    area / (2 * diffusivity * sum-of-neighbor-conductances)

(see FACE-CONDUCTANCE, MAKE-FLUX-STENCIL) is computed, and the minimum
across every cell/species is returned, scaled by SAFETY-FACTOR. The largest
diffusivity always gives the smallest bound, so only it is used. This is
for species' uniform diffusivities; a world with a per-cell diffusivity
field uses WORLD-STABLE-TIMESTEP.
Immobile species (diffusivity 0.0d0) don't constrain anything and are
skipped. This is a heuristic bound - validated empirically by the CFL
boundary test in tests/mechanistic-tests.lisp (state stays bounded at/under
it, diverges meaningfully above it), not a proof of stability for the
coupled reaction-diffusion system as a whole, since reaction kinetics can
independently impose their own stiffness constraint that this doesn't see."
  (let* ((stencil (make-flux-stencil tessellation (make-cell-index tessellation)))
         (max-d (reduce #'max species :key #'species-diffusivity :initial-value 0.0d0)))
    (stencil-stable-timestep stencil (uniform-column (length (flux-stencil-areas stencil)) max-d)
                             :safety-factor safety-factor)))

(defparameter *reaction-underflow-epsilon* 1.0d-9
  "How far below zero RK4-CELL-REACTION! will tolerate before snapping a
result back to 0.0d0 - concentrations shouldn't go negative, and RK4 can
overshoot by a tiny floating-point amount near zero even when the true
dynamics wouldn't (e.g. a fast Monod/Michaelis-Menten term nearly exhausting
a pool within one step). Deliberately NOT a blanket (MAX 0.0d0 ...): a large
negative excursion is the actual, useful symptom of a genuinely unstable
timestep (see STABLE-TIMESTEP and its CFL boundary test), and silently
floor-clamping every negative value would hide that instability instead of
surfacing it - the same 'fail loud, not quiet' call made elsewhere in this
codebase.")

(declaim (inline snap-underflow))
(defun snap-underflow (y)
  "Return Y, or 0.0d0 if Y is negative by less than
*REACTION-UNDERFLOW-EPSILON* (round-off near an exhausted pool; see there)."
  (if (and (minusp y) (> y (- *reaction-underflow-epsilon*))) 0.0d0 y))

(defun rk4-cell-reaction! (state i n-species species-index reactions dt)
  "Advance row I of STATE by DT of local reaction kinetics via a fixed
4-stage Runge-Kutta step - deterministic and simple rather than an adaptive
stiff-ODE solver, which is more than v1 needs (see the plan's rationale;
revisit if the mass-conservation/analytic tests ever reveal real kinetics
too stiff for this)."
  (let ((y0 (make-array n-species :element-type 'double-float))
        (k1 (make-array n-species :element-type 'double-float))
        (k2 (make-array n-species :element-type 'double-float))
        (k3 (make-array n-species :element-type 'double-float))
        (k4 (make-array n-species :element-type 'double-float))
        (tmp (make-array n-species :element-type 'double-float)))
    (dotimes (s n-species) (setf (aref y0 s) (aref state i s)))
    (net-reaction-derivative! k1 y0 species-index reactions)
    (dotimes (s n-species) (setf (aref tmp s) (+ (aref y0 s) (* 0.5d0 dt (aref k1 s)))))
    (net-reaction-derivative! k2 tmp species-index reactions)
    (dotimes (s n-species) (setf (aref tmp s) (+ (aref y0 s) (* 0.5d0 dt (aref k2 s)))))
    (net-reaction-derivative! k3 tmp species-index reactions)
    (dotimes (s n-species) (setf (aref tmp s) (+ (aref y0 s) (* dt (aref k3 s)))))
    (net-reaction-derivative! k4 tmp species-index reactions)
    (dotimes (s n-species)
      (let ((y (+ (aref y0 s)
                  (* (/ dt 6.0d0)
                     (+ (aref k1 s) (* 2.0d0 (aref k2 s)) (* 2.0d0 (aref k3 s)) (aref k4 s))))))
        (setf (aref state i s) (snap-underflow y)))))
  state)

(defun reaction-substep! (world dt)
  "Advance every cell's local reaction state by DT (see RK4-CELL-REACTION!)
- purely local per cell, no neighbor reads, so safe to run in parallel via
PMAP-CELL-RANGE!."
  (let ((state (mechanistic-world-state world))
        (species-index (mechanistic-world-species-index world))
        (reactions (mechanistic-world-reactions world))
        (n-species (mechanistic-world-n-species world))
        (n-cells (cell-index-count (mechanistic-world-cell-index world))))
    (pmap-cell-range!
     n-cells
     (lambda (i) (rk4-cell-reaction! state i n-species species-index reactions dt))))
  world)

(defun reaction-rate-array (world)
  "Return a fresh (array double-float (n-cells n-species)) holding, for
every cell of WORLD, the NET-REACTION-DERIVATIVE! f(c) at its current
state. Purely local per cell, so computed in parallel."
  (let* ((state (mechanistic-world-state world))
         (species-index (mechanistic-world-species-index world))
         (reactions (mechanistic-world-reactions world))
         (n-species (mechanistic-world-n-species world))
         (rates (make-array (array-dimensions state) :element-type 'double-float)))
    (pmap-cell-range!
     (cell-index-count (mechanistic-world-cell-index world))
     (lambda (i)
       (let ((y (make-array n-species :element-type 'double-float))
             (f (make-array n-species :element-type 'double-float)))
         (dotimes (s n-species) (setf (aref y s) (aref state i s)))
         (net-reaction-derivative! f y species-index reactions)
         (dotimes (s n-species) (setf (aref rates i s) (aref f s))))))
    rates))

(defun add-scaled-rates! (world dt rates)
  "Set WORLD's state to c + DT RATES (RATES a per-cell per-species array
like the state, from REACTION-RATE-ARRAY), with SNAP-UNDERFLOW. Changes
only WORLD's state, in place. Returns WORLD."
  (let ((state (mechanistic-world-state world)))
    (dotimes (k (array-total-size state) world)
      (setf (row-major-aref state k)
            (snap-underflow (+ (row-major-aref state k) (* dt (row-major-aref rates k))))))))

(defun euler-reaction-substep! (world dt)
  "Advance every cell's local reaction state by one explicit Euler step of
DT: c + DT f(c), f the NET-REACTION-DERIVATIVE! at the current state, with
SNAP-UNDERFLOW. The reaction half of the :IMEX scheme (STEP-MECHANISTIC!);
positive and stable only for DT below 1 / (the fastest reaction rate)."
  (add-scaled-rates! world dt (reaction-rate-array world)))

(defun diffusion-substep! (world dt)
  "Advance every mobile species by DT of explicit finite-volume diffusion:
flux from neighbor J into cell I is D_face * FACE-CONDUCTANCE(I,J) *
\(x_J - x_I), x = m / kappa the amount over the storage capacity (the
world's CAPACITIES) and D_face the harmonic mean of the two cells'
diffusivities, summed over neighbors (STENCIL-NET-FLUX on the world's
precomputed FLUX-STENCIL) and divided by cell I's own area. Species with zero
diffusivity in every cell pass through unchanged. DT must respect
WORLD-STABLE-TIMESTEP. Reads only the
tick's starting state (double-buffered via a fresh array, then swapped in)
so it's safe to parallelize with PMAP-CELL-RANGE! even though every cell's
new value depends on its neighbors' old ones - the standard safe way to do
a synchronous CA-style update."
  (when (mechanistic-world-face-fluxes world)
    (error "DIFFUSION-SUBSTEP!: advection needs the :IMPLICIT or :IMEX scheme (implicit upwinding)"))
  (let* ((stencil (mechanistic-world-stencil world))
         (areas (flux-stencil-areas stencil))
         (n-cells (length areas))
         (n-species (mechanistic-world-n-species world))
         (diffusivities (mechanistic-world-diffusivities world))
         (capacities (mechanistic-world-capacities world))
         (old-state (mechanistic-world-state world))
         (new-state (make-array (list n-cells n-species) :element-type 'double-float)))
    (dotimes (i n-cells)
      (dotimes (s n-species) (setf (aref new-state i s) (aref old-state i s))))
    (dotimes (s n-species)
      (let ((diffusivity (state-column diffusivities s)))
        (when (some #'plusp diffusivity)
          (let ((column (intensity-column (state-column old-state s) (state-column capacities s))))
            (pmap-cell-range!
             n-cells
             (lambda (i)
               (incf (aref new-state i s)
                     (* (/ dt (aref areas i)) (stencil-net-flux stencil column diffusivity i)))))))))
    (setf (mechanistic-world-state world) new-state))
  world)

;;; Second order in time (methods doc, time integration; decision 3 of
;;; 2026-12-09). Backward Euler is first order: measured on 16k 3D cells, a
;;; 0.25% time error took about 128 steps where BDF2 took about 10. Two
;;; second-order schemes are offered, one for each way of handling the
;;; reactions:
;;;
;;; :TR-BDF2 (Bank et al. 1985; Hosea and Shampine 1996) is one-step, so it
;;; fits inside Strang splitting with the RK4 reactions, which is second
;;; order overall. A trapezoidal stage to t + gamma dt, then BDF2 over the
;;; rest from c^n and that stage:
;;;
;;;     (A kappa + (gamma dt / 2) K) x* = (A kappa - (gamma dt / 2) K) x^n
;;;     (A kappa + d K) x^(n+1) = A (c* + b (c* - c^n)),
;;;
;;; b = (1 - gamma)^2 / (gamma (2 - gamma)), d = (1 - gamma) dt / (2 - gamma).
;;; With gamma = 2 - sqrt 2, d = gamma dt / 2: both solves share a matrix.
;;; L-stable, so stiff modes are damped, not left ringing as by
;;; Crank-Nicolson.
;;;
;;; :SBDF2 (Ascher, Ruuth and Wetton 1995) is the two-step form of :IMEX:
;;; BDF2 for diffusion, the reactions extrapolated explicitly,
;;;
;;;     (3/2 c^(n+1) - 2 c^n + 1/2 c^(n-1)) / dt = -A^-1 K x^(n+1) + 2 f^n - f^(n-1),
;;;
;;; solved as (A kappa + (2 dt / 3) K) x^(n+1) = A (c^n + (c^n - c^(n-1)) / 3
;;; + (2 dt / 3) (f^n + (f^n - f^(n-1)))). Its fixed point is K x = A f, the
;;; discrete steady state at any dt, as for :IMEX. Being two-step, it needs
;;; the previous level: the first step is IMEX Euler, and so is any step
;;; after the state was changed between steps or the step size changed
;;; (the history keeps the state it left, and a mismatch restarts). A
;;; two-step formula fed a state changed from outside would turn the change
;;; into a rate and carry a third of it into the next step.
;;;
;;; Neither is positivity-preserving at every step size: no linear method
;;; of order above one is unconditionally positive (Bolley and Crouzeix
;;; 1978). Each step is therefore checked, and a run that goes negative
;;; stops with NEGATIVE-CONCENTRATION instead of carrying on. Both are
;;; restricted to worlds without a flow field: their mass balance with
;;; boundary outflow is a multistep budget the export record does not keep.

(defparameter *tr-bdf2-gamma* (- 2d0 (sqrt 2d0))
  "The TR-BDF2 stage fraction gamma = 2 - sqrt 2 (Bank et al. 1985): the one
that gives both implicit solves the same matrix and minimises the local
error constant (Hosea and Shampine 1996).")

(defparameter *negativity-tolerance* 1d-9
  "How far below zero CHECK-NON-NEGATIVE lets a species go, relative to the
largest absolute amount of that species in the world: room for solver
round-off (the implicit solves stop at a relative residual of 1e-15), not
for a real undershoot.")

(define-condition negative-concentration (error)
  ((species :initarg :species :reader negative-concentration-species)
   (cell :initarg :cell :reader negative-concentration-cell)
   (value :initarg :value :reader negative-concentration-value)
   (scheme :initarg :scheme :reader negative-concentration-scheme))
  (:report (lambda (c stream)
             (format stream "~s went negative: ~,3e in cell ~s under the ~s scheme; ~
                             take a smaller step or use :IMEX or :IMPLICIT, which are positive at any step"
                     (negative-concentration-species c) (negative-concentration-value c)
                     (negative-concentration-cell c) (negative-concentration-scheme c))))
  (:documentation "Signalled by CHECK-NON-NEGATIVE when a second-order step
leaves a species below zero by more than *NEGATIVITY-TOLERANCE*: the step
was too large for the scheme to stay positive."))

(defun check-non-negative (world)
  "Return WORLD if no species in any cell is below zero by more than
*NEGATIVITY-TOLERANCE* times that species' largest absolute amount; signal
NEGATIVE-CONCENTRATION for the most negative one otherwise."
  (let ((state (mechanistic-world-state world)))
    (loop for species in (mechanistic-world-species-list world)
          for s from 0
          do (let ((scale 0d0) (worst 0d0) (where 0))
               (dotimes (i (array-dimension state 0))
                 (let ((v (aref state i s)))
                   (setf scale (max scale (abs v)))
                   (when (< v worst) (setf worst v where i))))
               (when (< worst (- (* *negativity-tolerance* scale)))
                 (error 'negative-concentration
                        :species (species-name species) :value worst
                        :cell (index->cell-id (mechanistic-world-cell-index world) where)
                        :scheme (mechanistic-world-diffusion-scheme world)))))
    world))

(defun check-no-flow-field (world)
  "Signal an error if WORLD has a flow field: the second-order schemes do
not advect (see above). Returns WORLD."
  (when (mechanistic-world-face-fluxes world)
    (error "The ~s scheme does not advect: use :IMPLICIT or :IMEX with a flow field"
           (mechanistic-world-diffusion-scheme world)))
  world)

(defun extrapolated-array (current previous factor)
  "Return a fresh array CURRENT + FACTOR (CURRENT - PREVIOUS), element by
element (arrays of one shape). Exactly CURRENT where the two agree."
  (let ((result (make-array (array-dimensions current) :element-type 'double-float)))
    (dotimes (k (array-total-size current) result)
      (let ((c (row-major-aref current k)))
        (setf (row-major-aref result k) (+ c (* factor (- c (row-major-aref previous k)))))))))

(defun tr-bdf2-diffusion-substep! (world dt)
  "Advance WORLD by DT of diffusion by TR-BDF2 (see above): the trapezoidal
stage as an explicit half (DIFFUSION-SUBSTEP!) and an implicit half
\(IMPLICIT-DIFFUSION-SUBSTEP!) of gamma DT / 2 each, then the BDF2 stage,
an IMPLICIT-DIFFUSION-SUBSTEP! of (1 - gamma) DT / (2 - gamma) from
c* + b (c* - c^n). Second order, stable at any DT, not positive at every
DT. Species that do not diffuse pass through unchanged. Signals an error
with a flow field. Returns WORLD."
  (check-no-flow-field world)
  (let* ((gamma *tr-bdf2-gamma*)
         (start (alexandria:copy-array (mechanistic-world-state world)))
         (half (* 0.5d0 gamma dt)))
    (diffusion-substep! world half)
    (implicit-diffusion-substep! world half)
    (setf (mechanistic-world-state world)
          (extrapolated-array (mechanistic-world-state world) start
                              (/ (expt (- 1d0 gamma) 2) (* gamma (- 2d0 gamma)))))
    (implicit-diffusion-substep! world (/ (* (- 1d0 gamma) dt) (- 2d0 gamma)))
    world))

(defstruct (multistep-history (:constructor make-multistep-history (state rates result dt)))
  "What :SBDF2 keeps of its last step: the STATE it started from, c^(n-1),
the reaction RATES there, f^(n-1), the state it left, RESULT, and its DT."
  state rates result dt)

(defun sbdf2-continues-p (history state dt)
  "Return true when HISTORY (a MULTISTEP-HISTORY or NIL) can continue into
a step of DT from STATE: it exists, had the same DT, and left exactly
STATE."
  (and history
       (= dt (multistep-history-dt history))
       (equalp state (multistep-history-result history))))

(defun sbdf2-step! (world dt)
  "Advance WORLD by DT of SBDF2 (see above): when its MULTISTEP-HISTORY
continues (SBDF2-CONTINUES-P), an IMPLICIT-DIFFUSION-SUBSTEP! of 2 DT / 3
from c^n + (c^n - c^(n-1)) / 3 + (2 DT / 3) (f^n + (f^n - f^(n-1)));
otherwise an IMEX Euler step (ADD-SCALED-RATES! then a backward Euler
step of DT). Records the new history in WORLD. Signals an error with a
flow field. Returns WORLD."
  (check-no-flow-field world)
  (let ((state (alexandria:copy-array (mechanistic-world-state world)))
        (rates (reaction-rate-array world))
        (history (mechanistic-world-multistep-history world)))
    (if (sbdf2-continues-p history state dt)
        (let ((reaction (extrapolated-array rates (multistep-history-rates history) 1d0))
              (rhs (extrapolated-array state (multistep-history-state history) (/ 1d0 3d0)))
              (two-thirds (/ (* 2d0 dt) 3d0)))
          (dotimes (k (array-total-size rhs))
            (incf (row-major-aref rhs k) (* two-thirds (row-major-aref reaction k))))
          (setf (mechanistic-world-state world) rhs)
          (implicit-diffusion-substep! world two-thirds))
        (progn (add-scaled-rates! world dt rates)
               (implicit-diffusion-substep! world dt)))
    (setf (mechanistic-world-multistep-history world)
          (make-multistep-history state rates (alexandria:copy-array (mechanistic-world-state world)) dt))
    world))

(defun scheme-diffusion-substep! (world dt)
  "Advance WORLD by DT of diffusion with the world's own DIFFUSION-SCHEME:
DIFFUSION-SUBSTEP! for :EXPLICIT, TR-BDF2-DIFFUSION-SUBSTEP! for :TR-BDF2,
IMPLICIT-DIFFUSION-SUBSTEP! for :IMPLICIT, :IMEX and :SBDF2 (diffusion alone
from one level is backward Euler there). Returns WORLD."
  (ecase (mechanistic-world-diffusion-scheme world)
    (:explicit (diffusion-substep! world dt))
    (:tr-bdf2 (tr-bdf2-diffusion-substep! world dt))
    ((:implicit :imex :sbdf2) (implicit-diffusion-substep! world dt)))
  world)

;;; The :IMEX scheme is not split. One explicit Euler reaction step followed
;;; by one backward Euler diffusion step is exactly IMEX Euler,
;;;
;;;     (A + dt K) c' = A (c + dt f(c)),
;;;
;;; whose fixed point is K c = A f(c): the steady state of the discrete
;;; equations, at any dt. Strang splitting does not have this property: its
;;; fixed point is off by O(dt), and by much more for modes that diffusion
;;; damps within one step (measured 2026-11-24: 11% error in the steady
;;; profile around a single producer at k dt = 0.1). Both are first order
;;; in time for transients (backward Euler); Strang's RK4 tolerates stiffer
;;; reactions.

(defun step-mechanistic! (world)
  "Advance WORLD by one tick of its own DT. For DIFFUSION-SCHEME :EXPLICIT,
:IMPLICIT or :TR-BDF2, by Strang splitting - RK4 reaction half-step, full
diffusion step, reaction half-step (see the file header). For :IMEX, by
IMEX Euler - EULER-REACTION-SUBSTEP! then IMPLICIT-DIFFUSION-SUBSTEP!,
which keeps steady states exact (see above); for :SBDF2, by its
second-order form (SBDF2-STEP!). After a :TR-BDF2 or :SBDF2 step, checks
that nothing went negative (CHECK-NON-NEGATIVE)."
  (let ((dt (mechanistic-world-dt world))
        (scheme (mechanistic-world-diffusion-scheme world)))
    (case scheme
      (:imex (euler-reaction-substep! world dt)
       (implicit-diffusion-substep! world dt))
      (:sbdf2 (sbdf2-step! world dt))
      (t (reaction-substep! world (/ dt 2.0d0))
       (scheme-diffusion-substep! world dt)
       (reaction-substep! world (/ dt 2.0d0))))
    (when (member scheme '(:tr-bdf2 :sbdf2))
      (check-non-negative world)))
  (incf (mechanistic-world-tick world))
  world)

(defun run-mechanistic! (world n-ticks)
  "Advance WORLD by N-TICKS calls to STEP-MECHANISTIC! and return WORLD.
One lparallel kernel is held for the whole run (CALL-WITH-KERNEL), instead
of one being started and stopped by every PMAP-CELL-RANGE! call - three per
tick."
  (call-with-kernel (lambda () (dotimes (k n-ticks) (step-mechanistic! world))))
  world)
