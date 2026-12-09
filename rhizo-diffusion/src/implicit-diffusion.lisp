(in-package :rhizo-diffusion)

;;; Implicit (backward Euler) diffusion - PLAN.md, Phase 1, step 6.
;;;
;;; The explicit step is stable only below STABLE-TIMESTEP, which the
;;; smallest cell sets (a 1,600-cell nearest-seed grid has cells from 8 to
;;; over 400 pixels). A run that must span slow diffusion and a fast event
;;; cannot afford that. Backward Euler is stable at any step:
;;;
;;;     (A + dt K) c' = A c
;;;
;;; with A the diagonal of cell areas and K the symmetric two-point-flux
;;; matrix held by the FLUX-STENCIL, (K x)_i = sum_j D_ij g_ij (x_i - x_j),
;;; D_ij the harmonic mean of the two cells' diffusivities. The
;;; matrix is symmetric positive definite, so it is solved by conjugate
;;; gradient with a Jacobi (diagonal) preconditioner. It is also an
;;; M-matrix, so the step obeys a discrete maximum principle: no new extrema
;;; and no negative concentrations, at any dt.
;;;
;;; Measured, not assumed: mass. Every row of K sums to zero, so
;;; sum_i A_i c'_i = sum_i b_i - sum_i r_i, where r is the solver residual.
;;; Mass is conserved only as well as the linear system is solved, hence the
;;; tight default tolerance, and an error rather than a silent result if CG
;;; does not converge. Backward Euler is first order in time; Strang
;;; splitting with it is first order overall.

(defparameter *implicit-tolerance* 1.0d-15
  "Default relative residual ||b - M x|| / ||b|| at which CONJUGATE-GRADIENT
stops. Mass is conserved to about this relative accuracy per step (see file
header). Measured 2026-11-24 on a 1,600-cell nearest-seed grid: 1e-13 left
4e-15 mass error per step (1.4e-11 over 4,466 steps); 1e-15 leaves 8e-16 to
1e-15 per step, i.e. round-off, for 1-5 extra CG iterations. CG still
converged at 3e-16 there.")

(defun vector-dot (u v)
  "Return the dot product of double-float vectors U and V."
  (declare (optimize (speed 3) (safety 1)) (type (simple-array double-float (*)) u v))
  (loop for i below (length u) sum (* (aref u i) (aref v i)) of-type double-float))

(define-condition linear-solver-failure (error)
  ((solver :initarg :solver :reader linear-solver-failure-solver)
   (iterations :initarg :iterations :reader linear-solver-failure-iterations)
   (residual :initarg :residual :reader linear-solver-failure-residual))
  (:report (lambda (c stream)
             (format stream "~a: no convergence after ~d iterations (relative residual ~,2e)"
                     (linear-solver-failure-solver c) (linear-solver-failure-iterations c)
                     (linear-solver-failure-residual c))))
  (:documentation "Signalled by CONJUGATE-GRADIENT and BICGSTAB when they do
not reach their tolerance, so a caller with a fallback (e.g. a smaller time
step, RUN-RICHARDS) can handle exactly this failure."))

(defun jacobi-preconditioner (inverse-diagonal)
  "Return a function from a double-float vector v to a fresh vector: v
scaled element-wise by INVERSE-DIAGONAL (the Jacobi preconditioner), or a
copy of v when INVERSE-DIAGONAL is NIL."
  (if inverse-diagonal
      (lambda (v)
        (declare (type (simple-array double-float (*)) v inverse-diagonal))
        (let ((w (make-array (length v) :element-type 'double-float)))
          (dotimes (i (length v) w)
            (setf (aref w i) (* (aref inverse-diagonal i) (aref v i))))))
      #'copy-seq))

(defun conjugate-gradient (apply-matrix b x0 &key inverse-diagonal preconditioner
                                                  (tolerance *implicit-tolerance*)
                                                  (max-iterations 10000))
  "Solve M x = B for a symmetric positive definite M given as APPLY-MATRIX,
a function from a double-float vector to a fresh vector M v. Starts from X0
and preconditions with PRECONDITIONER (a symmetric function from a vector
to a fresh vector, e.g. ILU-PRECONDITIONER :SYMMETRIC T) when given, else
with INVERSE-DIAGONAL (a vector of 1/M_ii; Jacobi) when given. Stops when ||B - M x|| <= TOLERANCE * ||B||. Returns (VALUES X
ITERATIONS RELATIVE-RESIDUAL), with X fresh; B and X0 are not modified.
Signals LINEAR-SOLVER-FAILURE if MAX-ITERATIONS pass without convergence."
  (declare (type (simple-array double-float (*)) b x0))
  (let* ((n (length b))
         (b-norm (sqrt (vector-dot b b)))
         (x (copy-seq x0))
         (r (let ((mx (funcall apply-matrix x0)))
              (map '(simple-array double-float (*)) #'- b mx)))
         (precondition (or preconditioner (jacobi-preconditioner inverse-diagonal)))
         (z (funcall precondition r))
         (p (copy-seq z))
         (rz (vector-dot r z)))
    (declare (type (simple-array double-float (*)) x r z p) (type double-float rz))
    (when (zerop b-norm)
      (return-from conjugate-gradient
        (values (make-array n :element-type 'double-float :initial-element 0d0) 0 0d0)))
    (loop for iteration from 0
          for residual = (/ (sqrt (vector-dot r r)) b-norm)
          when (<= residual tolerance)
            do (return-from conjugate-gradient (values x iteration residual))
          when (>= iteration max-iterations)
            do (error 'linear-solver-failure :solver 'conjugate-gradient
                                             :iterations iteration :residual residual)
          do (let* ((mp (funcall apply-matrix p))
                    (alpha (/ rz (vector-dot p mp))))
               (declare (type (simple-array double-float (*)) mp) (type double-float alpha))
               (dotimes (i n)
                 (incf (aref x i) (* alpha (aref p i)))
                 (decf (aref r i) (* alpha (aref mp i))))
               (setf z (funcall precondition r))
               (let ((rz-new (vector-dot r z)))
                 (dotimes (i n)
                   (setf (aref p i) (+ (aref z i) (* (/ rz-new rz) (aref p i)))))
                 (setf rz rz-new))))))

(defun vector-axpy (a x y)
  "Return a fresh vector A X + Y of double-float vectors X and Y."
  (declare (optimize (speed 3) (safety 1)) (type double-float a)
           (type (simple-array double-float (*)) x y))
  (let ((z (make-array (length x) :element-type 'double-float)))
    (dotimes (i (length x) z)
      (setf (aref z i) (+ (* a (aref x i)) (aref y i))))))

(defun vector-norm (v)
  "Return the Euclidean norm of the double-float vector V."
  (sqrt (vector-dot v v)))

(defun residual-vector (apply-matrix b x)
  "Return a fresh vector B - M X, M given as APPLY-MATRIX."
  (vector-axpy -1d0 (funcall apply-matrix x) b))

(defun bicgstab (apply-matrix b x0 &key inverse-diagonal preconditioner (tolerance *implicit-tolerance*)
                                        (max-iterations 10000))
  "Solve M x = B for a general (non-symmetric) nonsingular M given as
APPLY-MATRIX, a function from a double-float vector to a fresh vector M v,
by the stabilised biconjugate gradient method (van der Vorst 1992), right-
preconditioned with PRECONDITIONER (a function from a vector to a fresh
vector, e.g. ILU-PRECONDITIONER) when given, else with INVERSE-DIAGONAL
\(Jacobi) when given. Starts from X0.
Convergence is judged on the true residual ||B - M x|| <= TOLERANCE ||B||:
when the recurred residual says converged but the true one does not, the
iteration restarts from the true residual. Returns (VALUES X ITERATIONS
RELATIVE-RESIDUAL), X fresh; B and X0 are not modified. Signals
LINEAR-SOLVER-FAILURE after MAX-ITERATIONS, or on a breakdown it cannot
restart from."
  (declare (type (simple-array double-float (*)) b x0))
  (let* ((n (length b))
         (b-norm (vector-norm b))
         (precondition (or preconditioner (jacobi-preconditioner inverse-diagonal)))
         (x (copy-seq x0))
         (iterations 0))
    (declare (type fixnum iterations))
    (when (zerop b-norm)
      (return-from bicgstab (values (make-array n :element-type 'double-float :initial-element 0d0)
                                    0 0d0)))
    (flet ((fail (residual)
             (error 'linear-solver-failure :solver 'bicgstab :iterations iterations
                                           :residual residual)))
      (loop ; one pass per (re)start from the true residual
        (let* ((r (residual-vector apply-matrix b x))
               (residual (/ (vector-norm r) b-norm))
               (r-hat (copy-seq r))
               (p (make-array n :element-type 'double-float :initial-element 0d0))
               (v (make-array n :element-type 'double-float :initial-element 0d0))
               (rho 1d0) (alpha 1d0) (omega 1d0)
               (restart nil))
          (declare (type double-float residual rho alpha omega))
          (when (<= residual tolerance)
            (return-from bicgstab (values x iterations residual)))
          (loop until restart
                do (when (>= iterations max-iterations) (fail residual))
                   (incf iterations)
                   (let ((rho-new (vector-dot r-hat r)))
                     (when (zerop rho-new) (fail residual))
                     (let ((beta (* (/ rho-new rho) (/ alpha omega))))
                       ;; p = r + beta (p - omega v)
                       (dotimes (i n)
                         (setf (aref p i) (+ (aref r i)
                                             (* beta (- (aref p i) (* omega (aref v i))))))))
                     (setf rho rho-new)
                     (let* ((p-hat (funcall precondition p))
                            (av (funcall apply-matrix p-hat))
                            (denominator (vector-dot r-hat av)))
                       (when (zerop denominator) (fail residual))
                       (setf v av
                             alpha (/ rho denominator))
                       (let* ((s (vector-axpy (- alpha) v r))
                              (s-hat (funcall precondition s))
                              (ts (funcall apply-matrix s-hat))
                              (tt (vector-dot ts ts)))
                         (setf omega (if (zerop tt) 0d0 (/ (vector-dot ts s) tt)))
                         (dotimes (i n)
                           (incf (aref x i) (+ (* alpha (aref p-hat i)) (* omega (aref s-hat i)))))
                         (setf r (vector-axpy (- omega) ts s)
                               residual (/ (vector-norm r) b-norm))
                         (when (or (<= residual tolerance) (zerop omega))
                           (setf restart t))))))
          ;; confirm on the true residual; otherwise restart from it
          (let ((true-residual (/ (vector-norm (residual-vector apply-matrix b x)) b-norm)))
            (when (<= true-residual tolerance)
              (return-from bicgstab (values x iterations true-residual)))
            (when (>= iterations max-iterations) (fail true-residual))))))))

(defun apply-csr-matrix (stencil diagonal off-diagonal x)
  "Return a fresh vector M X for the general sparse matrix M with the
sparsity of STENCIL: row i is DIAGONAL_i X_i plus, over cell i's faces k,
OFF-DIAGONAL_k X_(neighbour across k). Neither symmetry nor zero row sums
are assumed (Newton Jacobians, upwind advection)."
  (declare (optimize (speed 3) (safety 1))
           (type (simple-array double-float (*)) diagonal off-diagonal x))
  (let* ((offsets (flux-stencil-offsets stencil))
         (neighbors (flux-stencil-neighbors stencil))
         (n (length diagonal))
         (y (make-array n :element-type 'double-float)))
    (declare (type (simple-array fixnum (*)) offsets neighbors))
    (dotimes (i n y)
      (let ((sum (* (aref diagonal i) (aref x i))))
        (declare (type double-float sum))
        (loop for k of-type fixnum from (aref offsets i) below (aref offsets (1+ i))
              do (incf sum (* (aref off-diagonal k) (aref x (aref neighbors k)))))
        (setf (aref y i) sum)))))

(defun implicit-matrix-product (stencil dt diffusivity x &optional capacity)
  "Return a fresh vector (A kappa + DT K) X, with A the cell areas, kappa the
storage CAPACITY (one value per cell, default 1) and K the two-point-flux
matrix of STENCIL weighted by face diffusivity (harmonic mean of
DIFFUSIVITY, one value per cell) - the backward Euler matrix."
  (let* ((areas (flux-stencil-areas stencil))
         (n (length areas))
         (y (make-array n :element-type 'double-float)))
    (dotimes (i n y)
      (setf (aref y i) (- (* (aref areas i) (if capacity (aref capacity i) 1d0) (aref x i))
                          (* dt (stencil-net-flux stencil x diffusivity i)))))))

(defun implicit-inverse-diagonal (stencil dt diffusivity &optional capacity)
  "Return a fresh vector of 1 / (A_i kappa_i + DT * STENCIL-TOTAL-CONDUCTANCE):
the Jacobi preconditioner for IMPLICIT-MATRIX-PRODUCT with the same
arguments."
  (let* ((areas (flux-stencil-areas stencil))
         (inverse (make-array (length areas) :element-type 'double-float)))
    (dotimes (i (length areas) inverse)
      (setf (aref inverse i)
            (/ 1.0d0 (+ (* (aref areas i) (if capacity (aref capacity i) 1d0))
                        (* dt (stencil-total-conductance stencil diffusivity i))))))))

;;; The same matrix, precomputed for speed. IMPLICIT-MATRIX-PRODUCT
;;; recomputes every face's harmonic-mean diffusivity on every call, i.e.
;;; on every CG iteration; a solve now builds the face coefficients
;;; dt D_face g once (FACE-COEFFICIENTS) and applies the matrix with a typed
;;; loop (APPLY-IMPLICIT-MATRIX). Measured 2026-11-24 on a 12-patch tagged
;;; world (900 cells): the 12 solves of a step took 648 ms before.

(defun face-coefficients (stencil dt diffusivity)
  "Return a fresh vector with one entry per face of STENCIL, in its order:
DT times the HARMONIC-MEAN of the two cells' DIFFUSIVITY times the face's
conductance - the off-diagonal weights of the backward Euler matrix."
  (let* ((offsets (flux-stencil-offsets stencil))
         (neighbors (flux-stencil-neighbors stencil))
         (conductances (flux-stencil-conductances stencil))
         (coefficients (make-array (length conductances) :element-type 'double-float)))
    (declare (type (simple-array double-float (*)) diffusivity))
    (dotimes (i (length (flux-stencil-areas stencil)) coefficients)
      (loop for k from (aref offsets i) below (aref offsets (1+ i))
            do (setf (aref coefficients k)
                     (* dt (aref conductances k)
                        (harmonic-mean (aref diffusivity i) (aref diffusivity (aref neighbors k)))))))))

(defun capacity-diagonal (stencil capacity)
  "Return a fresh vector of cell area times storage CAPACITY (one value per
cell; 1 when CAPACITY is NIL) for STENCIL's cells."
  (let ((areas (flux-stencil-areas stencil)))
    (if capacity
        (map '(simple-array double-float (*)) #'* areas capacity)
        (copy-seq areas))))

(defun apply-implicit-matrix (stencil coefficients diagonal x)
  "Return a fresh vector (A kappa + dt K) X, with DIAGONAL the A kappa of
CAPACITY-DIAGONAL and COEFFICIENTS the dt D_face g of FACE-COEFFICIENTS:
row i is DIAGONAL_i x_i + sum over faces of coefficient (x_i - x_j). Equal
to IMPLICIT-MATRIX-PRODUCT, without recomputing face diffusivities."
  (declare (optimize (speed 3) (safety 1))
           (type (simple-array double-float (*)) coefficients diagonal x))
  (let* ((offsets (flux-stencil-offsets stencil))
         (neighbors (flux-stencil-neighbors stencil))
         (n (length diagonal))
         (y (make-array n :element-type 'double-float)))
    (declare (type (simple-array fixnum (*)) offsets neighbors))
    (dotimes (i n y)
      (let ((xi (aref x i))
            (sum 0d0))
        (declare (type double-float xi sum))
        (loop for k of-type fixnum from (aref offsets i) below (aref offsets (1+ i))
              do (incf sum (* (aref coefficients k) (- xi (aref x (aref neighbors k))))))
        (setf (aref y i) (+ (* (aref diagonal i) xi) sum))))))

(defun implicit-diffusion-column (stencil dt diffusivity column
                                  &key (tolerance *implicit-tolerance*) capacity (preconditioner :jacobi))
  "Return the amounts after one backward Euler diffusion step of DT from
COLUMN (one species' amounts per cell volume), with DIFFUSIVITY that
species' value in each cell and CAPACITY its storage capacity kappa (one
value per cell; NIL for 1): kappa x', where x' solves (A kappa + DT K) x' =
A COLUMN, x = m / kappa being what diffusion equalises. PRECONDITIONER is
:JACOBI or :ILU (incomplete Cholesky, IC(0): fewer, dearer iterations - it
pays at large DT and on graded meshes). Second value: the number of CG
iterations."
  (let* ((areas (flux-stencil-areas stencil))
         (offsets (flux-stencil-offsets stencil))
         (b (map '(simple-array double-float (*)) #'* areas column))
         (coefficients (face-coefficients stencil dt diffusivity))
         (diagonal (capacity-diagonal stencil capacity))
         (inverse (make-array (length areas) :element-type 'double-float)))
    (dotimes (i (length areas))
      (setf (aref inverse i)
            (/ 1d0 (+ (aref diagonal i)
                      (loop for k from (aref offsets i) below (aref offsets (1+ i))
                            sum (aref coefficients k))))))
    (multiple-value-bind (solution iterations)
        (conjugate-gradient (lambda (v) (apply-implicit-matrix stencil coefficients diagonal v))
                            b (intensity-column column capacity)
                            :inverse-diagonal inverse
                            :preconditioner (when (eq (check-preconditioner preconditioner) :ilu)
                                              (implicit-matrix-ilu stencil coefficients diagonal))
                            :tolerance tolerance)
      (values (if capacity (map '(simple-array double-float (*)) #'* capacity solution) solution)
              iterations))))

;;; Steady states (PLAN.md, Phase 6). A species with first-order decay k
;;; produced at s per unit volume settles where (k A + K) c = A s: the
;;; backward Euler matrix with dt = 1 and capacity k, so the step above
;;; solves it directly - no long run toward the steady state, and no
;;; splitting error in it.

(defun cell-values (cell-index field)
  "Return a fresh double-float vector of FIELD - a number, or a function of
a cell id - at every cell, in CELL-INDEX order."
  (let ((values (make-array (cell-index-count cell-index) :element-type 'double-float)))
    (dotimes (i (length values) values)
      (setf (aref values i)
            (float (if (functionp field) (funcall field (index->cell-id cell-index i)) field) 1d0)))))

(defun steady-state-concentrations (tessellation diffusivity decay-rate source
                                    &key cell-index (tolerance *implicit-tolerance*)
                                         (preconditioner :ilu))
  "Return a fresh vector, in CELL-INDEX order (a fresh index by default),
of the steady concentrations on TESSELLATION of one species with
DIFFUSIVITY and first-order DECAY-RATE (numbers or functions of a cell
id), produced at SOURCE (a function of a cell id: amount per cell volume
per time), with no flux through the outer boundary: the solution of (k A +
K) c = A s, K the two-point-flux matrix with face diffusivities the
harmonic mean of the two cells' (so a cell of zero diffusivity is a wall).
Symmetric positive definite, solved by CG, preconditioned by IC(0)
\(PRECONDITIONER :ILU; :JACOBI is 1.6-1.8x slower on graded 3D meshes).
Second value: the number of CG iterations. Signals an error unless every
cell decays (k > 0)."
  (let* ((cell-index (or cell-index (make-cell-index tessellation)))
         (decay (cell-values cell-index decay-rate)))
    (unless (every #'plusp decay)
      (error "STEADY-STATE-CONCENTRATIONS: every cell needs a positive decay rate"))
    (multiple-value-bind (amounts iterations)
        (implicit-diffusion-column (make-flux-stencil tessellation cell-index) 1d0
                                   (cell-values cell-index diffusivity) (cell-values cell-index source)
                                   :tolerance tolerance :capacity decay
                                   :preconditioner preconditioner)
      (values (map '(simple-array double-float (*)) #'/ amounts decay) iterations))))

;;; Advection with implicit upwinding (PLAN.md, Phase 5). With a flow
;;; field (SET-FLOW-FIELD!), each dissolved species solves
;;;
;;;   A kappa x' + dt (K x' + U x' + B x') = A m,      m' = kappa x',
;;;
;;; U the upwind advection matrix - the flux out of i through face k carries
;;; x_i when it leaves i, x_j when it enters - and B the diagonal of
;;; boundary outflows. Not symmetric, so BICGSTAB. It is an M-matrix, so no
;;; new extrema; first-order upwinding adds a numerical dispersion v dx / 2
;;; (+ v^2 dt / 2 from backward Euler), measured in the tests. With kappa
;;; the water content after the flow step and the fluxes of that step, a
;;; uniform concentration stays uniform: the water balance and the solute
;;; balance are the same equation - unless roots take water, which leaves
;;; its solute behind (flow-signalling.lisp). U's columns sum to the
;;; outflows on the diagonal, so the matrix is an M-matrix with or without
;;; that sink. Interior fluxes cancel in pairs, so the
;;; amount lost is exactly dt sum_i B_i x'_i, which the world records as an
;;; export.

(defparameter *advection-tolerance* 1d-14
  "Relative residual at which BICGSTAB stops for an advection-diffusion
solve: amounts are conserved to about this accuracy per step. CG reaches
1e-15 on the symmetric diffusion system (*IMPLICIT-TOLERANCE*); BiCGSTAB's
true residual does not always get there.")

(defun advection-diffusion-column (stencil dt diffusivity column capacity face-fluxes
                                   boundary-outflows &key (tolerance *advection-tolerance*)
                                                          limiter geometry (preconditioner :jacobi)
                                                          (max-corrections *max-deferred-corrections*)
                                                          (correction-tolerance *deferred-correction-tolerance*))
  "Return (values AMOUNTS ITERATIONS EXPORTED CORRECTIONS): one backward
Euler step of DT of advection (FACE-FLUXES per stencil face,
BOUNDARY-OUTFLOWS per cell or NIL) and diffusion (DIFFUSIVITY per cell) of
COLUMN, one species' amounts per cell volume with storage CAPACITY (per
cell, or NIL for 1) - see above. Face values are upwind when LIMITER is
NIL; otherwise LIMITER (a function psi(r), see ADVECTION-LIMITER) limits
second-order face values built on GEOMETRY (MAKE-ADVECTION-GEOMETRY),
solved by deferred correction (flux-limiter.lisp) until the cell values
change by at most CORRECTION-TOLERANCE (relative, max norm), signalling
DEFERRED-CORRECTION-FAILURE after MAX-CORRECTIONS. EXPORTED is the amount
carried out through the boundary during the step (area-weighted, as
SPECIES-MASS); ITERATIONS the most BiCGSTAB iterations of any solve;
CORRECTIONS the number of deferred corrections (0 for upwind).
PRECONDITIONER is :JACOBI or :ILU (ILU(0), factored once per step)."
  (declare (type (simple-array double-float (*)) face-fluxes))
  (let* ((areas (flux-stencil-areas stencil))
         (offsets (flux-stencil-offsets stencil))
         (neighbors (flux-stencil-neighbors stencil))
         (n (length areas))
         (coefficients (face-coefficients stencil dt diffusivity))
         (diagonal (capacity-diagonal stencil capacity))
         (off (make-array (length neighbors) :element-type 'double-float))
         (b (map '(simple-array double-float (*)) #'* areas column)))
    (dotimes (i n)
      (when boundary-outflows
        (incf (aref diagonal i) (* dt (aref boundary-outflows i))))
      (loop for k from (aref offsets i) below (aref offsets (1+ i))
            for q = (aref face-fluxes k)
            do (incf (aref diagonal i) (+ (aref coefficients k) (* dt (max q 0d0))))
               (setf (aref off k) (- (+ (aref coefficients k) (* dt (max (- q) 0d0)))))))
    (let ((inverse (safe-inverse-diagonal diagonal))
          (ilu (when (eq (check-preconditioner preconditioner) :ilu)
                 (ilu-preconditioner (ilu0-factor stencil diagonal off))))
          (corrections 0))
      (flet ((solve (rhs x0)
               (bicgstab (lambda (v) (apply-csr-matrix stencil diagonal off v))
                         rhs x0 :inverse-diagonal inverse :preconditioner ilu :tolerance tolerance)))
        (multiple-value-bind (x iterations) (solve b (intensity-column column capacity))
          (when limiter
            (loop
              (let ((rhs (corrected-right-hand-side
                          stencil b dt (limited-correction-fluxes stencil geometry face-fluxes x limiter))))
                (multiple-value-bind (x-new its) (solve rhs x)
                  (incf corrections)
                  (setf iterations (max iterations its))
                  (let ((change (relative-change x-new x)))
                    (setf x x-new)
                    (cond ((<= change correction-tolerance) (return))
                          ((>= corrections max-corrections)
                           (error 'deferred-correction-failure :corrections corrections
                                                               :change change))))))))
          (values (if capacity (map '(simple-array double-float (*)) #'* capacity x) x)
                  iterations
                  (if boundary-outflows
                      (* dt (loop for i below n sum (* (aref boundary-outflows i) (aref x i))))
                      0d0)
                  corrections))))))

(defun corrected-right-hand-side (stencil b dt corrections)
  "Return a fresh vector B_i - DT * (sum of CORRECTIONS over cell i's faces):
the backward Euler right-hand side with the limited-minus-upwind face
fluxes (LIMITED-CORRECTION-FLUXES) moved to it."
  (declare (type (simple-array double-float (*)) b corrections) (type double-float dt))
  (let ((offsets (flux-stencil-offsets stencil))
        (rhs (copy-seq b)))
    (declare (type (simple-array fixnum (*)) offsets))
    (dotimes (i (length b) rhs)
      (loop for k from (aref offsets i) below (aref offsets (1+ i))
            do (decf (aref rhs i) (* dt (aref corrections k)))))))

(defun relative-change (new old)
  "Return max_i |NEW_i - OLD_i| / max_i |NEW_i| (0 when both are zero): how
much an iterate moved, relative to its size."
  (let ((change (loop for a across new for b across old maximize (abs (- a b))))
        (scale (loop for a across new maximize (abs a))))
    (if (zerop scale) (if (zerop change) 0d0 most-positive-double-float) (/ change scale))))

(defun safe-inverse-diagonal (diagonal)
  "Return a fresh vector of 1 / DIAGONAL_i, with 1 where DIAGONAL_i is 0:
a Jacobi preconditioner that cannot divide by zero."
  (map '(simple-array double-float (*)) (lambda (d) (if (zerop d) 1d0 (/ 1d0 d))) diagonal))

(defun implicit-diffusion-substep! (world dt &key (tolerance *implicit-tolerance*))
  "Advance every mobile species of WORLD by DT of backward Euler
finite-volume diffusion (see the file header), stable at any DT, with the
world's per-cell diffusivities - and, when WORLD has a flow field
\(SET-FLOW-FIELD!), upwind advection of every dissolved species (free-water
diffusivity above zero; ADVECTION-DIFFUSION-COLUMN), recording what leaves
in its exports. Species with zero diffusivity in every cell and no flow
pass through unchanged. Returns WORLD, and as
second value the largest number of CG iterations any species needed."
  (let* ((stencil (mechanistic-world-stencil world))
         (old-state (mechanistic-world-state world))
         (new-state (alexandria:copy-array old-state))
         (diffusivities (mechanistic-world-diffusivities world))
         (capacities (mechanistic-world-capacities world))
         (limiter (let ((name (mechanistic-world-advection-limiter world)))
                    (unless (eq name :upwind) (advection-limiter name))))
         (max-iterations 0))
    (loop for s below (mechanistic-world-n-species world)
          for species in (mechanistic-world-species-list world)
          for diffusivity = (state-column diffusivities s)
          do (cond ((and (mechanistic-world-face-fluxes world)
                         (plusp (species-diffusivity species)))
                    ;; dissolved (free-water D > 0) and the water moves
                    (multiple-value-bind (column iterations exported)
                        (advection-diffusion-column stencil dt diffusivity (state-column old-state s)
                                                    (state-column capacities s)
                                                    (mechanistic-world-face-fluxes world)
                                                    (mechanistic-world-boundary-outflows world)
                                                    :limiter limiter
                                                    :geometry (mechanistic-world-advection-geometry world)
                                                    :preconditioner (mechanistic-world-preconditioner world))
                      (setf max-iterations (max max-iterations iterations))
                      (incf (aref (mechanistic-world-exports world) s) exported)
                      (dotimes (i (length column))
                        (setf (aref new-state i s) (aref column i)))))
                   ((some #'plusp diffusivity)
                    (multiple-value-bind (column iterations)
                        (implicit-diffusion-column stencil dt diffusivity (state-column old-state s)
                                                   :tolerance tolerance
                                                   :capacity (state-column capacities s)
                                                   :preconditioner (mechanistic-world-preconditioner world))
                      (setf max-iterations (max max-iterations iterations))
                      (dotimes (i (length column))
                        (setf (aref new-state i s) (aref column i)))))))
    (setf (mechanistic-world-state world) new-state)
    (values world max-iterations)))
