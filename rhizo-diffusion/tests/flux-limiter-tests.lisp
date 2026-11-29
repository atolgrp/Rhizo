(in-package :rhizo-diffusion.tests)
(in-suite rhizo-diffusion-suite)

;;; Flux-limited (TVD) advection on unstructured cells - the follow-up to
;;; Phase 5 named in the report: first-order upwinding adds a numerical
;;; dispersion q dx / 2. The helpers ONE-SPECIES-WORLD, FACE-FLUX-VECTOR and
;;; INDEX-OF come from advection-tests.lisp.

(defun limiter-at (name r) (funcall (advection-limiter name) r))

(test limiters-take-their-published-values
  ;; minmod and superbee (Roe 1986), van Leer (1974), MC (van Leer 1977)
  (loop for (name . expected) in '((:upwind 0 0 0 0 0 0)
                                   (:minmod 0 0 1/2 1 1 1)
                                   (:van-leer 0 0 2/3 1 4/3 3/2)
                                   (:superbee 0 0 1 1 2 2)
                                   (:mc 0 0 3/4 1 3/2 2))
        do (loop for r in '(-1d0 0d0 0.5d0 1d0 2d0 3d0)
                 for psi in expected
                 do (is (< (abs (- (limiter-at name r) psi)) 1d-15)
                        "~a at r = ~a gave ~a, not ~a" name r (limiter-at name r) psi))))

(test limiters-lie-in-the-second-order-tvd-region
  ;; Sweby (1984): 0 <= psi(r) <= min(2r, 2) for r > 0, psi = 0 for r <= 0,
  ;; psi(1) = 1 for second order; all four are symmetric, psi(r)/r = psi(1/r)
  (dolist (name '(:minmod :van-leer :superbee :mc))
    (is (= 1d0 (limiter-at name 1d0)))
    (loop for r from -3d0 to 10d0 by 0.125d0
          for psi = (limiter-at name r)
          do (if (<= r 0d0)
                 (is (= 0d0 psi) "~a at r = ~a" name r)
                 (progn
                   (is (<= 0d0 psi (+ (min (* 2 r) 2d0) 1d-15)) "~a at r = ~a: ~a" name r psi)
                   (is (< (abs (- (/ psi r) (limiter-at name (/ 1d0 r)))) 1d-12)
                       "~a not symmetric at r = ~a" name r))))))

(test unknown-limiter-is-refused
  (signals error (advection-limiter :lax-wendroff))
  (let ((world (one-species-world (make-rectangular-tessellation 2 1)
                                  :initial '((:a . 1d0) (:fixed . 0d0)))))
    (signals error (set-advection-limiter! world :quick))
    (is (eq :upwind (mechanistic-world-advection-limiter world)) "a refused name changes nothing")))

(defun world-geometry (world)
  (make-advection-geometry (mechanistic-world-tessellation world)
                           (mechanistic-world-cell-index world)
                           (mechanistic-world-stencil world)))

(defun field-at-cells (world fn)
  "Test helper: a fresh vector of (FUNCALL FN x y) at each cell's value point."
  (let* ((tess (mechanistic-world-tessellation world))
         (index (mechanistic-world-cell-index world))
         (n (length (flux-stencil-areas (mechanistic-world-stencil world))))
         (v (make-array n :element-type 'double-float)))
    (dotimes (i n v)
      (let ((p (cell-position tess (index->cell-id index i))))
        (setf (aref v i) (float (funcall fn (car p) (cdr p)) 1d0))))))

(test least-squares-gradients-are-exact-for-linear-fields
  (let* ((grid (make-nearest-seed-grid 200 200 100 :seed 3))
         (world (one-species-world (voronoi-grid-tessellation grid)
                                   :initial '((:a . 0d0) (:fixed . 0d0))))
         (x (field-at-cells world (lambda (px py) (+ 2d0 (* 0.3d0 px) (* -0.7d0 py))))))
    (multiple-value-bind (gx gy) (cell-gradients (world-geometry world) (mechanistic-world-stencil world) x)
      (is (every (lambda (g) (< (abs (- g 0.3d0)) 1d-10)) gx))
      (is (every (lambda (g) (< (abs (+ g 0.7d0)) 1d-10)) gy))))
  ;; a row of cells: no neighbour across y, so the y component is 0, not singular
  (let* ((world (one-species-world (make-rectangular-tessellation 6 1)
                                   :initial '((:a . 0d0) (:fixed . 0d0))))
         (x (field-at-cells world (lambda (px py) (declare (ignore py)) (- 1d0 (* 0.25d0 px))))))
    (multiple-value-bind (gx gy) (cell-gradients (world-geometry world) (mechanistic-world-stencil world) x)
      (is (every (lambda (g) (< (abs (+ g 0.25d0)) 1d-12)) gx))
      (is (every #'zerop gy)))))

(defun twin-face (stencil i k)
  "Test helper: the face of row (neighbour across K) pointing back at I."
  (let* ((offsets (flux-stencil-offsets stencil))
         (neighbors (flux-stencil-neighbors stencil))
         (j (aref neighbors k)))
    (loop for f from (aref offsets j) below (aref offsets (1+ j))
          when (= (aref neighbors f) i) return f)))

(test limited-corrections-are-face-fluxes-that-cancel-in-pairs
  (let* ((grid (make-nearest-seed-grid 300 300 225 :seed 5))
         (world (one-species-world (voronoi-grid-tessellation grid)
                                   :initial '((:a . 0d0) (:fixed . 0d0))))
         (stencil (mechanistic-world-stencil world))
         (geometry (world-geometry world))
         (faces (uniform-flow-field world 0.7d0 :direction '(0.6d0 . 0.8d0)))
         (x (field-at-cells world (lambda (px py) (+ 1d0 (sin (/ px 40d0)) (* 0.5d0 (cos (/ py 25d0))))))))
    (let ((c (limited-correction-fluxes stencil geometry faces x (advection-limiter :van-leer)))
          (offsets (flux-stencil-offsets stencil)))
      (is (some (lambda (v) (> (abs v) 1d-6)) c) "a varying field gets corrections")
      (is (loop for i below (length (flux-stencil-areas stencil))
                always (loop for k from (aref offsets i) below (aref offsets (1+ i))
                             always (= (aref c k) (- (aref c (twin-face stencil i k))))))
          "exactly antisymmetric, so amounts are conserved to round-off"))
    (is (every #'zerop (limited-correction-fluxes stencil geometry faces (uniform-column (length x) 2.5d0)
                                                  (advection-limiter :superbee)))
        "a uniform field needs no correction")
    (is (every #'zerop (limited-correction-fluxes stencil geometry faces x (advection-limiter :upwind)))
        "the upwind limiter is plain upwinding")))

(defun pulse-world (limiter &key (n 200) (dt 0.5d0) (kappa 0.5d0) (d 0.5d0) (v 1d0) initial)
  "Test helper: a row of N unit cells, capacity KAPPA, pore velocity V to +x
with outflow at the end, and LIMITER set."
  (let* ((world (one-species-world (make-rectangular-tessellation n 1) :diffusivity d :dt dt
                                   :capacity kappa
                                   :initial (or initial
                                                (lambda (id) `((:a . ,(exp (- (/ (expt (- (+ id 0.5d0) 50d0) 2)
                                                                                  50d0))))
                                                               (:fixed . 0d0))))))
         (ids (mechanistic-world-cell-index world))
         (outflow (make-array n :element-type 'double-float :initial-element 0d0)))
    (setf (aref outflow (index-of world (1- n))) (* v kappa))
    (set-flow-field! world (face-flux-vector world (lambda (i j)
                                                     (if (> (index->cell-id ids j) (index->cell-id ids i))
                                                         (* v kappa) (- (* v kappa)))))
                     outflow)
    (set-advection-limiter! world limiter)
    world))

(defun row-profile (world)
  "Test helper: the amounts of :A along a row world, in cell-id order."
  (let ((ids (mechanistic-world-cell-index world))
        (state (mechanistic-world-state world)))
    (loop for id below (length (flux-stencil-areas (mechanistic-world-stencil world)))
          collect (aref state (cell-id->index ids id) 0))))

(defun profile-moments (profile)
  "Test helper: (values mean variance) of PROFILE over cell centres id + 1/2."
  (let* ((mass (reduce #'+ profile))
         (mean (/ (loop for c in profile for id from 0 sum (* (+ id 0.5d0) c)) mass)))
    (values mean (/ (loop for c in profile for id from 0 sum (* (expt (- (+ id 0.5d0) mean) 2) c)) mass))))

(test limiting-removes-most-of-upwinds-numerical-dispersion
  ;; the pulse of ADVECTED-PULSE-MOVES-AT-THE-PORE-VELOCITY: upwinding's
  ;; variance grows at 2 (D/kappa + v dx/2 + v^2 dt/2); a second-order face
  ;; value removes the v dx/2 term, leaving backward Euler's v^2 dt/2
  (let* ((dt 0.5d0) (steps 100) (time (* dt steps)) (d/kappa 1d0) (v 1d0)
         (upwind-term (* 2 time 0.5d0 v))
         (expected (* 2 time (+ d/kappa (* 0.5d0 v v dt)))))
    (dolist (limiter '(:van-leer :mc))
      (let ((world (pulse-world limiter)))
        (multiple-value-bind (mean0 var0) (profile-moments (row-profile world))
          (run-mechanistic! world steps)
          (multiple-value-bind (mean1 var1) (profile-moments (row-profile world))
            (is (< (abs (- (- mean1 mean0) (* v time))) 0.05d0) "~a: centroid moved ~a" limiter (- mean1 mean0))
            (is (< (abs (- (- var1 var0) expected)) (* 0.1d0 upwind-term))
                "~a: variance grew ~a; ~a without upwind dispersion, ~a with it"
                limiter (- var1 var0) expected (+ expected upwind-term))))))))

(defun total-variation (profile)
  (loop for (a b) on profile while b sum (abs (- b a))))

(defun smeared-cells (profile)
  (count-if (lambda (c) (< 0.01d0 c 0.99d0)) profile))

(test limited-advection-keeps-a-square-wave-bounded-and-sharper
  ;; TVD: no new extrema and no growth of total variation, at Courant 0.5
  (let* ((square (lambda (id) `((:a . ,(if (<= 20 id 39) 1d0 0d0)) (:fixed . 0d0))))
         (runs (loop for limiter in '(:upwind :minmod :van-leer :superbee)
                     collect (let ((world (pulse-world limiter :n 120 :kappa 1d0 :d 1d-12 :initial square)))
                               (run-mechanistic! world 60)
                               (cons limiter (row-profile world))))))
    (loop for (limiter . profile) in runs
          do (is (<= -1d-12 (reduce #'min profile)) "~a: minimum ~a" limiter (reduce #'min profile))
             (is (<= (reduce #'max profile) (+ 1d0 1d-12)) "~a: maximum ~a" limiter (reduce #'max profile))
             (is (<= (total-variation profile) (+ 2d0 1d-9)) "~a: total variation ~a" limiter
                 (total-variation profile)))
    (let ((width (lambda (name) (smeared-cells (cdr (assoc name runs))))))
      (is (< (funcall width :superbee) (funcall width :van-leer) (funcall width :upwind))
          "smeared cells: superbee ~a, van Leer ~a, upwind ~a"
          (funcall width :superbee) (funcall width :van-leer) (funcall width :upwind))
      (is (< (funcall width :minmod) (funcall width :upwind))))))

(test limited-advection-conserves-amounts-on-voronoi-cells
  ;; uniform flow across pixelated Voronoi cells (only approximately
  ;; divergence-free), out through the bottom: amount + export is constant
  (let* ((grid (make-nearest-seed-grid 600 600 400 :seed 2))
         (world (one-species-world (voronoi-grid-tessellation grid) :diffusivity 100d0 :dt 30d0
                                   :capacity 0.3d0
                                   :initial (lambda (id) (declare (ignore id)) '((:a . 0d0) (:fixed . 0d0)))))
         (tess (mechanistic-world-tessellation world))
         (index (mechanistic-world-cell-index world))
         (state (mechanistic-world-state world)))
    (dotimes (i (length (flux-stencil-areas (mechanistic-world-stencil world))))
      (let ((p (cell-position tess (index->cell-id index i))))
        (setf (aref state i 0) (exp (- (/ (+ (expt (- (car p) 300d0) 2) (expt (- (cdr p) 380d0) 2))
                                          (* 2 60d0 60d0)))))))
    (multiple-value-bind (faces outflows) (uniform-flow-field world 1d0)
      (set-flow-field! world faces outflows))
    (set-advection-limiter! world :van-leer)
    (let ((initial (species-mass world :a)))
      (run-mechanistic! world 20)
      (let ((exported (species-exported world :a))
            (column (loop for i below (array-dimension state 0) collect (aref (mechanistic-world-state world) i 0))))
        (is (plusp exported) "the blob reached the outflow boundary")
        (is (< (abs (- (+ (species-mass world :a) exported) initial)) (* 1d-12 initial))
            "amount + export off by ~a of ~a" (- (+ (species-mass world :a) exported) initial) initial)
        (is (<= -1d-12 (reduce #'min column)) "minimum ~a" (reduce #'min column))))))

(test limited-and-upwind-runs-differ-and-upwind-is-restored
  (let ((upwind (pulse-world :upwind))
        (limited (pulse-world :van-leer))
        (switched (pulse-world :van-leer)))
    (set-advection-limiter! switched :upwind)
    (dolist (w (list upwind limited switched)) (run-mechanistic! w 10))
    (is (eq :upwind (mechanistic-world-advection-limiter switched)))
    (is (equal (row-profile upwind) (row-profile switched)) "setting :UPWIND restores upwinding exactly")
    (is (> (reduce #'max (mapcar (lambda (a b) (abs (- a b))) (row-profile upwind) (row-profile limited)))
           1d-3))))

(test deferred-correction-converges-at-large-courant-numbers
  ;; Courant 4: the limited face values are iterated to convergence inside
  ;; each backward Euler step, against the upwind matrix
  (let* ((stencil-world (pulse-world :van-leer :dt 4d0))
         (stencil (mechanistic-world-stencil stencil-world))
         (column (map '(simple-array double-float (*)) #'identity
                      (mapcar (lambda (c) (* 0.5d0 c)) (row-profile stencil-world))))
         (ids (mechanistic-world-cell-index stencil-world))
         (amounts (let ((v (make-array (length column) :element-type 'double-float)))
                    (loop for id from 0 for c across column do (setf (aref v (cell-id->index ids id)) c))
                    v))
         (capacity (uniform-column (length column) 0.5d0))
         (diffusivity (uniform-column (length column) 0.5d0)))
    (multiple-value-bind (result iterations exported corrections)
        (advection-diffusion-column stencil 4d0 diffusivity amounts capacity
                                    (mechanistic-world-face-fluxes stencil-world)
                                    (mechanistic-world-boundary-outflows stencil-world)
                                    :limiter (advection-limiter :van-leer)
                                    :geometry (world-geometry stencil-world))
      (declare (ignore iterations exported))
      (is (< 1 corrections 200) "~a corrections" corrections)
      (is (<= 0d0 (reduce #'min result))))
    (signals deferred-correction-failure
      (advection-diffusion-column stencil 4d0 diffusivity amounts capacity
                                  (mechanistic-world-face-fluxes stencil-world)
                                  (mechanistic-world-boundary-outflows stencil-world)
                                  :limiter (advection-limiter :van-leer)
                                  :geometry (world-geometry stencil-world)
                                  :max-corrections 1))))
