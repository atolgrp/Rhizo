(in-package :rhizo-diffusion.tests)
(in-suite rhizo-diffusion-suite)

;;; Incomplete LU / Cholesky preconditioning (PLAN.md, Phase 6, step 5).

(defun diffusion-test-matrix (stencil &key (shift 1d0))
  "Test helper: (DIAGONAL OFF-DIAGONAL) of the SPD matrix SHIFT A + K on
STENCIL, K the two-point-flux matrix of unit diffusivity."
  (let* ((areas (flux-stencil-areas stencil))
         (offsets (flux-stencil-offsets stencil))
         (conductances (flux-stencil-conductances stencil))
         (diagonal (map '(simple-array double-float (*)) (lambda (a) (* shift a)) areas))
         (off (map '(simple-array double-float (*)) #'- conductances)))
    (dotimes (i (length areas) (list diagonal off))
      (loop for k from (aref offsets i) below (aref offsets (1+ i))
            do (incf (aref diagonal i) (aref conductances k))))))

(defun random-vector (n seed)
  "Test helper: a vector of N uniform values in [-1, 1)."
  (let ((state (sb-ext:seed-random-state seed)))
    (map-into (make-array n :element-type 'double-float) (lambda () (- (random 2d0 state) 1d0)))))

(test ilu-of-a-tridiagonal-matrix-is-its-exact-lu
  ;; no fill-in on a chain, so the preconditioner is the exact inverse
  (let* ((tess (make-rectangular-tessellation 12 1 :dx 0.5d0))
         (stencil (make-flux-stencil tess (make-cell-index tess))))
    (destructuring-bind (diagonal off) (diffusion-test-matrix stencil :shift 0.3d0)
      (let ((factors (ilu0-factor stencil diagonal off))
            (v (random-vector 12 1)))
        (dolist (symmetric '(nil t))
          (let ((back (apply-csr-matrix stencil diagonal off
                                        (funcall (ilu-preconditioner factors :symmetric symmetric) v))))
            (is (< (loop for a across back for b across v maximize (abs (- a b))) 1d-13)
                "symmetric ~a" symmetric)))))))

(test symmetric-ilu-preconditioner-is-symmetric
  ;; L D L^T: u . P v = v . P u, as CG needs
  (let* ((tess (make-voronoi-3d-tessellation (uniform-seeds 300 (vec3 0 0 0) (vec3 1 1 1) :seed 3) :hi (vec3 1 1 1)))
         (stencil (make-flux-stencil tess (make-cell-index tess))))
    (destructuring-bind (diagonal off) (diffusion-test-matrix stencil :shift 5d0)
      (let* ((p (ilu-preconditioner (ilu0-factor stencil diagonal off) :symmetric t))
             (u (random-vector 300 4)) (v (random-vector 300 5))
             (upv (vector-dot u (funcall p v))) (vpu (vector-dot v (funcall p u))))
        (is (< (abs (- upv vpu)) (* 1d-13 (abs upv))))
        (is (plusp (vector-dot u (funcall p u))) "positive definite")))))

(test cg-with-incomplete-cholesky-agrees-with-jacobi-in-fewer-iterations
  (let* ((tess (make-voronoi-3d-tessellation (uniform-seeds 2000 (vec3 0 0 0) (vec3 1 1 1) :seed 7) :hi (vec3 1 1 1)))
         (stencil (make-flux-stencil tess (make-cell-index tess))))
    (destructuring-bind (diagonal off) (diffusion-test-matrix stencil :shift 0.01d0)
      (let* ((b (random-vector 2000 8))
             (x0 (make-array 2000 :element-type 'double-float :initial-element 0d0))
             (apply-matrix (lambda (x) (apply-csr-matrix stencil diagonal off x))))
        (multiple-value-bind (jacobi jacobi-iterations)
            (conjugate-gradient apply-matrix b x0 :inverse-diagonal (map '(simple-array double-float (*)) #'/ diagonal))
          (multiple-value-bind (ilu ilu-iterations)
              (conjugate-gradient apply-matrix b x0
                                  :preconditioner (ilu-preconditioner (ilu0-factor stencil diagonal off) :symmetric t))
            (is (< (/ (vector-norm (vector-axpy -1d0 jacobi ilu)) (vector-norm jacobi)) 1d-12))
            (is (< ilu-iterations jacobi-iterations) "IC(0) ~d iterations, Jacobi ~d" ilu-iterations jacobi-iterations)))))))

(test bicgstab-with-ilu-solves-a-nonsymmetric-system
  (let* ((tess (make-rectangular-tessellation 6 6))
         (stencil (make-flux-stencil tess (make-cell-index tess))))
    (destructuring-bind (diagonal off) (upwind-test-matrix stencil)
      (let* ((b (random-vector 36 9))
             (x0 (make-array 36 :element-type 'double-float :initial-element 0d0))
             (apply-matrix (lambda (x) (apply-csr-matrix stencil diagonal off x)))
             (expected (dense-solve (csr-test-system stencil diagonal off) (coerce b 'list))))
        (multiple-value-bind (jacobi jacobi-iterations)
            (bicgstab apply-matrix b x0 :inverse-diagonal (map '(simple-array double-float (*)) #'/ diagonal))
          (declare (ignore jacobi))
          (multiple-value-bind (x iterations)
              (bicgstab apply-matrix b x0 :preconditioner (ilu-preconditioner (ilu0-factor stencil diagonal off)))
            (is (< (loop for a across x for e in expected maximize (abs (- a e))) 1d-12))
            (is (< iterations jacobi-iterations) "ILU(0) ~d iterations, Jacobi ~d" iterations jacobi-iterations)))))))

(test ilu-refuses-a-zero-pivot
  (let* ((tess (make-rectangular-tessellation 3 1))
         (stencil (make-flux-stencil tess (make-cell-index tess))))
    (destructuring-bind (diagonal off) (diffusion-test-matrix stencil)
      (setf (aref diagonal 0) 0d0)
      (signals error (ilu0-factor stencil diagonal off)))))

;;; Choosing the preconditioner: :ILU gives the answers :JACOBI gives.

(test worlds-can-diffuse-with-an-incomplete-cholesky-preconditioner
  (let* ((tess (make-voronoi-3d-tessellation (uniform-seeds 500 (vec3 0 0 0) (vec3 1 1 1) :seed 2) :hi (vec3 1 1 1)))
         (initial (lambda (id) `((:a . ,(if (< id 50) 1d0 0d0)) (:fixed . 1d0))))
         (worlds (mapcar (lambda (preconditioner)
                           (make-mechanistic-world tess :species (list (make-species :name :a :diffusivity 1d-2)
                                                                       (make-species :name :fixed :diffusivity 0d0))
                                                        :reactions '() :dt 0.5d0 :diffusion-scheme :implicit
                                                        :initial-state initial :preconditioner preconditioner))
                         '(:jacobi :ilu))))
    (dolist (world worlds) (run-mechanistic! world 10))
    (destructuring-bind (jacobi ilu) (mapcar #'mechanistic-world-state worlds)
      (is (< (loop for i below 500 maximize (abs (- (aref jacobi i 0) (aref ilu i 0)))) 1d-13)))
    (signals error (make-mechanistic-world tess :species '() :reactions '() :dt 1d0 :preconditioner :magic))))

(test advection-can-use-an-ilu-preconditioner
  (flet ((final-state (preconditioner)
           (let ((world (make-mechanistic-world (make-rectangular-tessellation 8 8)
                                                :species (list (make-species :name :a :diffusivity 0.1d0))
                                                :reactions '() :dt 0.5d0 :diffusion-scheme :implicit
                                                :initial-state (lambda (id) `((:a . ,(if (= id 27) 10d0 0d0))))
                                                :preconditioner preconditioner)))
             (multiple-value-bind (faces outflows) (uniform-flow-field world 0.3d0 :direction '(0.6d0 . 0.8d0))
               (set-flow-field! world faces outflows))
             (run-mechanistic! world 6)
             (mechanistic-world-state world))))
    (let ((jacobi (final-state :jacobi)) (ilu (final-state :ilu)))
      (is (< (loop for i below 64 maximize (abs (- (aref jacobi i 0) (aref ilu i 0)))) 1d-12)))))

(test richards-can-use-an-ilu-preconditioner
  (flet ((final-state (preconditioner)
           (let ((problem (make-richards-problem (make-rectangular-tessellation 3 20 :dx 5d0 :dy 5d0)
                                                 :soil (van-genuchten-soil (celia-sand-parameters))
                                                 :boundaries '((:top :head -75d0) (:bottom :head -1000d0))
                                                 :preconditioner preconditioner)))
             (richards-state-heads (run-richards problem (make-richards-state problem -1000d0) 1800d0
                                                 :dt 10d0 :dt-max 300d0)))))
    (is (< (loop for a across (final-state :jacobi) for b across (final-state :ilu) maximize (abs (- a b))) 1d-7))))

(test steady-states-agree-under-either-preconditioner
  (let* ((tess (make-voronoi-3d-tessellation (uniform-seeds 400 (vec3 0 0 0) (vec3 1 1 1) :seed 9) :hi (vec3 1 1 1)))
         (source (lambda (id) (if (< id 3) 1d0 0d0)))
         (ilu (steady-state-concentrations tess 0.01d0 0.1d0 source))
         (jacobi (steady-state-concentrations tess 0.01d0 0.1d0 source :preconditioner :jacobi)))
    (is (< (loop for a across ilu for b across jacobi maximize (abs (- a b))) (* 1d-12 (reduce #'max jacobi))))))
