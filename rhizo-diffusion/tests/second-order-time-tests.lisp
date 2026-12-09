(in-package :rhizo-diffusion.tests)
(in-suite rhizo-diffusion-suite)

;;; Second-order time integration: :TR-BDF2 (one-step, inside Strang
;;; splitting) and :SBDF2 (two-step IMEX), with the positivity check that
;;; both need (mechanistic-step.lisp; methods doc, time integration).

(defun decaying-gaussian-world (scheme dt &key (decay 0.005d0))
  "World on a 400-cell nearest-seed grid, 300 x 300, holding a Gaussian of
width 15 at the centre: species :C with D = 1 and first-order decay DECAY
\(no reactions when DECAY is 0), stepped by SCHEME at DT."
  (let ((tess (voronoi-grid-tessellation (make-nearest-seed-grid 300 300 400 :seed 3))))
    (make-mechanistic-world
     tess :species (list (make-species :name :c :diffusivity 1d0))
          :reactions (if (zerop decay)
                         '()
                         (list (make-reaction :name :decay :stoichiometry '((:c . -1d0))
                                              :rate-fn (first-order-decay-rate decay :c))))
          :dt dt :diffusion-scheme scheme
          :initial-state (field-initial-state
                          tess (list (cons :c (gaussian-field (cons 150d0 150d0) 15d0)))))))

(defun state-after (scheme steps t-end &rest keys)
  "Return a copy of the state vector of DECAYING-GAUSSIAN-WORLD (KEYS passed
on) after STEPS steps of T-END / STEPS."
  (let ((world (apply #'decaying-gaussian-world scheme (/ t-end steps) keys)))
    (run-mechanistic! world steps)
    (copy-seq (sb-ext:array-storage-vector (mechanistic-world-state world)))))

(defun max-relative-difference (a b)
  "Return max |A - B| over max |B| for two vectors."
  (/ (reduce #'max (map 'vector (lambda (x y) (abs (- x y))) a b))
     (reduce #'max (map 'vector #'abs b))))

(defun time-error-ratio (scheme coarse-steps t-end &rest keys)
  "Return (values ratio coarse-error): the time error of SCHEME after
COARSE-STEPS steps over that after twice as many, each against a run of
64 times as many steps (same mesh, so only the time error is measured).
About 4 for a second-order scheme, 2 for a first-order one."
  (let* ((reference (apply #'state-after scheme (* 64 coarse-steps) t-end keys))
         (coarse (max-relative-difference (apply #'state-after scheme coarse-steps t-end keys) reference))
         (fine (max-relative-difference (apply #'state-after scheme (* 2 coarse-steps) t-end keys) reference)))
    (values (/ coarse fine) coarse)))

(test tr-bdf2-and-sbdf2-are-second-order-in-time
  ;; diffusion with first-order decay, 10 and 20 steps of 20 and 10 (about
  ;; 10 and 5 times the explicit limit); backward Euler (:IMEX) for contrast.
  ;; Measured 2026-12-09 (errors relative to the peak): TR-BDF2 3.9e-4 ->
  ;; 9.6e-5, SBDF2 7.3e-3 -> 1.8e-3, :IMEX 3.2e-2 -> 1.6e-2; at 5 steps
  ;; SBDF2 without reactions is still pre-asymptotic (ratio 4.65)
  (dolist (scheme '(:tr-bdf2 :sbdf2))
    (multiple-value-bind (ratio err) (time-error-ratio scheme 10 200d0)
      (is (< 3.5d0 ratio 4.5d0) "~s halving the step divides the error by ~,2f (error ~,2e)" scheme ratio err)))
  (multiple-value-bind (ratio err) (time-error-ratio :imex 10 200d0)
    (is (< 1.8d0 ratio 2.2d0) ":IMEX ratio ~,2f (error ~,2e)" ratio err)))

(test tr-bdf2-and-sbdf2-are-second-order-without-reactions
  (dolist (scheme '(:tr-bdf2 :sbdf2))
    (let ((ratio (time-error-ratio scheme 10 200d0 :decay 0d0)))
      (is (< 3.5d0 ratio 4.5d0) "~s ratio ~,2f" scheme ratio))))

(test second-order-schemes-conserve-mass-in-pure-diffusion
  (dolist (scheme '(:tr-bdf2 :sbdf2))
    (let* ((world (decaying-gaussian-world scheme 20d0 :decay 0d0))
           (before (species-mass world :c)))
      (run-mechanistic! world 20)
      (is (< (abs (- (species-mass world :c) before)) (* 1d-12 before)) "~s" scheme))))

(test sbdf2-steady-state-is-exact-at-large-steps
  ;; as :IMEX: the fixed point of the step is K x = A f
  (let ((world (two-cell-source-world :sbdf2 1d0))) ; k dt = 0.5
    (dotimes (i 200) (step-mechanistic! world))
    (is (< (abs (- (cell-species-value world "0" :c) 1.2d0)) 1d-12))
    (is (< (abs (- (cell-species-value world "1" :c) 0.8d0)) 1d-12))))

(test sbdf2-starts-with-an-imex-euler-step
  (let ((sbdf2 (decaying-gaussian-world :sbdf2 20d0))
        (imex (decaying-gaussian-world :imex 20d0)))
    (step-mechanistic! sbdf2)
    (step-mechanistic! imex)
    (is (equalp (mechanistic-world-state imex) (mechanistic-world-state sbdf2)))
    (is (multistep-history-p (mechanistic-world-multistep-history sbdf2)))
    (step-mechanistic! sbdf2)
    (step-mechanistic! imex)
    (is (not (equalp (mechanistic-world-state imex) (mechanistic-world-state sbdf2)))
        "the second step is BDF2")))

(test sbdf2-continues-only-from-the-state-and-step-it-left
  (let* ((result (make-array '(2 1) :element-type 'double-float :initial-contents '((1d0) (2d0))))
         (history (make-multistep-history result result (alexandria:copy-array result) 5d0))
         (changed (alexandria:copy-array result)))
    (setf (aref changed 1 0) 2.5d0)
    (is-true (sbdf2-continues-p history (alexandria:copy-array result) 5d0))
    (is-false (sbdf2-continues-p history changed 5d0))
    (is-false (sbdf2-continues-p history (alexandria:copy-array result) 2.5d0))
    (is-false (sbdf2-continues-p nil result 5d0))))

(test sbdf2-restarts-when-the-state-is-changed-between-steps
  ;; mass added from outside stays exactly as added: a two-step formula that
  ;; continued would carry a third of it on as if it were a rate
  (let* ((world (decaying-gaussian-world :sbdf2 20d0 :decay 0d0)))
    (run-mechanistic! world 3)
    (let ((state (mechanistic-world-state world))
          (before (species-mass world :c)))
      (incf (aref state 7 0) 0.01d0)
      (step-mechanistic! world)
      (is (< (abs (- (species-mass world :c) (+ before (* 0.01d0 (cell-area (mechanistic-world-tessellation world)
                                                                             (index->cell-id (mechanistic-world-cell-index world) 7))))))
             (* 1d-12 before))))))

(test sbdf2-restarts-when-the-step-changes
  (let ((world (decaying-gaussian-world :sbdf2 20d0)))
    (run-mechanistic! world 2)
    (setf (mechanistic-world-dt world) 10d0)
    (let ((imex (decaying-gaussian-world :imex 10d0)))
      (setf (mechanistic-world-state imex) (alexandria:copy-array (mechanistic-world-state world)))
      (step-mechanistic! world)
      (step-mechanistic! imex)
      (is (equalp (mechanistic-world-state imex) (mechanistic-world-state world))))))

(test tr-bdf2-leaves-species-that-do-not-diffuse-alone
  (let* ((tess (voronoi-grid-tessellation (make-nearest-seed-grid 60 60 30 :seed 2)))
         (world (make-mechanistic-world
                 tess :species (list (make-species :name :c :diffusivity 1d0) (make-species :name :s))
                      :reactions '() :dt 5d0 :diffusion-scheme :tr-bdf2
                      :initial-state (lambda (id) `((:c . ,(if (eql id (first (cell-ids tess))) 1d0 0d0))
                                                    (:s . ,(+ 0.1d0 (* 0.01d0 (position id (cell-ids tess)))))))))
         (before (copy-seq (state-column (mechanistic-world-state world) 1))))
    (tr-bdf2-diffusion-substep! world 5d0)
    (is (equalp before (state-column (mechanistic-world-state world) 1)))))

(test second-order-schemes-refuse-a-flow-field
  (dolist (scheme '(:tr-bdf2 :sbdf2))
    (let* ((world (decaying-gaussian-world scheme 20d0))
           (n-faces (length (flux-stencil-neighbors (mechanistic-world-stencil world)))))
      (set-flow-field! world (make-array n-faces :element-type 'double-float :initial-element 0d0) nil)
      (signals error (step-mechanistic! world)))))

(test check-non-negative-allows-round-off-and-refuses-real-undershoots
  (let ((world (decaying-gaussian-world :tr-bdf2 20d0)))
    (setf (aref (mechanistic-world-state world) 4 0) -1d-14)
    (is (eq world (check-non-negative world)))
    (setf (aref (mechanistic-world-state world) 4 0) -1d-4)
    (handler-case (progn (check-non-negative world) (fail "no condition"))
      (negative-concentration (c)
        (is (eq :c (negative-concentration-species c)))
        (is (= -1d-4 (negative-concentration-value c)))
        (is (equal (index->cell-id (mechanistic-world-cell-index world) 4) (negative-concentration-cell c)))
        (is (eq :tr-bdf2 (negative-concentration-scheme c)))))))

(test a-large-tr-bdf2-step-from-a-spike-stops-on-the-negative-value
  ;; Bolley and Crouzeix (1978): no second-order linear method is positive
  ;; at every step; backward Euler (:IMEX) is. Measured 2026-12-09 on this
  ;; 30-cell grid (explicit limit 0.90): from a one-cell spike, TR-BDF2's
  ;; explicit trapezoid half leaves min/max -1.09 after one step of 1000,
  ;; and it stays positive at 100 and below; around a producer switched on from zero (400 cells,
  ;; explicit limit 1.9) it stays positive up to steps of 10,000
  (flet ((spike-world (scheme)
           (let ((tess (voronoi-grid-tessellation (make-nearest-seed-grid 60 60 30 :seed 2))))
             (make-mechanistic-world
              tess :species (list (make-species :name :c :diffusivity 1d0)) :reactions '()
                   :dt 1d3 :diffusion-scheme scheme
                   :initial-state (lambda (id) `((:c . ,(if (eql id (first (cell-ids tess))) 1d0 0d0))))))))
    (signals negative-concentration (run-mechanistic! (spike-world :tr-bdf2) 3))
    (finishes (check-non-negative (run-mechanistic! (spike-world :sbdf2) 3)))
    (finishes (check-non-negative (run-mechanistic! (spike-world :imex) 3)))))

(test sbdf2-stops-when-its-extrapolation-goes-negative
  ;; after a fall to under a quarter in one step, c^n + (c^n - c^(n-1)) / 3
  ;; is negative. From a spike its backward Euler start keeps it positive
  ;; (above); a fall like this comes from reactions too fast for the step:
  ;; its explicit part is unstable for decay at k dt above 4/3
  (let ((world (make-mechanistic-world
                (single-cell-tessellation 1d0)
                :species (list (make-species :name :c :diffusivity 1d0)) :reactions '()
                :dt 1d0 :diffusion-scheme :sbdf2 :initial-state '((:c . 0.1d0)))))
    (setf (mechanistic-world-multistep-history world)
          (make-multistep-history (make-array '(1 1) :element-type 'double-float :initial-element 1d0)
                                  (make-array '(1 1) :element-type 'double-float :initial-element 0d0)
                                  (alexandria:copy-array (mechanistic-world-state world))
                                  1d0))
    (signals negative-concentration (step-mechanistic! world))))

(test reaction-rates-and-their-euler-step
  (let* ((world (two-cell-source-world :imex 1d0))
         (rates (reaction-rate-array world))
         (index (mechanistic-world-cell-index world))
         (c (gethash :c (mechanistic-world-species-index world))))
    (is (= 1d0 (aref rates (cell-id->index index "0") c)) "the source produces at rate [S] = 1")
    (is (= 0d0 (aref rates (cell-id->index index "1") c)))
    (is (equalp (mechanistic-world-state world) (mechanistic-world-state (two-cell-source-world :imex 1d0)))
        "computing the rates leaves the state alone")
    (add-scaled-rates! world 0.5d0 rates)
    (is (= 0.5d0 (cell-species-value world "0" :c)))))

(test extrapolated-array-by-hand
  (let ((a (make-array 3 :element-type 'double-float :initial-contents '(1d0 2d0 3d0)))
        (b (make-array 3 :element-type 'double-float :initial-contents '(1d0 0d0 4d0))))
    (is (equalp #(1d0 3d0 2.5d0) (extrapolated-array a b 0.5d0)))
    (is (equalp #(1d0 2d0 3d0) a) "inputs are left alone")))
