(in-package :rhizo-diffusion.tests)
(in-suite rhizo-diffusion-suite)

;;; Root water uptake: a Feddes et al. (1978) sink in Richards' equation,
;;; the report's next step after flux-limited advection. Units here are cm
;;; and s unless a test says otherwise.

(defun potato-stress (&key (length-scale 1d0))
  (make-feddes-stress (potato-feddes-parameters) :length-scale length-scale))

(defun close-to (a b &optional (tolerance 1d-12))
  (< (abs (- a b)) (* tolerance (max 1d0 (abs a) (abs b)))))

(test feddes-stress-follows-its-four-pressure-heads
  ;; potato: h1 -10, h2 -25, h3 -300 (at or above r2H), h4 -16000 cm
  ;; at a break point (-10, -25, -300, -16000) the slope is the wetter side's
  (let ((stress (potato-stress))
        (tp (/ 1d0 86400d0)))               ; 1 cm/day, above r2H = 0.5 cm/day
    (loop for (h alpha slope) in `((-5d0 0d0 0d0) (-10d0 0d0 0d0) (-17.5d0 0.5d0 ,(/ -1d0 15))
                                   (-25d0 1d0 ,(/ -1d0 15)) (-100d0 1d0 0d0) (-300d0 1d0 0d0)
                                   (-8150d0 0.5d0 ,(/ 1d0 15700)) (-16000d0 0d0 ,(/ 1d0 15700))
                                   (-20000d0 0d0 0d0))
          do (multiple-value-bind (a da) (feddes-alpha stress h tp)
               (is (close-to a alpha) "alpha(~a) = ~a, not ~a" h a alpha)
               (is (close-to da slope) "alpha'(~a) = ~a, not ~a" h da slope)))
    ;; continuous across every break point
    (dolist (h '(-10d0 -25d0 -300d0 -16000d0))
      (is (< (abs (- (feddes-alpha stress (+ h 1d-9) tp) (feddes-alpha stress (- h 1d-9) tp))) 1d-9)))))

(test feddes-h3-follows-the-potential-transpiration
  ;; HYDRUS-1D (Simunek et al.) / SWATRE interpolation between P2H at r2H
  ;; and P2L at r2L
  (let ((stress (potato-stress)))
    (is (close-to (feddes-h3 stress (/ 0.8d0 86400d0)) -300d0))
    (is (close-to (feddes-h3 stress (/ 0.05d0 86400d0)) -500d0))
    (is (close-to (feddes-h3 stress (/ 0.3d0 86400d0)) -400d0))
    (is (close-to (feddes-alpha stress -400d0 (/ 0.05d0 86400d0)) 1d0) "low demand: still unstressed at -400 cm")
    (is (< (feddes-alpha stress -400d0 (/ 0.8d0 86400d0)) 1d0) "high demand: stressed at -400 cm")))

(test feddes-parameters-carry-their-source-and-scale
  (is (every (lambda (p) (search "Slama" (model-parameter-source p))) (potato-feddes-parameters)))
  (is (null (flagged-parameters (potato-feddes-parameters))))
  (let ((um (potato-stress :length-scale 1d4)))
    (is (close-to (feddes-alpha um -17.5d4 (/ 1d4 86400d0)) 0.5d0) "heads scale with the length unit")
    (is (close-to (feddes-h3 um (/ 0.3d4 86400d0)) -400d4) "so do the transpiration thresholds"))
  ;; heads out of order (h2 above h1) are refused
  (signals error (make-feddes-stress (cons (make-model-parameter :h2 -5d0 "cm" :source "test")
                                           (potato-feddes-parameters)))))

(test root-density-follows-jackson-et-al
  ;; temperate grassland beta 0.943: 80-90% of roots in the top 30 cm
  (is (< 0.8d0 (root-fraction-above 0.943d0 30d0) 0.9d0))
  (is (close-to (root-fraction-above 0.943d0 10d0) (- 1d0 (expt 0.943d0 10))))
  (let ((density (exponential-root-density 0.943d0)))
    (is (close-to (/ (funcall density 15d0) (funcall density 5d0)) (expt 0.943d0 10)))
    (is (close-to (funcall density 0d0) (- (log 0.943d0)))
        "a density in 1/cm: -ln(beta) beta^d integrates to 1 over depth"))
  (let ((density (exponential-root-density 0.943d0 :length-scale 1d4)))
    (is (close-to (/ (funcall density 15d4) (funcall density 5d4)) (expt 0.943d0 10)))))

(defun uptake-column (n &key (root-density (constantly 1d0)) (tp (/ 0.5d0 86400d0)) boundaries
                          (stress (potato-stress)))
  "Test helper: a 1 cm wide column of N 1 cm cells of sandy clay loam with
root uptake at potential rate TP per unit surface."
  (let ((tess (make-rectangular-tessellation 1 n :dx 1d0 :dy 1d0)))
    (make-richards-problem tess :soil (van-genuchten-soil (sandy-clay-loam-parameters))
                                :boundaries boundaries
                                :root-uptake (list :transpiration tp
                                                   :root-density (lambda (id) (funcall root-density
                                                                                       (+ 0.5d0 id)))
                                                   :stress stress))))

(defun hydrostatic-heads (problem top-head)
  "Test helper: heads in hydrostatic equilibrium (h + z constant) with
TOP-HEAD at the top face, cell by cell in PROBLEM's cell-index order."
  (map '(simple-array double-float (*)) (lambda (z) (- top-head z)) (richards-problem-elevations problem)))

(test unstressed-uptake-drains-a-closed-column-at-the-potential-rate
  ;; no-flux faces, uniform roots, heads between h2 and h3: water leaves at
  ;; exactly tp x width, whatever the redistribution inside
  (let* ((tp (/ 0.3d0 86400d0))         ; h3 = -400 cm at this demand
         (problem (uptake-column 20 :tp tp))
         (start (make-richards-state problem (hydrostatic-heads problem -150d0))))
    (multiple-value-bind (end stats) (run-richards problem start 86400d0 :dt 60d0 :dt-max 1800d0)
      (is (every (lambda (h) (<= (feddes-h3 (potato-stress) tp) h -25d0)) (richards-state-heads end))
          "still unstressed: heads ~a" (richards-state-heads end))
      (is (close-to (richards-cumulative-uptake end) (* tp 1d0 86400d0) 1d-12))
      (is (close-to (richards-net-inflow start end) (- (* tp 1d0 86400d0)) 1d-12)
          "closed faces: the net inflow is the uptake, negated")
      ;; storage meets the uptake to the Newton tolerance: at most 1e-10 of
      ;; water content per cell per step, i.e. 20 cm^2 x 1e-10 x steps
      (let ((drop (- (richards-storage problem start) (richards-storage problem end)))
            (bound (* 20d0 1d-10 (getf stats :steps))))
        (is (< (abs (- drop (* tp 86400d0))) bound)
            "storage fell by ~a, not ~a (bound ~a)" drop (* tp 86400d0) bound)))))

(test uptake-is-shared-in-proportion-to-root-density
  (let* ((density (exponential-root-density 0.943d0))
         (problem (uptake-column 20 :root-density density))
         (index (richards-problem-cell-index problem))
         (end (run-richards problem (make-richards-state problem (hydrostatic-heads problem -150d0))
                            3600d0 :dt 60d0))
         (volumes (richards-state-uptake-volumes end)))
    (flet ((uptake (id) (aref volumes (cell-id->index index id))))
      (is (close-to (/ (uptake 10) (uptake 0)) (expt 0.943d0 10) 1d-9)
          "cell 10 took ~a of cell 0's uptake" (/ (uptake 10) (uptake 0))))))

(test water-balance-counts-root-uptake
  ;; rain on top, free drainage below, roots taking water: storage change =
  ;; boundary inflow - uptake, to the Newton tolerance
  (let* ((problem (uptake-column 30 :root-density (exponential-root-density 0.943d0)
                                    :tp (/ 0.4d0 86400d0)
                                    :boundaries `((:top :flux ,(/ 1d0 3600d0)) (:bottom :free-drainage))))
         (start (make-richards-state problem (hydrostatic-heads problem -200d0)))
         (end (run-richards problem start 7200d0 :dt 10d0 :dt-max 600d0)))
    (is (plusp (richards-cumulative-uptake end)))
    (is (< (abs (richards-mass-balance-error problem start end :absolute t)) 1d-9)
        "absolute error ~a" (richards-mass-balance-error problem start end :absolute t))
    (is (< (abs (richards-mass-balance-error problem start end)) 1d-8))))

(test stressed-uptake-stops-at-the-wilting-point
  ;; one closed cell, high demand, a wilting point at -1000 cm: the head
  ;; falls toward h4 and never below it
  (let* ((stress (make-feddes-stress (list (make-model-parameter :h1 -10d0 "cm" :source "test")
                                           (make-model-parameter :h2 -25d0 "cm" :source "test")
                                           (make-model-parameter :h3-high -300d0 "cm" :source "test")
                                           (make-model-parameter :h3-low -500d0 "cm" :source "test")
                                           (make-model-parameter :h4 -1000d0 "cm" :source "test")
                                           (make-model-parameter :r2-high (/ 0.5d0 86400d0) "cm/s"
                                                                 :source "test")
                                           (make-model-parameter :r2-low (/ 0.1d0 86400d0) "cm/s"
                                                                 :source "test"))))
         (problem (uptake-column 1 :tp (/ 5d0 86400d0) :stress stress))
         (end (run-richards problem (make-richards-state problem -100d0) (* 20 86400d0) :dt 60d0
                            :dt-max 3600d0))
         (h (aref (richards-state-heads end) 0)))
    (is (< -1000d0 h -950d0) "head ~a cm" h)
    (is (< (richards-cumulative-uptake end) (* (/ 5d0 86400d0) 20 86400d0)) "stress cut the uptake")))

(test root-uptake-specs-are-checked
  (signals error (uptake-column 3 :root-density (constantly 0d0)))
  (signals error (uptake-column 3 :root-density (constantly -1d0)))
  (signals error (make-richards-problem (make-rectangular-tessellation 1 2)
                                        :soil (van-genuchten-soil (sandy-clay-loam-parameters))
                                        :root-uptake '(:transpiration 1d-6 :stress nil)))
  (let ((problem (make-richards-problem (make-rectangular-tessellation 1 2)
                                        :soil (van-genuchten-soil (sandy-clay-loam-parameters)))))
    (is (= 0d0 (richards-cumulative-uptake (make-richards-state problem -100d0))) "no roots, no uptake")))
