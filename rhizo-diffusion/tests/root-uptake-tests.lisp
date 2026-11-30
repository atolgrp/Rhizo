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
                          (stress (potato-stress)) (share 1d0))
  "Test helper: a 1 cm wide column of N 1 cm cells of sandy clay loam with
root uptake at potential rate SHARE x TP per unit surface."
  (let ((tess (make-rectangular-tessellation 1 n :dx 1d0 :dy 1d0)))
    (make-richards-problem tess :soil (van-genuchten-soil (sandy-clay-loam-parameters))
                                :boundaries boundaries
                                :root-uptake (list :transpiration tp
                                                   :root-density (lambda (id) (funcall root-density
                                                                                       (+ 0.5d0 id)))
                                                   :stress stress :share share))))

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

;;; A root inside the domain: uptake through the root surface, the faces
;;; between root cells and soil (ROOT-SURFACE-SOURCE's weights), as single-
;;; root models prescribe a flux at the root radius.

(defun log-slope (points)
  "Least-squares slope of the CDRs against the logs of the CARs of POINTS."
  (let* ((n (length points))
         (mx (/ (loop for (r . y) in points sum (log r)) n))
         (my (/ (loop for (r . y) in points sum y) n)))
    (/ (loop for (r . y) in points sum (* (- (log r) mx) (- y my)))
       (loop for (r . y) in points sum (expt (- (log r) mx) 2)))))

(defun steady-root-flow (tessellation q &key (side 1200d0) (r0 90d0) (hb -1d6) (t-end 3000d0))
  "Run flow on a horizontal SIDE x SIDE um plane of sandy clay loam, heads HB on all four sides, to
steady state with a root of radius R0 at the centre taking Q um^2/s through its surface; return
\(values PROBLEM BEFORE AFTER ROOT-P DISTANCE): states T-END apart after T-END."
  (let* ((loam (van-genuchten-soil (sandy-clay-loam-parameters) :length-scale 1d4))
         (c (/ side 2))
         (distance (lambda (id) (let ((p (cell-position tessellation id)))
                                  (sqrt (+ (expt (- (car p) c) 2) (expt (- (cdr p) c) 2))))))
         (root-p (lambda (id) (<= (funcall distance id) r0)))
         (problem (make-richards-problem tessellation :soil loam :elevation (constantly 0d0)
                                                      :boundaries (mapcar (lambda (s) (list s :head hb))
                                                                          '(:top :bottom :left :right))
                                                      :root-uptake (list :transpiration (/ q side)
                                                                         :root-density (root-surface-source
                                                                                        tessellation root-p 1d0)
                                                                         :stress (potato-stress :length-scale 1d4))))
         (before (run-richards problem (make-richards-state problem hb) t-end :dt 1d0))
         (after (run-richards problem before (* 2 t-end) :dt (or (richards-state-next-dt before) 1d0))))
    (values problem before after root-p distance)))

(test steady-uptake-by-a-root-follows-the-matric-flux-potential-log-law
  ;; Steady flow on a horizontal plane obeys Laplace's equation for the matric flux potential
  ;; Phi = int K dh (q = -grad Phi), so outside a root taking Q per unit length, Phi(r) = a + Q/(2 pi)
  ;; ln r (Gardner 1960; de Jong van Lier et al. 2008). Q = 1000 um^2/s pulls the head from -100 cm
  ;; to about -140 cm at the root, where K is a third of its boundary value, so the nonlinearity is
  ;; exercised; the potato h3 is -300 cm, so uptake is unstressed. Fit over 150-400 um.
  ;; Measured: slope -0.06% (rectangular, 30 um cells), -0.34% (nearest-seed, 1600 cells).
  (let ((q 1000d0) (hb -1d6))
    (loop for (label tess tolerance) in `(("rectangular" ,(make-rectangular-tessellation 40 40 :dx 30d0 :dy 30d0) 0.005d0)
                                          ("nearest-seed" ,(voronoi-grid-tessellation
                                                            (make-nearest-seed-grid 1200 1200 1600 :seed 1))
                                           0.015d0))
          do (multiple-value-bind (problem before after root-p distance) (steady-root-flow tess q :hb hb)
               (let* ((index (richards-problem-cell-index problem))
                      (span (- (richards-state-time after) (richards-state-time before)))
                      (loam (svref (richards-problem-soils problem) 0))
                      (heads (richards-state-heads after))
                      (taken (richards-state-uptake-volumes after))
                      (points (loop for id in (cell-ids tess)
                                    for r = (funcall distance id)
                                    when (<= 150d0 r 400d0)
                                      collect (cons r (matric-flux-potential
                                                       loam hb (aref heads (cell-id->index index id))))))
                      (slope (log-slope points)))
                 (is (close-to (/ (- (richards-cumulative-uptake after) (richards-cumulative-uptake before)) span)
                               q 1d-9)
                     "~a: unstressed uptake is Q" label)
                 (is (close-to (/ (- (richards-cumulative-inflow after) (richards-cumulative-inflow before)) span)
                               q 1d-6)
                     "~a: steady: the boundary supplies Q" label)
                 (is (< (abs (- (/ slope (/ q (* 2 pi))) 1)) tolerance)
                     "~a: log-law slope ~,4f vs Q/2pi ~,4f" label slope (/ q (* 2 pi)))
                 (is (every (lambda (id) (or (not (funcall root-p id))
                                             (zerop (aref taken (cell-id->index index id)))))
                            (cell-ids tess))
                     "~a: root cells take nothing themselves" label)
                 (is (every (lambda (id) (or (zerop (aref taken (cell-id->index index id)))
                                             (some root-p (neighbors-of tess id))))
                            (cell-ids tess))
                     "~a: only cells touching the root take water" label))))))

(test a-share-scales-the-potential-uptake-but-not-the-stress
  ;; :SHARE s takes s T_p W: one root's part of the plant's demand T_p (a root in the weather
  ;; window). Feddes h3 still follows T_p itself, the plant's transpiration.
  (let* ((tp (/ 0.3d0 86400d0))
         (problem (uptake-column 20 :tp tp :share 0.25d0))
         (end (run-richards problem (make-richards-state problem (hydrostatic-heads problem -150d0)) 86400d0
                            :dt 60d0 :dt-max 1800d0)))
    (is (close-to (richards-cumulative-uptake end) (* 0.25d0 tp 86400d0) 1d-12) "a quarter of T_p W"))
  ;; one closed cell at -450 cm under T_p = 0.8 cm/day: h3 = P2H = -300 cm, so stressed, alpha =
  ;; (h - h4)/(h3 - h4) = 15550/15700. Had h3 followed s T_p = 0.08 cm/day (below r2L), it would
  ;; be P2L = -500 cm and the cell unstressed.
  (let* ((tp (/ 0.8d0 86400d0))
         (problem (uptake-column 1 :tp tp :share 0.1d0))
         (end (run-richards problem (make-richards-state problem -450d0) 1d0 :dt 1d0)))
    (is (close-to (richards-cumulative-uptake end) (* 0.1d0 tp (/ 15550d0 15700d0)) 1d-6)
        "stressed as the plant's T_p says: uptake ~a" (richards-cumulative-uptake end)))
  (signals error (uptake-column 3 :share 0d0))
  (signals error (uptake-column 3 :share -0.5d0)))
