(in-package :rhizo-diffusion.tests)
(in-suite rhizo-diffusion-suite)

;;; Flow-driven water content and directional signalling (PLAN.md, Phase 5).

(defun um-loam ()
  (van-genuchten-soil (sandy-clay-loam-parameters) :length-scale 1d4))

(defun tracer-flow-world (tess theta0 c0 &key (dt 10d0))
  "Test helper: a world with :WATER and one dissolved tracer at pore-water
concentration C0 in water content THETA0, no reactions."
  (let ((world (make-mechanistic-world tess :species (list (water-species)
                                                           (make-species :name :tracer :diffusivity 490d0))
                                            :reactions '() :dt dt :diffusion-scheme :imex
                                            :initial-state `((:water . ,theta0) (:tracer . ,(* theta0 c0))))))
    (set-water-content! world (constantly theta0) (no-tortuosity))))

(test rain-dilutes-a-tracer-and-water-carries-it-out
  (let* ((soil (um-loam))
         (tess (make-rectangular-tessellation 1 10 :dx 50d0 :dy 50d0))
         (h0 -1d5)
         (theta0 (vg-water-content soil h0))
         (world (tracer-flow-world tess theta0 2d0))
         (problem (make-richards-problem tess :soil soil :cell-index (mechanistic-world-cell-index world)
                                              :boundaries '((:top :flux 1d0) (:bottom :free-drainage))))
         (state (make-richards-state problem h0))
         (balance0 (pool-balance world '(:tracer) '()))
         (end (run-with-flow! world problem state 200 (no-tortuosity)))
         (index (mechanistic-world-cell-index world))
         (concentration (lambda (id) (let ((i (cell-id->index index id)))
                                       (/ (aref (mechanistic-world-state world) i 1)
                                          (aref (mechanistic-world-state world) i 0))))))
    (is (= 2000d0 (richards-state-time end)))
    (is (< (abs (- (pool-balance world '(:tracer) '()) balance0)) (* 1d-10 balance0))
        "tracer in the soil plus tracer carried out is conserved")
    (is (plusp (species-exported world :tracer)) "drainage carries tracer out of the bottom")
    (is (< (funcall concentration 0) (funcall concentration 9)) "clean rain dilutes from the top")
    (is (every (lambda (id) (<= (funcall concentration id) (* 2d0 (+ 1 1d-12)))) (cell-ids tess))
        "no new maximum")
    (is (every (lambda (id) (= (aref (mechanistic-world-state world) (cell-id->index index id) 0)
                               (aref (richards-state-water-contents end) (cell-id->index index id))))
               (cell-ids tess))
        "the world's water is the flow solution's")))

(test still-water-transport-is-plain-diffusion
  ;; hydrostatic heads (h + z constant) and no boundary flow: no water moves
  (let* ((soil (um-loam))
         (tess (make-rectangular-tessellation 3 3 :dx 40d0 :dy 40d0))
         (theta0 (vg-water-content soil -2d5))
         (flowing (tracer-flow-world tess theta0 0d0))
         (still (tracer-flow-world tess theta0 0d0))
         (index (mechanistic-world-cell-index flowing)))
    (dolist (world (list flowing still))
      (setf (aref (mechanistic-world-state world) (cell-id->index index 4) 1) 5d0))
    (let* ((problem (make-richards-problem tess :soil soil :cell-index index))
           (state (make-richards-state problem (lambda (id) (+ -2d5 (cdr (cell-position tess id)))))))
      ;; the hydrostatic heads vary with depth, and so does theta: give the
      ;; comparison world the same water content
      (set-water-content! still (lambda (id) (vg-water-content soil (+ -2d5 (cdr (cell-position tess id)))))
                          (no-tortuosity))
      (run-with-flow! flowing problem state 20 (no-tortuosity))
      (run-mechanistic! still 20)
      (let ((difference (reduce #'max (map 'list (lambda (a b) (abs (- a b)))
                                           (state-column (mechanistic-world-state flowing) 1)
                                           (state-column (mechanistic-world-state still) 1)))))
        (is (< difference 1d-9) "largest difference ~a" difference)))))

(test advective-steady-source-solves-advection-diffusion-decay
  ;; D lap c - q dc/dx - k c = 0 away from the source, checked by finite
  ;; differences; at q = 0 the K0 profile
  (let ((s 3d0) (d 50d0) (k 0.02d0) (q 1.5d0) (h 0.01d0))
    (flet ((c (x y) (advective-point-source-steady-state s d k q x y)))
      (dolist (p '((30d0 . 10d0) (-25d0 . 5d0) (5d0 . -40d0)))
        (destructuring-bind (x . y) p
          (let* ((c0 (c x y))
                 (lap (/ (+ (c (+ x h) y) (c (- x h) y) (c x (+ y h)) (c x (- y h)) (* -4 c0)) (* h h)))
                 (dcdx (/ (- (c (+ x h) y) (c (- x h) y)) (* 2 h)))
                 (residual (- (* d lap) (* q dcdx) (* k c0))))
            (is (< (abs residual) (* 1d-4 (* k c0))) "at ~a: residual ~a vs k c ~a" p residual (* k c0))))))
    (is (< (abs (- (advective-point-source-steady-state s d k 0d0 12d0 5d0)
                   (point-source-steady-state s d k 13d0)))
           1d-14))
    (is (> (advective-point-source-steady-state s d k q 20d0 0d0)
           (advective-point-source-steady-state s d k q 0d0 20d0)
           (advective-point-source-steady-state s d k q -20d0 0d0))
        "downstream > across > upstream")))

(test advective-transient-tends-to-the-steady-state
  (let ((s 3d0) (d 50d0) (k 0.02d0) (q 1.5d0) (capacity 0.4d0))
    (is (< (abs (- (advective-point-source-transient s d k capacity 0d0 12d0 5d0 3600d0)
                   (point-source-transient s d k capacity 13d0 3600d0)))
           1d-15)
        "no flow: the radial transient")
    (let ((steady (advective-point-source-steady-state s d k q 30d0 10d0))
          (late (advective-point-source-transient s d k capacity q 30d0 10d0 1d5)))
      (is (< (abs (- late steady)) (* 1d-3 steady))))))

(test directional-calling-distance-is-longest-downstream
  (let ((s 1d3) (d 50d0) (k 0.002d0) (threshold 1d0))
    (flet ((range (q angle)
             (directional-calling-distance
              (lambda (along across) (advective-point-source-steady-state s d k q along across))
              threshold angle (sqrt (/ d k)))))
      (let ((still (steady-calling-distance s d k threshold)))
        (dolist (angle (list 0d0 (/ pi 2) pi))
          (is (< (abs (- (range 0d0 angle) still)) (* 1d-9 still)))))
      (is (> (range 1d0 0d0) (range 1d0 (/ pi 2)) (range 1d0 pi))))))

(test flow-edges-are-directional
  (let* ((parameters (with-parameter-values (ahl-literature-parameters) '((:water-content . 0.3d0))))
         (positions (random-patch-positions 80 1000d0 1000d0 :seed 4))
         (scenario '(:degrader-density 1d9))
         (still (flow-signalling-edges positions parameters 0d0 scenario :steady))
         (flowing (flow-signalling-edges positions parameters 2d0 scenario :steady)))
    (is (plusp (length still)))
    (is (zerop (one-way-fraction still)) "no flow: every link goes both ways")
    (is (plusp (one-way-fraction flowing)) "flow: some links go one way only")
    ;; flow is along +y: a one-way link points downstream
    (dolist (e flowing)
      (unless (member (cons (cdr e) (car e)) flowing :test #'equal)
        (is (> (cdr (nth (cdr e) positions)) (cdr (nth (car e) positions))))))))

(test flow-graph-connectivity-reports-both-axes
  (let* ((positions '((0d0 . 50d0) (40d0 . 50d0) (95d0 . 50d0) (50d0 . 0d0) (50d0 . 95d0)))
         (edges '((0 . 1) (1 . 2) (2 . 1) (3 . 1) (1 . 4)))
         (c (flow-graph-connectivity positions edges 100d0 100d0 10d0)))
    (is (getf c :spanning-across) "0-1-2 links left and right")
    (is (getf c :spanning-along) "3-1-4 links top and bottom")
    (is (= 5/5 (getf c :largest-weak-fraction)))
    (is (= 2/5 (getf c :largest-strong-fraction)) "only 1 <-> 2 goes both ways")
    (is (= 3/5 (getf c :one-way-fraction)))
    (is (getf c :spanning-along-directed) "a directed path from the top to the bottom: 3 -> 1 -> 4")))

(test steady-drainage-water-content-carries-the-flux-under-unit-gradient
  (let ((soil (um-loam)))
    (dolist (q '(1d-3 0.1d0 2d0))
      (let ((h (steady-drainage-head soil q)))
        (is (< (abs (- (vg-conductivity soil h) q)) (* 1d-9 q)))
        (is (= (vg-water-content soil h) (steady-drainage-water-content soil q)))))
    (is (= 0d0 (steady-drainage-head soil (* 2 (van-genuchten-ks soil)))) "above Ks: saturated")
    (is (< (steady-drainage-water-content soil 1d-3) (steady-drainage-water-content soil 1d0))
        "more rain, wetter soil")))

(test flow-soil-parameters-make-the-signal-see-the-hydraulic-soil
  (let* ((soil (um-loam))
         (p (flow-soil-parameters (ahl-literature-parameters) soil 0.3d0)))
    (is (= 0.3d0 (parameter-value p :water-content)))
    (is (= 0.39d0 (parameter-value p :porosity)) "Millington-Quirk porosity is theta_s")
    (is (< (abs (- (parameter-value p :bulk-density) (* 2.65d0 0.61d0))) 1d-12)
        "bulk density from theta_s and a mineral particle density")
    (is (model-parameter-source (find-parameter p :porosity)))
    (is (model-parameter-source (find-parameter p :bulk-density)))))

(test uniform-flow-field-is-divergence-free-on-rectangles
  (let* ((world (tracer-flow-world (make-rectangular-tessellation 4 3 :dx 10d0 :dy 5d0) 0.3d0 0d0))
         (stencil (mechanistic-world-stencil world))
         (offsets (flux-stencil-offsets stencil))
         (index (mechanistic-world-cell-index world)))
    (multiple-value-bind (faces outflows) (uniform-flow-field world 2d0)
      (dotimes (i 12)
        (let* ((id (index->cell-id index i))
               (row (floor id 4))
               (net-out (+ (aref outflows i)
                           (loop for k from (aref offsets i) below (aref offsets (1+ i))
                                 sum (aref faces k))))
               (inflow (if (= row 0) (* 2d0 10d0) 0d0)))
          (is (< (abs (- net-out inflow)) 1d-12) "cell ~a: out ~a, in ~a" id net-out inflow)
          (is (= (aref outflows i) (if (= row 2) 20d0 0d0))))))))

(test sector-profiles-measure-one-direction
  (let ((keep (sector-predicate '(0d0 . 0d0) 0d0 (/ pi 8))))
    (is (funcall keep '(1d0 . 10d0)) "downstream (+y) is angle 0")
    (is (not (funcall keep '(0d0 . -10d0))))
    (is (not (funcall keep '(10d0 . 0d0)))))
  (let ((keep (sector-predicate '(0d0 . 0d0) pi (/ pi 8))))
    (is (funcall keep '(0d0 . -10d0)) "upstream is angle pi")))

(test simulated-advective-source-converges-to-the-analytic-field
  ;; steady point source of a decaying tracer in uniform flow (Pe over the
  ;; decay length about 2) on rectangular grids of 10 and 5 um: the
  ;; relative error away from the source cell falls at first order (single-
  ;; cell source and upwinding are both first order)
  (let ((d 50d0) (k 0.02d0) (q 2d0) (side 410d0))
    (flet ((error-at (n)
             (let* ((dx (/ side n))
                    (tess (make-rectangular-tessellation n n :dx dx :dy dx))
                    (centre (+ (* (floor n 2) n) (floor n 2))) ; middle row and column
                    (world (make-mechanistic-world
                            tess :species (list (make-species :name :c :diffusivity d)
                                                (make-species :name :s :diffusivity 0d0))
                                 :reactions (list (make-reaction :name :source :stoichiometry '((:c . 1d0))
                                                                 :rate-fn (mass-action-rate 1d0 :s))
                                                  (make-reaction :name :decay :stoichiometry '((:c . -1d0))
                                                                 :rate-fn (first-order-decay-rate k :c)))
                                 :dt 20d0 :diffusion-scheme :imex
                                 :initial-state (lambda (id) (when (= id centre)
                                                               `((:s . ,(/ 1d0 (* dx dx)))))))))
               (multiple-value-call #'set-flow-field! world (uniform-flow-field world q))
               (step-to-steady-state! world :c :tolerance 1d-12)
               (let ((origin (cell-position tess centre)) (num 0d0) (den 0d0))
                 (loop for (area p c) in (species-cells world :c)
                       for along = (- (cdr p) (cdr origin))
                       for across = (- (car p) (car origin))
                       for r = (sqrt (+ (* along along) (* across across)))
                       when (< 20d0 r 150d0)
                         do (let ((exact (advective-point-source-steady-state 1d0 d k q along across)))
                              (incf num (* area (expt (- c exact) 2)))
                              (incf den (* area exact exact))))
                 (sqrt (/ num den))))))
      (let ((e41 (error-at 41)) (e82 (error-at 82)))
        (is (< e82 0.1d0) "5 um cells: relative L2 error ~a" e82)
        (is (< (/ e82 e41) 0.65d0) "first order: ~a -> ~a" e41 e82)))))

(test log-log-interpolant-follows-a-smooth-decreasing-function
  ;; linear in ln x, ln K0 errs by about du^2 x / 8 (ln K0 ~ -x = -e^u):
  ;; du = ln(2000)/400, so below 1e-3 out to x = 20
  (let ((f (log-log-interpolant #'bessel-k0 0.01d0 20d0 400)))
    (dolist (x '(0.013d0 0.5d0 1.7d0 9.3d0 19.5d0))
      (is (< (abs (- (funcall f x) (bessel-k0 x))) (* 1d-3 (bessel-k0 x))) "at ~a" x))
    (is (= (bessel-k0 0.001d0) (funcall f 0.001d0)) "below the table: the function itself")
    (is (= 0d0 (funcall f 25d0)) "beyond the table: zero")))

(test tabulated-transient-field-matches-the-direct-one
  (let* ((soil (um-loam))
         (p (flow-soil-parameters (ahl-literature-parameters) soil 0.33d0)))
    (multiple-value-bind (direct threshold) (flow-signal-field p 0.3d0 '() :transient :tabulate nil)
      (let ((tabulated (flow-signal-field p 0.3d0 '() :transient)))
        (dolist (point '((300d0 . 0d0) (-200d0 . 100d0) (50d0 . 500d0)))
          (let ((exact (funcall direct (car point) (cdr point))))
            (is (< (abs (- (funcall tabulated (car point) (cdr point)) exact)) (* 1d-3 exact))
                "at ~a: ~a vs ~a (threshold ~a)" point (funcall tabulated (car point) (cdr point))
                exact threshold)))))))

(test flow-connectivity-sample-compares-flow-with-still-water
  (let* ((soil (um-loam))
         (positions (random-patch-positions 60 800d0 800d0 :seed 2))
         (scenario '(:degrader-density 1d9))
         (none (flow-connectivity-sample (ahl-literature-parameters) soil 0d0 positions 800d0 800d0
                                         80d0 scenario :steady))
         (storm (flow-connectivity-sample (ahl-literature-parameters) soil 2d0 positions 800d0 800d0
                                          80d0 scenario :steady)))
    (is (equal (getf none :flow) (getf none :still)) "no flux: the same graph")
    (is (zerop (getf none :peclet)))
    (is (plusp (getf (getf storm :flow) :one-way-fraction)))
    (is (zerop (getf (getf storm :still) :one-way-fraction)))
    (is (> (getf storm :theta) (getf none :theta)) "rain wets the soil")
    (is (< (abs (- (getf storm :peclet)
                   (edge-peclet 2d0 (getf storm :diffusivity) (getf storm :still-range))))
           1d-12))))

(test edge-peclet-is-advection-over-diffusion-along-the-edge
  (is (= 4d0 (edge-peclet 2d0 50d0 100d0))))

(test rain-evaporation-schedule-alternates
  (let ((weather (rain-evaporation-schedule :rain-rate 0.5d0 :rain-time 3600d0
                                            :evaporation-rate 0.03d0 :period 86400d0)))
    (is (= 0.5d0 (funcall weather 100d0)))
    (is (= -0.03d0 (funcall weather 7200d0)))
    (is (= 0.5d0 (funcall weather (+ 86400d0 10d0))) "periodic")))

(test connectivity-over-flow-samples-the-tagged-graph
  (let* ((soil (um-loam))
         (tess (make-rectangular-tessellation 8 8 :dx 25d0 :dy 25d0))
         (nodes '(9 14 49 54))
         (positions (mapcar (lambda (id) (cell-position tess id)) nodes))
         (parameters (flow-soil-parameters (ahl-literature-parameters) soil 0.3d0)))
    (dolist (advect '(t nil))
      (let* ((world (make-tagged-ahl-world tess nodes :parameters parameters :dt 20d0
                                                      :degrader-density 1d9 :producer-density 5d14))
             (problem (make-richards-problem tess :soil soil
                                                  :cell-index (mechanistic-world-cell-index world)
                                                  :boundaries '((:top :flux 0.5d0) (:bottom :free-drainage))))
             (state (make-richards-state problem (steady-drainage-head soil 0.1d0)))
             (balance0 (tagged-pool-balance world)))
        (multiple-value-bind (samples end)
            (connectivity-over-flow world problem state nodes positions :millington-quirk 30 10 70d0
                                    200d0 200d0 :advect advect)
          (is (= 3 (length samples)))
          (is (= 600d0 (richards-state-time end)))
          (is (every (lambda (s) (and (getf s :time) (getf s :theta) (getf s :one-way-fraction)))
                     samples))
          (is (every (lambda (s) (= 0d0 (getf s :uptake))) samples) "no roots, no uptake")
          (is (< (abs (- (tagged-pool-balance world) balance0))
                 (* 1d-9 (max 1d0 (species-mass world :tags-produced))))
              "advect ~a: tagged balance incl. exports" advect)
          (unless advect
            (is (= 0d0 (species-exported world (tag-name 0))) "no advection: nothing carried out")))))))

(test connectivity-over-flow-calls-its-observer-after-each-sample
  (let* ((soil (um-loam))
         (tess (make-rectangular-tessellation 8 8 :dx 25d0 :dy 25d0))
         (nodes '(9 14 49 54))
         (positions (mapcar (lambda (id) (cell-position tess id)) nodes))
         (parameters (flow-soil-parameters (ahl-literature-parameters) soil 0.3d0))
         (world (make-tagged-ahl-world tess nodes :parameters parameters :dt 20d0
                                                  :degrader-density 1d9 :producer-density 5d14))
         (problem (make-richards-problem tess :soil soil
                                              :cell-index (mechanistic-world-cell-index world)
                                              :boundaries '((:top :flux 0.5d0) (:bottom :free-drainage))))
         (calls '())
         (samples (connectivity-over-flow world problem (make-richards-state problem (steady-drainage-head soil 0.1d0))
                                          nodes positions :millington-quirk 30 10 70d0 200d0 200d0
                                          :observer (lambda (sample w state)
                                                      (push (list sample w (richards-state-time state)) calls)))))
    (setf calls (reverse calls))
    (is (= 3 (length calls)))
    (is (every #'eq samples (mapcar #'first calls)) "the samples it returns, in order")
    (is (every (lambda (call) (eq world (second call))) calls))
    (is (equal '(200d0 400d0 600d0) (mapcar #'third calls)) "the flow state right after each sample")))

(test root-uptake-takes-water-and-leaves-the-solute
  ;; A closed horizontal 600 um square with a root in the centre cell taking 5 um^2/s through its
  ;; four faces (ROOT-SURFACE-SOURCE weights): the only water loss is uptake, which takes no
  ;; solute (root-uptake.lisp), so the tracer amount stays put while the water shrinks, and the
  ;; concentration rises where the water converges.
  (let* ((soil (um-loam))
         (tess (make-rectangular-tessellation 15 15 :dx 40d0 :dy 40d0))
         (h0 -1d6)
         (theta0 (vg-water-content soil h0))
         (world (tracer-flow-world tess theta0 1d0))
         (index (mechanistic-world-cell-index world))
         (root-p (lambda (id) (= id 112)))            ; the centre cell, at (300, 300)
         (problem (make-richards-problem tess :soil soil :cell-index index :elevation (constantly 0d0)
                                              :root-uptake (list :transpiration (/ 5d0 600d0)
                                                                 :root-density (root-surface-source tess root-p 1d0)
                                                                 :stress (make-feddes-stress (potato-feddes-parameters)
                                                                                             :length-scale 1d4))))
         (start (make-richards-state problem h0))
         (amount0 (species-mass world :tracer))
         (end (run-with-flow! world problem start 200 (no-tortuosity)))
         (concentration (lambda (id) (let ((i (cell-id->index index id)))
                                       (/ (aref (mechanistic-world-state world) i 1)
                                          (aref (mechanistic-world-state world) i 0)))))
         (peak (reduce (lambda (a b) (if (> (funcall concentration a) (funcall concentration b)) a b))
                       (cell-ids tess))))
    (is (close-to (richards-cumulative-uptake end) (* 5d0 2000d0) 1d-9) "unstressed: 5 um^2/s for 2000 s")
    (is (< (abs (richards-mass-balance-error problem start end)) 1d-7)
        "the water lost is the water taken up (measured 7.8e-9, the Newton tolerance)")
    (is (< (abs (- (species-mass world :tracer) amount0)) (* 1d-12 amount0)) "no tracer leaves with the water")
    (is (= 0d0 (species-exported world :tracer)))
    (is (every (lambda (id) (>= (funcall concentration id) (- 1d0 1d-12))) (cell-ids tess))
        "nowhere diluted")
    (is (> (funcall concentration 112) 1.01d0) "concentrated at the root")
    (is (or (funcall root-p peak) (some root-p (neighbors-of tess peak)))
        "highest at the root, cell ~a" peak)))

(test daytime-transpiration-is-a-half-sine-with-the-daily-total
  ;; zero at night, pi D / (2 L) at midday (L the day length), D over each day
  (let* ((d (/ 2000d0 86400d0))          ; any rate; 2 mm/day in um/s
         (tp (daytime-transpiration-schedule :daily-total (* d 86400d0))))
    (dolist (time '(0d0 3600d0 21600d0 64800d0 75600d0))
      (is (= 0d0 (funcall tp time)) "no transpiration at ~a s" time))
    (is (close-to (funcall tp 43200d0) (/ (* pi d 86400d0) (* 2 43200d0)) 1d-14) "the midday peak")
    (is (close-to (adaptive-simpson tp 21600d0 64800d0) (* d 86400d0) 1d-12) "the daily total")
    (is (close-to (funcall tp (+ 30000d0 (* 5 86400d0))) (funcall tp 30000d0) 1d-12) "the same every day")
    (is (close-to (funcall tp 30000d0) (funcall tp (- 86400d0 30000d0)) 1d-12) "symmetric about noon"))
  (let ((tp (daytime-transpiration-schedule :daily-total 1d0 :sunrise 18000d0 :sunset 68400d0)))
    (is (= 0d0 (funcall tp 17000d0)))
    (is (plusp (funcall tp 19000d0)))
    (is (close-to (adaptive-simpson tp 18000d0 68400d0) 1d0 1d-12))))

(test connectivity-over-flow-blocks-root-cells-and-reports-uptake
  ;; a root in cells 27, 28, 35, 36 (the centre of an 8 x 8 grid of 25 um cells, horizontal):
  ;; BLOCKED-P makes them walls for the signal, and each sample reports the mean root uptake rate
  (let* ((soil (um-loam))
         (tess (make-rectangular-tessellation 8 8 :dx 25d0 :dy 25d0))
         (root-p (lambda (id) (member id '(27 28 35 36))))
         (nodes '(9 14 49 54))
         (positions (mapcar (lambda (id) (cell-position tess id)) nodes))
         (parameters (flow-soil-parameters (ahl-literature-parameters) soil 0.3d0))
         (world (make-tagged-ahl-world tess nodes :parameters parameters :dt 20d0
                                                  :degrader-density 1d9 :producer-density 5d14))
         (index (mechanistic-world-cell-index world))
         (tp 1d-3)                                   ; um/s per unit surface; W = 200 um, s = 0.05
         (problem (make-richards-problem tess :soil soil :cell-index index :elevation (constantly 0d0)
                                              :root-uptake (list :transpiration tp :share 0.05d0
                                                                 :root-density (root-surface-source tess root-p 1d0)
                                                                 :stress (make-feddes-stress (potato-feddes-parameters)
                                                                                             :length-scale 1d4)))))
    (multiple-value-bind (samples end)
        (connectivity-over-flow world problem (make-richards-state problem -3d5) nodes positions
                                :millington-quirk 30 10 70d0 200d0 200d0 :advect nil :blocked-p root-p)
      (declare (ignore end))
      (is (every (lambda (s) (close-to (getf s :uptake) (* 0.05d0 tp 200d0) 1d-9)) samples)
          "unstressed: s T_p W, ~a" (mapcar (lambda (s) (getf s :uptake)) samples))
      (let ((column (gethash (tag-name 0) (mechanistic-world-species-index world))))
        (is (every (lambda (id) (zerop (aref (mechanistic-world-state world) (cell-id->index index id) column)))
                   '(27 28 35 36))
            "no signal enters the root")))))
