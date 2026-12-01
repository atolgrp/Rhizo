;;; Phase 5 gate report (PLAN.md): Richards flow.
;;;
;;; 1. Celia, Bouloutas & Zarba (1990) infiltration: 100 cm of sand,
;;;    h = -1000 cm initially, -75 cm at the top, -1000 cm at the bottom,
;;;    profiles at 1 day. Gate: mass-balance error under 0.1%.
;;;    a. reference: mixed form, dz = 0.1 cm, adaptive steps
;;;    b. mixed vs head form at dz = 1 cm and fixed steps (Celia et al.'s
;;;       comparison): mass balance ratio and wetting-front depth
;;;    c. the same column on an irregular nearest-seed Voronoi slab
;;;       (horizontal mean against the 1D reference)
;;; 2. Repeat of Phase 4 with flow-driven water content and directional
;;;    (advective) edges - see the second half of this file.
;;; Every random grid and layout is seeded; seeds are printed.
;;;
;;; Run with:
;;;   sbcl --dynamic-space-size 4096 --non-interactive --load scripts/phase5-gate.lisp

(ql:quickload "rhizo-diffusion" :silent t)

(in-package :rhizo-diffusion)

;;; RHIZO_GATE_QUICK=1 shrinks every section (smoke test of the script only;
;;; its numbers are not the gate's).
(defparameter *quick* (uiop:getenv "RHIZO_GATE_QUICK"))
(defmacro quick-or (small full) `(if *quick* ,small ,full))
;;; RHIZO_GATE_SECTIONS="2d,2e" runs only those sections (default: all).
(defparameter *sections* (let ((v (uiop:getenv "RHIZO_GATE_SECTIONS")))
                           (and v (uiop:split-string v :separator ","))))
(defun section-p (name) (or (null *sections*) (member name *sections* :test #'string=)))
(defmacro section (name &body body) `(when (section-p ,name) ,@body))

(defun celia-problem (tess &key (form :mixed))
  (make-richards-problem tess :soil (van-genuchten-soil (celia-sand-parameters))
                              :boundaries '((:top :head -75d0) (:bottom :head -1000d0))
                              :form form))

(defun column-profile (problem state)
  "List of (depth theta) of a one-cell-wide column, top to bottom."
  (let ((index (richards-problem-cell-index problem))
        (tess (richards-problem-tessellation problem)))
    (sort (loop for i below (cell-index-count index)
                collect (list (cdr (cell-position tess (index->cell-id index i)))
                              (aref (richards-state-water-contents state) i)))
          #'< :key #'first)))

(defun front-depth (profile)
  "Depth at which theta crosses halfway between its top and bottom values,
by linear interpolation in PROFILE ((depth theta) top to bottom)."
  (let* ((top (second (first profile))) (bottom (second (car (last profile))))
         (mid (* 0.5d0 (+ top bottom))))
    (loop for ((y0 t0) (y1 t1)) on profile
          while y1
          when (and (>= t0 mid) (< t1 mid))
            do (return (+ y0 (* (- y1 y0) (/ (- t0 mid) (- t0 t1))))))))

(defun profile-at (profile depth)
  "Theta of PROFILE at DEPTH by linear interpolation."
  (loop for ((y0 t0) (y1 t1)) on profile
        while y1
        when (<= y0 depth y1)
          do (return (+ t0 (* (- t1 t0) (/ (- depth y0) (- y1 y0)))))
        finally (return (second (car (last profile))))))

(defun timed (thunk)
  (let ((t0 (get-internal-real-time)))
    (multiple-value-call #'values
      (funcall thunk)
      (/ (- (get-internal-real-time) t0) internal-time-units-per-second 1.0))))

;;; ------------------------------------------------------------------
;;; Data for the report's graphs: written as JSON when RHIZO_REPORT_DIR is
;;; set (objects are alists, arrays vectors).

(defparameter *report-dir* (uiop:getenv "RHIZO_REPORT_DIR"))

;;; RHIZO_ADVECTION_LIMITER=van-leer (or minmod, superbee, mc) gives sections
;;; 2b and 2d flux-limited advection (flux-limiter.lisp); default upwind, as
;;; the gate was run. RHIZO_GATE_CELLS="1600" limits 2b to those cell counts.
(defparameter *advection-limiter*
  (let ((v (uiop:getenv "RHIZO_ADVECTION_LIMITER")))
    (if v (intern (string-upcase v) :keyword) :upwind)))
(advection-limiter *advection-limiter*) ; refuse an unknown name before any run
(defparameter *gate-cells*
  (let ((v (uiop:getenv "RHIZO_GATE_CELLS")))
    (and v (mapcar #'parse-integer (uiop:split-string v :separator ",")))))

(defun dump-json (name object)
  (when *report-dir*
    (with-open-file (s (merge-pathnames (format nil "~a.json" name)
                                        (uiop:ensure-directory-pathname *report-dir*))
                       :direction :output :if-exists :supersede :if-does-not-exist :create)
      (cl-json:encode-json object s))))

(defun vec (list) (coerce list 'vector))

(section "1"
(format t "~&== 1. Celia, Bouloutas & Zarba (1990) infiltration, profiles at 1 day ==~%")
(format t "  sand: theta_r 0.102, theta_s 0.368, alpha 0.0335 /cm, n 2, Ks 0.00922 cm/s; 100 cm column~%")
(defparameter *day* 86400d0)

(defparameter *reference*
  (let* ((problem (celia-problem (quick-or (make-rectangular-tessellation 1 200 :dy 0.5d0)
                                            (make-rectangular-tessellation 1 1000 :dy 0.1d0))))
         (start (make-richards-state problem -1000d0)))
    (multiple-value-bind (end stats seconds)
        (timed (lambda () (run-richards problem start *day* :dt 0.1d0 :dt-max 60d0)))
      (let ((profile (column-profile problem end)))
        (format t "  a. reference, dz 0.1 cm, adaptive (dt <= 60 s): ~d steps, ~d rejected, ~,1f s~%"
                (getf stats :steps) (getf stats :rejected) seconds)
        (format t "     mass balance ratio ~,8f (error ~,2e); front at ~,2f cm; inflow ~,4f cm^3/cm^2~%"
                (richards-mass-balance-ratio problem start end)
                (richards-mass-balance-error problem start end)
                (front-depth profile) (richards-cumulative-inflow end))
        profile))))
(finish-output)

(defun profile-error (profile)
  "Largest |theta - theta_reference| over PROFILE's depths."
  (loop for (y th) in profile maximize (abs (- th (profile-at *reference* y)))))

(format t "  b. dz 1 cm, fixed steps (halved after a failed Newton solve, then grown back):~%")
(format t "     form   dt(s)  steps  rejected   MB ratio      MB error   front(cm)  max|dtheta| vs a.~%")
(dolist (form '(:mixed :head))
  (dolist (dt '(10d0 60d0 600d0 1800d0))
    (let* ((problem (celia-problem (make-rectangular-tessellation 1 100 :dy 1d0) :form form))
           (start (make-richards-state problem -1000d0)))
      (multiple-value-bind (end stats)
          (run-richards problem start *day* :dt dt :dt-max dt :growth 2d0
                                            :easy-iterations 1000 :hard-iterations 1000
                                            :max-iterations 50)
        (let ((profile (column-profile problem end)))
          (format t "     ~6a ~6,0f ~6d ~6d   ~11,8f  ~10,2e  ~8,2f   ~8,4f~%"
                  form dt (getf stats :steps) (getf stats :rejected)
                  (richards-mass-balance-ratio problem start end)
                  (richards-mass-balance-error problem start end)
                  (front-depth profile) (profile-error profile))))
      (finish-output))))

(let* ((problem (celia-problem (make-rectangular-tessellation 1 100 :dy 1d0)))
       (start (make-richards-state problem -1000d0)))
  (multiple-value-bind (end stats seconds)
      (timed (lambda () (run-richards problem start *day* :dt 1d0)))
    (let ((profile (column-profile problem end)))
      (format t "     mixed, adaptive (no dt cap): ~d steps (~d rejected, ~d Newton iterations, ~,2f s), final dt ~,0f s~%"
              (getf stats :steps) (getf stats :rejected) (getf stats :newton-iterations) seconds
              (getf stats :final-dt))
      (format t "       MB error ~,2e, front ~,2f cm, max|dtheta| ~,4f~%"
              (richards-mass-balance-error problem start end) (front-depth profile)
              (profile-error profile)))))
(finish-output)

(format t "  c. the same column on a nearest-seed Voronoi slab (20 cm x 100 cm, 0.5 cm pixels):~%")
(dolist (n (quick-or '(400) '(400 1600 6400)))
  (let* ((grid (make-nearest-seed-grid 40 200 n :seed 11))
         (tess (voronoi-grid-tessellation grid))
         ;; lengths in pixels of 0.5 cm: 2 length units per cm (heads too)
         (problem (make-richards-problem tess
                                         :soil (van-genuchten-soil (celia-sand-parameters)
                                                                   :length-scale 2d0)
                                         :boundaries '((:top :head -150d0) (:bottom :head -2000d0))))
         (start (make-richards-state problem -2000d0)))
    (multiple-value-bind (end stats seconds)
        (timed (lambda () (run-richards problem start *day* :dt 1d0 :dt-max 600d0)))
      (let* ((index (richards-problem-cell-index problem))
             (bins (make-array 50 :initial-element nil)))
        ;; horizontal mean of theta in 2 cm depth bins
        (dotimes (i (cell-index-count index))
          (let ((depth-cm (* 0.5d0 (+ 0.5d0 (cdr (cell-position tess (index->cell-id index i)))))))
            (push (aref (richards-state-water-contents end) i)
                  (aref bins (min 49 (floor depth-cm 2))))))
        (let ((profile (loop for b below 50
                             when (aref bins b)
                               collect (list (+ 1d0 (* 2 b))
                                             (/ (reduce #'+ (aref bins b)) (length (aref bins b)))))))
          (format t "     ~4d cells (seed 11): ~d steps, ~,1f s; MB error ~,2e; front ~,2f cm (1D reference ~,2f); max|dtheta| of 2 cm means ~,4f~%"
                  n (getf stats :steps) seconds
                  (richards-mass-balance-error problem start end)
                  (front-depth profile) (front-depth *reference*) (profile-error profile)))))
    (finish-output)))



(dump-json "celia-reference" `((:depth . ,(vec (mapcar #'first *reference*)))
                               (:theta . ,(vec (mapcar #'second *reference*)))))
(dump-json "celia-forms"
           (vec (loop for form in '(:mixed :head)
                      nconc (loop for dt in '(60d0 600d0 1800d0)
                                  collect (let* ((problem (celia-problem (make-rectangular-tessellation 1 100 :dy 1d0)
                                                                         :form form))
                                                 (start (make-richards-state problem -1000d0))
                                                 (end (run-richards problem start *day* :dt dt :dt-max dt :growth 2d0
                                                                    :easy-iterations 1000 :hard-iterations 1000
                                                                    :max-iterations 50))
                                                 (profile (column-profile problem end)))
                                            `((:form . ,(string-downcase form)) (:dt . ,dt)
                                              (:mass-balance-error . ,(richards-mass-balance-error problem start end))
                                              (:depth . ,(vec (mapcar #'first profile)))
                                              (:theta . ,(vec (mapcar #'second profile))))))))))

;;; ------------------------------------------------------------------
(format t "~&== 2. Phase 4 repeated with flow-driven water content and directional links ==~%")
(format t "  soil: sandy clay loam (Carsel & Parrish 1988), um units; signalling porosity = theta_s 0.39,~%")
(format t "  bulk density 2.65 (1 - theta_s); Millington-Quirk; AHL literature parameters; flow along +y (down)~%")
(defparameter *loam* (van-genuchten-soil (sandy-clay-loam-parameters) :length-scale 1d4))
(defparameter *fluxes* '(1d-5 3d-5 1d-4 3d-4 1d-3 2d-3 3d-3 5d-3 1d-2 3d-2 0.1d0 0.3d0 1d0 2d0 3d0))
(defparameter *biotic* '(:degrader-density 1d9))
(defparameter *abiotic* '())

(defun loam-parameters (theta)
  (flow-soil-parameters (ahl-literature-parameters) *loam* theta))

(section "2a"
(format t "~&  2a. steady rain q: water content (K(theta) = q), D_s, Peclet over the still range, directional ranges (um)~%")
(format t "      q(um/s) mm/day  theta   D_s  | biotic steady: Pe  down  across  up | abiotic day one: Pe  down  across  up~%")
(defparameter *range-table*
  (loop for q in *fluxes*
        collect (let* ((theta (steady-drainage-water-content *loam* q))
                       (p (loam-parameters theta)))
                  (flet ((ranges (scenario measure)
                           (multiple-value-bind (c thr scale) (flow-signal-field p q scenario measure)
                             (let ((still (getf (calling-distance-scenario p scenario) measure))
                                   (d (getf (calling-distance-scenario p scenario) :diffusivity)))
                               (list* (edge-peclet q d still)
                                      (mapcar (lambda (a) (directional-calling-distance c thr a scale))
                                              (list 0d0 (/ pi 2) pi)))))))
                    (let ((b (ranges *biotic* :steady)) (a (ranges *abiotic* :transient))
                          (d (getf (calling-distance-scenario p *biotic*) :diffusivity)))
                      (format t "      ~8,5f ~6,2f  ~5,3f ~6,1f | ~6,3f ~6,1f ~6,1f ~6,1f | ~6,3f ~7,1f ~6,1f ~6,1f~%"
                              q (* q 86.4d0) theta d (first b) (second b) (third b) (fourth b)
                              (first a) (second a) (third a) (fourth a))
                      (finish-output)
                      `((:flux . ,q) (:theta . ,theta) (:diffusivity . ,d)
                        (:biotic . ,(vec b)) (:abiotic . ,(vec a))))))))
(dump-json "flow-ranges" (vec *range-table*)))

(section "2b"
(format t "~&  2b. engine check: one induced producer under Richards-driven steady rain, q = 1 um/s, 1e9 degraders/L~%")
(format t "      1600 um square (nearest-seed, seed 1); top flux, free drainage; steady state; ranges by 30-degree sectors~%")
(format t "      advection face values: ~(~a~)~%" *advection-limiter*)
(let* ((q 1d0)
       (theta (steady-drainage-water-content *loam* q))
       (base (loam-parameters theta))
       (p (with-parameter-values base
            `((:basal-production . ,(+ (parameter-value base :basal-production)
                                       (parameter-value base :induced-production)))
              (:induced-production . 0d0))))
       (analytic (multiple-value-bind (c thr scale) (flow-signal-field base q *biotic* :steady)
                   (mapcar (lambda (a) (directional-calling-distance c thr a scale))
                           (list 0d0 (/ pi 2) pi)))))
  (dolist (n (quick-or '(400) (or *gate-cells* '(1600 6400))))
    (let* ((tess (voronoi-grid-tessellation (make-nearest-seed-grid 1600 1600 n :seed 1)))
           (centre '(800d0 . 500d0))
           (source (nearest-cell tess centre))
           (density (/ (* 1000d0 5d14) (cell-area tess source)))
           (dt (/ 0.5d0 (+ (parameter-value p :hydrolysis-rate) (sorption-relaxation-rate p))))
           (world (make-ahl-world tess :parameters p :dt dt
                                       :initial-state (lambda (id)
                                                        `((:degrader . 1d9)
                                                          ,@(when (equal id source)
                                                              `((:producer . ,density)))))))
           (index (mechanistic-world-cell-index world))
           (problem (make-richards-problem tess :soil *loam* :cell-index index
                                                :boundaries `((:top :flux ,q) (:bottom :free-drainage))))
           (h (steady-drainage-head *loam* q))
           (start (make-richards-state problem h))
           (steady (run-richards problem start 4000d0 :dt 10d0))
           (t0 (get-internal-real-time)))
      (multiple-value-bind (faces outflows)
          (let ((later (run-richards problem steady 5000d0)))
            (richards-mean-fluxes steady later))
        (set-water-content! world (let ((th (richards-state-water-contents steady)))
                                    (lambda (id) (aref th (cell-id->index index id))))
                            (relative-diffusivity-model :millington-quirk p))
        (set-flow-field! world faces outflows)
        (set-advection-limiter! world *advection-limiter*))
      (let ((balance0 (signal-pool-balance world :ahl)))
        (multiple-value-bind (steps change outcome) (step-to-steady-state! world :ahl :max-steps 200000)
          (let ((simulated (mapcar (lambda (a)
                                     (calling-distance world (pore-water :ahl) (cell-position tess source) 70d0
                                                       :keep (sector-predicate (cell-position tess source) a
                                                                               (/ pi 12))))
                                   (list 0d0 (/ pi 2) pi))))
            (format t "      ~4d cells: ~d steps (~a, change ~,1e), ~,0f s; theta ~,3f~%"
                    n steps outcome change
                    (/ (- (get-internal-real-time) t0) internal-time-units-per-second) theta)
            (loop for label in '("downstream" "across" "upstream")
                  for s in simulated for a in analytic
                  do (format t "        ~10a simulated ~6,1f um  analytic ~6,1f um  (~5,1f%)~%"
                             label s a (* 100 (- (/ s a) 1))))
            (format t "        mass balance (signal pools + exported, over produced): ~,1e; exported ~,3e of ~,3e produced~%"
                    (/ (abs (- (signal-pool-balance world :ahl) balance0)) (species-mass world :ahl-produced))
                    (species-exported world :ahl) (species-mass world :ahl-produced))
            (finish-output))))))))

(section "2c"
(format t "~&  2c. percolation under steady rain: 600 patches, 4 mm square, seeds 1-20; margin 400 um~%")
(format t "      fraction of layouts spanning across the flow (x), along it (y), directed downstream (y, relay);~%")
(format t "      mean largest weak / strong component; one-way links. 'still' = same theta, no advection.~%")
(defparameter *seeds* (quick-or '(1 2) (alexandria:iota 20 :start 1)))
(defun mean (xs) (/ (reduce #'+ xs) (max 1 (length xs))))
(defun fraction-true (xs) (/ (count-if #'identity xs) (max 1 (length xs))))
(defparameter *percolation*
  (loop for (label scenario measure) in `(("1e9 degraders/L, steady" ,*biotic* :steady)
                                          ("abiotic, day one" ,*abiotic* :transient))
        collect
        (progn
          (format t "      ~a~%" label)
          (format t "      q(um/s)  theta   Pe   | flow: across along directed  weak strong one-way | still: across along weak~%")
          (cons label
                (vec
                 (loop for q in (quick-or '(1d-3 1d0) *fluxes*)
                       collect
                       (let* ((samples (mapcar (lambda (seed)
                                                 (flow-connectivity-sample
                                                  (ahl-literature-parameters) *loam* q
                                                  (random-patch-positions 600 4000d0 4000d0 :seed seed)
                                                  4000d0 4000d0 400d0 scenario measure))
                                               *seeds*))
                              (flow (mapcar (lambda (s) (getf s :flow)) samples))
                              (still (mapcar (lambda (s) (getf s :still)) samples)))
                         (flet ((f (rows key) (float (fraction-true (mapcar (lambda (r) (getf r key)) rows))))
                                (m (rows key) (float (mean (mapcar (lambda (r) (getf r key)) rows)))))
                           (format t "      ~8,5f ~5,3f ~6,3f | ~5,2f ~5,2f ~5,2f  ~5,2f ~5,2f ~5,2f | ~5,2f ~5,2f ~5,2f~%"
                                   q (getf (first samples) :theta) (getf (first samples) :peclet)
                                   (f flow :spanning-across) (f flow :spanning-along) (f flow :spanning-along-directed)
                                   (m flow :largest-weak-fraction) (m flow :largest-strong-fraction)
                                   (m flow :one-way-fraction)
                                   (f still :spanning-across) (f still :spanning-along)
                                   (m still :largest-weak-fraction))
                           (finish-output)
                           `((:flux . ,q) (:theta . ,(getf (first samples) :theta))
                             (:peclet . ,(getf (first samples) :peclet))
                             (:flow-across . ,(f flow :spanning-across)) (:flow-along . ,(f flow :spanning-along))
                             (:flow-directed . ,(f flow :spanning-along-directed))
                             (:flow-weak . ,(m flow :largest-weak-fraction))
                             (:flow-strong . ,(m flow :largest-strong-fraction))
                             (:one-way . ,(m flow :one-way-fraction))
                             (:still-across . ,(f still :spanning-across))
                             (:still-along . ,(f still :spanning-along))
                             (:still-weak . ,(m still :largest-weak-fraction)))))))))))
(dump-json "flow-percolation" *percolation*))

;;; Section 2d's run length, patch layout and transport can be changed without
;;; editing the script (defaults: the gate's 36 h run, layout seed 3, with and
;;; without advection):
;;;   RHIZO_WEATHER_HOURS=72  RHIZO_WEATHER_LAYOUT=5  RHIZO_WEATHER_ADVECT=yes|no
(defparameter *weather-hours* (let ((v (uiop:getenv "RHIZO_WEATHER_HOURS"))) (if v (parse-integer v) 36)))
(defparameter *weather-layout* (let ((v (uiop:getenv "RHIZO_WEATHER_LAYOUT"))) (if v (parse-integer v) 3)))
(defparameter *weather-advect* (let ((v (uiop:getenv "RHIZO_WEATHER_ADVECT")))
                                 (cond ((null v) '(t nil))
                                       ((string-equal v "yes") '(t))
                                       ((string-equal v "no") '(nil))
                                       (t (error "RHIZO_WEATHER_ADVECT must be yes or no, not ~s" v)))))
;;; Roots in 2d (F.3c; the defaults leave the gate's run unchanged):
;;;   RHIZO_WEATHER_TRANSPIRATION=2  potential transpiration, mm/day as a daily total, a half-sine over
;;;     06:00-18:00 (DAYTIME-TRANSPIRATION-SCHEDULE). The 30 cm column takes it up through the crop root
;;;     profile of Jackson et al. (1996) with potato Feddes stress. A scenario value: 2 mm/day with the
;;;     4 mm/day evaporation makes 6 mm/day, about the FAO-56 mid-season potato ETc (Kc 1.15; Allen et
;;;     al. 1998, Table 12) at ET0 5.2 mm/day; the 2:1 split of E and T is a choice. Default 0: no roots.
;;;   RHIZO_WEATHER_SIDES=column  the window's sides and bottom hold the column's pressure head at their
;;;     depth and time (linear between column cells, the top cell's above its centre), so the window is
;;;     a piece of the profile and can draw water sideways. Default closed: no-flux sides and the
;;;     column's flux at the bottom, as the gate was run.
;;;   RHIZO_WEATHER_ROOT=inert|yes  a root of radius 130 um crossing the window at its centre. Its cells
;;;     are walls for the signal, as for the root exudate, and patches within 30 um of its surface move
;;;     radially out to that ring, so every layout keeps 12 patches in soil. With yes it also takes
;;;     water through its surface: the column's uptake per volume at the window's mid-depth (600 um)
;;;     over the root length density, i.e. :SHARE b / (L_v W). Yes needs a transpiration and
;;;     SIDES=column: a closed 1.2 mm window holds a third of a day's uptake. Default no.
;;; Not modelled: uptake by the window's other (unresolved) roots, ~1% of the explicit root's at
;;; 1 cm/cm^3; root growth; solute uptake (AHL is excluded, root-uptake.lisp).
(defparameter *weather-transpiration*
  (let ((v (uiop:getenv "RHIZO_WEATHER_TRANSPIRATION")))
    (if v
        (let ((x (let ((*read-default-float-format* 'double-float)) (read-from-string v))))
          (unless (and (realp x) (>= x 0))
            (error "RHIZO_WEATHER_TRANSPIRATION must be mm/day, at least 0, not ~s" v))
          (float x 1d0))
        0d0)))
(defparameter *weather-sides*
  (let ((v (uiop:getenv "RHIZO_WEATHER_SIDES")))
    (cond ((or (null v) (string-equal v "closed")) :closed)
          ((string-equal v "column") :column)
          (t (error "RHIZO_WEATHER_SIDES must be closed or column, not ~s" v)))))
(defparameter *weather-root*
  (let ((v (uiop:getenv "RHIZO_WEATHER_ROOT")))
    (cond ((or (null v) (string-equal v "no")) nil)
          ((string-equal v "inert") :inert)
          ((string-equal v "yes") :yes)
          (t (error "RHIZO_WEATHER_ROOT must be no, inert or yes, not ~s" v)))))
(when (and (eq *weather-root* :yes) (or (zerop *weather-transpiration*) (eq *weather-sides* :closed)))
  (error "RHIZO_WEATHER_ROOT=yes needs RHIZO_WEATHER_TRANSPIRATION above 0 and RHIZO_WEATHER_SIDES=column"))
(defparameter *crop-root-beta* 0.961d0
  "Jackson et al. 1996, Oecologia 108:389-411, doi:10.1007/BF00333714, Table 1, crops (r2 0.82; 70% of
roots in the top 30 cm): the root fraction above d cm is 1 - beta^d.")
(defparameter *root-radius* 130d0
  "um. Potato root diameters within 50 cm of the surface 0.20-0.37 mm, about 0.26 mm on average (WUR
report on potato root characteristics under organic nitrogen treatments, edepot.wur.nl/7997; a report,
not a journal paper).")
(defparameter *root-length-density* 1d-8
  "1 cm/cm^3, in um of root per um^3. Vos & Groenwold 1986, Plant Soil 94:17-33, doi:10.1007/BF02380587:
potato root length densities 1-2 cm/cm^3 in the ridges, rarely above 1 below them; the lower value.")
(defparameter *potato-stress* (make-feddes-stress (potato-feddes-parameters) :length-scale 1d4))
(defun roots-suffix ()
  "The file-name suffix of the root options: empty when all are defaults."
  (concatenate 'string
               (if (plusp *weather-transpiration*)
                   (format nil "-T~a" (substitute #\p #\. (string-right-trim "." (string-right-trim "0" (format nil "~,2f" *weather-transpiration*)))))
                   "")
               (if (eq *weather-sides* :column) "-sides" "")
               (case *weather-root* (:inert "-root-inert") (:yes "-root") (t ""))))
(defparameter *weather-json*
  (if (and (= *weather-hours* 36) (= *weather-layout* 3) (equal *weather-advect* '(t nil))
           (string= (roots-suffix) ""))
      "flow-hysteresis"                 ; the gate run, read by the report builder
      (format nil "flow-hysteresis-~dh-layout~d~a~a" *weather-hours* *weather-layout*
              (cond ((rest *weather-advect*) "") ((first *weather-advect*) "-advect") (t "-still"))
              (roots-suffix))))
;;; RHIZO_WEATHER_FRAMES=1 also records, at every sample, each cell's water content, its total
;;; pore-water AHL (signal), each patch's calling zone (zones: the cells where that patch's own
;;; signal is at least 70 nM, as hex bits packed LSB first; a link i -> j is j's cell in zone
;;; i) and the active links, for time-lapse animation: <json name>-frames.json in
;;; RHIZO_REPORT_DIR. Values are scaled integers to keep the file small: theta x 1000, and
;;; log10 of AHL in nM x 100 (floored at 1e-3 nM). The raster maps every third pixel of the
;;; 1200 x 1200 um window (y down) to its cell's index in the frames.
(defparameter *weather-frames* (uiop:getenv "RHIZO_WEATHER_FRAMES"))

(section "2d"
(format t "~&  2d. hysteresis through weather (tagged simulation, Richards-driven theta):~%")
(format t "      the window is the top 1.2 mm of a 30 cm freely draining profile: a 1D column (0.3 mm cells) takes~%")
(format t "      the weather; its flux at 1.2 mm depth is the window's bottom boundary. Window: 1.2 mm square,~%")
(format t "      1600 cells (nearest-seed, seed 1), 12 patches (layout seed ~d), 1e9 degraders/L, constant induced~%"
        *weather-layout*)
(format t "      production; rain 2 mm/h for 2 h a day, then evaporation 4 mm/day (surface limit -15000 cm);~%")
(format t "      start at h = -80 cm; dt 30 s; ~d h; samples every 30 min; advection face values: ~(~a~)~%"
        *weather-hours* *advection-limiter*)
(defun column-flux-history (soil weather h0 t-end dt depth &key root-uptake)
  "Run a 1 um wide column of 0.3 mm cells, 30 cm deep (free drainage), under WEATHER from head H0, with
the :ROOT-UPTAKE spec ROOT-UPTAKE if given, and return (values FLUX-FN THETA-FN HEAD-FN): the water flux
into a layer DEPTH thick through its bottom (per unit width, piecewise constant over steps of DT) and the
column's mean water content over that layer, as functions of time, and the column's pressure head at
depth y (at most DEPTH) as a function of (y time): linear between cell centres, the top cell's above its
centre, piecewise constant over steps."
  (let* ((dz 300d0) (n 1000) (k (round depth dz))
         (problem (make-richards-problem (make-rectangular-tessellation 1 n :dx 1d0 :dy dz) :soil soil
                                         :boundaries `((:top :atmospheric ,weather -1.5d8) (:bottom :free-drainage))
                                         :root-uptake root-uptake))
         (index (richards-problem-cell-index problem))
         (stencil (richards-problem-stencil problem))
         (i (cell-id->index index (1- k))) (j (cell-id->index index k))
         (face (loop for f from (aref (flux-stencil-offsets stencil) i) below (aref (flux-stencil-offsets stencil) (1+ i))
                     when (= (aref (flux-stencil-neighbors stencil) f) j) return f))
         (steps (round t-end dt))
         (volumes (make-array (1+ steps) :element-type 'double-float :initial-element 0d0))
         (thetas (make-array (1+ steps) :element-type 'double-float :initial-element 0d0))
         (head-cells (1+ (ceiling depth dz)))     ; the cells whose centres bracket depths 0 to DEPTH
         (heads (make-array (list (1+ steps) head-cells) :element-type 'double-float :initial-element 0d0))
         (state (make-richards-state problem h0)))
    (flet ((layer-theta (st) (/ (loop for id below k sum (aref (richards-state-water-contents st) (cell-id->index index id))) k))
           (record-heads (s st) (dotimes (c head-cells)
                                  (setf (aref heads s c) (aref (richards-state-heads st) (cell-id->index index c))))))
      (setf (aref thetas 0) (layer-theta state))
      (record-heads 0 state)
      (loop for s from 1 to steps
            do (setf state (run-richards problem state (* s dt) :dt (or (richards-state-next-dt state) 1d0) :dt-max 600d0)
                     (aref volumes s) (aref (richards-state-face-volumes state) face)
                     (aref thetas s) (layer-theta state))
               (record-heads s state)))
    (flet ((slot (time) (max 1 (min steps (ceiling (- time 1d-9) dt)))))
      (values (lambda (time) (let ((s (slot time))) (- (/ (- (aref volumes s) (aref volumes (1- s))) dt))))
              (lambda (time) (aref thetas (min steps (round time dt))))
              (lambda (y time)
                (let ((s (slot time)) (u (/ (- y (* 0.5d0 dz)) dz)))
                  (if (<= u 0d0)
                      (aref heads s 0)
                      (let* ((c (min (- head-cells 2) (floor u))) (w (- u c)))
                        (+ (* (- 1d0 w) (aref heads s c)) (* w (aref heads s (1+ c))))))))))))
(let* ((side 1200d0)
       (grid (make-nearest-seed-grid 1200 1200 1600 :seed 1))
       (tess (voronoi-grid-tessellation grid))
       (centre (cons (/ side 2) (/ side 2)))
       (distance (lambda (p) (sqrt (+ (expt (- (car p) (car centre)) 2) (expt (- (cdr p) (cdr centre)) 2)))))
       (root-p (when *weather-root*
                 (lambda (id) (<= (funcall distance (cell-position tess id)) *root-radius*))))
       (layout (random-patch-positions 12 side side :seed *weather-layout*))
       ;; patches within 30 um of the root surface move radially out to that ring (then further in
       ;; 15 um steps until their cell is soil)
       (positions (if (null root-p)
                      layout
                      (mapcar (lambda (p)
                                (let ((d (funcall distance p)) (ring (+ *root-radius* 30d0)))
                                  (if (>= d ring)
                                      p
                                      (let ((ux (if (zerop d) 1d0 (/ (- (car p) (car centre)) d)))
                                            (uy (if (zerop d) 0d0 (/ (- (cdr p) (cdr centre)) d))))
                                        (loop for r from ring by 15d0
                                              for q = (cons (+ (car centre) (* r ux)) (+ (cdr centre) (* r uy)))
                                              unless (funcall root-p (nearest-cell tess q)) return q)))))
                              layout)))
       (moved (loop for p in positions for q in layout count (not (eq p q))))
       (nodes (mapcar (lambda (p) (nearest-cell tess p)) positions))
       (cell-positions (mapcar (lambda (id) (cell-position tess id)) nodes))
       (ring (when root-p
               (remove-if-not (lambda (id) (and (not (funcall root-p id)) (some root-p (neighbors-of tess id))))
                              (cell-ids tess))))
       (weather (rain-evaporation-schedule :rain-rate (/ 2000d0 3600d0) :rain-time 7200d0
                                           :evaporation-rate (/ 4000d0 86400d0) :period 86400d0))
       (transpiration (when (plusp *weather-transpiration*)
                        (daytime-transpiration-schedule :daily-total (* 1000d0 *weather-transpiration*))))
       (column-roots (when transpiration
                       (let ((rho (exponential-root-density *crop-root-beta* :length-scale 1d4)))
                         (list :transpiration transpiration :stress *potato-stress*
                               :root-density (lambda (id) (funcall rho (* (+ id 0.5d0) 300d0)))))))
       ;; the column's normalised root density at the window's mid-depth (600 um), per um: beta^(z/1e4)
       ;; over its integral down the 30 cm column; one root then takes b T_p / L_v
       (window-density (* (/ (- (log *crop-root-beta*)) (* 1d4 (- 1d0 (expt *crop-root-beta* 30))))
                          (expt *crop-root-beta* (/ 600d0 1d4))))
       (share (/ window-density (* *root-length-density* side)))
       (column-theta nil)
       (column-head nil)
       (bottom-flux (multiple-value-bind (flux theta head)
                        (column-flux-history *loam* weather -8d5 (quick-or (* 2 3600d0) (* *weather-hours* 3600d0)) 30d0 1200d0
                                             :root-uptake column-roots)
                      (setf column-theta theta column-head head)
                      flux))
       (base (loam-parameters 0.3d0))
       (parameters (with-parameter-values base
                     `((:basal-production . ,(+ (parameter-value base :basal-production)
                                                (parameter-value base :induced-production)))
                       (:induced-production . 0d0))))
       (runs '())
       (frame-runs '())
       (raster nil)
       (root-cells #()))
  (unless (= (length nodes) (length (remove-duplicates nodes)))
    (error "2d: two patches share a cell (layout seed ~d)" *weather-layout*))
  (when (or transpiration root-p (eq *weather-sides* :column))
    (format t "      roots: transpiration ~,2f mm/day (half-sine 06-18 h; column: Jackson et al. crops, beta ~,3f; potato~%"
            *weather-transpiration* *crop-root-beta*)
    (format t "      Feddes stress); window sides and bottom: ~:[closed, column flux at the bottom~;the column's heads~]; root ~(~a~)~%"
            (eq *weather-sides* :column) (or *weather-root* "none"))
    (when root-p
      (format t "      root: radius ~,0f um at the window centre, ~d cells, ~d soil cells at its surface; patches moved out: ~d~%"
              *root-radius* (count-if root-p (cell-ids tess)) (length ring) moved))
    (when (eq *weather-root* :yes)
      (let* ((mean-tp (/ (* 1000d0 *weather-transpiration*) 86400d0))
             (q-mean (* share mean-tp side)))
        (format t "      root uptake: share ~,4f of T_p W (L_v ~,1f cm/cm^3): mean ~,2f um^2/s (~,4f cm^3/cm/d), midday peak ~,2f um^2/s~%"
                share (* *root-length-density* 1d8) q-mean (* q-mean 86400d0 1d-8) (* q-mean (/ pi 2d0) 2d0)))))
  (dolist (advect *weather-advect*)
    (let* ((world (make-tagged-ahl-world tess nodes :parameters parameters :dt 30d0 :feedback nil
                                                    :degrader-density 1d9 :producer-density 5d14))
           (index (mechanistic-world-cell-index world))
           (problem (make-richards-problem
                     tess :soil *loam* :cell-index index
                          :boundaries (if (eq *weather-sides* :column)
                                          (let ((heads (list :along (lambda (point)
                                                                      (let ((y (cdr point)))
                                                                        (lambda (time) (funcall column-head y time)))))))
                                            `((:top :atmospheric ,weather -1.5d8)
                                              (:left :head ,heads) (:right :head ,heads) (:bottom :head ,heads)))
                                          `((:top :atmospheric ,weather -1.5d8)
                                            (:bottom :flux ,bottom-flux)))
                          :root-uptake (when (eq *weather-root* :yes)
                                         (list :transpiration transpiration :stress *potato-stress* :share share
                                               :root-density (root-surface-source tess root-p 1d0)))))
           (state (make-richards-state problem -8d5))
           (balance0 (progn (set-advection-limiter! world *advection-limiter*)
                            (tagged-pool-balance world)))
           (t0 (get-internal-real-time))
           (frames '())
           (ring-log (make-hash-table)))
      (when (and *weather-frames* (null raster))
        (when root-p
          (setf root-cells (vec (loop for id in (cell-ids tess)
                                      when (funcall root-p id) collect (cell-id->index index id)))))
        (setf raster (let ((ids (voronoi-grid-ids grid))
                           (cells (make-array (* 400 400))))
                       (dotimes (y 400 cells)
                         (dotimes (x 400)
                           (setf (aref cells (+ x (* 400 y)))
                                 (cell-id->index index (aref ids (1+ (* 3 x)) (1+ (* 3 y))))))))))
      (flet ((area-mean (ids values)  ; area-weighted mean over cell IDS of VALUES (dense-index vector)
               (/ (loop for id in ids sum (* (cell-area tess id) (aref values (cell-id->index index id))))
                  (loop for id in ids sum (cell-area tess id)))))
        (multiple-value-bind (samples end)
            (connectivity-over-flow world problem state nodes cell-positions :millington-quirk
                                    (quick-or 240 (round (* *weather-hours* 3600) 30)) 60 70d0 side side :advect advect
                                    :blocked-p (or root-p (constantly nil))
                                    :observer
                                    (when (or ring *weather-frames*)
                                      (lambda (sample w flow)
                                        (when ring
                                          (let ((signal (tagged-concentration-field w)))
                                            (setf (gethash (round (getf sample :time)) ring-log)
                                                  (list (area-mean ring (richards-state-water-contents flow))
                                                        (area-mean ring signal)
                                                        (area-mean (remove-if root-p (cell-ids tess)) signal)))))
                                        (when *weather-frames*
                                          (push `((:time . ,(round (getf sample :time)))
                                                  (:mean-theta . ,(getf sample :theta))
                                                  (:theta . ,(map 'vector (lambda (x) (round (* 1000 x)))
                                                                  (richards-state-water-contents flow)))
                                                  (:signal . ,(map 'vector (lambda (c) (round (* 100 (log (max c 1d-3) 10))))
                                                                   (tagged-concentration-field w)))
                                                  (:zones . ,(vec (mapcar (lambda (zone) ; bits packed LSB first, as hex
                                                                            (with-output-to-string (s)
                                                                              (loop for b below (ceiling (length zone) 8)
                                                                                    do (format s "~(~2,'0x~)"
                                                                                               (loop for i below 8
                                                                                                     for c = (+ (* 8 b) i)
                                                                                                     when (and (< c (length zone)) (= 1 (sbit zone c)))
                                                                                                       sum (ash 1 i))))))
                                                                          (tagged-zones w 70d0))))
                                                  (:edges . ,(vec (mapcar (lambda (e) (vector (car e) (cdr e)))
                                                                          (tagged-edges w nodes 70d0))))
                                                  (:weak . ,(float (getf sample :largest-weak-fraction)))
                                                  (:strong . ,(float (getf sample :largest-strong-fraction)))
                                                  (:degree . ,(float (getf sample :mean-degree)))
                                                  (:one-way . ,(float (getf sample :one-way-fraction))))
                                                frames)))))
          (declare (ignore end))
          (push (list advect samples ring-log) runs)
          (when *weather-frames* (push (cons advect (reverse frames)) frame-runs))
          (format t "~&      ~:[without advection (theta from the flow only)~;with advection~]: ~,0f s, mass balance ~,1e~%"
                  advect (/ (- (get-internal-real-time) t0) internal-time-units-per-second)
                  (/ (abs (- (tagged-pool-balance world) balance0))
                     (max 1d-300 (species-mass world :tags-produced))))
          ;; one gap per weather cycle after the first (day 1 starts from no signal): the samples
          ;; from the start of day D to the start of day D+1, so both branches are in it. NIL (printed
          ;; n/a) when they do not hold both a drying and a wetting branch (quick mode, a short last day).
          ;; Wetting = theta rising while rain falls (the weather's flux at the segment's midpoint is an
          ;; inflow): with roots, the window refills a little at dusk as uptake stops, and that is not
          ;; the rain's wetting branch (found 2026-12-01: it halved the day-2 gap of the root runs).
          (loop with rain-p = (lambda (s0 s1) (plusp (funcall weather (* 0.5d0 (+ (getf s0 :time) (getf s1 :time))))))
                for day from 2 to (ceiling *weather-hours* 24)
                for cycle = (remove-if-not (lambda (s) (<= (* (1- day) 86400d0) (getf s :time) (* day 86400d0)))
                                           samples)
                do (format t "        hysteresis gap (day ~d): mean degree ~:[n/a~;~:*~,3f~], largest weak ~:[n/a~;~:*~,3f~], one-way ~:[n/a~;~:*~,3f~]~%"
                           day
                           (ignore-errors (hysteresis-gap cycle :key :mean-degree :wetting-p rain-p))
                           (ignore-errors (hysteresis-gap cycle :key :largest-weak-fraction :wetting-p rain-p))
                           (ignore-errors (hysteresis-gap cycle :key :one-way-fraction :wetting-p rain-p))))
          (format t "        window theta ~,3f-~,3f over the run~%"
                  (reduce #'min samples :key (lambda (s) (getf s :theta))) (reduce #'max samples :key (lambda (s) (getf s :theta))))
          (format t "        time(h) theta (column) inflow(um^2/s)  weak  strong  degree  one-way  across along directed")
          (when ring (format t "  uptake(um^2/s) theta@root AHL@root(nM) AHL mean(nM)"))
          (terpri)
          (dolist (s samples)
            (when (zerop (mod (round (getf s :time)) 7200))
              (format t "        ~5,1f  ~5,3f (~5,3f) ~10,3f   ~5,3f  ~5,3f  ~6,2f  ~6,3f    ~3a   ~3a   ~3a"
                      (/ (getf s :time) 3600) (getf s :theta) (funcall column-theta (getf s :time)) (getf s :inflow)
                      (float (getf s :largest-weak-fraction)) (float (getf s :largest-strong-fraction))
                      (float (getf s :mean-degree)) (float (getf s :one-way-fraction))
                      (if (getf s :spanning-across) "yes" "no") (if (getf s :spanning-along) "yes" "no")
                      (if (getf s :spanning-along-directed) "yes" "no"))
              (when ring
                (destructuring-bind (theta-root ahl-root ahl-mean) (gethash (round (getf s :time)) ring-log)
                  (format t "  ~10,3f      ~5,3f    ~9,2f   ~9,2f" (getf s :uptake) theta-root ahl-root ahl-mean)))
              (terpri)))
          (finish-output)))))
  (when *weather-frames*
    (dump-json (format nil "~a-frames" *weather-json*)
               `((:hours . ,*weather-hours*) (:layout-seed . ,*weather-layout*) (:grid-seed . 1)
                 (:side . ,side) (:threshold . 70)
                 (:raster . ((:width . 400) (:height . 400) (:pixel . 3) (:cells . ,raster)))
                 (:patches . ,(vec (mapcar (lambda (p) (vector (car p) (cdr p))) cell-positions)))
                 (:root-cells . ,root-cells)
                 (:runs . ,(vec (loop for (advect . frames) in (reverse frame-runs)
                                      collect `((:advect . ,(if advect t :false))
                                                (:frames . ,(vec frames)))))))))
  (dump-json *weather-json*
             (vec (loop for (advect samples ring-log) in runs
                        collect `((:advect . ,(if advect t :false))
                                  (:transpiration . ,*weather-transpiration*)
                                  (:sides . ,(string-downcase (symbol-name *weather-sides*)))
                                  (:root . ,(if *weather-root* (string-downcase (symbol-name *weather-root*)) "no"))
                                  (:share . ,(if (eq *weather-root* :yes) share 0d0))
                                  (:patches-moved . ,moved)
                                  (:samples . ,(vec (mapcar (lambda (s)
                                                              (let ((r (gethash (round (getf s :time)) ring-log)))
                                                                `((:time . ,(getf s :time)) (:theta . ,(getf s :theta))
                                                                  (:column-theta . ,(funcall column-theta (getf s :time)))
                                                                  (:inflow . ,(getf s :inflow))
                                                                  (:uptake . ,(getf s :uptake))
                                                                  ,@(when r `((:root-theta . ,(first r))
                                                                              (:root-signal . ,(second r))
                                                                              (:mean-signal . ,(third r))))
                                                                  (:weak . ,(float (getf s :largest-weak-fraction)))
                                                                  (:strong . ,(float (getf s :largest-strong-fraction)))
                                                                  (:degree . ,(float (getf s :mean-degree)))
                                                                  (:one-way . ,(float (getf s :one-way-fraction))))))
                                                            samples)))))))))

(section "2e"
(format t "~&  2e. Peclet and Damkohler numbers of the links (biotic steady, layout seed 1, 600 patches):~%")
(dolist (q '(1d-3 0.1d0 1d0))
  (let* ((theta (steady-drainage-water-content *loam* q))
         (p (loam-parameters theta))
         (positions (random-patch-positions 600 4000d0 4000d0 :seed 1))
         (edges (flow-signalling-edges positions p q *biotic* :steady))
         (d (getf (calling-distance-scenario p *biotic*) :diffusivity))
         (lengths (sort (mapcar (lambda (e) (point-distance (nth (car e) positions) (nth (cdr e) positions)))
                                edges)
                        #'<))
         (median (if lengths (nth (floor (length lengths) 2) lengths) 0d0)))
    (format t "      q ~6,3f um/s (theta ~5,3f): ~d links, median length ~,0f um; Pe median ~,3f (max ~,3f); Da median ~,2f~%"
            q theta (length edges) median (edge-peclet q d median)
            (if lengths (edge-peclet q d (car (last lengths))) 0d0)
            (edge-damkohler p theta median :degrader-density 1d9))))
(finish-output))
