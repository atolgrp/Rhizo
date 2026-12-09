;;; Phase 6 gate report (PLAN.md): the 3D transport core.
;;;
;;; 1. A Gaussian spreading on exact 3D Voronoi meshes: error falls at
;;;    second order, D_eff within 1% of D, error under 3% on the finest mesh.
;;; 2. A steady point source with first-order decay, C = Q e^(-r/l) /
;;;    (4 pi D r), on graded meshes relaxed by 10 density-weighted Lloyd
;;;    iterations and read at the cell centroids (restated 2026-12-09,
;;;    decisions 1-2 of the methods review): band means within 1% and every
;;;    cell within 2% beyond 4 h0; nearer cells by convergence as h0 halves.
;;;    (2b, beside the gate: the steady exudation from a root cylinder.)
;;; 3. Celia, Bouloutas & Zarba (1990) infiltration on 3D grids against the
;;;    1D reference: front within 0.5 cm, mass-balance error under 1e-6.
;;; 4. Mass conserved to round-off in every transport run; implicit and
;;;    explicit steps agree where both are stable.
;;; 5. The cost table (step 6.6): cells, memory and wall time per solve and
;;;    per simulated hour, at the mesh sizes Phases 7-8 need.
;;; Every random mesh is seeded; seeds are printed.
;;;
;;; Run with (at most 3-4 SBCL jobs at once on this machine; run section 5
;;; on its own: its largest mesh needs about 7 GB):
;;;   sbcl --dynamic-space-size 12000 --non-interactive --load scripts/phase6-gate.lisp
;;; RHIZO_GATE_SECTIONS="1,3" runs only those sections; RHIZO_GATE_QUICK=1
;;; is a smoke test of the script (its numbers are not the gate's).

(ql:quickload "rhizo-diffusion" :silent t)

(in-package :rhizo-diffusion)

(load (merge-pathnames "gate-support.lisp" *load-truename*))

(defun verdict (pass label &rest format-args)
  "Print one gate line, PASS or FAIL, and return PASS."
  (format t "  GATE ~:[FAIL~;PASS~]  ~?~%" pass label format-args)
  pass)

(defun mean (numbers) (/ (reduce #'+ numbers) (length numbers)))

(defun unit-cube-mesh (n seed)
  "Exact Voronoi mesh of N uniform random seeds (UNIFORM-SEEDS, SEED) in the unit cube."
  (make-voronoi-3d-tessellation (uniform-seeds n (vec3 0 0 0) (vec3 1 1 1) :seed seed) :hi (vec3 1 1 1)))

(defun field-difference (world-a world-b)
  "Volume-weighted relative L2 difference of species :C between two worlds
on the same tessellation: sqrt(sum V (a - b)^2 / sum V b^2)."
  (let ((a (species-cells world-a :c)) (b (species-cells world-b :c)))
    (sqrt (/ (loop for (v nil x) in a for (nil nil y) in b sum (* v (expt (- x y) 2)))
             (loop for (v nil y) in b sum (* v y y))))))

(defparameter *worst-mass-error* 0d0
  "The largest relative mass error of any transport run in this report.")
(defun note-mass-error (e) (setf *worst-mass-error* (max *worst-mass-error* e)) e)

;;; ------------------------------------------------------------------
(section "1"
(format t "~&== 1. A Gaussian spreading on exact 3D Voronoi meshes ==~%")
(format t "  unit cube, uniform random seeds 1-3; D = 1, width 0.08 -> 0.12 about the centre; explicit steps~%")
(format t "      cells seed   error    D_eff   mass error  steps  build(s)  run(s)~%")
(let ((rows
        (loop for n in (quick-or '(1000 4000) '(2000 16000 128000))
              collect (cons n (loop for seed in '(1 2 3)
                                    collect (multiple-value-bind (tess build) (timed (lambda () (unit-cube-mesh n seed)))
                                              (multiple-value-bind (run seconds)
                                                  (timed (lambda () (gaussian-spreading-error
                                                                     tess :centre (vec3 0.5d0 0.5d0 0.5d0)
                                                                          :sigma-start 0.08d0 :sigma-end 0.12d0)))
                                                (note-mass-error (getf run :mass-error))
                                                (format t "     ~6d   ~d   ~6,3f%   ~,4f   ~,1e   ~5d   ~6,1f  ~6,1f~%"
                                                        n seed (* 100 (getf run :l2)) (getf run :d-eff)
                                                        (getf run :mass-error) (getf run :steps) build seconds)
                                                (finish-output)
                                                (list :seed seed :l2 (getf run :l2) :d-eff (getf run :d-eff)
                                                      :mass-error (getf run :mass-error)))))))))
  (format t "  mean error by size, and the observed order between sizes (3D: cell side ~~ N^(-1/3)):~%")
  (loop for ((n . runs) next) on rows
        do (format t "     ~6d cells  ~6,3f%~@[  order to the next ~,2f~]~%" n
                   (* 100 (mean (mapcar (lambda (r) (getf r :l2)) runs)))
                   (when next
                     (observed-order (mean (mapcar (lambda (r) (getf r :l2)) runs))
                                     (mean (mapcar (lambda (r) (getf r :l2)) (cdr next)))
                                     (/ (car next) n) 3))))
  (let ((orders (loop for ((n . runs) next) on rows while next
                      collect (observed-order (mean (mapcar (lambda (r) (getf r :l2)) runs))
                                              (mean (mapcar (lambda (r) (getf r :l2)) (cdr next)))
                                              (/ (car next) n) 3)))
        (d-effs (loop for (nil . runs) in rows nconc (mapcar (lambda (r) (getf r :d-eff)) runs)))
        (finest (mean (mapcar (lambda (r) (getf r :l2)) (cdr (car (last rows)))))))
    (verdict (every (lambda (p) (<= 1.8d0 p 2.2d0)) orders) "second order: observed orders ~{~,2f~^, ~} (criterion 1.8-2.2)" orders)
    (verdict (every (lambda (d) (< (abs (- d 1)) 0.01d0)) d-effs) "D_eff within 1%: ~,4f to ~,4f"
             (reduce #'min d-effs) (reduce #'max d-effs))
    (verdict (< finest 0.03d0) "error under 3% on the finest mesh: ~,3f%" (* 100 finest)))
  (dump-json "phase6-gaussian"
             (vec (loop for (n . runs) in rows
                        collect `((:cells . ,n) (:l2 . ,(vec (mapcar (lambda (r) (getf r :l2)) runs)))
                                  (:d-eff . ,(vec (mapcar (lambda (r) (getf r :d-eff)) runs))))))))
(finish-output))

;;; ------------------------------------------------------------------
(defparameter *lloyd-iterations* (quick-or 3 10)
  "Density-weighted Lloyd iterations for the section 2 meshes (decision 1).")

(defun point-source-mesh (h0 grading far half seed)
  "Mesh of the cube [-HALF, HALF]^3 graded about a seed at the origin: GRADED-SEEDS
with spacing min(FAR, H0 + GRADING r), those within H0/2 of the origin replaced by
the origin itself, which is seed (and cell) 0; relaxed by *LLOYD-ITERATIONS* of
LLOYD-RELAX-SEEDS (density h^-5, the origin fixed) and read at cell centroids."
  (let* ((lo (vec3 (- half) (- half) (- half))) (hi (vec3 half half half))
         (spacing (lambda (p) (min far (+ h0 (* grading (v3-norm p))))))
         (seeds (concatenate 'vector (vector (vec3 0 0 0))
                             (remove-if (lambda (p) (< (v3-norm p) (* 0.5d0 h0)))
                                        (graded-seeds lo hi spacing :grading grading :seed seed)))))
    (make-voronoi-3d-tessellation (lloyd-relax-seeds seeds lo hi :spacing spacing :iterations *lloyd-iterations*
                                                                 :fixed #'zerop)
                                  :lo lo :hi hi :reading-point :centroid)))

(defparameter *point-source-solutions* (make-hash-table :test 'equal)
  "(h0 grading far half seed) -> the plist of POINT-SOURCE-SOLUTION, so a mesh
used twice in section 2 is built and solved once.")

(defun point-source-solution (h0 grading far half seed)
  "Return a plist :tess :index :c :build :solve :iterations: the steady point
source (D = k = Q = 1, Q spread over cell 0) on POINT-SOURCE-MESH, built and
solved once; BUILD and SOLVE in seconds, ITERATIONS the CG iterations."
  (let ((key (list h0 grading far half seed)))
    (or (gethash key *point-source-solutions*)
        (setf (gethash key *point-source-solutions*)
              (multiple-value-bind (tess build) (timed (lambda () (point-source-mesh h0 grading far half seed)))
                (let ((volume (cell-area tess 0)) (index (make-cell-index tess)))
                  ;; STEADY-STATE-CONCENTRATIONS returns (values c iterations): before
                  ;; 2026-12-09 this bound the iterations as the solve time
                  (multiple-value-bind (c iterations solve)
                      (timed (lambda () (steady-state-concentrations tess 1d0 1d0 (lambda (id) (if (eql id 0) (/ volume) 0d0))
                                                                     :cell-index index)))
                    (list :tess tess :index index :c c :build build :solve solve :iterations iterations))))))))

(defun point-source-samples (solution point-of from to)
  "Rows (r . relative error) of the cells of SOLUTION (POINT-SOURCE-SOLUTION)
whose point POINT-OF (a function of tess and cell id) lies FROM <= r < TO,
against the exact C at that point."
  (destructuring-bind (&key tess index c &allow-other-keys) solution
    (loop for i below (length c)
          for r = (v3-norm (funcall point-of tess (index->cell-id index i)))
          when (and (<= from r) (< r to))
            collect (let ((exact (/ (exp (- r)) (* 4 pi r))))
                      (cons r (/ (- (aref c i) exact) exact))))))

(defun error-bands (samples edges)
  "Rows (from to n mean p95|e| max|e|) of SAMPLES ((r . relative-error) ...) in
the bands between successive EDGES."
  (loop for (from to) on edges while to
        for errors = (sort (loop for (r . e) in samples when (and (<= from r) (< r to)) collect e) #'< :key #'abs)
        when errors
          collect (list from to (length errors) (mean errors)
                        (abs (nth (floor (* 0.95d0 (length errors))) errors)) (abs (car (last errors))))))

(defun print-bands (bands)
  (dolist (b bands)
    (destructuring-bind (from to n m p95 mx) b
      (format t "       r ~4,2f-~4,2f  ~6d cells  mean ~6,2@f%  95% within ~5,2f%  largest ~5,2f%~%"
              from to n (* 100 m) (* 100 p95) (* 100 mx)))))

(section "2"
(format t "~&== 2. Steady point source with decay on graded meshes: C = Q exp(-r/l) / (4 pi D r) ==~%")
(format t "  D = k = Q = 1 (l = 1); the source is cell 0, a seed at the origin, Q spread over its volume;~%")
(format t "  no flux through the cube's walls, compared up to 3 l from them (their images add < 0.1%);~%")
(format t "  spacing min(far, h0 + g r): h0 = 0.05 l at the source; ~d density-weighted Lloyd iterations~%" *lloyd-iterations*)
(format t "  (rho = h^-5, source seed fixed); cells read at their centroids, gated beyond 4 h0~%")
(let ((results
        (loop for (h0 g far half seed) in (quick-or '((0.1d0 0.1d0 1d0 5d0 1))
                                                    '((0.05d0 0.1d0 1d0 8d0 1) (0.05d0 0.1d0 1d0 8d0 2)
                                                      (0.05d0 0.05d0 0.5d0 6d0 1)))
              collect
              (let ((solution (point-source-solution h0 g far half seed)))
               (destructuring-bind (&key tess index c build solve iterations) solution
                (let* ((rc (expt (/ (* 3 (cell-area tess 0)) (* 4 pi)) 1/3))
                       (balance (abs (- 1 (loop for i below (length c)
                                                sum (* (aref c i) (cell-area tess (index->cell-id index i)))))))
                       (from (* 4 h0)) (to (- half 3))
                       (samples (point-source-samples solution #'cell-reading-point from to))
                       (at-seeds (point-source-samples solution #'cell-point from to))
                       (edges (cons from (remove-if (lambda (e) (<= e from)) '(0.5d0 1d0 2d0 3d0 5d0))))
                       (bands (error-bands samples edges))
                       (within (count-if (lambda (s) (<= (abs (cdr s)) 0.02d0)) samples)))
                  (note-mass-error balance)
                  (format t "  g ~,2f (far ~,2f, cube +-~a, mesh seed ~d): ~d cells, r_c ~,4f; build ~,1f s (with Lloyd), solve ~,1f s (~d CG iterations);~%"
                          g far half seed (cell-count tess) rc build solve iterations)
                  (format t "     balance |Q - k sum V c| / Q = ~,1e; ~,1f% of the ~d cells beyond 4 h0 within 2%; at centroids:~%"
                          balance (/ (* 100 within) (length samples)) (length samples))
                  (print-bands bands)
                  (format t "     the same cells read at their seeds, band means:~{ ~6,2@f%~}~%"
                          (mapcar (lambda (b) (* 100 (fourth b))) (error-bands at-seeds edges)))
                  (finish-output)
                  (list :grading g :seed seed :bands bands
                        :largest (reduce #'max samples :key (lambda (s) (abs (cdr s))))
                        :largest-mean (reduce #'max bands :key (lambda (b) (abs (fourth b)))))))))))
  (dolist (r results)
    (verdict (<= (getf r :largest) 0.02d0) "g ~,2f seed ~d: every cell beyond 4 h0 within 2%: largest ~,2f%"
             (getf r :grading) (getf r :seed) (* 100 (getf r :largest)))
    (verdict (<= (getf r :largest-mean) 0.01d0) "g ~,2f seed ~d: band means within 1%: largest ~,2f%"
             (getf r :grading) (getf r :seed) (* 100 (getf r :largest-mean))))
  (dump-json "phase6-point-source"
             (vec (loop for r in results
                        collect `((:grading . ,(getf r :grading)) (:seed . ,(getf r :seed))
                                  (:bands . ,(vec (mapcar #'vec (getf r :bands)))))))))
(finish-output)

(format t "  near the source (r 0.1-0.2 l), g 0.10, mesh seed 1, as h0 halves (cells read at centroids):~%")
(let ((rows (loop for h0 in (quick-or '(0.2d0 0.1d0) '(0.1d0 0.05d0 0.025d0))
                  collect (let* ((solution (point-source-solution h0 0.1d0 1d0 (quick-or 5d0 8d0) 1))
                                 (tess (getf solution :tess))
                                 (band (first (error-bands (point-source-samples solution #'cell-reading-point 0.1d0 0.2d0)
                                                           '(0.1d0 0.2d0)))))
                            (progn
                              (format t "     h0 ~5,3f: ~6d cells; r 0.1-0.2: ~5d cells, mean ~6,2@f%, 95% within ~5,2f%, largest ~5,2f%~%"
                                      h0 (cell-count tess) (third band) (* 100 (fourth band)) (* 100 (fifth band)) (* 100 (sixth band)))
                              (finish-output)
                              (list h0 (fifth band) (sixth band)))))))
  (verdict (loop for (a b) on rows while b always (and (< (second b) (second a)) (< (third b) (third a))))
           "near the source the 95th-percentile and largest errors fall each time h0 halves: ~{~{h0 ~,3f ~,2f% / ~,2f%~}~^; ~}"
           (mapcar (lambda (row) (list (first row) (* 100 (second row)) (* 100 (third row)))) rows)))
(finish-output)

(format t "  2b. beside the gate: steady exudation from a root, radius R = 1 along z, l = 1.5 R,~%")
(format t "      root cells walled off, flux 1 through the root surface (conforming seeds at 0.1 R);~%")
(format t "      seeds relaxed (~d Lloyd iterations) before conforming, cells read at centroids;~%" *lloyd-iterations*)
(format t "      against F l / D K0(r/l) / K1(R/l), cells at R + 0.2 <= r <= 3 R:~%")
(dolist (g (quick-or '(0.2d0) '(0.1d0 0.05d0)))
  (let* ((axis (vec3 0 0 0)) (direction (vec3 0 0 1)) (lo (vec3 -9 -9 0)) (hi (vec3 9 9 0.6d0))
         (k (/ 1d0 2.25d0))
         (spacing (lambda (p) (min 1d0 (+ 0.1d0 (* g (abs (- (cylinder-axis-distance p axis direction) 1d0)))))))
         (tess (make-voronoi-3d-tessellation
                (conform-seeds-to-cylinder (lloyd-relax-seeds (graded-seeds lo hi spacing :grading g :seed 1) lo hi
                                                              :spacing spacing :iterations *lloyd-iterations*)
                                           axis direction 1d0 0.6d0 0.1d0)
                :lo lo :hi hi :reading-point :centroid))
         (root-p (cylinder-root-predicate tess axis direction 1d0))
         (index (make-cell-index tess))
         (c (steady-state-concentrations tess (lambda (id) (if (funcall root-p id) 0d0 1d0)) k
                                         (root-surface-source tess root-p 1d0) :cell-index index))
         (samples (loop for id in (cell-ids tess)
                        for r = (cylinder-axis-distance (cell-reading-point tess id) axis direction)
                        when (<= 1.2d0 r 3d0)
                          collect (cons r (- (/ (aref c (cell-id->index index id))
                                                (cylinder-source-steady-state 1d0 1d0 k 1d0 r))
                                             1)))))
    (format t "      g ~,2f (mesh seed 1): ~d cells~%" g (cell-count tess))
    (print-bands (error-bands samples '(1.2d0 1.5d0 2d0 3.01d0)))
    (finish-output))))

;;; ------------------------------------------------------------------
(defun depth-profile (problem state &key bin)
  "List of (depth theta), top to bottom: the volume-weighted mean water
content of the cells whose value point is at each depth (y), or, with BIN,
in depth bins of that width (depth = the bin's centre)."
  (let* ((index (richards-problem-cell-index problem))
         (tess (richards-problem-tessellation problem))
         (groups (make-hash-table)))
    (dotimes (i (cell-index-count index))
      (let* ((id (index->cell-id index i))
             (y (point-coordinate (cell-value-point tess id) 1))
             (key (if bin (+ (* bin (floor y bin)) (* 0.5d0 bin)) y))
             (entry (or (gethash key groups) (setf (gethash key groups) (list 0d0 0d0))))
             (v (cell-area tess id)))
        (incf (first entry) v)
        (incf (second entry) (* v (aref (richards-state-water-contents state) i)))))
    (sort (loop for depth being the hash-keys of groups using (hash-value (v vt))
                collect (list depth (/ vt v)))
          #'< :key #'first)))

(defun run-celia (tess &key (dt-max 600d0) bin)
  "Run Celia's problem on TESS for a day (adaptive steps from 1 s, at most
DT-MAX); returns a plist :profile :front :mb-error :steps :seconds."
  (let* ((problem (celia-problem tess))
         (start (make-richards-state problem -1000d0)))
    (multiple-value-bind (end stats seconds) (timed (lambda () (run-richards problem start 86400d0 :dt 1d0 :dt-max dt-max)))
      (let ((profile (depth-profile problem end :bin bin)))
        (list :profile profile :front (front-depth profile) :steps (getf stats :steps) :seconds seconds
              :mb-error (richards-mass-balance-error problem start end))))))

(section "3"
(format t "~&== 3. Celia, Bouloutas & Zarba (1990) infiltration on 3D grids, profiles at 1 day ==~%")
(format t "  100 cm of sand, h = -1000 cm initially, -75 cm at the top, -1000 cm at the bottom; adaptive steps <= 600 s~%")
(let* ((reference (run-celia (quick-or (make-rectangular-tessellation 1 200 :dy 0.5d0)
                                       (make-rectangular-tessellation 1 1000 :dy 0.1d0))
                             :dt-max 60d0))
       (column (run-celia (make-rectangular-tessellation 1 100 :dy 1d0)))
       (rows '()))
  (format t "  1D reference, dz ~a cm (dt <= 60 s): front ~,2f cm, MB error ~,2e, ~,1f s~%"
          (quick-or 0.5 0.1) (getf reference :front) (getf reference :mb-error) (getf reference :seconds))
  (format t "  1D column, dz 1 cm: front ~,2f cm, MB error ~,2e~%" (getf column :front) (getf column :mb-error))
  (flet ((row (label run &optional same)
           (format t "  ~38a front ~6,2f cm (~5,2@f vs reference~@[, ~,1e vs the 1D column~])  MB error ~,2e  ~5d steps ~6,1f s~%"
                   label (getf run :front) (- (getf run :front) (getf reference :front))
                   (when same (loop for (y th) in (getf run :profile)
                                    maximize (abs (- th (profile-at (getf column :profile) y)))))
                   (getf run :mb-error) (getf run :steps) (getf run :seconds))
           (finish-output)
           (push (cons label run) rows)))
    (row "3D box 3 x 100 x 3 cells, 1 cm" (run-celia (make-box-tessellation 3 100 3)) t)
    (row "3D box 2 x 400 x 2 cells, dz 0.25 cm" (run-celia (make-box-tessellation 2 400 2 :dy 0.25d0)))
    (dolist (n (quick-or '(500) '(2500 10000)))
      (row (format nil "3D Voronoi 5x100x5 cm, ~d cells (seed 1)" n)
           (run-celia (make-voronoi-3d-tessellation (uniform-seeds n (vec3 0 0 0) (vec3 5 100 5) :seed 1)
                                                    :hi (vec3 5 100 5))
                      :bin 2d0))))
  (format t "  (Voronoi profiles: volume-weighted means in 2 cm depth bins)~%")
  (dolist (r (reverse rows))
    (verdict (< (abs (- (getf (cdr r) :front) (getf reference :front))) 0.5d0) "~a: front within 0.5 cm (~,2@f)"
             (car r) (- (getf (cdr r) :front) (getf reference :front)))
    (verdict (< (getf (cdr r) :mb-error) 1d-6) "~a: MB error under 1e-6 (~,1e)" (car r) (getf (cdr r) :mb-error)))
  (dump-json "phase6-celia"
             (vec (loop for (label . run) in (list* (cons "1D reference" reference) (cons "1D column 1 cm" column)
                                                    (reverse rows))
                        collect `((:label . ,label) (:front . ,(getf run :front)) (:mb-error . ,(getf run :mb-error))
                                  (:depth . ,(vec (mapcar #'first (getf run :profile))))
                                  (:theta . ,(vec (mapcar #'second (getf run :profile))))))))
  (finish-output)))

;;; ------------------------------------------------------------------
(section "4"
(format t "~&== 4. Implicit against explicit steps, and mass ==~%")
(format t "  the Gaussian of section 1 on ~d-cell meshes, seeds 1-3; steps as multiples of the explicit stable step~%"
        (quick-or 2000 16000))
(let* ((meshes (mapcar (lambda (seed) (unit-cube-mesh (quick-or 2000 16000) seed)) '(1 2 3)))
       (explicit nil))
  (format t "     scheme      step   error    D_eff   worst mass error  steps  rel. L2 difference from explicit~%")
  (dolist (spec '((:explicit 1) (:implicit 1) (:implicit 10) (:implicit 100)))
    (let ((runs (mapcar (lambda (tess)
                          (gaussian-spreading-error tess :centre (vec3 0.5d0 0.5d0 0.5d0) :sigma-start 0.08d0
                                                         :sigma-end 0.12d0 :scheme (first spec)
                                                         :time-step-factor (second spec)))
                        meshes)))
      (mapc (lambda (r) (note-mass-error (getf r :mass-error))) runs)
      (when (eq (first spec) :explicit) (setf explicit runs))
      (format t "     ~9a x~3d  ~6,3f%  ~,4f   ~,1e        ~5d  ~@[~,2e~]~%"
              (first spec) (second spec) (* 100 (mean (mapcar (lambda (r) (getf r :l2)) runs)))
              (mean (mapcar (lambda (r) (getf r :d-eff)) runs))
              (reduce #'max runs :key (lambda (r) (getf r :mass-error))) (getf (first runs) :steps)
              (unless (eq (first spec) :explicit)
                (mean (mapcar (lambda (r e) (field-difference (getf r :world) (getf e :world))) runs explicit))))
      (when (equal spec '(:implicit 1))
        (let ((difference (mean (mapcar (lambda (r e) (field-difference (getf r :world) (getf e :world))) runs explicit)))
              (error-size (mean (mapcar (lambda (e) (getf e :l2)) explicit))))
          (verdict (< difference (* 0.1d0 error-size))
                   "implicit and explicit at the same stable step agree: difference ~,2e, a tenth of the error ~,2e"
                   difference error-size)))
      (finish-output)))
  (verdict (< *worst-mass-error* 1d-10) "mass to round-off in every transport run of this report so far: worst ~,1e"
           *worst-mass-error*))
(finish-output))

;;; ------------------------------------------------------------------
;;; 5. The cost table. Lengths in um, times in s: the AHL diffusivity (Hense
;;; et al. 2012) and hydrolysis rate (Fekete et al. 2010) of the literature
;;; parameter set. The geometry of the Phase 7-8 windows is a scenario
;;; until Phase 7 sources it: a root of radius 150 um (assumed: tomato
;;; seedling roots are 0.3-0.5 mm across), cells of 2-4 um at its surface
;;; (a bacterium is about 1 x 2 um), coarsening at grading g.

(defun peak-rss-mb ()
  "The process's peak resident memory so far (VmHWM), in MB."
  (with-open-file (s "/proc/self/status")
    (loop for line = (read-line s nil) while line
          when (and (> (length line) 6) (string= "VmHWM:" line :end2 6))
            return (/ (parse-integer line :start 6 :junk-allowed t) 1024d0))))

(defun reset-peak-rss ()
  "Reset the process's peak resident memory (VmHWM) to its current size (Linux 4.0+)."
  (sb-ext:gc :full t)
  (with-open-file (s "/proc/self/clear_refs" :direction :output :if-exists :append)
    (write-string "5" s)))

(defun heap-mb () (sb-ext:gc :full t) (/ (sb-kernel:dynamic-usage) 1048576d0))

(defun root-window-seeds (radius length half-width surface-spacing grading far seed &key (inward 0.3d0))
  "Seeds of [-HALF-WIDTH, HALF-WIDTH]^2 x [0, LENGTH] about a root of RADIUS along
z: conforming seeds at SURFACE-SPACING on its surface, the spacing growing at
GRADING per unit distance outward from it up to FAR, and at INWARD into the
root (a wall to solutes). Returns (values seeds lo hi)."
  (let* ((axis (vec3 0 0 0)) (direction (vec3 0 0 1))
         (spacing (lambda (p) (let ((d (- (cylinder-axis-distance p axis direction) radius)))
                                (min far (+ surface-spacing (* (if (plusp d) grading inward) (abs d))))))))
    (let ((lo (vec3 (- half-width) (- half-width) 0)) (hi (vec3 half-width half-width length)))
      (values (conform-seeds-to-cylinder (graded-seeds lo hi spacing :grading (max grading inward) :seed seed)
                                         axis direction radius length surface-spacing)
              lo hi))))

(defun available-mb ()
  "MemAvailable from /proc/meminfo, in MB: what the machine can give without swapping."
  (with-open-file (s "/proc/meminfo")
    (loop for line = (read-line s nil) while line
          when (and (> (length line) 13) (string= "MemAvailable:" line :end2 13))
            return (/ (parse-integer line :start 13 :junk-allowed t) 1024d0))))

(defparameter *peak-kb-per-cell* 7.5d0
  "Peak resident memory per cell of a cost row, measured on the 4 um root
window (7.1 kB/cell, 150k cells, SBCL image included), rounded up.")

(defun plist-alist (plist)
  "PLIST as an alist for JSON, values that are plists converted too."
  (loop for (key value) on plist by #'cddr
        collect (cons key (if (and (consp value) (keywordp (car value))) (plist-alist value) value))))

(defun solve-with-fallback (solve)
  "Call (SOLVE tolerance), a solver returning (values result iterations), at
the default *IMPLICIT-TOLERANCE* (1e-15) and, if CG does not converge there,
at 1e-12. Returns a plist :seconds :iterations :tolerance, and :failed (the
LINEAR-SOLVER-FAILURE's message) when the default failed."
  (let ((failed nil))
    (dolist (tolerance (list *implicit-tolerance* 1d-12))
      (handler-case
          (multiple-value-bind (result seconds) (timed (lambda () (multiple-value-list (funcall solve tolerance))))
            (return-from solve-with-fallback
              (list :seconds seconds :iterations (second result) :tolerance tolerance :failed failed)))
        (linear-solver-failure (e) (setf failed (princ-to-string e)))))
    (list :seconds nil :iterations nil :tolerance nil :failed failed)))

(defun cost-row (label builder centre width)
  "Build the mesh (BUILDER returns a tessellation, or a list (tess root-p)),
then time a steady solve (root cells walled off, the source on the root
surface or in one cell) and one backward Euler step of 60 s with each
preconditioner from a Gaussian of WIDTH about CENTRE - the solve a world's
implicit diffusion step makes for each species. Returns a plist and prints
a row."
  (let* ((parameters (ahl-literature-parameters))
         (d (parameter-value parameters :diffusivity))
         (k (parameter-value parameters :hydrolysis-rate))
         (base (progn (reset-peak-rss) (heap-mb))))
    (multiple-value-bind (built build) (timed builder)
      (destructuring-bind (tess &optional root-p) (alexandria:ensure-list built)
        (let* ((mesh-mb (- (heap-mb) base))
               (n (cell-count tess))
               (index (make-cell-index tess))
               (stencil (make-flux-stencil tess index))
               (stencil-mb (- (heap-mb) base mesh-mb))
               (source (if root-p
                           (root-surface-source tess root-p 1d0)
                           (let ((cell (index->cell-id index (floor n 2)))) (lambda (id) (if (eql id cell) 1d0 0d0)))))
               (steady (solve-with-fallback
                        (lambda (tolerance)
                          (steady-state-concentrations tess (if root-p (lambda (id) (if (funcall root-p id) 0d0 d)) d) k
                                                       source :cell-index index :tolerance tolerance))))
               (column (let ((g (gaussian-field centre width)))
                         (cell-values index (lambda (id) (funcall g (cell-value-point tess id))))))
               (diffusivities (cell-values index d))
               (steps (loop for preconditioner in '(:jacobi :ilu)
                            collect (let ((preconditioner preconditioner))
                                      (solve-with-fallback
                                       (lambda (tolerance)
                                         (implicit-diffusion-column stencil 60d0 diffusivities column
                                                                    :tolerance tolerance
                                                                    :preconditioner preconditioner))))))
               (fastest (reduce #'min (remove nil (mapcar (lambda (s) (getf s :seconds)) steps))
                                :initial-value most-positive-double-float))
               (row (list :label label :cells n :build build :kb-per-cell (/ (* 1024 mesh-mb) n)
                          :stencil-mb stencil-mb :peak (peak-rss-mb) :steady steady
                          :step-jacobi (first steps) :step-ilu (second steps)
                          :hour-minutes (/ (* 60 fastest) 60))))
          (flet ((cell (s) (if (getf s :seconds)
                               (format nil "~7,1f ~5d~:[~;*~]" (getf s :seconds) (getf s :iterations) (getf s :failed))
                               "  no convergence")))
            (format t "  ~30a ~8d ~7,1f ~6,2f ~6d ~7d ~a ~a ~a ~8,1f~%"
                    label n build (/ (* 1024 mesh-mb) n) (round stencil-mb) (round (peak-rss-mb))
                    (cell steady) (cell (first steps)) (cell (second steps)) (getf row :hour-minutes))
            (dolist (s (list* steady steps))
              (when (getf s :failed) (format t "      * at 1e-15: ~a~%" (getf s :failed)))))
          (finish-output)
          row)))))

(section "5"
(format t "~&== 5. Cost table (this machine: i7-2600, 8 threads, 15 GB; builds on 4 threads, solves on 1-4) ==~%")
(format t "  one species, D = 490 um^2/s (Hense et al. 2012), hydrolysis 0.005545/h (Fekete et al. 2010)~%")
(format t "  steady: one steady solve (CG + IC(0)); Jacobi / ILU: one backward Euler step of 60 s (s, CG iterations);~%")
(format t "  * = CG did not reach 1e-15 within 10000 iterations, figure at 1e-12; hour: 60 steps with the faster~%")
(format t "  preconditioner, per species (dt = 60 s is an assumption: the biology moves in minutes);~%")
(format t "  build: the Voronoi mesh from its seeds; kB/cell: retained mesh; stencil: flux stencil (MB);~%")
(format t "  peak: the process's peak RSS in this row (MB); a mesh needing more than the free memory less 1 GB is not built~%")
(format t "  mesh                              cells build(s) kB/cell stencil  peak    steady(s) its   Jacobi(s) its    ILU(s) its hour(min)~%")
(let ((rows
        (append
         (loop for n in (quick-or '(8000) '(16000 128000 512000))
               for side = (* 2d0 (expt n 1/3))
               collect (let ((side side) (n n))
                         (cost-row (format nil "uniform ~d, h = 2 um" n)
                                   (lambda () (make-voronoi-3d-tessellation (uniform-seeds n (vec3 0 0 0) (vec3 side side side) :seed 1)
                                                                            :hi (vec3 side side side)))
                                   (vec3 (/ side 2) (/ side 2) (/ side 2)) 4d0)))
         (unless *quick*
           (list (cost-row "P8 percolation box 1 mm, 20 um"
                           (lambda () (make-voronoi-3d-tessellation (uniform-seeds 125000 (vec3 0 0 0) (vec3 1000 1000 1000) :seed 1)
                                                                    :hi (vec3 1000 1000 1000)))
                           (vec3 500 500 500) 40d0)))
         (loop for (label radius length half h-s g far quick) in
               '(("P7 window, 4 um, g 0.1" 150d0 300d0 1000d0 4d0 0.1d0 100d0 t)
                 ("P7 window, 2 um, g 0.1" 150d0 300d0 1000d0 2d0 0.1d0 100d0 nil)
                 ("P8 root window, 10 um, g 0.1" 150d0 2000d0 5000d0 10d0 0.1d0 500d0 nil)
                 ("P7 window, 2 um, g 0.05" 150d0 300d0 1000d0 2d0 0.05d0 100d0 nil))
               when (or quick (not *quick*))
                 nconc (multiple-value-bind (seeds lo hi) (root-window-seeds radius length half h-s g far 1)
                         (let* ((n (length seeds))
                                (needed (* n *peak-kb-per-cell* (/ 1024d0)))
                                (free (available-mb)))
                           (if (> needed (- free 1024))
                               (progn
                                 (format t "  ~30a ~8d   not built: needs ~~~d MB at ~,1f kB/cell, ~d MB free (the desktop holds the rest)~%"
                                         label n (round needed) *peak-kb-per-cell* (round free))
                                 (finish-output)
                                 (list (list :label label :cells n :needed needed :free free)))
                               (let ((radius radius) (seeds seeds) (lo lo) (hi hi))
                                 (list (cost-row label
                                                 (lambda ()
                                                   (let ((tess (make-voronoi-3d-tessellation seeds :lo lo :hi hi)))
                                                     (list tess (cylinder-root-predicate tess (vec3 0 0 0) (vec3 0 0 1) radius))))
                                                 (vec3 (+ radius (* 2 h-s)) 0 (/ length 2)) (* 3 h-s)))))))))))
  (dump-json "phase6-cost"
             (vec (mapcar #'plist-alist rows)))
  (let* ((skipped (remove-if-not (lambda (r) (getf r :needed)) rows))
         (rows (set-difference rows skipped))
         (largest (car (last (sort (copy-list rows) #'< :key (lambda (r) (getf r :cells)))))))
    (format t "  per cell at the largest mesh (~d cells): build ~,2f ms, mesh ~,2f kB, peak ~,1f kB~%"
            (getf largest :cells) (/ (* 1000 (getf largest :build)) (getf largest :cells))
            (getf largest :kb-per-cell) (/ (* 1024 (getf largest :peak)) (getf largest :cells)))
    (verdict (and (null skipped) (< (reduce #'max rows :key (lambda (r) (getf r :peak))) 12000))
           "the Phase 7-8 meshes fit: built meshes peak at ~d MB~:[~;; not built for lack of free memory: ~:*~{~a (~d cells, ~~~d MB)~^, ~}~]"
           (round (reduce #'max rows :key (lambda (r) (getf r :peak))))
           (loop for r in skipped nconc (list (getf r :label) (getf r :cells) (round (getf r :needed)))))))
(finish-output))
