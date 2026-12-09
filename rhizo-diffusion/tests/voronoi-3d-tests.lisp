(in-package :rhizo-diffusion.tests)
(in-suite rhizo-diffusion-suite)

;;; Exact 3D Voronoi meshes (PLAN.md, Phase 6, step 3).

(defun random-points-3d (n seed &key (size 1d0))
  "Test helper: a vector of N points uniform in the cube [0, SIZE]^3."
  (let ((state (sb-ext:seed-random-state seed)))
    (coerce (loop repeat n collect (vec3 (random size state) (random size state) (random size state)))
            'vector)))

(defun face-labelled (faces label)
  "Test helper: the face of FACES with LABEL, or NIL."
  (find label faces :key #'polyhedron-face-label :test #'equal))

(defun face-area (faces label)
  "Test helper: the area of the face of FACES with LABEL (0 if none)."
  (let ((face (face-labelled faces label)))
    (if face (face-polygon-area (polyhedron-face-vertices face)) 0d0)))

(test kd-tree-finds-the-same-points-as-a-brute-force-search
  (let* ((points (random-points-3d 500 3))
         (tree (make-kd-tree points))
         (queries (random-points-3d 20 4)))
    (loop for q across queries
          for radius in '(0.01d0 0.05d0 0.1d0 0.2d0 0.4d0 0.7d0 1d0 2d0 0d0 0.15d0
                          0.01d0 0.05d0 0.1d0 0.2d0 0.4d0 0.7d0 1d0 2d0 0d0 0.15d0)
          do (let ((expected (loop for p across points for i from 0
                                   when (<= (point-distance p q) radius) collect i))
                   (found (kd-tree-within tree q radius)))
               (is (equal expected (sort (mapcar #'car found) #'<)) "radius ~a" radius)
               (is (every (lambda (entry) (= (cdr entry) (point-distance (aref points (car entry)) q)))
                          found)
                   "each entry carries its exact distance")))
    (loop for i from 0 below 500 by 37
          do (let ((expected (loop with best = nil and best-d = 0d0
                                   for p across points for j from 0
                                   for d = (point-distance p (aref points i))
                                   when (and (/= j i) (or (null best) (< d best-d)))
                                     do (setf best j best-d d)
                                   finally (return best))))
               (multiple-value-bind (found distance) (kd-tree-nearest tree (aref points i) i)
                 (is (= expected found))
                 (is (= distance (point-distance (aref points i) (aref points found)))))))))

(test box-polyhedron-has-six-labelled-faces
  (let ((cube (box-polyhedron (vec3 0 0 0) (vec3 2 1 0.5d0))))
    (is (= 6 (length cube)))
    (is (null (set-exclusive-or '(:top :bottom :left :right :front :back)
                                (mapcar #'polyhedron-face-label cube))))
    (is (= 0.5d0 (face-area cube :left)))
    (is (= 1d0 (face-area cube :top)))
    (is (= 2d0 (face-area cube :front)))
    (is (< (abs (- 1d0 (polyhedron-volume cube))) 1d-15))))

(test clipping-a-cube-by-an-axis-plane
  ;; keep x <= 0.25 of the unit cube
  (let* ((cube (box-polyhedron (vec3 0 0 0) (vec3 1 1 1)))
         (cut (clip-polyhedron cube (vec3 0.25d0 0 0) (vec3 1 0 0) 7)))
    (is (< (abs (- 0.25d0 (polyhedron-volume cut))) 1d-15))
    (is (= 6 (length cut)))
    (is (null (face-labelled cut :right)) "the far face is cut away")
    (is (< (abs (- 1d0 (face-area cut 7))) 1d-15) "the new face carries the label")
    (is (< (abs (- 0.25d0 (face-area cut :top))) 1d-15))
    (is (= 6 (length cube)) "the input is not changed")
    (is (< (abs (- 1d0 (polyhedron-volume cube))) 1d-15))))

(test clipping-a-cube-through-its-centre-across-the-diagonal
  ;; the section is a regular hexagon of side sqrt(2)/2, area 3 sqrt(3)/4
  (let ((cut (clip-polyhedron (box-polyhedron (vec3 0 0 0) (vec3 1 1 1))
                              (vec3 0.5d0 0.5d0 0.5d0) (vec3 1 1 1) :diagonal)))
    (is (< (abs (- 0.5d0 (polyhedron-volume cut))) 1d-14))
    (is (= 7 (length cut)))
    (is (= 6 (length (polyhedron-face-vertices (face-labelled cut :diagonal)))))
    (is (< (abs (- (* 3 (sqrt 3d0) 1/4) (face-area cut :diagonal))) 1d-14))))

(test planes-that-only-touch-a-cube-leave-it-whole
  (let ((cube (box-polyhedron (vec3 0 0 0) (vec3 1 1 1))))
    (loop for (label point normal) in
          (list (list :edge (vec3 1 1 0) (vec3 1 1 0))         ; through the edge x = y = 1
                (list :vertex (vec3 1 1 1) (vec3 1 1 1))       ; through the corner
                (list :face (vec3 1 0 0) (vec3 1 0 0))         ; along the face x = 1
                (list :far (vec3 5 0 0) (vec3 1 0 0)))         ; nowhere near
          do (let ((cut (clip-polyhedron cube point normal label)))
               (is (= 6 (length cut)) "~a: no face added or lost" label)
               (is (null (face-labelled cut label)) "~a" label)
               (is (< (abs (- 1d0 (polyhedron-volume cut))) 1d-15) "~a" label)))
    (is (null (clip-polyhedron cube (vec3 -1 0 0) (vec3 1 0 0) :all))
        "a plane with the whole cube outside leaves nothing")))

(test polyhedron-max-distance-is-the-farthest-vertex
  (let ((cube (box-polyhedron (vec3 0 0 0) (vec3 1 2 2))))
    (is (= 3d0 (polyhedron-max-distance cube (vec3 0 0 0))))
    (is (= 1.5d0 (polyhedron-max-distance cube (vec3 0.5d0 1 1))))))

;;; The Voronoi tessellation builder.

(test two-seeds-split-a-box-at-their-bisector
  ;; seeds at x = 0.4 and 1.0 in [0,2] x [0,1] x [0,1]: the bisector is x = 0.7
  (let ((tess (make-voronoi-3d-tessellation (list (vec3 0.4d0 0.5d0 0.5d0) (vec3 1 0.5d0 0.5d0))
                                            :lo (vec3 0 0 0) :hi (vec3 2 1 1))))
    (is (= 3 (spatial-dimension tess)))
    (is (< (abs (- 0.7d0 (cell-area tess 0))) 1d-14))
    (is (< (abs (- 1.3d0 (cell-area tess 1))) 1d-14))
    (is (equal '(1) (neighbors-of tess 0)))
    (is (< (abs (- 1d0 (edge-length tess 0 1))) 1d-14))
    (is (< (abs (- 0.6d0 (face-distance tess 0 1))) 1d-14))
    (is (equalp '((0 1d0 0.4d0)) (boundary-faces tess :left)))
    (is (equalp '((1 1d0 1d0)) (boundary-faces tess :right)))
    (destructuring-bind ((id0 area0 d0) (id1 area1 d1)) (sort (copy-list (boundary-faces tess :top)) #'< :key #'first)
      (is (and (= 0 id0) (= 1 id1)))
      (is (< (abs (- 0.7d0 area0)) 1d-14))
      (is (< (abs (- 1.3d0 area1)) 1d-14))
      (is (= 0.5d0 d0 d1)))))

(test a-cubic-lattice-gives-the-box-grid
  ;; every diagonal bisector only touches a cube at an edge or corner: no
  ;; face of zero area may survive, and the geometry is the box grid's
  (let* ((nx 4) (ny 3) (nz 2) (dx 1.5d0) (dy 0.5d0) (dz 0.25d0)
         (box (make-box-tessellation nx ny nz :dx dx :dy dy :dz dz))
         (seeds (loop for id below (* nx ny nz) collect (cell-point box id)))
         (tess (make-voronoi-3d-tessellation seeds :lo (vec3 0 0 0) :hi (vec3 (* nx dx) (* ny dy) (* nz dz)))))
    (flet ((close-to (a b) (< (abs (- a b)) (* 1d-12 (max 1d0 (abs a))))))
      (dolist (id (cell-ids box))
        (is (close-to (cell-area box id) (cell-area tess id)))
        (is (null (set-exclusive-or (neighbors-of box id) (neighbors-of tess id))) "cell ~a" id)
        (dolist (nb (neighbors-of box id))
          (is (close-to (edge-length box id nb) (edge-length tess id nb)))
          (is (close-to (face-distance box id nb) (face-distance tess id nb)))))
      (dolist (side '(:top :bottom :left :right :front :back))
        (let ((expected (sort (copy-list (boundary-faces box side)) #'< :key #'first))
              (found (sort (copy-list (boundary-faces tess side)) #'< :key #'first)))
          (is (equal (mapcar #'first expected) (mapcar #'first found)) "~a" side)
          (is (every (lambda (e f) (and (close-to (second e) (second f)) (close-to (third e) (third f))))
                     expected found)
              "~a" side))))))

(defun brute-force-voronoi-cell (i seeds lo hi)
  "Test helper: seed I's Voronoi cell clipped by every other seed, nearest first."
  (let ((s (elt seeds i)) (faces (box-polyhedron lo hi)))
    (loop for (j . nil) in (sort (loop for p in (coerce seeds 'list) for j from 0
                                       unless (= j i) collect (cons j (point-distance s p)))
                                 #'< :key #'cdr)
          for p = (elt seeds j)
          do (setf faces (clip-polyhedron faces (v3-lerp s p 0.5d0) (v3- p s) j)))
    faces))

(test voronoi-cells-match-cells-clipped-by-every-seed
  ;; the k-d tree and the stopping rule lose no face
  (let* ((seeds (random-points-3d 60 11))
         (lo (vec3 0 0 0)) (hi (vec3 1 1 1))
         (tess (make-voronoi-3d-tessellation seeds :lo lo :hi hi)))
    (dotimes (i 60)
      (let* ((faces (brute-force-voronoi-cell i seeds lo hi))
             (neighbours (loop for f in faces
                               for label = (polyhedron-face-label f)
                               when (and (integerp label)
                                         (> (face-polygon-area (polyhedron-face-vertices f)) 1d-12))
                                 collect label)))
        (is (< (abs (- (polyhedron-volume faces (elt seeds i)) (cell-area tess i))) 1d-13) "cell ~a volume" i)
        (is (null (set-exclusive-or neighbours (neighbors-of tess i))) "cell ~a neighbours" i)
        (dolist (f faces)
          (when (member (polyhedron-face-label f) (neighbors-of tess i))
            (is (< (abs (- (face-polygon-area (polyhedron-face-vertices f))
                           (edge-length tess i (polyhedron-face-label f))))
                   1d-12))))))))

(test voronoi-cell-geometry-keeps-the-volume-centroid-and-each-face-area
  ;; the builder keeps this summary of each cell instead of its polyhedron
  (let* ((seeds (random-points-3d 30 12))
         (tree (make-kd-tree seeds))
         (box (box-polyhedron (vec3 0 0 0) (vec3 1 1 1))))
    (dotimes (i 30)
      (multiple-value-bind (j nearest) (kd-tree-nearest tree (svref seeds i) i)
        (declare (ignore j))
        (let* ((faces (voronoi-cell i seeds tree box nearest))
               (geometry (voronoi-cell-geometry faces (svref seeds i))))
          (is (= (polyhedron-volume faces (svref seeds i)) (cell-geometry-volume geometry)) "cell ~a volume" i)
          (is (equalp (polyhedron-centroid faces (svref seeds i)) (cell-geometry-centroid geometry))
              "cell ~a centroid" i)
          (is (equal (mapcar #'polyhedron-face-label faces) (mapcar #'car (cell-geometry-faces geometry)))
              "cell ~a labels" i)
          (is (every (lambda (face entry) (= (face-polygon-area (polyhedron-face-vertices face)) (cdr entry)))
                     faces (cell-geometry-faces geometry))
              "cell ~a areas" i))))))

(test polyhedron-centroid-of-a-box-is-its-centre-from-any-apex
  (let ((box (box-polyhedron (vec3 1 2 3) (vec3 3 3 7))))
    (dolist (apex (list (vec3 2 2.5d0 5) (vec3 1.1d0 2.9d0 3.2d0) (vec3 1 2 3)))
      (multiple-value-bind (centroid mass) (polyhedron-centroid box apex)
        (is (< (abs (- mass 8d0)) 1d-12) "volume from ~a" apex)
        (is (< (v3-distance centroid (vec3 2 2.5d0 5)) 1d-12) "centroid from ~a" apex)))))

(test polyhedron-centroid-weighs-by-the-density
  ;; one point per tetrahedron integrates a linear density exactly, so the
  ;; mass of rho = 1 + x over the unit cube is 3/2; the first moment is
  ;; quadratic, so the weighted centroid (exact x = 5/9) is approximate
  (let ((box (box-polyhedron (vec3 0 0 0) (vec3 1 1 1))))
    (multiple-value-bind (centroid mass)
        (polyhedron-centroid box (vec3 0.5d0 0.5d0 0.5d0) (lambda (p) (+ 1 (aref p 0))))
      (is (< (abs (- mass 1.5d0)) 1d-12))
      (is (< (abs (- (aref centroid 0) 5/9)) 0.02d0))
      (is (< 0.5d0 (aref centroid 0))))
    (is (equalp (polyhedron-centroid box (vec3 0.2d0 0.3d0 0.4d0))
                (polyhedron-centroid box (vec3 0.2d0 0.3d0 0.4d0) (constantly 2d0))))
    (signals error (polyhedron-centroid box (vec3 0.5d0 0.5d0 0.5d0) (constantly 0d0)))))

(test voronoi-3d-centroids-balance-the-box
  ;; sum of volume x centroid over the cells is the box's first moment
  (let* ((lo (vec3 0 0 0)) (hi (vec3 1 2 0.5d0))
         (tess (make-voronoi-3d-tessellation (uniform-seeds 200 lo hi :seed 5) :lo lo :hi hi))
         (moment (vec3 0 0 0)))
    (dolist (id (cell-ids tess))
      (let ((c (cell-centroid tess id)))
        (is (= 3 (length c)))
        (dotimes (k 3) (incf (aref moment k) (* (cell-area tess id) (aref c k))))))
    (is (< (v3-distance moment (vec3 0.5d0 1d0 0.25d0)) 1d-12))))

(test voronoi-3d-meshes-are-read-at-seeds-unless-built-for-centroids
  (let* ((lo (vec3 0 0 0)) (hi (vec3 1 1 1))
         (seeds (uniform-seeds 100 lo hi :seed 6))
         (raw (make-voronoi-3d-tessellation seeds :lo lo :hi hi))
         (relaxed (make-voronoi-3d-tessellation seeds :lo lo :hi hi :reading-point :centroid)))
    (is (equalp (cell-point raw 7) (cell-reading-point raw 7)))
    (is (equalp (cell-centroid relaxed 7) (cell-reading-point relaxed 7)))
    (is (not (equalp (cell-point relaxed 7) (cell-reading-point relaxed 7))) "the seed is not the centroid")
    (is (equalp (cell-point raw 7) (cell-point relaxed 7)) "the value point stays the seed")
    (signals error (make-voronoi-3d-tessellation seeds :lo lo :hi hi :reading-point :middle))))

(test lloyd-relax-seeds-moves-seeds-toward-their-centroids
  (let* ((lo (vec3 0 0 0)) (hi (vec3 1 1 1))
         (seeds (uniform-seeds 300 lo hi :seed 8)))
    (flet ((mean-offset (seeds)
             (let ((tess (make-voronoi-3d-tessellation seeds :lo lo :hi hi)))
               (/ (loop for id in (cell-ids tess)
                        sum (v3-distance (cell-point tess id) (cell-centroid tess id)))
                  (cell-count tess)))))
      (let ((relaxed (lloyd-relax-seeds seeds lo hi :iterations 5 :workers 2)))
        (is (= 300 (length relaxed)))
        (is (< (mean-offset relaxed) (* 0.3d0 (mean-offset seeds))))
        (is (equalp relaxed (lloyd-relax-seeds seeds lo hi :iterations 5 :workers 1))
            "independent of the number of workers")
        (is (equalp seeds (uniform-seeds 300 lo hi :seed 8)) "the input is left alone")
        (is (equalp seeds (lloyd-relax-seeds seeds lo hi :iterations 0)))
        (signals error (lloyd-relax-seeds seeds lo hi :iterations -1))))))

(test lloyd-relax-seeds-keeps-fixed-seeds-in-place
  (let* ((lo (vec3 0 0 0)) (hi (vec3 1 1 1))
         (seeds (uniform-seeds 120 lo hi :seed 2))
         (relaxed (lloyd-relax-seeds seeds lo hi :iterations 3 :fixed (lambda (i) (< i 5)))))
    (dotimes (i 5) (is (equalp (svref seeds i) (svref relaxed i)) "seed ~a" i))
    (is (notany #'equalp (subseq seeds 5) (subseq relaxed 5)))))

(test density-weighted-lloyd-keeps-the-grading
  ;; spacing doubles across x, so the half x < 0.5 should hold 74% of the
  ;; seeds (density 1/h^3). Measured 2026-12-09 (1,755 seeds): 73.5% drawn;
  ;; after 10 iterations 73.0% weighted by h^-5, 71.3% unweighted (70.0%
  ;; after 20 - unweighted Lloyd evens the cells out)
  (let* ((lo (vec3 0 0 0)) (hi (vec3 1 1 1))
         (spacing (lambda (p) (+ 0.06d0 (* 0.06d0 (aref p 0)))))
         (seeds (graded-seeds lo hi spacing :grading 0.1d0 :seed 4)))
    (flet ((fine-share (seeds) (/ (count-if (lambda (p) (< (aref p 0) 0.5d0)) seeds) (length seeds))))
      (let ((weighted (lloyd-relax-seeds seeds lo hi :spacing spacing :iterations 10))
            (plain (lloyd-relax-seeds seeds lo hi :iterations 10)))
        (is (< (abs (- (fine-share weighted) (fine-share seeds))) 0.01d0))
        (is (< (fine-share plain) (- (fine-share seeds) 0.02d0)))))))

(test voronoi-cells-fill-the-box-and-close
  (let* ((lo (vec3 0 0 0)) (hi (vec3 1 2 0.5d0))
         (seeds (map 'vector (lambda (p) (vec3 (aref p 0) (* 2 (aref p 1)) (* 0.5d0 (aref p 2))))
                     (random-points-3d 300 5)))
         (tess (make-voronoi-3d-tessellation seeds :lo lo :hi hi)))
    (is (< (abs (- 1d0 (reduce #'+ (cell-ids tess) :key (lambda (id) (cell-area tess id))))) 1d-12)
        "the volumes add up to the box")
    (loop for (side area) in '((:left 1d0) (:right 1d0) (:top 0.5d0) (:bottom 0.5d0) (:front 2d0) (:back 2d0))
          do (is (< (abs (- area (reduce #'+ (boundary-faces tess side) :key #'second))) 1d-12) "~a" side))
    (loop for (side axis plane) in '((:left 0 0d0) (:bottom 1 2d0) (:back 2 0.5d0))
          do (is (every (lambda (face)
                          (< (abs (- (third face) (abs (- plane (aref (cell-point tess (first face)) axis))))) 1d-15))
                        (boundary-faces tess side))
                 "~a: each boundary distance is the seed's distance to the side" side))
    (is (every (lambda (id)
                 (every (lambda (nb) (and (= (edge-length tess id nb) (edge-length tess nb id))
                                          (= (face-distance tess id nb)
                                             (point-distance (cell-point tess id) (cell-point tess nb)))))
                        (neighbors-of tess id)))
               (cell-ids tess))
        "faces are symmetric and their distance is the seed distance")))

(test voronoi-volumes-agree-with-nearest-seed-sampling
  ;; independent of the clipping code: the share of random points nearest
  ;; each seed estimates its cell's volume
  (let* ((seeds (random-points-3d 40 21))
         (tess (make-voronoi-3d-tessellation seeds :lo (vec3 0 0 0) :hi (vec3 1 1 1)))
         (tree (make-kd-tree seeds))
         (samples 40000)
         (counts (make-array 40 :initial-element 0)))
    (loop for p across (random-points-3d samples 22)
          do (incf (aref counts (kd-tree-nearest tree p))))
    (is (< (loop for i below 40
                 for expected = (* samples (cell-area tess i))
                 maximize (/ (abs (- (aref counts i) expected)) (sqrt expected)))
           4.5d0)
        "every cell within 4.5 binomial standard deviations")))

(test voronoi-builder-rejects-seeds-outside-the-box-or-repeated
  (signals error (make-voronoi-3d-tessellation (list (vec3 0.5d0 0.5d0 0.5d0) (vec3 1.5d0 0.5d0 0.5d0))
                                               :lo (vec3 0 0 0) :hi (vec3 1 1 1)))
  (signals error (make-voronoi-3d-tessellation (list (vec3 0.5d0 0.5d0 0.5d0) (vec3 0 0.5d0 0.5d0))
                                               :lo (vec3 0 0 0) :hi (vec3 1 1 1))
    "a seed on a side would have no distance to it")
  (signals error (make-voronoi-3d-tessellation (list (vec3 0.5d0 0.5d0 0.5d0) (vec3 0.5d0 0.5d0 0.5d0))
                                               :lo (vec3 0 0 0) :hi (vec3 1 1 1))))

(test a-uniform-solute-stays-uniform-on-a-voronoi-mesh
  ;; no flux between equal concentrations, and mass to round-off
  (let* ((tess (make-voronoi-3d-tessellation (random-points-3d 200 8) :lo (vec3 0 0 0) :hi (vec3 1 1 1)))
         (world (one-species-world tess :diffusivity 1d-2 :dt 0.5d0
                                        :initial (lambda (id) `((:a . ,(if (< id 100) 2d0 0d0)) (:fixed . 1d0)))))
         (uniform (one-species-world tess :diffusivity 1d-2 :dt 0.5d0 :initial '((:a . 3d0) (:fixed . 1d0))))
         (before (species-mass world :a)))
    (run-mechanistic! world 20)
    (run-mechanistic! uniform 20)
    (is (< (abs (- (species-mass world :a) before)) (* 1d-13 before)))
    (is (every (lambda (id) (< (abs (- 3d0 (aref (mechanistic-world-state uniform) (index-of uniform id) 0))) 1d-12))
               (cell-ids tess)))))

;;; Seeds for 3D meshes: uniform and graded.

(test uniform-seeds-are-reproducible-and-strictly-inside
  (let ((a (uniform-seeds 500 (vec3 0 -1 2) (vec3 1 1 3) :seed 4))
        (b (uniform-seeds 500 (vec3 0 -1 2) (vec3 1 1 3) :seed 4))
        (c (uniform-seeds 500 (vec3 0 -1 2) (vec3 1 1 3) :seed 5)))
    (is (= 500 (length a)))
    (is (every #'equalp a b) "same seed, same points")
    (is (notevery #'equalp a c))
    (is (every (lambda (p) (and (< 0 (aref p 0) 1) (< -1 (aref p 1) 1) (< 2 (aref p 2) 3))) a))))

(test graded-seeds-with-a-constant-spacing-fill-the-box-evenly
  ;; one seed per h^3 on average: 1 / 0.1^3 = 1000 in the unit cube
  (let ((seeds (graded-seeds (vec3 0 0 0) (vec3 1 1 1) (constantly 0.1d0) :seed 3)))
    (is (< (abs (- (length seeds) 1000)) (* 4 (sqrt 1000d0))))
    (is (every (lambda (p) (every (lambda (c) (< 0 c 1)) p)) seeds))
    (is (equalp seeds (graded-seeds (vec3 0 0 0) (vec3 1 1 1) (constantly 0.1d0) :seed 3)))))

(test graded-seeds-follow-the-spacing-function
  ;; h = a + g x over the unit cube: the expected number of seeds between
  ;; x1 and x2 is the integral of 1/h^3, (1/2g) (1/h(x1)^2 - 1/h(x2)^2)
  (let* ((a 0.02d0) (g 0.2d0)
         (seeds (graded-seeds (vec3 0 0 0) (vec3 1 1 1) (lambda (p) (+ a (* g (aref p 0)))) :grading g :seed 9)))
    (loop for (x1 x2) in '((0d0 0.05d0) (0.05d0 0.2d0) (0.2d0 0.5d0) (0.5d0 1d0))
          do (let ((expected (* (/ 1 (* 2 g)) (- (/ 1 (expt (+ a (* g x1)) 2)) (/ 1 (expt (+ a (* g x2)) 2)))))
                   (found (count-if (lambda (p) (<= x1 (aref p 0) x2)) seeds)))
               (is (< (abs (- found expected)) (+ 3 (* 4 (sqrt expected))))
                   "x in [~a, ~a]: ~a seeds, expected ~,1f" x1 x2 found expected)))))

(test graded-seeds-refuse-a-spacing-steeper-than-its-grading
  ;; a jump from 0.1 to 0.01 at x = 0.3 breaks |grad h| <= 0.1. It is found
  ;; where a candidate falls past the jump in a box whose centre is short
  ;; of it; at x = 0.5, on an octree split, no box would straddle the jump,
  ;; and the density would be right on both sides anyway
  (signals error (graded-seeds (vec3 0 0 0) (vec3 1 1 1)
                               (lambda (p) (if (< (aref p 0) 0.3d0) 0.1d0 0.01d0)) :grading 0.1d0 :seed 1))
  (signals error (graded-seeds (vec3 0 0 0) (vec3 1 1 1) (constantly 0d0) :seed 1)))

(test a-graded-voronoi-mesh-has-small-cells-where-the-spacing-is-small
  (let* ((centre (vec3 0.5d0 0.5d0 0.5d0))
         (spacing (lambda (p) (min 0.15d0 (+ 0.03d0 (* 0.3d0 (v3-distance p centre))))))
         (seeds (graded-seeds (vec3 0 0 0) (vec3 1 1 1) spacing :grading 0.3d0 :seed 2))
         (tess (make-voronoi-3d-tessellation seeds :hi (vec3 1 1 1))))
    (is (< (abs (- 1d0 (reduce #'+ (cell-ids tess) :key (lambda (id) (cell-area tess id))))) 1d-12))
    (flet ((mean-volume (keep)
             (let ((ids (remove-if-not (lambda (id) (funcall keep (v3-distance (cell-point tess id) centre)))
                                       (cell-ids tess))))
               (/ (reduce #'+ ids :key (lambda (id) (cell-area tess id))) (length ids)))))
      (let ((near (mean-volume (lambda (r) (< r 0.05d0))))
            (far (mean-volume (lambda (r) (> r 0.45d0)))))
        (is (< (* 20 near) far) "cells near the centre ~,2e, far ~,2e" near far)))))
