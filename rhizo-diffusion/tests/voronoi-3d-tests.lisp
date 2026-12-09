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
