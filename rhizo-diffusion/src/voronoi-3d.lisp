(in-package :rhizo-diffusion)

;;; Exact 3D Voronoi meshes (PLAN.md, Phase 6, step 3).
;;;
;;; Each cell is built on its own, as voro++ does: start from the domain
;;; box and clip it with the bisector plane of each nearby seed, nearest
;;; first. A seed farther than twice the distance from the cell's own seed
;;; to its farthest vertex cannot cut it (its bisector lies beyond every
;;; vertex), so the clipping stops there. The cell is then exact: its face
;;; areas, its volume and the faces it shares with the box sides come from
;;; the polygon geometry, not from voxel counts. Every face between two
;;; cells lies on their bisector, so the segment between the two seeds is
;;; perpendicular to it and the two-point flux is consistent, as in 2D.
;;;
;;; Cells are found independently, so a face is computed twice, once from
;;; each side; the assembly checks the two agree. Faces of zero area (seeds
;;; whose bisector only touches a cell at an edge or a corner, as on a
;;; cubic lattice) are dropped.
;;;
;;; Neighbour candidates come from a k-d tree: graded meshes put cells of
;;; 1 um next to cells of 50 um, and uniform bins would hold up to 50^3
;;; times more seeds in a fine region than in a coarse one.

;;; Vectors: (SIMPLE-ARRAY DOUBLE-FLOAT (3)), as CELL-POINT returns in 3D.

(deftype vec3 () '(simple-array double-float (3)))

(defun vec3 (x y z)
  "Return a fresh 3D point #(X Y Z) of double-floats."
  (let ((v (make-array 3 :element-type 'double-float)))
    (setf (aref v 0) (float x 1d0) (aref v 1) (float y 1d0) (aref v 2) (float z 1d0))
    v))

(defun as-vec3 (point)
  "Return POINT, any sequence of three reals, as a fresh VEC3."
  (unless (= 3 (length point))
    (error "AS-VEC3: ~s is not a 3D point" point))
  (vec3 (elt point 0) (elt point 1) (elt point 2)))

(declaim (inline v3- v3-dot v3-cross v3-norm))
(defun v3- (a b)
  "Return the fresh vector A - B."
  (declare (type vec3 a b))
  (vec3 (- (aref a 0) (aref b 0)) (- (aref a 1) (aref b 1)) (- (aref a 2) (aref b 2))))

(defun v3-dot (a b)
  "Return the dot product of A and B."
  (declare (type vec3 a b))
  (+ (* (aref a 0) (aref b 0)) (* (aref a 1) (aref b 1)) (* (aref a 2) (aref b 2))))

(defun v3-cross (a b)
  "Return the fresh cross product A x B."
  (declare (type vec3 a b))
  (vec3 (- (* (aref a 1) (aref b 2)) (* (aref a 2) (aref b 1)))
        (- (* (aref a 2) (aref b 0)) (* (aref a 0) (aref b 2)))
        (- (* (aref a 0) (aref b 1)) (* (aref a 1) (aref b 0)))))

(defun v3-norm (a)
  "Return the length of A."
  (declare (type vec3 a))
  (sqrt (v3-dot a a)))

(defun v3-lerp (a b u)
  "Return the fresh point A + U (B - A)."
  (declare (type vec3 a b) (type double-float u))
  (vec3 (+ (aref a 0) (* u (- (aref b 0) (aref a 0))))
        (+ (aref a 1) (* u (- (aref b 1) (aref a 1))))
        (+ (aref a 2) (* u (- (aref b 2) (aref a 2))))))

;;; k-d tree: an implicit tree over a permutation of point indices. The
;;; range [lo, hi) is sorted along axis (depth mod 3); its median at mid =
;;; floor((lo + hi) / 2) splits it into [lo, mid) and (mid, hi).

(defstruct (kd-tree (:constructor %make-kd-tree (points order)))
  (points #() :type simple-vector)                  ; the points, as given
  (order nil :type (simple-array fixnum (*))))      ; the permutation

(defun make-kd-tree (points)
  "Return a k-d tree over POINTS, a sequence of VEC3, for KD-TREE-WITHIN and
KD-TREE-NEAREST. Results name points by their index in POINTS."
  (let* ((points (coerce points 'simple-vector))
         (n (length points))
         (order (make-array n :element-type 'fixnum)))
    (dotimes (i n) (setf (aref order i) i))
    (labels ((build (lo hi depth)
               (when (> (- hi lo) 1)
                 (let ((axis (mod depth 3)))
                   (replace order (sort (subseq order lo hi) #'<
                                        :key (lambda (i) (aref (the vec3 (svref points i)) axis)))
                            :start1 lo))
                 (let ((mid (floor (+ lo hi) 2)))
                   (build lo mid (1+ depth))
                   (build (1+ mid) hi (1+ depth))))))
      (build 0 n 0))
    (%make-kd-tree points order)))

(defun kd-tree-within (tree query radius)
  "Return a fresh list of (index . distance), in no particular order, for
every point of TREE at distance at most RADIUS from QUERY (a VEC3), the
distance as POINT-DISTANCE gives it."
  (let ((points (kd-tree-points tree)) (order (kd-tree-order tree)) (found '()))
    (labels ((visit (lo hi depth)
               (when (< lo hi)
                 (let* ((mid (floor (+ lo hi) 2))
                        (i (aref order mid))
                        (p (svref points i))
                        (axis (mod depth 3))
                        (diff (- (aref query axis) (aref (the vec3 p) axis)))
                        (d (point-distance p query)))
                   (when (<= d radius) (push (cons i d) found))
                   (when (<= diff radius) (visit lo mid (1+ depth)))
                   (when (>= diff (- radius)) (visit (1+ mid) hi (1+ depth)))))))
      (visit 0 (length order) 0))
    found))

(defun kd-tree-nearest (tree query &optional exclude)
  "Return (values index distance) of the point of TREE nearest to QUERY (a
VEC3), other than the point with index EXCLUDE; NIL if there is none."
  (let ((points (kd-tree-points tree)) (order (kd-tree-order tree))
        (best nil) (best-d most-positive-double-float))
    (labels ((visit (lo hi depth)
               (when (< lo hi)
                 (let* ((mid (floor (+ lo hi) 2))
                        (i (aref order mid))
                        (p (svref points i))
                        (axis (mod depth 3))
                        (diff (- (aref query axis) (aref (the vec3 p) axis)))
                        (d (point-distance p query)))
                   (when (and (/= i (or exclude -1)) (< d best-d))
                     (setf best i best-d d))
                   (if (<= diff 0)
                       (progn (visit lo mid (1+ depth))
                              (when (<= (- diff) best-d) (visit (1+ mid) hi (1+ depth))))
                       (progn (visit (1+ mid) hi (1+ depth))
                              (when (<= diff best-d) (visit lo mid (1+ depth)))))))))
      (visit 0 (length order) 0))
    (values best (and best best-d))))

;;; Convex polyhedra as lists of labelled faces. A face is a convex polygon,
;;; its vertices a list of VEC3 in cyclic order (either orientation); its
;;; label names what lies across it: a neighbouring seed's index or a box
;;; side (:LEFT ... :BACK). Clipping never changes a face or a vertex: it
;;; builds new ones.

(defstruct (polyhedron-face (:constructor make-polyhedron-face (label vertices)))
  label
  (vertices '() :type list))

(defun box-polyhedron (lo hi)
  "Return the box with opposite corners LO and HI (VEC3s) as a list of six
POLYHEDRON-FACEs labelled with the side each lies on: :LEFT and :RIGHT
normal to x, :TOP and :BOTTOM normal to y (y down: :TOP is the smaller y),
:FRONT and :BACK normal to z."
  (flet ((corner (ix iy iz)
           (vec3 (aref (if (zerop ix) lo hi) 0) (aref (if (zerop iy) lo hi) 1)
                 (aref (if (zerop iz) lo hi) 2))))
    (let ((corners (make-array '(2 2 2))))
      (dotimes (ix 2) (dotimes (iy 2) (dotimes (iz 2)
                                        (setf (aref corners ix iy iz) (corner ix iy iz)))))
      (flet ((face (label &rest indices)
               (make-polyhedron-face label (mapcar (lambda (c) (apply #'aref corners c)) indices))))
        (list (face :left '(0 0 0) '(0 1 0) '(0 1 1) '(0 0 1))
              (face :right '(1 0 0) '(1 0 1) '(1 1 1) '(1 1 0))
              (face :top '(0 0 0) '(0 0 1) '(1 0 1) '(1 0 0))
              (face :bottom '(0 1 0) '(1 1 0) '(1 1 1) '(0 1 1))
              (face :front '(0 0 0) '(1 0 0) '(1 1 0) '(0 1 0))
              (face :back '(0 0 1) '(0 1 1) '(1 1 1) '(1 0 1)))))))

(defun newell-normal (vertices)
  "Return the fresh normal vector of the planar polygon VERTICES (a list of
VEC3 in cyclic order) by Newell's method, measured from the first vertex:
its length is twice the polygon's area."
  (let ((origin (first vertices)) (sum (vec3 0 0 0)))
    (loop for (a b) on (rest vertices)
          while b
          do (let ((c (v3-cross (v3- a origin) (v3- b origin))))
               (dotimes (k 3) (incf (aref sum k) (aref c k)))))
    sum))

(defun face-polygon-area (vertices)
  "Return the area of the planar convex polygon VERTICES (a list of VEC3 in
cyclic order); 0 for fewer than three vertices."
  (if (cddr vertices) (* 0.5d0 (v3-norm (newell-normal vertices))) 0d0))

(defun polyhedron-vertices (faces)
  "Return a fresh list of every vertex of every face in FACES (a vertex
shared by several faces appears once per face)."
  (loop for face in faces append (polyhedron-face-vertices face)))

(defun polyhedron-volume (faces &optional interior)
  "Return the volume of the convex polyhedron FACES: the sum of the
pyramids from INTERIOR (a VEC3 inside it; by default the mean of its
vertices) to each face, area x height / 3."
  (let ((p (or interior
               (let ((vertices (polyhedron-vertices faces)) (sum (vec3 0 0 0)))
                 (dolist (v vertices) (dotimes (k 3) (incf (aref sum k) (aref v k))))
                 (dotimes (k 3 sum) (setf (aref sum k) (/ (aref sum k) (max 1 (length vertices)))))))))
    (loop for face in faces
          for vertices = (polyhedron-face-vertices face)
          when (cddr vertices)
            sum (/ (abs (v3-dot (newell-normal vertices) (v3- (first vertices) p))) 6d0))))

(defun polyhedron-max-distance (faces point)
  "Return the largest distance from POINT to a vertex of FACES (0 for none)."
  (loop for face in faces
        maximize (loop for v in (polyhedron-face-vertices face)
                       maximize (point-distance v point))
        into r
        finally (return (float (or r 0d0) 1d0))))

(defun order-around (points normal)
  "Return a fresh list of POINTS (VEC3s on one plane with normal NORMAL,
the corners of a convex polygon) in cyclic order around their centroid."
  (let* ((n (length points))
         (g (let ((sum (vec3 0 0 0)))
              (dolist (p points) (dotimes (k 3) (incf (aref sum k) (aref p k))))
              (dotimes (k 3 sum) (setf (aref sum k) (/ (aref sum k) n)))))
         (far (reduce (lambda (a b) (if (>= (point-distance a g) (point-distance b g)) a b)) points))
         (u (let* ((d (v3- far g)) (length (v3-norm d))) (map 'vec3 (lambda (c) (/ c length)) d)))
         (w (v3-cross normal u)))
    (mapcar #'cdr
            (sort (mapcar (lambda (p) (let ((d (v3- p g))) (cons (atan (v3-dot d w) (v3-dot d u)) p)))
                          points)
                  #'< :key #'car))))

(defun clip-polyhedron (faces point normal label &key tolerance)
  "Return the convex polyhedron FACES cut by the plane through POINT with
normal NORMAL (VEC3s; NORMAL need not be a unit vector), keeping the side
NORMAL points away from, as a fresh list of faces: each face clipped to
that side, faces left with fewer than three corners dropped, and a new
face labelled LABEL where the plane cuts. Vertices within TOLERANCE of the
plane count as on it, so a plane that only touches FACES at a corner, an
edge or along a face leaves FACES as they are (and adds no face). By
default TOLERANCE is 1e-12 of FACES' extent across the plane plus 1e-14 of
POINT's largest coordinate (the round-off in coordinates that size). NIL
when the whole polyhedron is beyond the plane."
  (let* ((normal (let ((length (v3-norm normal)))
                   (map 'vec3 (lambda (c) (/ c length)) normal)))
         (side (lambda (v) (v3-dot normal (v3- v point))))
         (extent (loop for face in faces
                       maximize (loop for v in (polyhedron-face-vertices face)
                                      maximize (abs (funcall side v)))
                       into e finally (return (or e 0d0))))
         (tol (or tolerance (+ (* 1d-12 extent)
                               (* 1d-14 (reduce #'max point :key #'abs))))))
    (cond ((loop for face in faces
                 never (loop for v in (polyhedron-face-vertices face) thereis (> (funcall side v) tol)))
           faces)
          ((loop for face in faces
                 always (loop for v in (polyhedron-face-vertices face) always (> (funcall side v) tol)))
           '())
          (t
           (let ((cut-points '()))
             (flet ((note (p) (unless (find-if (lambda (q) (<= (point-distance p q) (* 10 tol))) cut-points)
                                (push p cut-points))))
               (let ((kept
                       (loop for face in faces
                             for vertices = (polyhedron-face-vertices face)
                             for clipped = (loop for (a . rest) on vertices
                                                 for b = (if rest (first rest) (first vertices))
                                                 for sa = (funcall side a)
                                                 for sb = (funcall side b)
                                                 when (<= sa tol)
                                                   collect a
                                                   and do (when (>= sa (- tol)) (note a))
                                                 when (or (and (< sa (- tol)) (> sb tol))
                                                          (and (> sa tol) (< sb (- tol))))
                                                   collect (let ((p (v3-lerp a b (/ sa (- sa sb)))))
                                                             (note p)
                                                             p))
                             when (cddr clipped)
                               collect (make-polyhedron-face (polyhedron-face-label face) clipped))))
                 (if (cddr cut-points)
                     (cons (make-polyhedron-face label (order-around cut-points normal)) kept)
                     kept))))))))
