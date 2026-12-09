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

(declaim (inline v3- v3-dot v3-cross v3-norm v3-distance))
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

(defun v3-distance (a b)
  "Return the distance between A and B: the same double-float
POINT-DISTANCE returns, without its generic dispatch and boxing."
  (declare (type vec3 a b))
  (let ((dx (- (aref b 0) (aref a 0))) (dy (- (aref b 1) (aref a 1))) (dz (- (aref b 2) (aref a 2))))
    (sqrt (+ (* dx dx) (* dy dy) (* dz dz)))))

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
                        (d (v3-distance p query)))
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
                        (d (v3-distance p query)))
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

(defun polyhedron-centroid (faces apex &optional density)
  "Return (values centroid mass) of the convex polyhedron FACES, from the
tetrahedra fanned from APEX (a VEC3 inside it or on its boundary) over a
triangle fan of each face, each weighted by its volume, times DENSITY (a
function of a VEC3) at its own centroid when DENSITY is given. Without
DENSITY the centroid is exact and MASS is the volume; with it, the
one-point rule per tetrahedron is second-order accurate. The CENTROID is
a fresh VEC3. Signals an error for a polyhedron of zero mass."
  (let ((mass 0d0) (sum (vec3 0 0 0)))
    (dolist (face faces)
      (let ((vertices (polyhedron-face-vertices face)))
        (when (cddr vertices)
          (loop with v0 = (first vertices)
                for (a b) on (rest vertices)
                while b
                do (let* ((volume (/ (abs (v3-dot (v3-cross (v3- a v0) (v3- b v0)) (v3- apex v0))) 6d0))
                          (centre (map 'vec3 (lambda (p q r s) (* 0.25d0 (+ p q r s))) apex v0 a b))
                          (weight (if density (* volume (float (funcall density centre) 1d0)) volume)))
                     (incf mass weight)
                     (dotimes (k 3) (incf (aref sum k) (* weight (aref centre k)))))))))
    (unless (plusp mass)
      (error "POLYHEDRON-CENTROID: the polyhedron has no ~:[volume~;mass~]" density))
    (dotimes (k 3) (setf (aref sum k) (/ (aref sum k) mass)))
    (values sum mass)))

(defun polyhedron-max-distance (faces point)
  "Return the largest distance from POINT to a vertex of FACES (0 for none)."
  (loop for face in faces
        maximize (loop for v in (polyhedron-face-vertices face)
                       maximize (v3-distance v point))
        into r
        finally (return (float (or r 0d0) 1d0))))

(defun order-around (points normal)
  "Return a fresh list of POINTS (VEC3s on one plane with normal NORMAL,
the corners of a convex polygon) in cyclic order around their centroid."
  (let* ((n (length points))
         (g (let ((sum (vec3 0 0 0)))
              (dolist (p points) (dotimes (k 3) (incf (aref sum k) (aref p k))))
              (dotimes (k 3 sum) (setf (aref sum k) (/ (aref sum k) n)))))
         (far (reduce (lambda (a b) (if (>= (v3-distance a g) (v3-distance b g)) a b)) points))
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
  (declare (type vec3 point normal))
  (let* ((length (v3-norm normal))
         (nx (/ (aref normal 0) length)) (ny (/ (aref normal 1) length)) (nz (/ (aref normal 2) length))
         (px (aref point 0)) (py (aref point 1)) (pz (aref point 2))
         (sides (mapcar (lambda (face)
                          (mapcar (lambda (v)
                                    (declare (type vec3 v))
                                    (+ (* nx (- (aref v 0) px)) (* ny (- (aref v 1) py)) (* nz (- (aref v 2) pz))))
                                  (polyhedron-face-vertices face)))
                        faces))
         (extent (loop for ss in sides maximize (loop for s in ss maximize (abs s)) into e
                       finally (return (or e 0d0))))
         (tol (or tolerance (+ (* 1d-12 extent) (* 1d-14 (max (abs px) (abs py) (abs pz)))))))
    (cond ((loop for ss in sides never (loop for s in ss thereis (> s tol)))
           faces)
          ((loop for ss in sides always (loop for s in ss always (> s tol)))
           '())
          (t
           (let ((cut-points '()) (merge (* 10 tol)))
             (flet ((note (p) (unless (find-if (lambda (q) (<= (v3-distance p q) merge)) cut-points)
                                (push p cut-points))))
               (let ((kept
                       (loop for face in faces
                             for ss in sides
                             for vertices = (polyhedron-face-vertices face)
                             for clipped = (loop for (a . rest) on vertices
                                                 for (sa . rest-s) on ss
                                                 for b = (if rest (first rest) (first vertices))
                                                 for sb = (if rest-s (first rest-s) (first ss))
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
                     (cons (make-polyhedron-face label (order-around cut-points (vec3 nx ny nz))) kept)
                     kept))))))))

;;; Voronoi cells and the tessellation.

(defun voronoi-cell (i seeds tree box nearest)
  "Return the faces of seed I's Voronoi cell within BOX (a BOX-POLYHEDRON):
BOX clipped by the bisector plane of each other seed of SEEDS (a vector of
VEC3, indexed in TREE, a k-d tree over them), nearest first, each new face
labelled with that seed's index. NEAREST is the distance from seed I to
its nearest other seed. Candidates are fetched within a radius that starts
at 3 NEAREST and doubles until it covers twice the cell's farthest vertex
distance R: no seed beyond 2R can cut the cell, so the clipping stops at
the first one."
  (let ((s (svref seeds i)) (faces box) (done -1d0) (radius (* 3 nearest)))
    (flet ((reach () (* 2 (polyhedron-max-distance faces s))))
      (loop
        (dolist (candidate (sort (remove-if (lambda (entry) (or (= (car entry) i) (<= (cdr entry) done)))
                                            (kd-tree-within tree s radius))
                                 (lambda (a b) (or (< (cdr a) (cdr b))
                                                   (and (= (cdr a) (cdr b)) (< (car a) (car b)))))))
          (destructuring-bind (j . distance) candidate
            (when (> distance (reach))
              (return-from voronoi-cell faces))
            (let ((p (svref seeds j)))
              (setf faces (clip-polyhedron faces (v3-lerp s p 0.5d0) (v3- p s) j)))))
        (let ((needed (reach)))
          (when (<= needed radius)
            (return faces))
          ;; grow geometrically: a cell still open to the box walls has a
          ;; reach the size of the box, and fetching that would cost O(n)
          (setf done radius radius (min needed (* 2 radius))))))))

(defun check-voronoi-seeds (seeds tree lo hi)
  "Return a fresh vector of each seed's distance to its nearest other seed,
after checking every seed of SEEDS lies strictly inside the box LO-HI and
none coincide; signals an error otherwise."
  (loop for s across seeds for i from 0
        unless (loop for axis below 3 always (< (aref lo axis) (aref s axis) (aref hi axis)))
          do (error "MAKE-VORONOI-3D-TESSELLATION: seed ~d at ~s is not strictly inside the box ~s-~s"
                    i s lo hi))
  (map 'vector (lambda (i)
                 (multiple-value-bind (j distance) (kd-tree-nearest tree (svref seeds i) i)
                   (when (and j (zerop distance))
                     (error "MAKE-VORONOI-3D-TESSELLATION: seeds ~d and ~d coincide at ~s" i j (svref seeds i)))
                   (or distance (reduce #'max (v3- hi lo)))))
       (alexandria:iota (length seeds))))

(defstruct (cell-geometry (:constructor make-cell-geometry (volume centroid faces)))
  "What the 3D builder keeps of a Voronoi cell: its VOLUME, its CENTROID (a
VEC3) and FACES, a list of (label . area), one per face."
  volume centroid faces)

(defun voronoi-cell-geometry (faces seed)
  "Return a fresh CELL-GEOMETRY of the Voronoi cell FACES of SEED: its
POLYHEDRON-VOLUME from SEED, its POLYHEDRON-CENTROID (fanned from SEED,
which lies inside its own cell) and a list of (label . area), one per face
in the order of FACES. The builder keeps this instead of the polyhedron,
which takes about five times the memory."
  (make-cell-geometry (polyhedron-volume faces seed)
                      (polyhedron-centroid faces seed)
                      (mapcar (lambda (face)
                                (cons (polyhedron-face-label face)
                                      (face-polygon-area (polyhedron-face-vertices face))))
                              faces)))

(defun voronoi-face-areas (geometries seeds)
  "Return a fresh EQUAL hash-table (i . j), i < j -> the area of the face
between cells I and J, from GEOMETRIES (a vector of each seed's
VORONOI-CELL-GEOMETRY) and SEEDS: the mean of the areas the two cells give
it. Faces both cells give as below 1e-10 d^2 (d the seed distance) - a
bisector touching at an edge or corner, up to round-off - are left out.
Signals an error when the two cells disagree by more than 1e-9 (d^2 +
area)."
  (let ((pairs (make-hash-table :test 'equal)))
    (loop for geometry across geometries for i from 0
          do (loop for (j . area) in (cell-geometry-faces geometry)
                   when (integerp j)
                     do (let ((entry (or (gethash (cons (min i j) (max i j)) pairs)
                                         (setf (gethash (cons (min i j) (max i j)) pairs) (cons 0d0 0d0)))))
                          (if (< i j) (incf (car entry) area) (incf (cdr entry) area)))))
    (let ((areas (make-hash-table :test 'equal)))
      (maphash (lambda (pair entry)
                 (destructuring-bind (a . b) entry
                   (let ((d2 (expt (point-distance (svref seeds (car pair)) (svref seeds (cdr pair))) 2)))
                     (when (> (abs (- a b)) (* 1d-9 (+ d2 (max a b))))
                       (error "MAKE-VORONOI-3D-TESSELLATION: cells ~d and ~d disagree on their face: ~a vs ~a"
                              (car pair) (cdr pair) a b))
                     (unless (< (max a b) (* 1d-10 d2))
                       (setf (gethash pair areas) (* 0.5d0 (+ a b)))))))
               pairs)
      areas)))

(defun voronoi-boundary-faces (geometries seeds lo hi)
  "Return the BOUNDARY-FACES alist (side . list of (cell-id area distance))
of the cells of GEOMETRIES (a vector of each seed's VORONOI-CELL-GEOMETRY)
on the six sides of the box LO-HI, DISTANCE from the seed to the side's
plane. Faces of zero area are left out."
  (loop for side in '(:top :bottom :left :right :front :back)
        collect (multiple-value-bind (axis sign) (side-axis side)
                  (let ((plane (aref (if (minusp sign) lo hi) axis)))
                    (cons side
                          (loop for geometry across geometries for i from 0
                                for area = (or (cdr (assoc side (cell-geometry-faces geometry))) 0d0)
                                when (plusp area)
                                  collect (list i area (abs (- plane (aref (svref seeds i) axis))))))))))

(defun map-voronoi-cells (function seeds lo hi workers)
  "Return a fresh vector holding, for each seed i of SEEDS (a vector of
VEC3), (FUNCALL FUNCTION faces seed) for its VORONOI-CELL faces in the box
LO-HI. The cells are built on WORKERS threads (CALL-WITH-KERNEL; each on
its own, so the result does not depend on WORKERS), and only FUNCTION's
result is kept. Signals an error for a seed not strictly inside the box
or coinciding seeds (CHECK-VORONOI-SEEDS)."
  (let* ((tree (make-kd-tree seeds))
         (nearest (check-voronoi-seeds seeds tree lo hi))
         (box (box-polyhedron lo hi)))
    (call-with-kernel
     (lambda ()
       (lparallel:pmap 'vector
                       (lambda (i)
                         (let ((seed (svref seeds i)))
                           (funcall function (voronoi-cell i seeds tree box (aref nearest i)) seed)))
                       (alexandria:iota (length seeds))))
     :workers workers)))

(defun make-voronoi-3d-tessellation (seeds &key (lo (vec3 0 0 0)) hi (workers 4)
                                                (reading-point :value-point))
  "Return the finite-volume HASH-GRAPH-TESSELLATION of the exact Voronoi
diagram of SEEDS (a sequence of 3D points) clipped to the box with corners
LO and HI: cell i is seed i's region, its value point the seed, CELL-AREA
its volume, CELL-CENTROID its centroid, EDGE-LENGTH the area of a shared
face and EDGE-WEIGHT and FACE-DISTANCE the seed distance, and
BOUNDARY-FACES the faces on the six box sides (y the depth axis, growing
downward). The cells are built on WORKERS threads (MAP-VORONOI-CELLS),
each reduced to its VORONOI-CELL-GEOMETRY as soon as it is clipped.
READING-POINT is where CELL-READING-POINT reads the cells: :VALUE-POINT
\(the seeds; default) or :CENTROID, for seeds relaxed by LLOYD-RELAX-SEEDS
\(on raw seeds the centroid reads worse - see CELL-READING-POINT). Signals
an error for a seed not strictly inside the box, for coinciding seeds, or
if two cells disagree on a shared face."
  (unless hi (error "MAKE-VORONOI-3D-TESSELLATION: give the box's far corner :HI"))
  (let* ((seeds (map 'vector #'as-vec3 seeds))
         (lo (as-vec3 lo)) (hi (as-vec3 hi))
         (n (length seeds))
         (geometries (map-voronoi-cells #'voronoi-cell-geometry seeds lo hi workers))
         (face-areas (voronoi-face-areas geometries seeds))
         (adjacency (make-hash-table :test 'equal))
         (volumes (make-hash-table :test 'equal))
         (edge-lengths (make-hash-table :test 'equal)))
    (dotimes (i n)
      (ensure-cell! adjacency i)
      (setf (gethash i volumes) (cell-geometry-volume (aref geometries i))))
    (maphash (lambda (pair area)
               (destructuring-bind (i . j) pair
                 (add-edge! adjacency i j (point-distance (svref seeds i) (svref seeds j)))
                 (set-edge-length! edge-lengths i j area)))
             face-areas)
    (make-fv-tessellation adjacency :cell-areas volumes :edge-lengths edge-lengths
                                    :cell-positions (positions-table (alexandria:iota n) (lambda (i) (svref seeds i)))
                                    :cell-centroids (positions-table (alexandria:iota n)
                                                                     (lambda (i) (cell-geometry-centroid (aref geometries i))))
                                    :boundary-faces (voronoi-boundary-faces geometries seeds lo hi)
                                    :reading-point reading-point)))

;;; Seeds. A Voronoi mesh is only as fine as its seeds are dense: one seed
;;; per h^3 gives cells of mean volume h^3. GRADED-SEEDS lets h vary - fine
;;; at bacteria and the root surface, coarse far away - by thinning: in a
;;; box where h cannot fall below h_low, candidates are drawn uniformly at
;;; density 1/h_low^3 and each is kept with probability (h_low / h)^3. The
;;; boxes come from an octree, split until the spacing can change by at
;;; most a quarter across a box, so at least (3/4)^3 = 42% of candidates
;;; are kept however strongly the mesh is graded. Each box draws
;;; floor(m) or floor(m) + 1 candidates for an expected m: the density is
;;; right on average, and counts vary less than a Poisson process's would.

(defun uniform-point-in (lo hi random-state)
  "Return a fresh VEC3 uniform in the box LO-HI and strictly inside it
\(a draw on a face is drawn again), using RANDOM-STATE."
  (loop for p = (vec3 (+ (aref lo 0) (random (- (aref hi 0) (aref lo 0)) random-state))
                      (+ (aref lo 1) (random (- (aref hi 1) (aref lo 1)) random-state))
                      (+ (aref lo 2) (random (- (aref hi 2) (aref lo 2)) random-state)))
        when (loop for axis below 3 always (< (aref lo axis) (aref p axis) (aref hi axis)))
          return p))

(defun uniform-seeds (n lo hi &key (seed 0))
  "Return a fresh vector of N VEC3 seeds drawn uniformly, strictly inside
the box with corners LO and HI, from a random state seeded with SEED."
  (let ((lo (as-vec3 lo)) (hi (as-vec3 hi)) (state (sb-ext:seed-random-state seed)))
    (coerce (loop repeat n collect (uniform-point-in lo hi state)) 'vector)))

(defun graded-seeds (lo hi spacing &key (grading 0.5d0) (seed 0))
  "Return a fresh vector of VEC3 seeds strictly inside the box with
corners LO and HI, with expected density 1 / h(x)^3 for h = SPACING, a
function of a VEC3 returning the local spacing (> 0): cells of a Voronoi
mesh over them have mean volume h^3 where h is locally constant. GRADING
bounds how fast h may change, |h(x) - h(y)| <= GRADING |x - y| (0.5: h at
most doubles over a distance of 2h). Reproducible for a given SEED.
Signals an error for a spacing that is not positive or that changes
faster than GRADING (a candidate where h is below its box's bound)."
  (let ((lo (as-vec3 lo)) (hi (as-vec3 hi))
        (state (sb-ext:seed-random-state seed))
        (seeds '()))
    (labels ((h-at (p)
               (let ((h (float (funcall spacing p) 1d0)))
                 (unless (plusp h) (error "GRADED-SEEDS: spacing ~a at ~s is not positive" h p))
                 h))
             (fill-box (box-lo box-hi)
               (let* ((centre (v3-lerp box-lo box-hi 0.5d0))
                      (radius (* 0.5d0 (v3-distance box-lo box-hi)))
                      (h-centre (h-at centre)))
                 (if (> (* grading radius) (* 0.25d0 h-centre))
                     (dotimes (octant 8)
                       (flet ((corner (axis) (if (logbitp axis octant) (aref centre axis) (aref box-lo axis)))
                              (far (axis) (if (logbitp axis octant) (aref box-hi axis) (aref centre axis))))
                         (fill-box (vec3 (corner 0) (corner 1) (corner 2)) (vec3 (far 0) (far 1) (far 2)))))
                     (let* ((h-low (- h-centre (* grading radius)))
                            (volume (reduce #'* (v3- box-hi box-lo)))
                            (expected (/ volume (expt h-low 3))))
                       (multiple-value-bind (whole part) (floor expected)
                         (dotimes (k (if (< (random 1d0 state) part) (1+ whole) whole))
                           (let* ((p (uniform-point-in box-lo box-hi state))
                                  (h (h-at p)))
                             (when (< h h-low)
                               (error "GRADED-SEEDS: the spacing falls to ~a at ~s, below ~a, faster than the grading ~a allows"
                                      h p h-low grading))
                             (when (< (random 1d0 state) (expt (/ h-low h) 3))
                               ;; a seed on an inner box face would be on no
                               ;; outer side, but one on an outer side would
                               (when (loop for axis below 3 always (< (aref lo axis) (aref p axis) (aref hi axis)))
                                 (push p seeds)))))))))))
      (fill-box lo hi))
    (coerce (nreverse seeds) 'vector)))

;;; Relaxing the seeds (methods doc, the grading bias). The finite-volume
;;; balance holds cell means, the two-point flux treats each value as the
;;; seed's, and on a graded mesh the two points differ systematically:
;;; Poisson seeds sit 0.20 h from their centroids, and the local mean of
;;; that offset is about 0.55 h |grad h| toward the coarse side, which reads
;;; as a -0.55 h |grad h| |grad c| / c bias at the seeds (measured 2026-12-09:
;;; -1.9% at grading 0.1 around a point source). Lloyd's algorithm moves
;;; each seed to its cell's centroid and rebuilds, converging to a
;;; centroidal Voronoi tessellation (Lloyd 1982; Du, Faber and Gunzburger
;;; 1999). Unweighted, it evens the cells out and erodes the grading; with
;;; the centroid weighted by a density rho, a centroidal tessellation in d
;;; dimensions has local spacing proportional to rho^(-1/(d+2)) (Gersho
;;; 1979; Du et al. 1999), so rho = h^-5 keeps the spacing h of
;;; GRADED-SEEDS. Measured on 64-96k cells: the random seed-centroid offset
;;; falls from 0.20 h to 0.044 h after 3 iterations, 0.018 h after 10 and
;;; 0.011 h after 20. The systematic offset stays (a weighted centroidal
;;; seed sits at its density-weighted centroid, not its centroid), so build
;;; the relaxed mesh with :READING-POINT :CENTROID: band means then agree
;;; with the exact solution to 0.1-0.5%, and no cell beyond the source's
;;; neighbourhood is off by 2% after 10 iterations. On a uniform mesh
;;; relaxation alone cuts the Gaussian's L2 error threefold (16k cells,
;;; seeds 1-2: 2.1-2.5% raw, 0.8-0.85% after 10 iterations, read at seeds;
;;; 0.89-0.96% at centroids, there being no grading to correct).

(defun lloyd-relax-seeds (seeds lo hi &key spacing (iterations 10) fixed (workers 4))
  "Return a fresh vector of SEEDS (3D points in the box LO-HI), in the same
order, after ITERATIONS steps of Lloyd's algorithm: every seed moves to the
centroid of its Voronoi cell weighted by the density h^-5, h = SPACING (a
function of a VEC3, as given to GRADED-SEEDS, so that the relaxed mesh
keeps that spacing; NIL for unit density, which evens cells out), except
those whose index FIXED (a predicate, NIL for none) is true of, which stay
put - a point source's seed, say. Each step builds every cell on WORKERS
threads (MAP-VORONOI-CELLS), so it costs about one mesh build. A cell's
centroid lies inside it, so seeds stay strictly inside the box and
distinct. For a root mesh, relax before CONFORM-SEEDS-TO-CYLINDER: the
surface pairs must keep their mirrored positions."
  (let ((seeds (map 'vector #'as-vec3 seeds))
        (density (when spacing (lambda (p) (expt (float (funcall spacing p) 1d0) -5)))))
    (when (minusp iterations)
      (error "LLOYD-RELAX-SEEDS: ~a iterations" iterations))
    (dotimes (step iterations seeds)
      (let ((centroids (map-voronoi-cells (lambda (faces seed) (polyhedron-centroid faces seed density))
                                          seeds (as-vec3 lo) (as-vec3 hi) workers)))
        (setf seeds (map 'vector (lambda (i seed centroid) (if (and fixed (funcall fixed i)) seed centroid))
                         (alexandria:iota (length seeds)) seeds centroids))))))

;;; A cylindrical root (PLAN.md, Phase 6, step 4). Its surface is made to
;;; lie on cell faces by seeding it in mirrored pairs: one seed at R - delta
;;; and one at R + delta on the same radial line. The face between such a
;;; pair is on their bisector, the plane tangent to the cylinder at R, so
;;; the root surface is a polyhedral cylinder whose area and volume are
;;; right to O((h/R)^2), where seeds left to chance would give a jagged
;;; surface. Ordinary seeds are kept out of a band around the surface so
;;; that the pairs alone shape it. Cells whose seeds lie inside are root:
;;; walls for solutes, soil for Richards, as in the 2D root runs.

(defun unit-vec3 (v)
  "Return V scaled to unit length, as a fresh VEC3."
  (let ((length (v3-norm v)))
    (when (zerop length) (error "UNIT-VEC3: the zero vector has no direction"))
    (map 'vec3 (lambda (c) (/ c length)) v)))

(defun cylinder-axial-coordinate (point axis-point direction)
  "Return how far POINT lies along the axis through AXIS-POINT with
DIRECTION (need not be a unit vector), measured from AXIS-POINT."
  (v3-dot (v3- point axis-point) (unit-vec3 direction)))

(defun cylinder-axis-distance (point axis-point direction)
  "Return the distance from POINT to the axis line through AXIS-POINT with
DIRECTION (need not be a unit vector)."
  (let* ((u (unit-vec3 direction))
         (v (v3- point axis-point))
         (along (v3-dot v u)))
    (v3-norm (vec3 (- (aref v 0) (* along (aref u 0)))
                   (- (aref v 1) (* along (aref u 1)))
                   (- (aref v 2) (* along (aref u 2)))))))

(defun inside-cylinder-p (point axis-point direction radius &optional length)
  "Return true when POINT lies within RADIUS of the axis through AXIS-POINT
with DIRECTION, and, if LENGTH is given, between AXIS-POINT and LENGTH
along the axis from it."
  (and (< (cylinder-axis-distance point axis-point direction) radius)
       (or (null length)
           (<= 0 (cylinder-axial-coordinate point axis-point direction) length))))

(defun cylinder-root-predicate (tessellation axis-point direction radius &key length)
  "Return a predicate of a cell id of the 3D TESSELLATION: true for root
cells, those whose value point lies inside the cylinder (INSIDE-CYLINDER-P
with AXIS-POINT, DIRECTION, RADIUS and LENGTH). The cells are found once,
when the predicate is made."
  (let ((root (make-hash-table :test 'equal)))
    (dolist (id (cell-ids tessellation))
      (when (inside-cylinder-p (cell-point tessellation id) axis-point direction radius length)
        (setf (gethash id root) t)))
    (lambda (id) (values (gethash id root)))))

(defun perpendicular-basis (direction)
  "Return (values e1 e2): two unit VEC3s perpendicular to DIRECTION and to
each other, e2 = u x e1 for u the unit DIRECTION."
  (let* ((u (unit-vec3 direction))
         (axis (let ((k (position (reduce #'min u :key #'abs) u :key #'abs)))
                 (vec3 (if (= k 0) 1 0) (if (= k 1) 1 0) (if (= k 2) 1 0))))
         (e1 (unit-vec3 (v3-cross u axis))))
    (values e1 (v3-cross u e1))))

(defun cylinder-surface-seeds (axis-point direction radius length spacing &key (offset 0.25d0))
  "Return a fresh vector of seeds in mirrored pairs across the surface of
the cylinder of RADIUS whose axis runs from AXIS-POINT along DIRECTION for
LENGTH: each pair an inner seed at RADIUS - delta followed by an outer one
at RADIUS + delta on the same radial line, delta = OFFSET x SPACING. Pairs
lie in rings of ceiling(2 pi RADIUS / SPACING) around the axis, rings
about SPACING sqrt(3)/2 apart and turned by half a step in turn, so the
surface is tiled by near-hexagonal faces about SPACING across. Signals an
error unless delta is below RADIUS."
  (let ((delta (* offset spacing)))
    (unless (< 0 delta radius)
      (error "CYLINDER-SURFACE-SEEDS: the pair offset ~a must lie between 0 and the radius ~a" delta radius))
    (multiple-value-bind (e1 e2) (perpendicular-basis direction)
      (let* ((u (unit-vec3 direction))
             (n-around (max 3 (ceiling (* 2 pi radius) spacing)))
             (n-rings (max 1 (ceiling length (* spacing (sqrt 3d0) 0.5d0))))
             (ring-step (/ length n-rings))
             (seeds '()))
        (dotimes (ring n-rings)
          (let ((along (* (+ ring 0.5d0) ring-step)))
            (dotimes (m n-around)
              (let* ((phi (/ (* 2 pi (+ m (if (oddp ring) 0.5d0 0d0))) n-around))
                     (c (cos phi)) (s (sin phi)))
                (flet ((at (r)
                         (let ((p (make-array 3 :element-type 'double-float)))
                           (dotimes (k 3 p)
                             (setf (aref p k) (+ (aref axis-point k) (* along (aref u k))
                                                 (* r (+ (* c (aref e1 k)) (* s (aref e2 k))))))))))
                  (push (at (- radius delta)) seeds)
                  (push (at (+ radius delta)) seeds))))))
        ;; pushed outer last: reverse keeps (inner outer) order within each pair
        (coerce (nreverse seeds) 'vector)))))

(defun conform-seeds-to-cylinder (seeds axis-point direction radius length spacing
                                  &key (offset 0.25d0) (band 1d0))
  "Return a fresh vector of SEEDS with the root cylinder (AXIS-POINT,
DIRECTION, RADIUS, LENGTH) made to lie on cell faces: the seeds within
BAND x SPACING of its curved surface, inside or outside (between the
cylinder's ends), are dropped, and its CYLINDER-SURFACE-SEEDS at SPACING
and OFFSET added after the rest. The root cells are then the cells of the
inner surface seeds and of the SEEDS deeper inside. SEEDS should fill the
root's interior (coarsening inward): without them the inner surface cells
reach the axis as wedges, and clipping each costs about (RADIUS /
SPACING)^2 times more (measured 2026-12-09: a 300 um segment of a 150 um
root at 4 um spacing, 112k seeds, built in 44 s with its interior filled
and did not finish in 10 minutes without). Assumed: a root that ends inside
the domain ends in a flat, unconforming cap."
  (let ((outer (+ radius (* band spacing))) (inner (- radius (* band spacing))))
    (concatenate 'vector
                 (remove-if (lambda (p)
                              (let ((p (as-vec3 p)))
                                (and (inside-cylinder-p p axis-point direction outer length)
                                     (not (inside-cylinder-p p axis-point direction inner length)))))
                            seeds)
                 (cylinder-surface-seeds axis-point direction radius length spacing :offset offset))))
