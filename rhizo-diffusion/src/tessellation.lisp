(in-package :rhizo-diffusion)

;;; The tessellation protocol.
;;;
;;; Diffusion and metrics code never touches a grid, a random point set,
;;; a polygon, or anything specific to how a tessellation was built - they
;;; only ever call these four functions. That is deliberate: it means a
;;; tessellation built by growing a CA-Voronoi diagram (VORONOI-GRID, in
;;; voronoi-ca.lisp) and one built from real GIS polygons (GIS-TESSELLATION.
;;; LISP) can be handed to the exact same diffusion/metrics code unchanged.

(defgeneric cell-ids (tessellation)
  (:documentation "Return a fresh list of every cell id in TESSELLATION."))

(defgeneric neighbors-of (tessellation cell-id)
  (:documentation "Return the list of ids adjacent to CELL-ID in TESSELLATION."))

(defgeneric cell-count (tessellation)
  (:documentation "Return the number of cells in TESSELLATION."))

(defgeneric edge-weight (tessellation a b)
  (:documentation "Return the weight (distance/cost of crossing) of the
edge between adjacent cells A and B in TESSELLATION. Symmetric: (EDGE-WEIGHT
tess a b) and (EDGE-WEIGHT tess b a) are always equal."))

;;; Geometry: needed by the mechanistic reaction-diffusion engine
;;; (mechanistic-step.lisp) for real finite-volume flux, on top of what
;;; topological diffusion (front-propagation, Dijkstra) already uses.
;;; The two-point flux across a face is D * EDGE-LENGTH / FACE-DISTANCE * dC:
;;; EDGE-LENGTH is the length of the shared boundary, FACE-DISTANCE the
;;; distance between the two points where the cells hold their values.
;;;
;;; FACE-DISTANCE is deliberately NOT EDGE-WEIGHT. EDGE-WEIGHT is the cost
;;; of one hop for front propagation and Dijkstra; the CA-grown grid sets it
;;; to 1.0 on every edge, which is right for hop counting and the published
;;; isotropy study but wrong as a flux distance (real seed spacing on a
;;; 200x200 grid with 400 cells is 3-22 pixels - PLAN.md, Phase 1). Keeping
;;; the two apart lets each caller read the quantity it actually means.
;;;
;;; Deliberately NOT defaulted to 1.0 for tessellations without geometry
;;; data (e.g. hand-built test fixtures for the topological-only tests) -
;;; a silent default here would be exactly the shape of bug the eql/equal
;;; mixup was: something that looks like it works but silently computes on
;;; the wrong data. See the HASH-GRAPH-TESSELLATION methods below.

(defgeneric cell-area (tessellation cell-id)
  (:documentation "Return the measure of CELL-ID in TESSELLATION: its area
in 2D (a proxy for volume per unit depth) and its volume in 3D. Used to
convert flux into a concentration rate."))

(defgeneric edge-length (tessellation a b)
  (:documentation "Return the measure of the boundary shared by adjacent
cells A and B in TESSELLATION: its length in 2D, its area in 3D. Symmetric,
like EDGE-WEIGHT."))

(defgeneric face-distance (tessellation a b)
  (:documentation "Return the distance between the points at which
adjacent cells A and B hold their values - the d of the two-point
finite-volume flux D * EDGE-LENGTH / d * (C_b - C_a). Seed-to-seed distance
for Voronoi grids, centroid distance for GIS polygons. Always positive and
symmetric. Not the same as EDGE-WEIGHT - see the comment above."))

(defgeneric boundary-faces (tessellation side)
  (:documentation "Return a list of (cell-id length distance), one entry
per cell of TESSELLATION that touches the outer boundary SIDE (:TOP,
:BOTTOM, :LEFT or :RIGHT of the domain, and in 3D :FRONT or :BACK; y grows
downward, so :TOP is the smallest y, and :FRONT the smallest z): LENGTH is
the boundary the cell shares with that side (a length in 2D, an area in
3D) and DISTANCE the perpendicular distance from the cell's value point to
it - the d of a two-point flux to a boundary value (Richards flow, PLAN.md
Phase 5). Signals an error for an unknown SIDE, a side TESSELLATION does
not have (:FRONT in 2D) or a tessellation built without boundary
geometry."))

(defgeneric cell-position (tessellation cell-id)
  (:documentation "Return the point (x . y), as double-floats, at which
CELL-ID holds its value: its seed on a Voronoi grid, its centroid for a GIS
polygon. FACE-DISTANCE is measured between these points, so this is where
the two-point flux is consistent. Initial conditions, source placement and
comparisons with analytic solutions evaluate fields here. 2D only: a 3D
tessellation signals an error here, and its points are read with
CELL-POINT."))

(defgeneric cell-point (tessellation cell-id)
  (:documentation "Return a fresh double-float coordinate vector, #(x y)
in 2D or #(x y z) in 3D, of the point at which CELL-ID holds its value - the
point CELL-POSITION gives as (x . y) in 2D. Code that must work in 3D reads
value points through this (PLAN.md Phase 6, step 1)."))

(defgeneric cell-centroid (tessellation cell-id)
  (:documentation "Return a fresh double-float coordinate vector of the
centroid of CELL-ID's region, or NIL when TESSELLATION records no
centroids (every 2D builder; the 3D Voronoi builder records them). Not the
value point: two-point fluxes are measured between value points (seeds on
a Voronoi mesh), and they must stay there. See CELL-READING-POINT for when
values are read at the centroid instead."))

(defgeneric cell-reading-point (tessellation cell-id)
  (:documentation "Return the point at which to read CELL-ID's value, or
evaluate a field for it: its CELL-CENTROID on a tessellation built to be
read there (reading point :CENTROID - a 3D mesh of Lloyd-relaxed seeds,
LLOYD-RELAX-SEEDS), else its CELL-VALUE-POINT. Fluxes, gravity and
boundary distances stay at the value point whatever this returns.
Measured 2026-12-09 (methods doc, the grading bias): on a graded mesh the
discrete solution matches the exact one at the seed displaced by the local
mean of the seed-centroid offsets, about 0.55 h |grad h| toward the coarse
side. On relaxed seeds each cell's own offset is that mean (the random
part falls from 0.20 h to 0.02 h), so the centroid removes the bias (band
means within 0.1-0.5% around a point source, against -1.25% at the seeds
at grading 0.1). On raw seeds the random part dominates and the centroid
reads worse than the seed (Gaussian, 16k uniform cells: L2 error 5.8%
against 2.5%), hence the choice is the mesh builder's."))

(defgeneric spatial-dimension (tessellation)
  (:documentation "Return 2 or 3: the number of coordinates of
TESSELLATION's value points. Signals an error for a tessellation built
without value points."))

;;; The one concrete implementation used everywhere in this project: an
;;; explicit adjacency table, id -> alist of (neighbor-id . weight). Any
;;; builder that can produce such a table (CA growth today; GIS polygons;
;;; a Delaunay triangulation, etc. later) can be wrapped in this class.
;;;
;;; CA-grown cells are roughly equal size, so voronoi-ca.lisp gives every
;;; edge a uniform weight of 1.0 - which makes weighted diffusion exactly
;;; equivalent to the plain hop-counting it replaces there. Real GIS
;;; polygons vary hugely in size, so gis-tessellation.lisp gives each edge
;;; a real distance. Same representation either way.

(defclass hash-graph-tessellation ()
  ((adjacency :initarg :adjacency :reader tessellation-adjacency
              :documentation "EQL hash-table: cell-id -> alist of (neighbor-id . weight).")
   (cell-areas :initarg :cell-areas :initform nil :reader tessellation-cell-areas
               :documentation "EQUAL hash-table: cell-id -> area, or NIL if
this tessellation was built without geometry data - see CELL-AREA.")
   (edge-lengths :initarg :edge-lengths :initform nil :reader tessellation-edge-lengths
                 :documentation "EQUAL hash-table: cell-id -> alist of
(neighbor-id . length), or NIL if built without geometry data - see EDGE-LENGTH.")
   (face-distances :initarg :face-distances :initform nil :reader tessellation-face-distances
                   :documentation "EQUAL hash-table: cell-id -> alist of
(neighbor-id . distance), or NIL if built without geometry data - see
FACE-DISTANCE and FACE-DISTANCES-FROM-POSITIONS.")
   (cell-positions :initarg :cell-positions :initform nil :reader tessellation-cell-positions
                   :documentation "EQUAL hash-table: cell-id -> value point,
an (x . y) cons of double-floats in 2D or a double-float vector #(x y z) in
3D, all of one kind; or NIL if built without geometry data - see
CELL-POSITION, CELL-POINT and SPATIAL-DIMENSION.")
   (boundary-faces :initarg :boundary-faces :initform nil :reader tessellation-boundary-faces
                   :documentation "Alist side -> list of (cell-id length
distance), or NIL if built without boundary geometry - see BOUNDARY-FACES.")
   (cell-centroids :initarg :cell-centroids :initform nil :reader tessellation-cell-centroids
                   :documentation "EQUAL hash-table: cell-id -> the centroid
of the cell's region as a double-float coordinate vector, or NIL if the
builder records none - see CELL-CENTROID.")
   (reading-point :initarg :reading-point :initform :value-point :reader tessellation-reading-point
                  :documentation ":VALUE-POINT or :CENTROID: where
CELL-READING-POINT reads each cell.")))

(defun make-hash-graph-tessellation (adjacency &key cell-areas edge-lengths face-distances
                                                    cell-positions boundary-faces cell-centroids
                                                    (reading-point :value-point))
  "Return a HASH-GRAPH-TESSELLATION over ADJACENCY. CELL-AREAS,
EDGE-LENGTHS, FACE-DISTANCES and CELL-POSITIONS are optional - omit them (as
every topological-only caller does) to get a tessellation that still
supports every topological operation (NEIGHBORS-OF, EDGE-WEIGHT, front
propagation, Dijkstra), just not the finite-volume geometry. Builders
derive FACE-DISTANCES from CELL-POSITIONS (FACE-DISTANCES-FROM-POSITIONS),
so the two agree by construction. BOUNDARY-FACES is an alist side -> list
of (cell-id length distance) (see the generic function BOUNDARY-FACES).
CELL-CENTROIDS, optional, is a hash-table cell-id -> centroid (see
CELL-CENTROID). READING-POINT is :VALUE-POINT (default) or :CENTROID, which
needs CELL-CENTROIDS (see CELL-READING-POINT)."
  (unless (member reading-point '(:value-point :centroid))
    (error "MAKE-HASH-GRAPH-TESSELLATION: unknown reading point ~s" reading-point))
  (when (and (eq reading-point :centroid) (null cell-centroids))
    (error "MAKE-HASH-GRAPH-TESSELLATION: reading at centroids needs the cell centroids"))
  (make-instance 'hash-graph-tessellation
                 :adjacency adjacency :cell-areas cell-areas :edge-lengths edge-lengths
                 :face-distances face-distances :cell-positions cell-positions
                 :boundary-faces boundary-faces :cell-centroids cell-centroids
                 :reading-point reading-point))

(defun make-fv-tessellation (adjacency &key cell-areas edge-lengths cell-positions
                                            boundary-faces cell-centroids
                                            (reading-point :value-point))
  "Return a HASH-GRAPH-TESSELLATION over ADJACENCY with full finite-volume
geometry: CELL-AREAS, EDGE-LENGTHS, CELL-POSITIONS and (optionally)
BOUNDARY-FACES, CELL-CENTROIDS and READING-POINT as given, and
FACE-DISTANCES derived from CELL-POSITIONS (FACE-DISTANCES-FROM-POSITIONS). Every grid builder goes through here, so
FACE-DISTANCE and CELL-POSITION cannot disagree. Signals an error if
CELL-POSITIONS mixes 2D conses and coordinate vectors, or vectors of
different lengths (POSITIONS-DIMENSION)."
  (when cell-positions
    (positions-dimension cell-positions))
  (make-hash-graph-tessellation
   adjacency :cell-areas cell-areas :edge-lengths edge-lengths
             :cell-positions cell-positions :boundary-faces boundary-faces
             :cell-centroids cell-centroids :reading-point reading-point
             :face-distances (face-distances-from-positions
                              adjacency (lambda (id) (gethash id cell-positions)))))

(defmethod cell-ids ((tess hash-graph-tessellation))
  (loop for id being the hash-keys of (tessellation-adjacency tess) collect id))

(defmethod neighbors-of ((tess hash-graph-tessellation) cell-id)
  (mapcar #'car (gethash cell-id (tessellation-adjacency tess))))

(defmethod cell-count ((tess hash-graph-tessellation))
  (hash-table-count (tessellation-adjacency tess)))

(defmethod edge-weight ((tess hash-graph-tessellation) a b)
  (cdr (assoc b (gethash a (tessellation-adjacency tess)) :test 'equal)))

(defmethod cell-area ((tess hash-graph-tessellation) cell-id)
  (let ((areas (tessellation-cell-areas tess)))
    (unless areas
      (error "CELL-AREA: this tessellation was built without geometry data - ~
it can only be used for topological diffusion (front-propagation, Dijkstra), ~
not the mechanistic reaction-diffusion engine."))
    (multiple-value-bind (area foundp) (gethash cell-id areas)
      (unless foundp
        (error "CELL-AREA: no area recorded for cell ~s" cell-id))
      area)))

(defmethod edge-length ((tess hash-graph-tessellation) a b)
  (let ((lengths (tessellation-edge-lengths tess)))
    (unless lengths
      (error "EDGE-LENGTH: this tessellation was built without geometry data - ~
it can only be used for topological diffusion (front-propagation, Dijkstra), ~
not the mechanistic reaction-diffusion engine."))
    ;; No entry for this specific pair, even though the table itself
    ;; exists, is a legitimate zero, not a gap: BUILD-ADJACENCY's
    ;; 8-connected adjacency detection (see voronoi-ca.lisp) counts two
    ;; only-diagonally-touching cells as neighbors (needed for the
    ;; isotropy-averaging growth rule), but they share a single corner
    ;; point, not a boundary - zero shared length, correctly zero flux.
    (let ((entry (assoc b (gethash a lengths) :test 'equal)))
      (if entry (cdr entry) 0.0d0))))

(defmethod face-distance ((tess hash-graph-tessellation) a b)
  (let ((distances (tessellation-face-distances tess)))
    (unless distances
      (error "FACE-DISTANCE: this tessellation was built without geometry data - ~
it can only be used for topological diffusion (front-propagation, Dijkstra), ~
not the mechanistic reaction-diffusion engine."))
    ;; Unlike EDGE-LENGTH, a missing pair is never a legitimate value: every
    ;; pair of neighbours has two value points some positive distance apart.
    (let ((entry (assoc b (gethash a distances) :test 'equal)))
      (unless entry
        (error "FACE-DISTANCE: no distance recorded between cells ~s and ~s" a b))
      (cdr entry))))

(defun stored-cell-point (tess cell-id caller)
  "Return the value point TESS stores for CELL-ID, as stored: an (x . y)
cons in 2D or a coordinate vector in 3D. Signals an error naming CALLER if
TESS has no value points or none for CELL-ID."
  (let ((positions (tessellation-cell-positions tess)))
    (unless positions
      (error "~a: this tessellation was built without geometry data." caller))
    (multiple-value-bind (point foundp) (gethash cell-id positions)
      (unless foundp
        (error "~a: no position recorded for cell ~s" caller cell-id))
      point)))

(defmethod cell-position ((tess hash-graph-tessellation) cell-id)
  (let ((point (stored-cell-point tess cell-id "CELL-POSITION")))
    (unless (consp point)
      (error "CELL-POSITION: cell ~s has a ~dD value point; use CELL-POINT."
             cell-id (length point)))
    point))

(defmethod cell-point ((tess hash-graph-tessellation) cell-id)
  (let ((point (stored-cell-point tess cell-id "CELL-POINT")))
    (if (consp point)
        (make-array 2 :element-type 'double-float
                      :initial-contents (list (car point) (cdr point)))
        (copy-seq point))))

(defmethod cell-centroid ((tess hash-graph-tessellation) cell-id)
  (let ((centroids (tessellation-cell-centroids tess)))
    (when centroids
      (multiple-value-bind (point foundp) (gethash cell-id centroids)
        (unless foundp
          (error "CELL-CENTROID: no centroid recorded for cell ~s" cell-id))
        (copy-seq point)))))

(defun point-dimension (point)
  "Return the number of coordinates of POINT: 2 for an (x . y) cons, the
length of a coordinate vector."
  (if (consp point) 2 (length point)))

(defun positions-dimension (positions)
  "Return the number of coordinates (2 or 3) shared by every value point in
the hash-table POSITIONS. Signals an error if POSITIONS is empty, mixes
\(x . y) conses with coordinate vectors, mixes vector lengths, or holds
vectors that are neither 2 nor 3 long."
  (let ((kinds (remove-duplicates
                (loop for point being the hash-values of positions
                      collect (if (consp point) :cons (length point))))))
    (cond ((null kinds)
           (error "POSITIONS-DIMENSION: no value points."))
          ((rest kinds)
           (error "POSITIONS-DIMENSION: value points of mixed kinds ~s (conses are :CONS, vectors their length)."
                  kinds))
          ((eq (first kinds) :cons) 2)
          ((member (first kinds) '(2 3)) (first kinds))
          (t (error "POSITIONS-DIMENSION: value points have ~d coordinates; expected 2 or 3."
                    (first kinds))))))

(defmethod spatial-dimension ((tess hash-graph-tessellation))
  (let ((positions (tessellation-cell-positions tess)))
    (unless (and positions (plusp (hash-table-count positions)))
      (error "SPATIAL-DIMENSION: this tessellation was built without value points."))
    (block first-point
      (maphash (lambda (id point)
                 (declare (ignore id))
                 (return-from first-point (point-dimension point)))
               positions))))

(defmethod boundary-faces ((tess hash-graph-tessellation) side)
  (side-axis side)                      ; signals for an unknown side
  (let ((faces (tessellation-boundary-faces tess)))
    (unless faces
      (error "BOUNDARY-FACES: this tessellation was built without boundary geometry."))
    (let ((entry (assoc side faces)))
      (unless entry
        (error "BOUNDARY-FACES: this tessellation has no ~s side~@[ (it is ~dD)~]."
               side (ignore-errors (spatial-dimension tess))))
      (cdr entry))))

(defun well-mixed-tessellation (&key (area 1d0) (id "cell"))
  "Return a finite-volume tessellation of one cell ID of AREA, at the
origin, with no faces: a well-mixed compartment, so a world over it runs
reactions alone - e.g. a spatially uniform population, which has no
gradients."
  (let ((adjacency (make-hash-table :test 'equal))
        (areas (make-hash-table :test 'equal)))
    (ensure-cell! adjacency id)
    (setf (gethash id areas) (float area 1d0))
    (make-fv-tessellation adjacency :cell-areas areas :edge-lengths (make-hash-table :test 'equal)
                                    :cell-positions (positions-table (list id)
                                                                     (constantly '(0 . 0))))))

(defun nearest-cell (tessellation point)
  "Return the id of the cell of TESSELLATION whose CELL-POSITION is closest
to POINT (x . y). On a nearest-seed Voronoi grid this is the cell that
contains POINT; on other tessellations it is the cell whose value point is
nearest. Used to place sources. Ties go to the first cell in CELL-IDS order."
  (let ((ids (cell-ids tessellation)))
    (reduce (lambda (best id)
              (if (< (point-distance point (cell-position tessellation id))
                     (point-distance point (cell-position tessellation best)))
                  id best))
            (rest ids) :initial-value (first ids))))

(defun double-float-point (point)
  "Return POINT with every coordinate converted to a double-float: a fresh
\(x . y) cons for a cons, a fresh (SIMPLE-ARRAY DOUBLE-FLOAT (*)) for a
coordinate vector."
  (if (consp point)
      (cons (float (car point) 1.0d0) (float (cdr point) 1.0d0))
      (map '(simple-array double-float (*)) (lambda (c) (float c 1.0d0)) point)))

(defun positions-table (ids position-of)
  "Return a fresh EQUAL hash-table cell-id -> value point for every id in
IDS, each point from (FUNCALL POSITION-OF id) converted to double-floats
\(DOUBLE-FLOAT-POINT): an (x . y) cons stays a cons, a coordinate vector
such as #(x y z) becomes a double-float vector."
  (let ((table (make-hash-table :test 'equal :size (length ids))))
    (dolist (id ids table)
      (setf (gethash id table) (double-float-point (funcall position-of id))))))

(defun point-distance (p0 p1)
  "Return the Euclidean distance between points P0 and P1 as a
double-float: both (x . y) conses, or both coordinate vectors of the same
length (2D or 3D). Integer coordinates are converted first, so the square
root is never taken in single precision. Signals an error for a cons and a
vector, or vectors of different lengths."
  (cond ((and (consp p0) (consp p1))
         (let ((dx (float (- (car p1) (car p0)) 1.0d0))
               (dy (float (- (cdr p1) (cdr p0)) 1.0d0)))
           (sqrt (+ (* dx dx) (* dy dy)))))
        ((and (vectorp p0) (vectorp p1) (= (length p0) (length p1)))
         (loop with sum of-type double-float = 0d0
               for a across p0
               for b across p1
               do (let ((d (float (- b a) 1.0d0)))
                    (incf sum (* d d)))
               finally (return (sqrt sum))))
        (t (error "POINT-DISTANCE: ~s and ~s are not two points of the same kind and dimension."
                  p0 p1))))

;;; Points of either dimension (PLAN.md, Phase 6, step 2). A value point is
;;; an (x . y) cons in 2D and a coordinate vector #(x y z) in 3D; y is the
;;; depth axis in both, growing downward. Code that must work in either
;;; dimension reads coordinates by axis and moves points through sides.

(defun point-coordinate (point axis)
  "Return coordinate AXIS (0 = x, 1 = y, 2 = z) of POINT, an (x . y) cons
or a coordinate vector. Signals an error for an axis POINT does not have."
  (if (consp point)
      (case axis
        (0 (car point))
        (1 (cdr point))
        (t (error "POINT-COORDINATE: a 2D point ~s has no axis ~s" point axis)))
      (if (and (integerp axis) (< -1 axis (length point)))
          (aref point axis)
          (error "POINT-COORDINATE: the point ~s has no axis ~s" point axis))))

(defun side-axis (side)
  "Return (values axis sign) of the outer boundary SIDE: the axis it is
normal to (0 = x, 1 = y, 2 = z) and the sign of its outward normal along
that axis. y grows downward, so :TOP is (1, -1). Signals an error for an
unknown SIDE."
  (case side
    (:left (values 0 -1)) (:right (values 0 1))
    (:top (values 1 -1)) (:bottom (values 1 1))
    (:front (values 2 -1)) (:back (values 2 1))
    (t (error "unknown boundary side ~s (expected :TOP, :BOTTOM, :LEFT, :RIGHT, :FRONT or :BACK)"
              side))))

(defun boundary-point (point side distance)
  "Return a fresh point of POINT's kind, DISTANCE from POINT outward across
the boundary SIDE (y down: :TOP is toward smaller y, :FRONT toward smaller
z): where a boundary face lies, given its cell's value point and
BOUNDARY-FACES distance. Signals an error for a side POINT's dimension does
not have."
  (multiple-value-bind (axis sign) (side-axis side)
    (flet ((moved (c) (if (minusp sign) (- c distance) (+ c distance))))
      (if (consp point)
          (case axis
            (0 (cons (moved (car point)) (cdr point)))
            (1 (cons (car point) (moved (cdr point))))
            (t (error "BOUNDARY-POINT: a 2D point ~s has no side ~s" point side)))
          (let ((moved-point (copy-seq point)))
            (setf (aref moved-point axis) (moved (point-coordinate point axis)))
            moved-point)))))

(defun cell-value-point (tessellation cell-id)
  "Return the point at which CELL-ID holds its value, in TESSELLATION's own
kind: (x . y) in 2D, as CELL-POSITION gives it, and a fresh #(x y z) in
3D, as CELL-POINT gives it. For code that works in either dimension and
hands points to functions written for that dimension - elevations,
boundary profiles, initial fields - so 2D runs see exactly the points they
always have."
  (if (= 3 (spatial-dimension tessellation))
      (cell-point tessellation cell-id)
      (cell-position tessellation cell-id)))

(defmethod cell-reading-point ((tess hash-graph-tessellation) cell-id)
  (if (eq (tessellation-reading-point tess) :centroid)
      (cell-centroid tess cell-id)
      (cell-value-point tess cell-id)))

(defun face-distances-from-positions (adjacency position-of)
  "Return a fresh EQUAL hash-table cell-id -> alist of (neighbor-id .
distance), with one symmetric entry for every adjacent pair in ADJACENCY.
The distance is POINT-DISTANCE between (FUNCALL POSITION-OF a) and
\(FUNCALL POSITION-OF b) - the points where the two cells hold their
values. Signals an error if two adjacent cells share a position, because a
zero distance would make the two-point flux infinite."
  (let ((distances (make-hash-table :test 'equal)))
    (maphash (lambda (a neighbors)
               (ensure-cell! distances a)
               (dolist (b (mapcar #'car neighbors))
                 (let ((d (point-distance (funcall position-of a) (funcall position-of b))))
                   (unless (plusp d)
                     (error "FACE-DISTANCES-FROM-POSITIONS: adjacent cells ~s and ~s ~
share the position ~s" a b (funcall position-of a)))
                   (add-edge! distances a b d))))
             adjacency)
    distances))

;;; Shared by every tessellation builder, so an edge is never accidentally
;;; recorded in only one direction.

(defun ensure-cell! (adjacency id)
  "Make sure ID has a (possibly empty) entry in ADJACENCY."
  (unless (nth-value 1 (gethash id adjacency))
    (setf (gethash id adjacency) '())))

(defun add-edge! (adjacency a b weight)
  "Record a two-way edge between A and B with WEIGHT in ADJACENCY (a
hash-table id -> alist of (neighbor-id . weight)). Idempotent - calling it
again for a pair that's already connected does nothing.

Cell ids are integers for CA-grown tessellations but strings for GIS ones
(taken straight from GeoJSON feature properties), so every comparison here
is :TEST 'EQUAL, never the default EQL - EQL happens to work for integers
but silently fails to match two distinct string objects with the same
characters, which is exactly the shape of bug a caller doing
\(compute-weighted-arrival-times tess (list \"some-id\")\) with a freshly
constructed string would hit. ADJACENCY itself must also be built with
:TEST 'EQUAL for the same reason - see voronoi-ca.lisp/gis-tessellation.lisp."
  (ensure-cell! adjacency a)
  (ensure-cell! adjacency b)
  (unless (assoc b (gethash a adjacency) :test 'equal)
    (push (cons b weight) (gethash a adjacency)))
  (unless (assoc a (gethash b adjacency) :test 'equal)
    (push (cons a weight) (gethash b adjacency))))

(defun set-edge-length! (edge-lengths a b length)
  "Record a two-way edge LENGTH between A and B in EDGE-LENGTHS (same shape
ADD-EDGE! uses: id -> alist of (neighbor-id . length)). Unlike ADD-EDGE!,
repeat calls for an already-recorded pair ADD to the length rather than
being a no-op - both builders call this once per unit of shared boundary
they find (once per 4-connected pixel pair for the CA grid, once per shared
polygon edge for GIS regions), so a pair touching along more than one
stretch of boundary gets its true total contact length, not just the first
piece found."
  (ensure-cell! edge-lengths a)
  (ensure-cell! edge-lengths b)
  (let ((entry-ab (assoc b (gethash a edge-lengths) :test 'equal)))
    (if entry-ab
        (incf (cdr entry-ab) length)
        (push (cons b length) (gethash a edge-lengths))))
  (let ((entry-ba (assoc a (gethash b edge-lengths) :test 'equal)))
    (if entry-ba
        (incf (cdr entry-ba) length)
        (push (cons a length) (gethash b edge-lengths)))))

;;; A dense 0..N-1 index over a tessellation's cells, in whatever order
;;; CELL-IDS returns them. The mechanistic engine (mechanistic-world.lisp,
;;; mechanistic-step.lisp) stores per-tick state as plain
;;; (ARRAY DOUBLE-FLOAT (n-cells n-species)) arrays keyed by this index,
;;; rather than a hash-table per tick - needed for PMAP-CELL-RANGE! (see
;;; parallel.lisp) to split the cell range into contiguous chunks across
;;; worker threads.

(defstruct (cell-index (:constructor %make-cell-index))
  ids        ; (simple-vector n) - index -> cell-id
  id->index) ; EQUAL hash-table: cell-id -> index

(defun make-cell-index (tessellation)
  (let* ((ids (coerce (cell-ids tessellation) 'simple-vector))
         (id->index (make-hash-table :test 'equal :size (length ids))))
    (loop for i from 0 below (length ids)
          do (setf (gethash (aref ids i) id->index) i))
    (%make-cell-index :ids ids :id->index id->index)))

(defun cell-index-count (cell-index)
  (length (cell-index-ids cell-index)))

(defun index->cell-id (cell-index i)
  (aref (cell-index-ids cell-index) i))

(defun cell-id->index (cell-index id)
  (or (gethash id (cell-index-id->index cell-index))
      (error "CELL-ID->INDEX: ~s is not a cell in this CELL-INDEX" id)))
