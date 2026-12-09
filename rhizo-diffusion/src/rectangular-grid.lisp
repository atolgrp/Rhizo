(in-package :rhizo-diffusion)

;;; Structured finite-volume grids: rectangles in 2D (PLAN.md, Phase 5) and
;;; cuboids in 3D (Phase 6, step 2).
;;;
;;; The Richards benchmark of Celia, Bouloutas & Zarba (1990) is a 1D
;;; vertical column; a grid one cell wide is that column, and the same
;;; builder gives structured 2D and 3D grids. Cells are numbered with x
;;; fastest (id = i + NX (j + NY k)), hold their values at their centres,
;;; and y grows downward, as on the pixel grids, so row 0 is the :TOP; in
;;; 3D, layer 0 (smallest z) is the :FRONT. On a rectangle or cuboid the
;;; face between two neighbours is perpendicular to the segment between
;;; their centres, so the two-point flux is consistent, as on a Voronoi
;;; grid. In 3D, CELL-AREA is the volume and EDGE-LENGTH the face area.

(defparameter *structured-grid-sides* '(:top :bottom :left :right :front :back)
  "The outer sides of a structured grid, in the order its boundary faces are
recorded; a 2D grid has the first four.")

(defun grid-indices (id counts)
  "Return the list of per-axis indices (i j) or (i j k) of cell ID on a
structured grid with COUNTS cells per axis, x fastest."
  (loop for count in counts
        for rest = id then quotient
        for (quotient index) = (multiple-value-list (floor rest count))
        collect index))

(defun structured-tessellation (counts spacings)
  "Return the finite-volume HASH-GRAPH-TESSELLATION of a structured grid
with COUNTS cells per axis, (nx ny) or (nx ny nz), of sizes SPACINGS, (dx
dy) or (dx dy dz): cell i + nx (j + ny k) centred at ((i + 1/2) dx, (j +
1/2) dy[, (k + 1/2) dz]) - an (x . y) cons in 2D, a vector in 3D - with
CELL-AREA the product of the spacings, the face between neighbours along an
axis the product of the other spacings, and BOUNDARY-FACES on every side
\(distance half the spacing normal to it). EDGE-WEIGHT is the centre-to-centre
distance. Signals an error unless every count is a positive integer."
  (unless (and (member (length counts) '(2 3)) (= (length counts) (length spacings))
               (every (lambda (n) (typep n '(integer 1))) counts))
    (error "STRUCTURED-TESSELLATION: need 2 or 3 positive cell counts with as many spacings, not ~s and ~s"
           counts spacings))
  (let* ((spacings (mapcar (lambda (s) (float s 1d0)) spacings))
         (dimension (length counts))
         (strides (loop for count in counts for stride = 1 then (* stride previous)
                        for previous = count collect stride))
         (volume (reduce #'* spacings))
         (face-areas (loop for axis below dimension
                           collect (reduce #'* (loop for s in spacings for a from 0
                                                     unless (= a axis) collect s))))
         (ids (alexandria:iota (reduce #'* counts)))
         (position-of (lambda (id)
                        (let ((centre (mapcar (lambda (index spacing) (* (+ index 0.5d0) spacing))
                                              (grid-indices id counts) spacings)))
                          (if (= dimension 2)
                              (cons (first centre) (second centre))
                              (coerce centre 'vector)))))
         (adjacency (make-hash-table :test 'equal))
         (areas (make-hash-table :test 'equal))
         (edge-lengths (make-hash-table :test 'equal)))
    (dolist (id ids)
      (ensure-cell! adjacency id)
      (setf (gethash id areas) volume)
      (loop for index in (grid-indices id counts)
            for count in counts for stride in strides
            for spacing in spacings for face-area in face-areas
            when (< (1+ index) count)
              do (add-edge! adjacency id (+ id stride) spacing)
                 (set-edge-length! edge-lengths id (+ id stride) face-area)))
    (make-fv-tessellation
     adjacency :cell-areas areas :edge-lengths edge-lengths
               :cell-positions (positions-table ids position-of)
               :boundary-faces
               (loop for side in *structured-grid-sides*
                     for (axis sign) = (multiple-value-list (side-axis side))
                     when (< axis dimension)
                       collect (let ((edge (if (minusp sign) 0 (1- (nth axis counts))))
                                     (face-area (nth axis face-areas))
                                     (distance (* 0.5d0 (nth axis spacings))))
                                 (cons side (loop for id in ids
                                                  when (= edge (nth axis (grid-indices id counts)))
                                                    collect (list id face-area distance))))))))

(defun make-rectangular-tessellation (nx ny &key (dx 1d0) (dy 1d0))
  "Return the finite-volume HASH-GRAPH-TESSELLATION of NX x NY rectangular
cells of size DX x DY: cell j NX + i at ((i + 1/2) DX, (j + 1/2) DY), area
DX DY, faces of length DY between horizontal and DX between vertical
neighbours, and BOUNDARY-FACES on all four sides (distance DY/2 or DX/2).
EDGE-WEIGHT is the centre-to-centre distance."
  (structured-tessellation (list nx ny) (list dx dy)))

(defun make-box-tessellation (nx ny nz &key (dx 1d0) (dy 1d0) (dz 1d0))
  "Return the finite-volume HASH-GRAPH-TESSELLATION of NX x NY x NZ cuboid
cells of size DX x DY x DZ: cell i + NX (j + NY k) at the value point
#((i + 1/2) DX, (j + 1/2) DY, (k + 1/2) DZ), y the depth axis growing
downward; CELL-AREA the volume DX DY DZ; faces of area DY DZ, DX DZ and DX
DY between neighbours along x, y and z; and BOUNDARY-FACES on all six sides
\(:TOP and :BOTTOM normal to y, :LEFT and :RIGHT to x, :FRONT and :BACK to
z). EDGE-WEIGHT is the centre-to-centre distance."
  (structured-tessellation (list nx ny nz) (list dx dy dz)))
