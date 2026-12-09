(in-package :rhizo-diffusion.tests)
(in-suite rhizo-diffusion-suite)

;;; Rectangular grids and outer-boundary geometry (PLAN.md, Phase 5: the
;;; Richards benchmark is a 1D column, and flow needs boundary faces).

(test rectangular-tessellation-has-the-finite-volume-geometry
  ;; 3 columns x 2 rows of 2 x 1 cells; row-major ids, y grows downward
  (let ((tess (make-rectangular-tessellation 3 2 :dx 2d0 :dy 1d0)))
    (is (= 6 (cell-count tess)))
    (is (every (lambda (id) (= 2d0 (cell-area tess id))) (cell-ids tess)))
    (is (equal '(1d0 . 0.5d0) (cell-position tess 0)))
    (is (equal '(5d0 . 1.5d0) (cell-position tess 5)))
    (is (null (set-exclusive-or '(1 3) (neighbors-of tess 0))))
    (is (null (set-exclusive-or '(0 2 4) (neighbors-of tess 1))))
    (is (= 1d0 (edge-length tess 0 1)) "side-by-side cells share a vertical face of length dy")
    (is (= 2d0 (edge-length tess 0 3)) "stacked cells share a horizontal face of length dx")
    (is (= 2d0 (face-distance tess 0 1)))
    (is (= 1d0 (face-distance tess 0 3)))))

(test rectangular-boundary-faces-cover-each-side
  (let ((tess (make-rectangular-tessellation 3 2 :dx 2d0 :dy 1d0)))
    (is (equal '((0 2d0 0.5d0) (1 2d0 0.5d0) (2 2d0 0.5d0))
               (sort (copy-list (boundary-faces tess :top)) #'< :key #'first)))
    (is (equal '(3 4 5) (sort (mapcar #'first (boundary-faces tess :bottom)) #'<)))
    (is (equal '((0 1d0 1d0) (3 1d0 1d0))
               (sort (copy-list (boundary-faces tess :left)) #'< :key #'first)))
    (is (equal '(2 5) (sort (mapcar #'first (boundary-faces tess :right)) #'<)))
    (signals error (boundary-faces tess :front))))

(test column-tessellation-is-a-one-cell-wide-rectangular-grid
  (let ((tess (make-rectangular-tessellation 1 100 :dx 1d0 :dy 1d0)))
    (is (= 100 (cell-count tess)))
    (is (equal '((0 1d0 0.5d0)) (boundary-faces tess :top)))
    (is (equal '((99 1d0 0.5d0)) (boundary-faces tess :bottom)))
    (is (= 100 (length (boundary-faces tess :left))))))

(test every-cell-perimeter-is-accounted-for
  ;; interior face lengths plus boundary lengths add up to the perimeters
  (flet ((total-perimeter (tess)
           (+ (loop for id in (cell-ids tess)
                    sum (loop for nb in (neighbors-of tess id) sum (edge-length tess id nb)))
              (loop for side in '(:top :bottom :left :right)
                    sum (reduce #'+ (boundary-faces tess side) :key #'second)))))
    (let ((tess (make-rectangular-tessellation 4 3 :dx 1.5d0 :dy 0.5d0)))
      (is (< (abs (- (total-perimeter tess) (* 12 2 (+ 1.5d0 0.5d0)))) 1d-12)))))

(test nearest-seed-boundary-faces-follow-the-raster-edges
  (let* ((grid (make-nearest-seed-grid 60 40 30 :seed 7))
         (tess (voronoi-grid-tessellation grid))
         (ids (voronoi-grid-ids grid)))
    (flet ((side-length (side) (reduce #'+ (boundary-faces tess side) :key #'second)))
      (is (= 60d0 (side-length :top)))
      (is (= 60d0 (side-length :bottom)))
      (is (= 40d0 (side-length :left)))
      (is (= 40d0 (side-length :right))))
    (dolist (face (boundary-faces tess :top))
      (destructuring-bind (id length distance) face
        (is (= length (loop for x below 60 count (= id (aref ids x 0)))))
        (is (= distance (+ 0.5d0 (cdr (cell-position tess id))))
            "perpendicular distance from the seed to the edge y = -1/2")))
    (dolist (face (boundary-faces tess :right))
      (destructuring-bind (id length distance) face
        (declare (ignore length))
        (is (= distance (- 59.5d0 (car (cell-position tess id)))))))))

(test boundary-faces-need-recorded-geometry
  (signals error (boundary-faces (well-mixed-tessellation) :top)))

;;; 3D box grids (PLAN.md, Phase 6, step 2): cuboid cells, six boundary
;;; sides, y still the depth axis.

(test box-tessellation-has-the-finite-volume-geometry
  ;; 3 x 2 x 2 cells of 2 x 1 x 0.5; ids i + 3 (j + 2 k), y grows downward
  (let ((tess (make-box-tessellation 3 2 2 :dx 2d0 :dy 1d0 :dz 0.5d0)))
    (is (= 12 (cell-count tess)))
    (is (= 3 (spatial-dimension tess)))
    (is (every (lambda (id) (= 1d0 (cell-area tess id))) (cell-ids tess)) "CELL-AREA is the volume")
    (is (equalp #(1d0 0.5d0 0.25d0) (cell-point tess 0)))
    (is (equalp #(5d0 1.5d0 0.75d0) (cell-point tess 11)))
    (is (null (set-exclusive-or '(1 3 6) (neighbors-of tess 0))))
    (is (null (set-exclusive-or '(1 3 5 10) (neighbors-of tess 4))) "cell (1,1,0)")
    (is (= 0.5d0 (edge-length tess 0 1)) "x neighbours share a face of dy dz")
    (is (= 1d0 (edge-length tess 0 3)) "y neighbours share a face of dx dz")
    (is (= 2d0 (edge-length tess 0 6)) "z neighbours share a face of dx dy")
    (is (= 2d0 (face-distance tess 0 1)))
    (is (= 1d0 (face-distance tess 0 3)))
    (is (= 0.5d0 (face-distance tess 0 6)))
    (signals error (cell-position tess 0))))

(test box-boundary-faces-cover-all-six-sides
  (let ((tess (make-box-tessellation 3 2 2 :dx 2d0 :dy 1d0 :dz 0.5d0)))
    (flet ((side (name) (sort (copy-list (boundary-faces tess name)) #'< :key #'first)))
      (is (equal '((0 1d0 0.5d0) (1 1d0 0.5d0) (2 1d0 0.5d0) (6 1d0 0.5d0) (7 1d0 0.5d0) (8 1d0 0.5d0))
                 (side :top)))
      (is (equal '(3 4 5 9 10 11) (mapcar #'first (side :bottom))))
      (is (equal '((0 0.5d0 1d0) (3 0.5d0 1d0) (6 0.5d0 1d0) (9 0.5d0 1d0)) (side :left)))
      (is (equal '(2 5 8 11) (mapcar #'first (side :right))))
      (is (equal '((0 2d0 0.25d0) (1 2d0 0.25d0) (2 2d0 0.25d0) (3 2d0 0.25d0) (4 2d0 0.25d0) (5 2d0 0.25d0))
                 (side :front)))
      (is (equal '(6 7 8 9 10 11) (mapcar #'first (side :back)))))
    (signals error (boundary-faces tess :up))))

(test every-cell-surface-is-accounted-for-in-a-box
  ;; interior face areas plus boundary areas add up to the cells' surfaces
  (let* ((dx 1.5d0) (dy 0.5d0) (dz 0.25d0)
         (tess (make-box-tessellation 4 3 2 :dx dx :dy dy :dz dz))
         (total (+ (loop for id in (cell-ids tess)
                         sum (loop for nb in (neighbors-of tess id) sum (edge-length tess id nb)))
                   (loop for side in '(:top :bottom :left :right :front :back)
                         sum (reduce #'+ (boundary-faces tess side) :key #'second)))))
    (is (< (abs (- total (* 24 2 (+ (* dx dy) (* dy dz) (* dx dz))))) 1d-12))))

(test a-box-one-cell-deep-has-the-flux-geometry-of-its-rectangle
  ;; with dz = 1 every volume, face area and distance equals the 2D grid's
  (let ((box (make-box-tessellation 4 3 1 :dx 1.5d0 :dy 0.5d0 :dz 1d0))
        (rect (make-rectangular-tessellation 4 3 :dx 1.5d0 :dy 0.5d0)))
    (is (equal (cell-ids rect) (cell-ids box)))
    (dolist (id (cell-ids rect))
      (is (= (cell-area rect id) (cell-area box id)))
      (is (null (set-exclusive-or (neighbors-of rect id) (neighbors-of box id))))
      (dolist (nb (neighbors-of rect id))
        (is (= (edge-length rect id nb) (edge-length box id nb)))
        (is (= (face-distance rect id nb) (face-distance box id nb)))))
    (dolist (side '(:top :bottom :left :right))
      (is (equal (boundary-faces rect side) (boundary-faces box side))))))

(test box-grids-need-at-least-one-cell-per-axis
  (signals error (make-box-tessellation 0 2 2))
  (signals error (make-box-tessellation 2 2 -1))
  (signals error (make-rectangular-tessellation 3 0)))

(test diffusion-along-z-in-a-box-matches-diffusion-along-x-in-a-rectangle
  ;; a 1 x 1 x 12 column of unit-section cells against a 12 x 1 row: the
  ;; same volumes, face areas and distances, so the same concentrations,
  ;; and the :front/:back sides are no-flux like :left/:right
  (let* ((n 12) (h 0.25d0)
         (initial (lambda (id) `((:a . ,(if (< id 4) (+ 1d0 id) 0d0)) (:fixed . 1d0))))
         (column (one-species-world (make-box-tessellation 1 1 n :dx 1d0 :dy 1d0 :dz h)
                                    :diffusivity 0.01d0 :dt 0.5d0 :initial initial))
         (row (one-species-world (make-rectangular-tessellation n 1 :dx h :dy 1d0)
                                 :diffusivity 0.01d0 :dt 0.5d0 :initial initial))
         (before (species-mass column :a)))
    (run-mechanistic! column 40)
    (run-mechanistic! row 40)
    (is (< (loop for id below n
                 maximize (abs (- (aref (mechanistic-world-state column) (index-of column id) 0)
                                  (aref (mechanistic-world-state row) (index-of row id) 0))))
           1d-14))
    (is (> (aref (mechanistic-world-state column) (index-of column (1- n)) 0) 1d-6) "it spread to the back")
    (is (< (abs (- (species-mass column :a) before)) (* 1d-14 before)) "mass conserved")))
