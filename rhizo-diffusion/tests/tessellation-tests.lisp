(in-package :rhizo-diffusion.tests)
(in-suite rhizo-diffusion-suite)

(defun tiny-square-adjacency ()
  "A hand-built 2x2 ring: 0-1-2-3-0, with distinct weights so EDGE-WEIGHT
can be checked precisely. Small enough to check everything by hand."
  (let ((adjacency (make-hash-table :test 'eql)))
    (add-edge! adjacency 0 1 1.0d0)
    (add-edge! adjacency 1 2 2.0d0)
    (add-edge! adjacency 2 3 3.0d0)
    (add-edge! adjacency 3 0 4.0d0)
    adjacency))

(test hash-graph-tessellation-basic-protocol
  (let ((tess (make-hash-graph-tessellation (tiny-square-adjacency))))
    (is (= 4 (cell-count tess)))
    (is (set-equal '(0 1 2 3) (cell-ids tess)))
    (is (set-equal '(1 3) (neighbors-of tess 0)))
    (is (set-equal '(0 2) (neighbors-of tess 1)))))

(test hash-graph-tessellation-edge-weight
  (let ((tess (make-hash-graph-tessellation (tiny-square-adjacency))))
    (is (= 1.0d0 (edge-weight tess 0 1)))
    (is (= 1.0d0 (edge-weight tess 1 0))) ; symmetric
    (is (= 3.0d0 (edge-weight tess 2 3)))
    (is (= 4.0d0 (edge-weight tess 3 0)))))

(test add-edge!-is-idempotent
  (let ((adjacency (make-hash-table :test 'eql)))
    (add-edge! adjacency 0 1 5.0d0)
    (add-edge! adjacency 0 1 999.0d0) ; must not overwrite or duplicate
    (add-edge! adjacency 1 0 999.0d0)
    (is (= 1 (length (gethash 0 adjacency))))
    (is (= 1 (length (gethash 1 adjacency))))
    (is (= 5.0d0 (cdr (assoc 1 (gethash 0 adjacency)))))))

(test set-edge-length!-accumulates-across-calls
  ;; Unlike ADD-EDGE!, repeat calls for an already-recorded pair ADD to the
  ;; length - needed for both real callers: the CA grid calls it once per
  ;; shared 4-connected pixel pair, and a pair of GIS regions touching along
  ;; more than one boundary stretch should get the true total.
  (let ((edge-lengths (make-hash-table :test 'equal)))
    (set-edge-length! edge-lengths 0 1 1.0d0)
    (set-edge-length! edge-lengths 0 1 1.0d0)
    (set-edge-length! edge-lengths 1 0 1.0d0)
    (is (= 3.0d0 (cdr (assoc 1 (gethash 0 edge-lengths)))))
    (is (= 3.0d0 (cdr (assoc 0 (gethash 1 edge-lengths))))))) ; symmetric

(test hash-graph-tessellation-without-geometry-signals-clear-errors
  ;; A tessellation built without CELL-AREAS/EDGE-LENGTHS - every topological
  ;; fixture in this file, and every caller before the mechanistic engine
  ;; needed real geometry - must fail loudly if CELL-AREA/EDGE-LENGTH are
  ;; called on it, not silently return some default that would hide a real
  ;; gap. Same "fail loud, not quiet" call already made for
  ;; LINEAR-REGRESSION's zero-variance case.
  (let ((tess (make-hash-graph-tessellation (tiny-square-adjacency))))
    (signals error (cell-area tess 0))
    (signals error (edge-length tess 0 1))
    (signals error (face-distance tess 0 1))))

(defun tiny-square-positions (id)
  "Corners of a 3 x 4 rectangle for the 0-1-2-3 ring: sides 3 and 4."
  (ecase id (0 '(0 . 0)) (1 '(3 . 0)) (2 '(3 . 4)) (3 '(0 . 4))))

(test point-distance-is-double-precision-for-integer-points
  ;; Pixel seeds are integer conses; SQRT of an integer would otherwise be
  ;; a single-float, losing about 8 digits before any flux is computed.
  (is (eql 5.0d0 (point-distance '(0 . 0) '(3 . 4))))
  (is (typep (point-distance '(0 . 0) '(1 . 1)) 'double-float))
  (is (= (sqrt 2.0d0) (point-distance '(0 . 0) '(1 . 1)))))

(test face-distances-from-positions-is-symmetric-euclidean
  (let ((distances (face-distances-from-positions (tiny-square-adjacency)
                                                  #'tiny-square-positions)))
    (flet ((d (a b) (cdr (assoc b (gethash a distances)))))
      (is (= 3.0d0 (d 0 1) (d 1 0)))
      (is (= 4.0d0 (d 1 2) (d 2 1)))
      (is (= 3.0d0 (d 2 3) (d 3 2)))
      (is (= 4.0d0 (d 3 0) (d 0 3)))
      (is (null (d 0 2)) "only adjacent pairs get a distance")
      (is (= 2 (length (gethash 0 distances))) "no duplicate entries"))))

(test face-distances-from-positions-rejects-coincident-positions
  (signals error (face-distances-from-positions (tiny-square-adjacency)
                                                (lambda (id) (declare (ignore id)) '(1 . 1)))))

(test face-distance-is-independent-of-edge-weight
  ;; The point of FACE-DISTANCE: the ring's EDGE-WEIGHTs are 1, 2, 3, 4,
  ;; but its face distances come from the rectangle's corners.
  (let ((tess (make-hash-graph-tessellation
               (tiny-square-adjacency)
               :face-distances (face-distances-from-positions (tiny-square-adjacency)
                                                              #'tiny-square-positions))))
    (is (= 1.0d0 (edge-weight tess 0 1)))
    (is (= 3.0d0 (face-distance tess 0 1)))
    (is (= 2.0d0 (edge-weight tess 1 2)))
    (is (= 4.0d0 (face-distance tess 1 2)))
    (is (= 4.0d0 (face-distance tess 2 1)))
    (signals error (face-distance tess 0 2) "non-adjacent pair has no face distance")))

(test hash-graph-tessellation-with-geometry
  (let ((tess (make-hash-graph-tessellation
               (tiny-square-adjacency)
               :cell-areas (alexandria:alist-hash-table '((0 . 5.0d0) (1 . 6.0d0)) :test 'equal)
               :edge-lengths (let ((h (make-hash-table :test 'equal)))
                               (set-edge-length! h 0 1 2.5d0)
                               h))))
    (is (= 5.0d0 (cell-area tess 0)))
    (is (= 6.0d0 (cell-area tess 1)))
    (is (= 2.5d0 (edge-length tess 0 1)))
    (is (= 2.5d0 (edge-length tess 1 0)))))

(test cell-index-basic
  (let* ((tess (make-hash-graph-tessellation (tiny-square-adjacency)))
         (index (make-cell-index tess)))
    (is (= 4 (cell-index-count index)))
    (is (set-equal '(0 1 2 3) (loop for i from 0 below 4 collect (index->cell-id index i))))
    (dotimes (i 4)
      (is (= i (cell-id->index index (index->cell-id index i)))))
    (signals error (cell-id->index index 999))))

(test ca-voronoi-grid-geometry-basic
  ;; width=3, height=1, n-points=3: every pixel is its own seed point, so
  ;; growth does nothing and the result is fully deterministic regardless of
  ;; random seed - three unit-area cells in a row, each pair of horizontal
  ;; neighbors sharing exactly one unit of boundary.
  (let* ((grid (make-voronoi-grid 3 1 3 :seed 1))
         (tess (voronoi-grid-tessellation grid))
         (ids (cell-ids tess)))
    (is (= 3 (length ids)))
    (is (= 3.0d0 (reduce #'+ (mapcar (lambda (id) (cell-area tess id)) ids))))
    (let ((pairs (remove-duplicates
                  (loop for a in ids append (loop for b in (neighbors-of tess a) collect (sort (list a b) #'<)))
                  :test #'equal)))
      (is (= 2 (length pairs)) "a 1x3 row of singleton cells should have exactly 2 adjacent pairs")
      (dolist (pair pairs)
        (is (= 1.0d0 (edge-length tess (first pair) (second pair))))
        (is (= 1.0d0 (edge-length tess (second pair) (first pair))))
        ;; every pixel is its own seed, so neighbouring seeds are 1 apart
        (is (= 1.0d0 (face-distance tess (first pair) (second pair))))))))

(test ca-voronoi-grid-keeps-uniform-edge-weight-and-gets-seed-distances
  ;; The CA-grown builder's EDGE-WEIGHT must stay 1.0 everywhere so the
  ;; isotropy study reproduces (CLAUDE.md, rule 1). FACE-DISTANCE is added
  ;; next to it: seed points are distinct integer pixels, so every face
  ;; distance is at least 1 and, on a 40x40 grid with 16 seeds, almost
  ;; all are well above 1.
  (let* ((tess (voronoi-grid-tessellation (make-voronoi-grid 40 40 16 :seed 11)))
         (pairs (loop for a in (cell-ids tess)
                      append (loop for b in (neighbors-of tess a) collect (cons a b))))
         (distances (mapcar (lambda (p) (face-distance tess (car p) (cdr p))) pairs)))
    (is (every (lambda (p) (= 1.0d0 (edge-weight tess (car p) (cdr p)))) pairs))
    (is (every (lambda (d) (>= d 1.0d0)) distances))
    (is (every (lambda (p) (= (face-distance tess (car p) (cdr p))
                              (face-distance tess (cdr p) (car p))))
               pairs))
    (is (> (/ (reduce #'+ distances) (length distances)) 3.0d0)
        "mean seed spacing on a 40x40 grid with 16 cells should be several pixels")))

(test ca-voronoi-growth-is-unchanged-since-the-isotropy-study
  ;; Fingerprint of one grown grid, measured on commit 8989ba1 (before any
  ;; Phase 1 change). CA growth and adjacency must stay bit-identical so the
  ;; published isotropy study reproduces (CLAUDE.md, rule 1).
  (let* ((grid (make-voronoi-grid 60 50 30 :seed 20261123))
         (tess (voronoi-grid-tessellation grid)))
    (is (= 58986553 (loop for x below 60
                          sum (loop for y below 50
                                    sum (* (voronoi-grid-id-at grid x y) (+ 1 x (* 60 y)))))))
    (is (= 71 (/ (loop for id in (cell-ids tess) sum (length (neighbors-of tess id))) 2)))))

(test ca-voronoi-grid-keeps-its-seed-points
  (let* ((grid (make-voronoi-grid 40 40 16 :seed 11))
         (tess (voronoi-grid-tessellation grid))
         (seeds (voronoi-grid-seed-points grid)))
    (is (typep seeds 'simple-vector))
    (is (= 16 (length seeds)))
    (loop for id from 0 for (x . y) across seeds
          do (is (= id (voronoi-grid-id-at grid x y)) "seed ~a must lie in its own cell" id)
             (is (equal (cons (float x 1d0) (float y 1d0)) (cell-position tess id))))
    ;; FACE-DISTANCE is exactly the distance between the two seeds
    (dolist (a (cell-ids tess))
      (dolist (b (neighbors-of tess a))
        (is (= (point-distance (aref seeds a) (aref seeds b)) (face-distance tess a b)))))))

(test positions-table-converts-to-double-floats
  (let ((table (positions-table '(0 1) (lambda (id) (if (= id 0) '(1 . 2) '(3/2 . 4))))))
    (is (equal '(1.0d0 . 2.0d0) (gethash 0 table)))
    (is (equal '(1.5d0 . 4.0d0) (gethash 1 table)))
    (is (= 2 (hash-table-count table)))))

(test cell-position-signals-clear-errors
  (let ((bare (make-hash-graph-tessellation (tiny-square-adjacency)))
        (partial (make-hash-graph-tessellation
                  (tiny-square-adjacency)
                  :cell-positions (positions-table '(0) #'tiny-square-positions))))
    (signals error (cell-position bare 0))
    (is (equal '(0.0d0 . 0.0d0) (cell-position partial 0)))
    (signals error (cell-position partial 1))))

;;; Coordinate vectors and the spatial dimension (PLAN.md Phase 6, step 1).
;;; A 3D tessellation stores each value point as a double-float vector
;;; #(x y z); 2D tessellations keep their (x . y) conses, so every 2D result
;;; stays bit-identical. CELL-POINT reads either as a coordinate vector.

(defun line-3d-adjacency ()
  "Three cells in a chain, 0-1-2."
  (let ((adjacency (make-hash-table :test 'eql)))
    (add-edge! adjacency 0 1 1.0d0)
    (add-edge! adjacency 1 2 1.0d0)
    adjacency))

(defun line-3d-position (id)
  "Value points 3 apart (0 to 1) and 4 apart (1 to 2) in 3D."
  (ecase id (0 #(0 0 0)) (1 #(1 2 2)) (2 #(1 2 6))))

(defun line-3d-tessellation ()
  "A finite-volume tessellation of the three-cell chain with 3D value points."
  (make-fv-tessellation (line-3d-adjacency)
                        :cell-areas (alexandria:alist-hash-table '((0 . 1d0) (1 . 1d0) (2 . 1d0))
                                                                 :test 'equal)
                        :edge-lengths (let ((h (make-hash-table :test 'equal)))
                                        (set-edge-length! h 0 1 1d0)
                                        (set-edge-length! h 1 2 1d0)
                                        h)
                        :cell-positions (positions-table '(0 1 2) #'line-3d-position)))

(test point-distance-takes-coordinate-vectors-of-any-dimension
  (is (eql 3.0d0 (point-distance #(0 0 0) #(1 2 2))))
  (is (eql 5.0d0 (point-distance #(0 0) #(3 4))))
  (is (= (point-distance '(1 . 2) '(4 . 6)) (point-distance #(1 2) #(4 6))))
  (signals error (point-distance '(0 . 0) #(3 4)) "a cons and a vector do not mix")
  (signals error (point-distance #(0 0) #(1 2 2)) "dimensions must agree"))

(test positions-table-keeps-3d-points-as-double-float-vectors
  (let ((table (positions-table '(0 1) (lambda (id) (if (= id 0) #(1 2 3) #(1/2 0 4))))))
    (is (equalp #(1d0 2d0 3d0) (gethash 0 table)))
    (is (typep (gethash 1 table) '(simple-array double-float (3))))
    (is (equalp #(0.5d0 0d0 4d0) (gethash 1 table)))))

(test spatial-dimension-of-2d-and-3d-tessellations
  (is (= 2 (spatial-dimension (voronoi-grid-tessellation (make-nearest-seed-grid 40 40 10 :seed 2)))))
  (is (= 3 (spatial-dimension (line-3d-tessellation))))
  (signals error (spatial-dimension (make-hash-graph-tessellation (tiny-square-adjacency)))
    "a tessellation without value points has no dimension"))

(test cell-point-matches-cell-position-in-2d
  (let ((tess (voronoi-grid-tessellation (make-nearest-seed-grid 40 40 10 :seed 2))))
    (dolist (id (cell-ids tess))
      (let ((p (cell-position tess id)))
        (is (equalp (vector (car p) (cdr p)) (cell-point tess id)))))))

(test cell-point-returns-a-fresh-vector
  (let* ((tess (line-3d-tessellation))
         (p (cell-point tess 1)))
    (setf (aref p 0) 99d0)
    (is (equalp #(1d0 2d0 2d0) (cell-point tess 1)))))

(test a-3d-tessellation-measures-face-distances-in-3d
  (let ((tess (line-3d-tessellation)))
    (is (= 3d0 (face-distance tess 0 1)))
    (is (= 4d0 (face-distance tess 1 2)))
    (is (equalp #(1d0 2d0 6d0) (cell-point tess 2)))
    (signals error (cell-position tess 0) "CELL-POSITION is (x . y) only")))

(test make-fv-tessellation-rejects-mixed-position-kinds
  (signals error (make-fv-tessellation
                  (line-3d-adjacency)
                  :cell-positions (positions-table '(0 1 2)
                                                   (lambda (id)
                                                     (if (= id 1) '(1 . 2) (line-3d-position id)))))))

(test nearest-cell-picks-the-closest-value-point
  (let ((tess (make-hash-graph-tessellation
               (tiny-square-adjacency)
               :cell-positions (positions-table '(0 1 2 3) #'tiny-square-positions))))
    (is (= 0 (nearest-cell tess '(0.1d0 . 0.2d0))))
    (is (= 1 (nearest-cell tess '(2.9d0 . -5.0d0))))
    (is (= 2 (nearest-cell tess '(10.0d0 . 10.0d0))))
    (is (= 3 (nearest-cell tess '(0.0d0 . 4.0d0))) "exactly on a value point")))

(test nearest-cell-on-a-ca-grid-finds-the-seed-cell
  ;; Standing on a seed, the nearest value point is that seed itself.
  (let* ((grid (make-voronoi-grid 40 40 16 :seed 11))
         (tess (voronoi-grid-tessellation grid)))
    (loop for id from 0 for seed across (voronoi-grid-seed-points grid)
          do (is (= id (nearest-cell tess seed))))))

;;; Points of either dimension (PLAN.md, Phase 6, step 2).

(test point-coordinate-reads-2d-and-3d-points
  (is (= 1d0 (point-coordinate '(1d0 . 2d0) 0)))
  (is (= 2d0 (point-coordinate '(1d0 . 2d0) 1)))
  (is (= 3d0 (point-coordinate #(1d0 2d0 3d0) 2)))
  (signals error (point-coordinate '(1d0 . 2d0) 2)))

(test boundary-point-moves-outward-across-each-side
  ;; y grows downward: :top is toward smaller y; :front toward smaller z
  (is (equal '(1d0 . 1.5d0) (boundary-point '(1d0 . 2d0) :top 0.5d0)))
  (is (equal '(1d0 . 2.5d0) (boundary-point '(1d0 . 2d0) :bottom 0.5d0)))
  (is (equal '(0.5d0 . 2d0) (boundary-point '(1d0 . 2d0) :left 0.5d0)))
  (is (equal '(1.5d0 . 2d0) (boundary-point '(1d0 . 2d0) :right 0.5d0)))
  (let ((point (vector 1d0 2d0 3d0)))
    (is (equalp #(1d0 2d0 2.5d0) (boundary-point point :front 0.5d0)))
    (is (equalp #(1d0 2d0 3.5d0) (boundary-point point :back 0.5d0)))
    (is (equalp #(1d0 1.5d0 3d0) (boundary-point point :top 0.5d0)))
    (is (equalp #(1d0 2d0 3d0) point) "the point itself is not changed"))
  (signals error (boundary-point '(1d0 . 2d0) :front 0.5d0))
  (signals error (boundary-point '(1d0 . 2d0) :up 0.5d0)))

(test cell-value-point-gives-each-tessellation-its-own-kind-of-point
  (let ((rect (make-rectangular-tessellation 3 2 :dx 2d0))
        (box (make-box-tessellation 3 2 2 :dx 2d0)))
    (is (equal (cell-position rect 4) (cell-value-point rect 4)))
    (is (equalp (cell-point box 10) (cell-value-point box 10)))
    (is (= 3 (length (cell-value-point box 10))))))

(test cell-reading-point-falls-back-to-the-value-point-without-centroids
  ;; builders that record no centroids read at their value points, as before
  (let ((rect (make-rectangular-tessellation 3 2 :dx 2d0))
        (box (make-box-tessellation 3 2 2 :dx 2d0)))
    (is (null (cell-centroid rect 4)))
    (is (null (cell-centroid box 10)))
    (is (equal (cell-value-point rect 4) (cell-reading-point rect 4)))
    (is (equalp (cell-value-point box 10) (cell-reading-point box 10)))))

(test cell-centroid-returns-a-fresh-copy-and-refuses-unknown-cells
  (let* ((adjacency (make-hash-table :test 'equal))
         (centroids (make-hash-table :test 'equal)))
    (ensure-cell! adjacency "a")
    (setf (gethash "a" centroids) (make-array 3 :element-type 'double-float :initial-contents '(1d0 2d0 3d0)))
    (let ((tess (make-hash-graph-tessellation adjacency :cell-centroids centroids)))
      (setf (aref (cell-centroid tess "a") 0) 9d0)
      (is (equalp #(1d0 2d0 3d0) (cell-centroid tess "a")))
      (signals error (cell-centroid tess "b")))
    (signals error (make-hash-graph-tessellation adjacency :reading-point :centroid)
      "reading at centroids needs them")
    (signals error (make-hash-graph-tessellation adjacency :cell-centroids centroids :reading-point :seed))))
