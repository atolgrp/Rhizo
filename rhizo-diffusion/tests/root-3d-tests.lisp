(in-package :rhizo-diffusion.tests)
(in-suite rhizo-diffusion-suite)

;;; A cylindrical root in 3D meshes (PLAN.md, Phase 6, step 4).

(test cylinder-axis-distance-is-measured-across-the-axis
  (is (= 5d0 (cylinder-axis-distance (vec3 3 4 7) (vec3 0 0 0) (vec3 0 0 2))))
  (is (< (abs (- (sqrt 0.5d0) (cylinder-axis-distance (vec3 1 0 0) (vec3 0 0 0) (vec3 1 1 0)))) 1d-15)
      "the direction need not be a unit vector"))

(test cylinder-surface-seeds-come-in-pairs-across-the-surface
  (let* ((radius 1d0) (spacing 0.2d0)
         (seeds (cylinder-surface-seeds (vec3 0 0 0) (vec3 0 0 1) radius 1d0 spacing))
         (n-around (ceiling (* 2 pi radius) spacing)))
    (is (zerop (mod (length seeds) (* 2 n-around))) "whole rings of pairs")
    (loop for k from 0 below (length seeds) by 2
          for inner = (aref seeds k) and outer = (aref seeds (1+ k))
          do (is (< (cylinder-axis-distance inner (vec3 0 0 0) (vec3 0 0 1)) radius
                    (cylinder-axis-distance outer (vec3 0 0 0) (vec3 0 0 1))))
             (is (< (abs (- (+ (cylinder-axis-distance inner (vec3 0 0 0) (vec3 0 0 1))
                               (cylinder-axis-distance outer (vec3 0 0 0) (vec3 0 0 1)))
                            (* 2 radius)))
                    1d-12)
                 "mirrored across the surface")
             (is (< (abs (- (atan (aref inner 1) (aref inner 0)) (atan (aref outer 1) (aref outer 0)))) 1d-12)
                 "on one radial line")
             (is (< 0 (aref inner 2) 1)))))

(defun root-test-mesh (&key (radius 1d0) (spacing 0.1d0) (half-width 4d0) (depth 0.6d0) (far 0.8d0)
                            (grading 0.3d0) (seed 1))
  "Test helper: a 3D mesh around a root of RADIUS along z through the
centre of [-HALF-WIDTH, HALF-WIDTH]^2 x [0, DEPTH], conforming seeds at
SPACING on the root surface, the spacing growing at GRADING per unit
distance from it, outward to FAR and inward. Returns (values tess root-p)."
  (let* ((axis (vec3 0 0 0)) (direction (vec3 0 0 1))
         (lo (vec3 (- half-width) (- half-width) 0)) (hi (vec3 half-width half-width depth))
         (spacing-fn (lambda (p) (min far (+ spacing (* grading (abs (- (cylinder-axis-distance p axis direction) radius)))))))
         (seeds (conform-seeds-to-cylinder (graded-seeds lo hi spacing-fn :grading grading :seed seed)
                                           axis direction radius depth spacing))
         (tess (make-voronoi-3d-tessellation seeds :lo lo :hi hi)))
    (values tess (cylinder-root-predicate tess axis direction radius))))

(test conforming-seeds-clear-only-a-band-about-the-root-surface
  ;; seeds within one spacing of the surface go, inside or out; seeds deep
  ;; inside stay, so the inner surface cells do not reach the axis as wedges
  (let* ((axis (vec3 0 0 0)) (direction (vec3 0 0 1)) (h 0.1d0)
         (deep (vec3 0.2d0 0 0.3d0)) (inner-band (vec3 0.95d0 0 0.3d0))
         (outer-band (vec3 0 1.05d0 0.3d0)) (outside (vec3 1.3d0 0 0.3d0))
         (seeds (conform-seeds-to-cylinder (vector deep inner-band outer-band outside) axis direction 1d0 0.6d0 h)))
    (is (find deep seeds :test #'equalp))
    (is (find outside seeds :test #'equalp))
    (is (not (find inner-band seeds :test #'equalp)))
    (is (not (find outer-band seeds :test #'equalp)))
    (is (= (+ 2 (length (cylinder-surface-seeds axis direction 1d0 0.6d0 h))) (length seeds)))))

(test a-conforming-mesh-has-the-root-surface-and-volume
  (multiple-value-bind (tess root-p) (root-test-mesh)
    (let ((area (root-perimeter tess root-p))
          (volume (loop for id in (cell-ids tess) when (funcall root-p id) sum (cell-area tess id))))
      (is (< (abs (- 1 (/ area (* 2 pi 1d0 0.6d0)))) 0.01d0) "surface ~,4f vs 2 pi R L ~,4f" area (* 2 pi 0.6d0))
      (is (< (abs (- 1 (/ volume (* pi 0.6d0)))) 0.02d0) "volume ~,4f vs pi R^2 L ~,4f" volume (* pi 0.6d0)))))

(test root-surface-density-carries-the-root-surface
  (multiple-value-bind (tess root-p) (root-test-mesh :spacing 0.2d0 :half-width 2.5d0)
    (let ((density (root-surface-density tess root-p))
          (source (root-surface-source tess root-p 3d0)))
      (is (< (abs (- (root-perimeter tess root-p)
                     (loop for id in (cell-ids tess) sum (* (cell-area tess id) (funcall density id)))))
             1d-12))
      (is (every (lambda (id) (<= (abs (- (funcall source id) (* 3d0 (funcall density id))))
                                  (* 1d-15 (funcall source id))))
                 (cell-ids tess)))
      (is (every (lambda (id) (= 0d0 (funcall density id))) (remove-if-not root-p (cell-ids tess)))))))

(test cylinder-source-steady-state-meets-the-surface-flux
  ;; -D dC/dr = F at r = R, and the profile falls off as K0(r / lambda)
  (let* ((flux 2d0) (d 1.5d0) (k 0.3d0) (radius 0.7d0) (h 1d-6)
         (slope (/ (- (cylinder-source-steady-state flux d k radius (+ radius h))
                      (cylinder-source-steady-state flux d k radius (- radius h)))
                   (* 2 h)))
         (lambda* (sqrt (/ d k))))
    (is (< (abs (- flux (* (- d) slope))) 1d-6))
    (is (< (abs (- (/ (cylinder-source-steady-state flux d k radius 3d0)
                      (cylinder-source-steady-state flux d k radius 2d0))
                   (/ (bessel-k0 (/ 3d0 lambda*)) (bessel-k0 (/ 2d0 lambda*)))))
           1d-14))))

(test steady-exudation-from-a-root-matches-the-cylinder-solution
  ;; A root along z through a slab: radial K0 profile, uniform along z.
  ;; lambda = 1.5 R. Read at the seeds, the mesh's grading g = |grad h| sets
  ;; the error, a bias low everywhere: measured 2026-12-09 at r = 2 R, -0.7%
  ;; at g = 0.1, -3.9% at 0.2, -7.4% at 0.3, the same for two seed sets.
  ;; Hence g = 0.1 here. Cause (scratch probes, 2026-12-09): on a graded mesh
  ;; the discrete value matches the exact one at the seed shifted by the local
  ;; mean seed-to-centroid offset, about 0.55 h |grad h| towards the coarse
  ;; side; read there, the mean error is under 0.4% for g 0.05-0.2. Lloyd steps
  ;; leave the bias at the seeds because a density-weighted CVT puts each seed
  ;; at its density centroid, not its geometric centroid.
  (let ((flux 1d0) (d 1d0) (k (/ 1d0 2.25d0)) (radius 1d0) (spacing 0.1d0))
    (multiple-value-bind (tess root-p) (root-test-mesh :radius radius :spacing spacing :half-width 9d0 :far 1d0
                                                       :grading 0.1d0)
      (let* ((index (make-cell-index tess))
             (c (steady-state-concentrations tess (lambda (id) (if (funcall root-p id) 0d0 d)) k
                                             (root-surface-source tess root-p flux) :cell-index index))
             (errors (loop for id in (cell-ids tess)
                           for r = (cylinder-axis-distance (cell-point tess id) (vec3 0 0 0) (vec3 0 0 1))
                           when (<= (+ radius (* 2 spacing)) r 3d0)
                             collect (abs (- 1 (/ (aref c (cell-id->index index id))
                                                  (cylinder-source-steady-state flux d k radius r)))))))
        (is (> (length errors) 100))
        (is (< (/ (reduce #'+ errors) (length errors)) 0.015d0) "mean error ~,4f" (/ (reduce #'+ errors) (length errors)))
        (is (< (reduce #'max errors) 0.03d0) "largest error ~,4f" (reduce #'max errors))))))

(test root-water-uptake-comes-through-the-root-surface
  ;; Richards' Feddes sink spread by ROOT-SURFACE-DENSITY: only soil cells
  ;; touching the root take up water, in proportion to the root face they share
  (multiple-value-bind (tess root-p) (root-test-mesh :spacing 0.2d0 :half-width 2.5d0)
    (let* ((density (root-surface-density tess root-p))
           (problem (make-richards-problem tess :soil (celia-sand)
                                                :root-uptake (list :transpiration 1d-6 :root-density density
                                                                   :stress (make-feddes-stress (potato-feddes-parameters)))))
           (index (richards-problem-cell-index problem))
           (weights (richards-uptake-weights (richards-problem-uptake problem))))
      (is (< (abs (- 1d0 (loop for id in (cell-ids tess)
                               sum (* (cell-area tess id) (aref weights (cell-id->index index id))))))
             1d-12))
      (is (every (lambda (id) (eq (plusp (aref weights (cell-id->index index id)))
                                  (and (not (funcall root-p id)) (some root-p (neighbors-of tess id)))))
                 (cell-ids tess))
          "weights only in soil cells next to the root"))))
