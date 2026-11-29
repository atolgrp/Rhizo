(in-package :rhizo-diffusion)

;;; Flux-limited (TVD) advection on unstructured cells - the follow-up to
;;; Phase 5 that the report names after the three-day weather run.
;;;
;;; Why: implicit first-order upwinding (implicit-diffusion.lisp) is stable
;;; and monotone but adds a numerical dispersion q dx / 2, about 8% of D_s
;;; at 20 um cells and 1 um/s, and it shortens upstream ranges most. A
;;; second-order face value removes that term where the field is smooth;
;;; a limiter falls back to upwinding near steep fronts and extrema, so no
;;; new extrema appear (total variation diminishing, TVD).
;;;
;;; Face value (Darwish & Moukalled 2003, Int J Heat Mass Transfer
;;; 46(4):599-611, doi:10.1016/S0017-9310(02)00330-7). For water leaving the
;;; upwind cell C into the downwind cell D across a face,
;;;
;;;     x_f = x_C + psi(r) (x_D - x_C) / 2,
;;;     r   = 2 grad(x)_C . d_CD / (x_D - x_C) - 1,
;;;
;;; with d_CD the vector between the two value points (seeds). r is the
;;; ratio of successive gradients through a virtual node upwind of C, so it
;;; needs no structured neighbour. psi = 0 is upwinding, psi = 1 the linear
;;; (second-order) face value; for a linear field r = 1 exactly. Cell
;;; gradients come from inverse-distance-squared weighted least squares
;;; over each cell's faces, exact for linear fields on any cell shape.
;;;
;;; Limiters (each in Sweby's second-order TVD region, Sweby 1984, SIAM J
;;; Numer Anal 21(5):995-1011, doi:10.1137/0721062):
;;;   :MINMOD   max(0, min(1, r))                 Roe 1986, Annu Rev Fluid Mech
;;;   :SUPERBEE max(0, min(2r, 1), min(r, 2))     18:337-365, doi:10.1146/annurev.fl.18.010186.002005
;;;   :VAN-LEER (r + |r|) / (1 + |r|)             van Leer 1974, J Comput Phys 14(4):361-370,
;;;                                               doi:10.1016/0021-9991(74)90019-9
;;;   :MC       max(0, min(2r, (1 + r)/2, 2))     van Leer 1977, J Comput Phys 23(3):276-299,
;;;                                               doi:10.1016/0021-9991(77)90095-X
;;;   :UPWIND   0                                 first-order upwinding (the default)
;;;
;;; Implicit time stepping by deferred correction (Khosla & Rubin 1974,
;;; Comput Fluids 2(2):207-209, doi:10.1016/0045-7930(74)90014-0): the
;;; matrix stays the upwind backward Euler M-matrix, and the difference
;;; between the limited and the upwind face flux, q (x_f - x_C), goes to the
;;; right-hand side, evaluated at the latest iterate, until the iterates
;;; stop changing. Each correction is a flux across a face, equal and
;;; opposite for the two cells, so amounts are conserved at every iterate,
;;; converged or not. Time stays first order (backward Euler adds a
;;; dispersion v^2 dt / 2 that limiting does not touch).
;;;
;;; Measured, not assumed: the dispersion removed, boundedness, mass
;;; balance and convergence of the corrections (tests/flux-limiter-tests).

(defparameter +advection-limiter-names+ '(:upwind :minmod :van-leer :superbee :mc)
  "The limiter names ADVECTION-LIMITER and SET-ADVECTION-LIMITER! accept.")

(defun advection-limiter (name)
  "Return the limiter function psi(r) of NAME, one of
+ADVECTION-LIMITER-NAMES+ (see the file header for formulas and sources),
as a function from a double-float r to a double-float. Signals an error
for any other NAME."
  (case name
    (:upwind (lambda (r) (declare (ignore r)) 0d0))
    (:minmod (lambda (r) (declare (type double-float r)) (max 0d0 (min 1d0 r))))
    (:van-leer (lambda (r) (declare (type double-float r)) (if (<= r 0d0) 0d0 (/ (* 2d0 r) (+ 1d0 r)))))
    (:superbee (lambda (r) (declare (type double-float r)) (max 0d0 (min (* 2d0 r) 1d0) (min r 2d0))))
    (:mc (lambda (r) (declare (type double-float r)) (max 0d0 (min (* 2d0 r) (* 0.5d0 (+ 1d0 r)) 2d0))))
    (t (error "Unknown advection limiter ~s; use one of ~s" name +advection-limiter-names+))))

(defstruct (advection-geometry (:constructor %make-advection-geometry))
  ;; per stencil face k (row i, neighbour j): d = position(j) - position(i)
  (dx nil :type (simple-array double-float (*)))
  (dy nil :type (simple-array double-float (*)))
  ;; per cell: the (pseudo-)inverse of the weighted normal matrix
  ;; sum_k w_k d_k d_k^T, w_k = 1 / |d_k|^2, symmetric: xx, xy, yy
  (inverse-xx nil :type (simple-array double-float (*)))
  (inverse-xy nil :type (simple-array double-float (*)))
  (inverse-yy nil :type (simple-array double-float (*))))

(defun symmetric-pseudo-inverse (a b c)
  "Return (values XX XY YY): the inverse of the symmetric matrix [A B; B C],
or its Moore-Penrose pseudo-inverse when it is singular (rank 1: M / trace^2;
rank 0: zero) - so a cell whose neighbours all lie on one line gets the
gradient along that line and 0 across it."
  (let ((det (- (* a c) (* b b)))
        (trace (+ a c)))
    (cond ((zerop trace) (values 0d0 0d0 0d0))
          ((> det (* 1d-12 trace trace)) (values (/ c det) (/ (- b) det) (/ a det)))
          (t (let ((s (/ 1d0 (* trace trace)))) (values (* a s) (* b s) (* c s)))))))

(defun make-advection-geometry (tessellation cell-index stencil)
  "Return a fresh ADVECTION-GEOMETRY for STENCIL's faces, rows in
CELL-INDEX order: each face's vector between value points (CELL-POSITION of
TESSELLATION) and each cell's least-squares inverse - what CELL-GRADIENTS
and LIMITED-CORRECTION-FLUXES need."
  (let* ((offsets (flux-stencil-offsets stencil))
         (neighbors (flux-stencil-neighbors stencil))
         (n (length (flux-stencil-areas stencil)))
         (positions (map 'vector (lambda (i) (cell-position tessellation (index->cell-id cell-index i)))
                         (alexandria:iota n)))
         (dx (make-array (length neighbors) :element-type 'double-float))
         (dy (make-array (length neighbors) :element-type 'double-float))
         (ixx (make-array n :element-type 'double-float))
         (ixy (make-array n :element-type 'double-float))
         (iyy (make-array n :element-type 'double-float)))
    (dotimes (i n)
      (let ((a 0d0) (b 0d0) (c 0d0)
            (pi* (aref positions i)))
        (loop for k from (aref offsets i) below (aref offsets (1+ i))
              for pj = (aref positions (aref neighbors k))
              for ex = (- (float (car pj) 1d0) (float (car pi*) 1d0))
              for ey = (- (float (cdr pj) 1d0) (float (cdr pi*) 1d0))
              for w = (/ 1d0 (+ (* ex ex) (* ey ey)))
              do (setf (aref dx k) ex (aref dy k) ey)
                 (incf a (* w ex ex)) (incf b (* w ex ey)) (incf c (* w ey ey)))
        (multiple-value-bind (xx xy yy) (symmetric-pseudo-inverse a b c)
          (setf (aref ixx i) xx (aref ixy i) xy (aref iyy i) yy))))
    (%make-advection-geometry :dx dx :dy dy :inverse-xx ixx :inverse-xy ixy :inverse-yy iyy)))

(defun cell-gradients (geometry stencil x)
  "Return (values GX GY), fresh vectors: the weighted least-squares
gradient of X (one value per cell) in each cell of STENCIL, from the
differences to its face neighbours - exact for linear fields."
  (declare (optimize (speed 3) (safety 1)) (type (simple-array double-float (*)) x))
  (let* ((offsets (flux-stencil-offsets stencil))
         (neighbors (flux-stencil-neighbors stencil))
         (dx (advection-geometry-dx geometry))
         (dy (advection-geometry-dy geometry))
         (ixx (advection-geometry-inverse-xx geometry))
         (ixy (advection-geometry-inverse-xy geometry))
         (iyy (advection-geometry-inverse-yy geometry))
         (n (length x))
         (gx (make-array n :element-type 'double-float))
         (gy (make-array n :element-type 'double-float)))
    (declare (type (simple-array fixnum (*)) offsets neighbors)
             (type (simple-array double-float (*)) dx dy ixx ixy iyy))
    (dotimes (i n (values gx gy))
      (let ((sx 0d0) (sy 0d0) (xi (aref x i)))
        (declare (type double-float sx sy xi))
        (loop for k of-type fixnum from (aref offsets i) below (aref offsets (1+ i))
              for ex of-type double-float = (aref dx k)
              for ey of-type double-float = (aref dy k)
              for w of-type double-float = (/ 1d0 (+ (* ex ex) (* ey ey)))
              for delta of-type double-float = (- (aref x (aref neighbors k)) xi)
              do (incf sx (* w ex delta)) (incf sy (* w ey delta)))
        (setf (aref gx i) (+ (* (aref ixx i) sx) (* (aref ixy i) sy))
              (aref gy i) (+ (* (aref ixy i) sx) (* (aref iyy i) sy)))))))

(defun limiter-ratio (numerator delta)
  "Return r = NUMERATOR / DELTA - 1 for a non-zero DELTA, with the ratio
held within +-1e8 so a near-zero DELTA cannot overflow. Every limiter has
reached its plateau long before (psi changes by < 2e-8 beyond 1e8)."
  (declare (type double-float numerator delta))
  (- (if (> (abs numerator) (* 1d8 (abs delta)))
         (if (eq (minusp numerator) (minusp delta)) 1d8 -1d8)
         (/ numerator delta))
     1d0))

(defun limited-correction-fluxes (stencil geometry face-fluxes x limiter)
  "Return a fresh vector, one entry per face of STENCIL: the limited minus
the upwind advective flux out of the cell through that face, q (x_f -
x_upwind) = q psi(r) (x_down - x_up) / 2 (see the file header), for water
fluxes FACE-FLUXES (antisymmetric, positive out of the cell), cell values X
and LIMITER, a function psi(r). The entries of a face's two sides are
exactly opposite when FACE-FLUXES is exactly antisymmetric."
  (declare (type (simple-array double-float (*)) face-fluxes x) (type function limiter))
  (multiple-value-bind (gx gy) (cell-gradients geometry stencil x)
    (declare (type (simple-array double-float (*)) gx gy))
    (let* ((offsets (flux-stencil-offsets stencil))
           (neighbors (flux-stencil-neighbors stencil))
           (dx (advection-geometry-dx geometry))
           (dy (advection-geometry-dy geometry))
           (corrections (make-array (length neighbors) :element-type 'double-float :initial-element 0d0)))
      (declare (type (simple-array fixnum (*)) offsets neighbors)
               (type (simple-array double-float (*)) dx dy))
      (dotimes (i (length x) corrections)
        (loop for k of-type fixnum from (aref offsets i) below (aref offsets (1+ i))
              for q of-type double-float = (aref face-fluxes k)
              unless (zerop q)
                do (let* ((j (aref neighbors k))
                          (outflow (plusp q))
                          (up (if outflow i j))
                          (down (if outflow j i))
                          ;; d from the upwind to the downwind value point
                          (ex (if outflow (aref dx k) (- (aref dx k))))
                          (ey (if outflow (aref dy k) (- (aref dy k))))
                          (delta (- (aref x down) (aref x up))))
                     (declare (type double-float ex ey delta))
                     (unless (zerop delta)
                       (let* ((numerator (* 2d0 (+ (* (aref gx up) ex) (* (aref gy up) ey))))
                              (psi (funcall limiter (limiter-ratio numerator delta))))
                         (declare (type double-float numerator psi))
                         (setf (aref corrections k) (* q 0.5d0 psi delta))))))))))

(define-condition deferred-correction-failure (error)
  ((corrections :initarg :corrections :reader deferred-correction-failure-corrections)
   (change :initarg :change :reader deferred-correction-failure-change))
  (:report (lambda (c stream)
             (format stream "Limited advection: the deferred corrections did not settle after ~d ~
                             (last relative change ~,2e)"
                     (deferred-correction-failure-corrections c) (deferred-correction-failure-change c))))
  (:documentation "Signalled by ADVECTION-DIFFUSION-COLUMN when the limited
face values have not converged within the allowed number of corrections.
The amounts are conserved at every iterate; the error means the limited
scheme was not solved, not that mass was lost."))

(defparameter *deferred-correction-tolerance* 1d-10
  "Relative change (max norm) of the cell values between two deferred
corrections below which the limited advection step counts as converged.")

(defparameter *max-deferred-corrections* 200
  "Corrections allowed per limited advection step before
DEFERRED-CORRECTION-FAILURE is signalled.")

(defun set-advection-limiter! (world name)
  "Make WORLD advect with the limiter NAME (one of +ADVECTION-LIMITER-NAMES+;
:UPWIND, the default, is first-order upwinding), building its
ADVECTION-GEOMETRY the first time it is needed. Signals an error, changing
nothing, for an unknown NAME. Changes only WORLD; returns WORLD."
  (advection-limiter name)              ; validates NAME before any change
  (when (and (not (eq name :upwind)) (null (mechanistic-world-advection-geometry world)))
    (setf (mechanistic-world-advection-geometry world)
          (make-advection-geometry (mechanistic-world-tessellation world)
                                   (mechanistic-world-cell-index world)
                                   (mechanistic-world-stencil world))))
  (setf (mechanistic-world-advection-limiter world) name)
  world)
