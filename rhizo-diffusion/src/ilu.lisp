(in-package :rhizo-diffusion)

;;; Incomplete LU and Cholesky preconditioning (PLAN.md, Phase 6, step 5).
;;;
;;; ILU(0) factors a matrix M with the sparsity of a FLUX-STENCIL (a
;;; diagonal and one entry per face) into L U, L unit lower and U upper
;;; triangular, keeping only the entries M has: (L U)_ij = M_ij wherever M_ij
;;; is stored. For an M-matrix - the diffusion and upwind advection systems
;;; here - the factorisation exists and its pivots are positive (Meijerink &
;;; van der Vorst 1977, Math Comp 31:148). BICGSTAB is preconditioned with
;;; (L U)^-1. For a symmetric M, U = D L^T in exact arithmetic, D the
;;; diagonal of U, so L D L^T is the incomplete Cholesky factorisation
;;; IC(0); CONJUGATE-GRADIENT is preconditioned with (L D L^T)^-1, built from
;;; L and D alone so that it is exactly symmetric whatever the rounding.
;;;
;;; Rows are factored in the stencil's cell order. On a Voronoi mesh that is
;;; the seed order, which affects how good the factorisation is, not
;;; whether it is correct.

(defstruct (ilu-factors (:constructor %make-ilu-factors))
  (row-start nil :type (simple-array fixnum (*)))        ; n + 1 row starts
  (columns nil :type (simple-array fixnum (*)))          ; sorted within each row
  (entries nil :type (simple-array double-float (*)))    ; L below, U on and above the diagonal
  (diagonal-position nil :type (simple-array fixnum (*))))

(defun sorted-csr-rows (stencil diagonal off-diagonal)
  "Return (values row-start columns entries diagonal-position): the matrix
with DIAGONAL and one OFF-DIAGONAL entry per face of STENCIL (as for
APPLY-CSR-MATRIX) in compressed rows, each row's columns sorted, the
diagonal included, entries for the same column summed."
  (let* ((n (length diagonal))
         (offsets (flux-stencil-offsets stencil))
         (neighbors (flux-stencil-neighbors stencil))
         (rows (make-array n)))
    (dotimes (i n)
      (let ((row (list (cons i (aref diagonal i)))))
        (loop for k from (aref offsets i) below (aref offsets (1+ i))
              for j = (aref neighbors k)
              for entry = (assoc j row)
              do (if entry
                     (incf (cdr entry) (aref off-diagonal k))
                     (push (cons j (aref off-diagonal k)) row)))
        (setf (svref rows i) (sort row #'< :key #'car))))
    (let* ((nnz (loop for row across rows sum (length row)))
           (row-start (make-array (1+ n) :element-type 'fixnum))
           (columns (make-array nnz :element-type 'fixnum))
           (entries (make-array nnz :element-type 'double-float))
           (diagonal-position (make-array n :element-type 'fixnum))
           (slot 0))
      (dotimes (i n)
        (setf (aref row-start i) slot)
        (dolist (entry (svref rows i))
          (when (= (car entry) i) (setf (aref diagonal-position i) slot))
          (setf (aref columns slot) (car entry) (aref entries slot) (float (cdr entry) 1d0))
          (incf slot)))
      (setf (aref row-start n) slot)
      (values row-start columns entries diagonal-position))))

(defun ilu0-factor (stencil diagonal off-diagonal)
  "Return the ILU-FACTORS of the matrix with DIAGONAL and one OFF-DIAGONAL
entry per face of STENCIL (as for APPLY-CSR-MATRIX): its incomplete LU
factorisation with no fill-in, ILU(0). Signals an error when a pivot
vanishes (below 1e-14 of its row's original diagonal)."
  (multiple-value-bind (row-start columns entries diagonal-position)
      (sorted-csr-rows stencil diagonal off-diagonal)
    (declare (type (simple-array fixnum (*)) row-start columns diagonal-position)
             (type (simple-array double-float (*)) entries))
    (let* ((n (length diagonal))
           (position (make-array n :element-type 'fixnum :initial-element -1)))
      (dotimes (i n)
        (loop for s from (aref row-start i) below (aref row-start (1+ i))
              do (setf (aref position (aref columns s)) s))
        ;; IKJ: eliminate row i's lower entries in increasing column order
        (loop for s from (aref row-start i) below (aref diagonal-position i)
              for j = (aref columns s)
              do (let ((l (/ (aref entries s) (aref entries (aref diagonal-position j)))))
                   (setf (aref entries s) l)
                   (loop for u from (1+ (aref diagonal-position j)) below (aref row-start (1+ j))
                         for target = (aref position (aref columns u))
                         when (>= target 0)
                           do (decf (aref entries target) (* l (aref entries u))))))
        (let ((pivot (aref entries (aref diagonal-position i))))
          (unless (> (abs pivot) (* 1d-14 (abs (aref diagonal i))))
            (error "ILU0-FACTOR: pivot ~a in row ~d vanishes (diagonal ~a)" pivot i (aref diagonal i))))
        (loop for s from (aref row-start i) below (aref row-start (1+ i))
              do (setf (aref position (aref columns s)) -1)))
      (%make-ilu-factors :row-start row-start :columns columns :entries entries
                         :diagonal-position diagonal-position))))

(defun ilu-solve (factors v symmetric)
  "Return a fresh vector z with L U z = V for the ILU-FACTORS (L D L^T z =
V when SYMMETRIC, D the diagonal of U)."
  (declare (optimize (speed 3) (safety 1)) (type (simple-array double-float (*)) v))
  (let* ((row-start (ilu-factors-row-start factors))
         (columns (ilu-factors-columns factors))
         (entries (ilu-factors-entries factors))
         (diagonal-position (ilu-factors-diagonal-position factors))
         (n (length v))
         (z (copy-seq v)))
    (declare (type (simple-array fixnum (*)) row-start columns diagonal-position)
             (type (simple-array double-float (*)) entries z))
    ;; forward: L y = v
    (dotimes (i n)
      (let ((sum (aref z i)))
        (declare (type double-float sum))
        (loop for s of-type fixnum from (aref row-start i) below (aref diagonal-position i)
              do (decf sum (* (aref entries s) (aref z (aref columns s)))))
        (setf (aref z i) sum)))
    (if symmetric
        ;; D u = y, then L^T z = u, by columns of L (rows, scattered)
        (progn
          (dotimes (i n)
            (setf (aref z i) (/ (aref z i) (aref entries (aref diagonal-position i)))))
          (loop for i of-type fixnum from (1- n) downto 0
                do (let ((zi (aref z i)))
                     (loop for s of-type fixnum from (aref row-start i) below (aref diagonal-position i)
                           do (decf (aref z (aref columns s)) (* (aref entries s) zi))))))
        ;; backward: U z = y
        (loop for i of-type fixnum from (1- n) downto 0
              do (let ((sum (aref z i)))
                   (declare (type double-float sum))
                   (loop for s of-type fixnum from (1+ (aref diagonal-position i)) below (aref row-start (1+ i))
                         do (decf sum (* (aref entries s) (aref z (aref columns s)))))
                   (setf (aref z i) (/ sum (aref entries (aref diagonal-position i)))))))
    z))

(defun ilu-preconditioner (factors &key symmetric)
  "Return a function from a double-float vector v to a fresh vector:
\(L U)^-1 v for the ILU-FACTORS, or (L D L^T)^-1 v when SYMMETRIC (IC(0),
exactly symmetric, for CONJUGATE-GRADIENT)."
  (lambda (v) (ilu-solve factors v symmetric)))

(defun check-preconditioner (kind)
  "Return KIND if it names a preconditioner (:JACOBI or :ILU); signal an
error otherwise."
  (unless (member kind '(:jacobi :ilu))
    (error "unknown preconditioner ~s (expected :JACOBI or :ILU)" kind))
  kind)

(defun implicit-matrix-ilu (stencil coefficients diagonal)
  "Return the IC(0) preconditioner (ILU-PRECONDITIONER :SYMMETRIC T) of the
backward Euler matrix of APPLY-IMPLICIT-MATRIX: DIAGONAL (the A kappa of
CAPACITY-DIAGONAL) plus each row's COEFFICIENTS on the diagonal, minus each
coefficient off it."
  (let ((offsets (flux-stencil-offsets stencil))
        (full (copy-seq diagonal)))
    (dotimes (i (length full))
      (loop for k from (aref offsets i) below (aref offsets (1+ i))
            do (incf (aref full i) (aref coefficients k))))
    (ilu-preconditioner (ilu0-factor stencil full (map '(simple-array double-float (*)) #'- coefficients))
                        :symmetric t)))
