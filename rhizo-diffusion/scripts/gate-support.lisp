;;; Helpers shared by the phase gate reports (scripts/phaseN-gate.lisp):
;;; section selection, quick mode, timing, JSON output for the report's
;;; graphs, and the Celia, Bouloutas & Zarba (1990) infiltration problem
;;; with its wetting-front measurement. Loaded by a gate script after
;;; (in-package :rhizo-diffusion).

(in-package :rhizo-diffusion)

;;; RHIZO_GATE_QUICK=1 shrinks every section (smoke test of the script only;
;;; its numbers are not the gate's).
(defparameter *quick* (uiop:getenv "RHIZO_GATE_QUICK"))
(defmacro quick-or (small full) `(if *quick* ,small ,full))
;;; RHIZO_GATE_SECTIONS="2d,2e" runs only those sections (default: all).
(defparameter *sections* (let ((v (uiop:getenv "RHIZO_GATE_SECTIONS")))
                           (and v (uiop:split-string v :separator ","))))
(defun section-p (name) (or (null *sections*) (member name *sections* :test #'string=)))
(defmacro section (name &body body) `(when (section-p ,name) ,@body))

(defun celia-problem (tess &key (form :mixed))
  (make-richards-problem tess :soil (van-genuchten-soil (celia-sand-parameters))
                              :boundaries '((:top :head -75d0) (:bottom :head -1000d0))
                              :form form))

(defun front-depth (profile)
  "Depth at which theta crosses halfway between its top and bottom values,
by linear interpolation in PROFILE ((depth theta) top to bottom)."
  (let* ((top (second (first profile))) (bottom (second (car (last profile))))
         (mid (* 0.5d0 (+ top bottom))))
    (loop for ((y0 t0) (y1 t1)) on profile
          while y1
          when (and (>= t0 mid) (< t1 mid))
            do (return (+ y0 (* (- y1 y0) (/ (- t0 mid) (- t0 t1))))))))

(defun profile-at (profile depth)
  "Theta of PROFILE at DEPTH by linear interpolation."
  (loop for ((y0 t0) (y1 t1)) on profile
        while y1
        when (<= y0 depth y1)
          do (return (+ t0 (* (- t1 t0) (/ (- depth y0) (- y1 y0)))))
        finally (return (second (car (last profile))))))

(defun timed (thunk)
  (let ((t0 (get-internal-real-time)))
    (multiple-value-call #'values
      (funcall thunk)
      (/ (- (get-internal-real-time) t0) internal-time-units-per-second 1.0))))

;;; ------------------------------------------------------------------
;;; Data for the report's graphs: written as JSON when RHIZO_REPORT_DIR is
;;; set (objects are alists, arrays vectors).

(defparameter *report-dir* (uiop:getenv "RHIZO_REPORT_DIR"))

(defun dump-json (name object)
  (when *report-dir*
    (with-open-file (s (merge-pathnames (format nil "~a.json" name)
                                        (uiop:ensure-directory-pathname *report-dir*))
                       :direction :output :if-exists :supersede :if-does-not-exist :create)
      (cl-json:encode-json object s))))

(defun vec (list) (coerce list 'vector))
