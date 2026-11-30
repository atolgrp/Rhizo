(in-package :rhizo-diffusion)

;;; Root water uptake - the report's next step after flux-limited
;;; advection. Roots take water out of the soil; signal molecules stay
;;; behind. Uptake enters Richards' equation as a sink (richards.lisp):
;;;
;;;     S_i = alpha(h_i) b_i U_p,     U_p = s T_p W,
;;;
;;; per unit cell area, with T_p the potential transpiration per unit
;;; surface (a length per time), W the width of the domain's top surface,
;;; s the share of that demand met by these roots (:SHARE, default 1; a
;;; single root in a small window meets less than its width's worth),
;;; b_i each cell's share of the roots (sum_i A_i b_i = 1) and alpha the
;;; water stress response of Feddes, Kowalik & Zaradny (1978, Simulation of
;;; Field Water Use and Crop Yield, Pudoc, Wageningen) as implemented in
;;; HYDRUS-1D (Simunek et al., manual v4.17, eq. 2.7 and Table 12.7):
;;;
;;;     alpha = 0                       h >= h1   (too wet: anaerobiosis)
;;;           = (h1 - h) / (h1 - h2)    h2 <= h < h1
;;;           = 1                       h3 <= h < h2
;;;           = (h - h4) / (h3 - h4)    h4 <= h < h3
;;;           = 0                       h < h4    (wilting point)
;;;
;;; with h3 between P2H (at T_p >= r2H) and P2L (at T_p <= r2L), linear in
;;; T_p in between (the SWATRE scheme, Wesseling & Brandyk 1985, as HYDRUS
;;; implements it). Uptake is not compensated: a stressed cell's shortfall
;;; is not made up by wetter cells.
;;;
;;; Roots follow the asymptotic profile of Gale & Grigal (1987) as fitted
;;; by Jackson et al. (1996, Oecologia 108(3):389-411,
;;; doi:10.1007/BF00333714): the fraction of roots above depth d (cm) is
;;; Y = 1 - beta^d, so the density is -ln(beta) beta^d per cm.
;;;
;;; A root inside the domain - cells satisfying a predicate ROOT-P, as for
;;; the root exudate (signalling.lisp) - takes water through its surface:
;;; pass (ROOT-SURFACE-SOURCE tessellation root-p 1) as the root density.
;;; Each soil cell touching the root then gets the share of its faces with
;;; the root, a uniform uptake flux per unit root surface (the prescribed
;;; flux at the root radius of single-root models), and root cells take
;;; nothing. Checked in the tests against the steady radial solution of
;;; the matric flux potential (soil-hydraulics.lisp): slope of Phi against
;;; ln r within 0.06% (rectangular cells) and 0.34% (nearest-seed, 1600
;;; cells) of Q / 2 pi. Root cells are still soil to Richards' equation, so
;;; water can pass through them; with no sink inside, their own water only
;;; follows the heads around them.
;;;
;;; Assumed: uptake takes no solute (the plant excludes AHL); roots do not
;;; grow during a run; no osmotic stress.

(defun potato-feddes-parameters ()
  "Return the Feddes stress parameters of HYDRUS-1D's potato entry, in cm
and s: h1 (P0), h2 (Popt), h3-high (P2H), h3-low (P2L), h4 (P3), r2-high
and r2-low."
  (let ((source "Slama et al. 2019, Water 11:425, doi:10.3390/w11030425, sec. 2.4.2: potato parameters 'available in HYDRUS-1D'"))
    (list (make-model-parameter :h1 -10d0 "cm" :source source)
          (make-model-parameter :h2 -25d0 "cm" :source source)
          (make-model-parameter :h3-high -300d0 "cm" :source source)
          (make-model-parameter :h3-low -500d0 "cm" :source source)
          (make-model-parameter :h4 -16000d0 "cm" :source source)
          (make-model-parameter :r2-high (/ 0.5d0 86400d0) "cm/s" :source source
                                :note "0.5 cm/day")
          (make-model-parameter :r2-low (/ 0.1d0 86400d0) "cm/s" :source source
                                :note "0.1 cm/day"))))

(defstruct (feddes-stress (:constructor %make-feddes-stress))
  (h1 0d0 :type double-float) (h2 0d0 :type double-float)
  (h3-high 0d0 :type double-float) (h3-low 0d0 :type double-float)
  (h4 0d0 :type double-float)
  (r2-high 0d0 :type double-float) (r2-low 0d0 :type double-float))

(defun make-feddes-stress (parameters &key (length-scale 1d0))
  "Return the FEDDES-STRESS of PARAMETERS (a set in cm and s, such as
POTATO-FEDDES-PARAMETERS) in a length unit LENGTH-SCALE times smaller than
a cm (1d4 for um): heads and transpiration rates times LENGTH-SCALE.
Signals an error unless h4 < h3-low <= h3-high < h2 < h1 and r2-low <
r2-high."
  (flet ((p (name) (* (float (parameter-value parameters name) 1d0) length-scale)))
    (let ((stress (%make-feddes-stress :h1 (p :h1) :h2 (p :h2) :h3-high (p :h3-high)
                                       :h3-low (p :h3-low) :h4 (p :h4)
                                       :r2-high (p :r2-high) :r2-low (p :r2-low))))
      (with-slots (h1 h2 h3-high h3-low h4 r2-high r2-low) stress
        (unless (and (< h4 h3-low) (<= h3-low h3-high) (< h3-high h2) (< h2 h1) (< r2-low r2-high))
          (error "MAKE-FEDDES-STRESS: need h4 < h3-low <= h3-high < h2 < h1 and r2-low < r2-high")))
      stress)))

(defun feddes-h3 (stress tp)
  "Return the head h3 below which uptake falls short of the potential, for
potential transpiration TP (per unit surface, STRESS's units): P2H at or
above r2H, P2L at or below r2L, linear in TP between (HYDRUS-1D)."
  (with-slots (h3-high h3-low r2-high r2-low) stress
    (cond ((>= tp r2-high) h3-high)
          ((<= tp r2-low) h3-low)
          (t (+ h3-high (* (/ (- h3-low h3-high) (- r2-high r2-low)) (- r2-high tp)))))))

(defun feddes-alpha (stress h tp)
  "Return (values ALPHA DALPHA/DH): the Feddes water stress response at
pressure head H under potential transpiration TP (see the file header), a
number in [0, 1], and its derivative (one-sided, from the wetter side, at a
break point)."
  (let ((h1 (feddes-stress-h1 stress)) (h2 (feddes-stress-h2 stress))
        (h3 (feddes-h3 stress tp)) (h4 (feddes-stress-h4 stress)))
    (cond ((>= h h1) (values 0d0 0d0))
          ((>= h h2) (values (/ (- h1 h) (- h1 h2)) (/ -1d0 (- h1 h2))))
          ((>= h h3) (values 1d0 0d0))
          ((>= h h4) (values (/ (- h h4) (- h3 h4)) (/ 1d0 (- h3 h4))))
          (t (values 0d0 0d0)))))

(defun root-fraction-above (beta depth)
  "Return the fraction of roots above DEPTH (cm), 1 - BETA^DEPTH (Gale &
Grigal 1987; Jackson et al. 1996, who give temperate grassland BETA =
0.943)."
  (- 1d0 (expt beta depth)))

(defun exponential-root-density (beta &key (length-scale 1d0))
  "Return a function of depth (in a unit LENGTH-SCALE times smaller than a
cm) giving the root density -ln(BETA) BETA^d per cm of depth, d in cm -
the derivative of ROOT-FRACTION-ABOVE. Only ratios matter to the uptake
sink, which normalises the density over the cells."
  (let ((k (- (log beta))))
    (lambda (depth) (* k (expt beta (/ depth length-scale))))))
