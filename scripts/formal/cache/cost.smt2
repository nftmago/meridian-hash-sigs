; Unit cost per binary hash and common leaf cost L. This models hash work, not time.
(set-logic QF_NIA)
(declare-const n Int)
(declare-const h Int)
(declare-const leafCost Int)
(declare-const commonWork Int)
(define-fun rebuild ((leaves Int) (l Int)) Int (+ (* leaves l) (- leaves 1)))
(define-fun lookup ((height Int) (l Int)) Int (+ l height))
(define-fun saving ((leaves Int) (height Int) (l Int)) Int
  (+ (* (- leaves 1) l) (- leaves 1 height)))
; The formulas respect both the leaf case and joining two height-h subtrees.
; The equality for halving a doubled size checks the shape-descent identity.
(push)
(assert (or (distinct (rebuild 1 leafCost) leafCost)
            (distinct (lookup 0 leafCost) leafCost)
            (distinct (rebuild (* 2 n) leafCost) (+ (* 2 (rebuild n leafCost)) 1))
            (distinct (lookup (+ h 1) leafCost) (+ (lookup h leafCost) 1))
            (distinct (div (* 2 n) 2) n)))
(check-sat)
(pop)
; Exact total saving, including cancellation of all common signing work; use
; n-1>=h from the independently checked unbounded Shape relation in shape.smt2.
(push)
(assert (and (>= h 0) (>= leafCost 0) (>= n (+ h 1))))
(assert (or (distinct (- (+ commonWork (rebuild n leafCost))
                         (+ commonWork (lookup h leafCost))) (saving n h leafCost))
            (< (saving n h leafCost) 0)
            (and (> h 0) (> leafCost 0) (<= (saving n h leafCost) 0))))
(check-sat)
(pop)
; C profile: h=10, w=16, 32 WOTS chains; SHA-256 T_l uses 9 compressions.
(push)
(define-fun l10 () Int (+ (* 32 16) 9))
(assert (or (distinct (rebuild 1024 l10) 534527) (distinct (lookup 10 l10) 531)
            (distinct (saving 1024 10 l10) 533996) (distinct (* 16 (- (* 2 1024) 1)) 32752)))
(check-sat)
(pop)
