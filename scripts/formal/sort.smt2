; Insertion sort scans the old prefix from the end, shifting strictly shorter
; jobs. At its stopping point the previous value is at least the inserted key,
; and the first shifted value, if any, is less. Every old position retains its
; stable relative order, and the new job follows all old ties.
(set-logic AUFLIA)
(declare-const old (Array Int Int))
(declare-const n Int)
(declare-const cut Int)
(declare-const key Int)
(declare-const i Int)
(declare-const j Int)
(assert (and (<= 0 cut) (<= cut n) (<= 0 i) (< i j) (<= j n)))
(assert (forall ((a Int) (b Int)) (=> (and (<= 0 a) (< a b) (< b n)) (>= (select old a) (select old b)))))
(assert (=> (> cut 0) (>= (select old (- cut 1)) key)))
(assert (=> (< cut n) (< (select old cut) key)))
(define-fun origin ((x Int)) Int (ite (< x cut) x (ite (= x cut) n (- x 1))))
(define-fun value ((x Int)) Int (ite (= x cut) key (select old (origin x))))
(assert (or (< (value i) (value j)) (= (origin i) (origin j))
            (and (= (value i) (value j)) (>= (origin i) (origin j)))))
(check-sat)
