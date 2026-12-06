; Number of complete groups of four and tail members for a positive FTS block
; count. Rank 0 is block zero, already computed. Each other index is emitted
; at exactly its own position by either a 4-way group or the scalar tail.
(set-logic QF_LIA)
(declare-const n Int)
(declare-const i Int)
(define-fun t () Int (+ 1 (* 4 (div (- n 1) 4))))
(push)
(assert (and (>= n 1) (> i 0) (< i n)))
(assert (or (> t n) (>= (- n t) 4)
            (and (< i t) (or (distinct i (+ 1 (* 4 (div (- i 1) 4)) (mod (- i 1) 4)))
                             (>= (+ 4 (* 4 (div (- i 1) 4))) n)))
            (and (>= i t) (or (>= (- i t) 3) (< (- i t) 0)))))
(check-sat)
(pop)
; Within a worker or serial vectorized search, groups scan offsets k=0..3.
; Their lexicographic (group, lane) order equals increasing uint32 counter
; when the base/range guards keep the whole group inside [0,2^32).
(declare-const a Int)
(declare-const b Int)
(declare-const k Int)
(declare-const m Int)
(push)
(assert (and (>= a 0) (>= b 0) (>= k 0) (< k 4) (>= m 0) (< m 4)))
(assert (distinct (< (+ (* 4 a) k) (+ (* 4 b) m)) (or (< a b) (and (= a b) (< k m)))))
(check-sat)
(pop)
; Separate ordered worker chunks; every hit in the lower chunk precedes any
; hit in the higher chunk. Polling an existing best never omits a smaller hit
; when the skipped suffix starts at or above that best.
(declare-const c Int)
(declare-const d Int)
(declare-const best Int)
(assert (and (>= a 0) (< a b) (>= c 0) (< c 65536) (>= d 0) (< d 65536)))
(assert (or (>= (+ (* 65536 a) c) (+ (* 65536 b) d))
            (and (>= i best) (>= n i) (< n best))))
(check-sat)
