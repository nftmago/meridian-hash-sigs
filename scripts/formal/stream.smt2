; A lane at chain id c, position p and digest x agrees with independent
; scalar iteration at the same position. Its initial digest is arbitrary.
(set-logic HORN)
(declare-rel Step (Int Int Int Int Int Int))
(declare-rel Bad ())
(declare-var c Int)
(declare-var p Int)
(declare-var v Int)
(declare-var q Int)
(declare-var x Int)
(declare-var y Int)
(declare-var f (Array Int (Array Int (Array Int Int))))
(define-fun h ((map (Array Int (Array Int (Array Int Int)))) (id Int) (pos Int) (node Int)) Int
  (select (select (select map id) pos) node))
(rule (Step c c p p v v))
(rule (=> (Step c v p q x y)
          (Step c v (+ p 1) (+ q 1) (h f c p x) (h f v q y))))
(rule (=> (and (Step c v p q x y) (or (distinct c v) (distinct p q) (distinct x y))) Bad))
(query Bad)
