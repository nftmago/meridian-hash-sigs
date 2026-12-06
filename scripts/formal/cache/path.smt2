; Cached authentication path versus complete-tree reduction, for arbitrarily
; many steps. Reach(cached node, full-tree node, cached trace, full trace).
; A trace records (level, sibling value) at every step, in insertion order.
(set-logic HORN)
(set-option :timeout 20000)
(declare-datatypes ((Path 0))
  (((emptyPath) (appendSibling (level Int) (sibling Int) (previous Path)))))
(declare-rel Reach (Int Int Path Path))
(declare-rel Mismatch ())
; For the active row the zero-based heap slot offset is width - 1.
(declare-var off Int)
(declare-var j Int)
(declare-var h Int)
(declare-var cached Int)
(declare-var full Int)
(declare-var row (Array Int Int))
(declare-var cache (Array Int Int))
(declare-var parent (Array Int (Array Int Int)))
(declare-var cachedPath Path)
(declare-var fullPath Path)

; Digests are opaque integers and the hash at the current address is arbitrary.
; An array-of-arrays is a total binary function on digest values. There is no
; injectivity, cryptographic hardness or commutativity axiom.
(define-fun hash ((parentAtAddress (Array Int (Array Int Int))) (left Int) (right Int)) Int
  (select (select parentAtAddress left) right))

; The target WOTS public leaf is the leaf of the same authenticated tree.
(rule (Reach full full emptyPath emptyPath))

; Even target i = 2*j. Its sibling is the right child. Concrete cache reads
; (width-1) + (i xor 1); the heap address equivalence is checked in heap.smt2.
(rule
  (let ((i (* 2 j)) (s (+ (* 2 j) 1)))
    (=> (and (Reach cached full cachedPath fullPath)
             (= full (select row i))
             (= (select cache (+ off s)) (select row s)))
        (Reach (hash parent cached (select cache (+ off s)))
               (hash parent (select row i) (select row s))
               (appendSibling h (select cache (+ off s)) cachedPath)
               (appendSibling h (select row s) fullPath)))))

; Odd target i = 2*j+1. Its sibling goes first in the parent hash.
(rule
  (let ((i (+ (* 2 j) 1)) (s (* 2 j)))
    (=> (and (Reach cached full cachedPath fullPath)
             (= full (select row i))
             (= (select cache (+ off s)) (select row s)))
        (Reach (hash parent (select cache (+ off s)) cached)
               (hash parent (select row s) (select row i))
               (appendSibling h (select cache (+ off s)) cachedPath)
               (appendSibling h (select row s) fullPath)))))

; Arrays may differ between steps; each sibling read must be authentic at
; its actual address. This includes every immutable authentic full-tree cache.
(rule (=> (and (Reach cached full cachedPath fullPath)
               (or (distinct cached full) (distinct cachedPath fullPath))) Mismatch))
(query Mismatch :print-certificate true)
