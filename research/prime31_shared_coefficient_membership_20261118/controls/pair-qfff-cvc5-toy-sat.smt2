; Frozen cvc5 QF_FF syntax/semantics control over y^2 = x^3 + 2x + 3 in F_31.
; (3,6) doubles to (19,7), so S3(3,3,19) = 0.
(set-logic QF_FF)
(set-option :produce-models true)
(define-sort F () (_ FiniteField 31))
(define-fun fp.sub ((lhs F) (rhs F)) F (ff.add lhs (ff.neg rhs)))
(define-fun s3 ((x F) (y F) (z F)) F
  (ff.add
    (ff.mul (fp.sub x y) (fp.sub x y) z z)
    (ff.neg (ff.mul (as ff2 F) (ff.add (ff.mul (ff.add x y) (ff.add (ff.mul x y) (as ff2 F))) (as ff6 F)) z))
    (ff.mul (fp.sub (ff.mul x y) (as ff2 F)) (fp.sub (ff.mul x y) (as ff2 F)))
    (ff.neg (ff.mul (as ff12 F) (ff.add x y)))))
(define-fun addk ((li Bool) (lx F) (ri Bool) (rx F) (pi Bool) (px F)) Bool
  (or
    (and li ri pi)
    (and li (not ri) (not pi) (= rx px))
    (and (not li) ri (not pi) (= lx px))
    (and (not li) (not ri) pi (= lx rx))
    (and (not li) (not ri) (not pi) (= (s3 lx rx px) (as ff0 F)))))
(declare-const x F)
(declare-const y F)
(declare-const z F)
(assert (= x (as ff3 F)))
(assert (= y (as ff3 F)))
(assert (= z (as ff19 F)))
(assert (addk false x false y false z))
(check-sat)
(get-value (x y z))
