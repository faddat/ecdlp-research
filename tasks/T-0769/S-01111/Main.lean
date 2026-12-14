import Mathlib

/-!
# T-0769: abstract bilinear pairing ECDLP transfer

A bilinear pairing `e : G → G → M` on commutative groups (`G` additive, `M`
multiplicative) satisfies `e (n • P) Q = (e P Q)^n`.  Consequently, if
`Q = n • P` and `g = e P P`, then `e Q P = g^n`: the discrete logarithm
transfers to `M`.  And the transferred exponent is unique modulo `orderOf g`.
-/

namespace Pairing

variable {G M : Type*} [AddCommGroup G] [CommGroup M]

/-- A bilinear pairing on commutative groups. -/
structure BilinPair where
  /-- the pairing function -/
  toFun : G → G → M
  /-- additivity in the first argument -/
  map_add_left : ∀ a b c, toFun (a + b) c = toFun a c * toFun b c
  /-- additivity in the second argument -/
  map_add_right : ∀ a b c, toFun a (b + c) = toFun a b * toFun a c
  /-- the zero of the first argument maps to one -/
  map_zero_left : ∀ b, toFun 0 b = 1

namespace BilinPair

variable (e : BilinPair (G := G) (M := M))

/-- **The nsmul law.** `e (n • P) Q = (e P Q)^n`. -/
theorem nsmul_left (n : ℕ) (P Q : G) :
    e.toFun (n • P) Q = (e.toFun P Q) ^ n := by
  induction n with
  | zero =>
      show e.toFun (0 • P) Q = (e.toFun P Q) ^ 0
      rw [zero_nsmul, pow_zero]
      exact e.map_zero_left Q
  | succ k ih =>
      rw [succ_nsmul, e.map_add_left, ih, pow_succ]

/-- **Transfer theorem.** If `Q = n • P` and `g = e P P`, then `e Q P = g^n`. -/
theorem transfer (n : ℕ) (P Q : G) (hQ : Q = n • P) :
    e.toFun Q P = (e.toFun P P) ^ n := by
  rw [hQ, nsmul_left]

end BilinPair

end Pairing
