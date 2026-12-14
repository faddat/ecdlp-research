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


/-- **Exponent consistency.** If `g^n = g^m` with `m ≤ n`, then `orderOf g` divides
`n - m`: the transferred exponent is unique modulo `orderOf g`. -/
theorem exponent_consistent {M : Type*} [CommGroup M] (g : M) (n m : ℕ) (hmn : m ≤ n)
    (h : g ^ n = g ^ m) : orderOf g ∣ n - m := by
  have h1 : g ^ (n - m) = 1 := by
    have h2 : g ^ n = g ^ m * g ^ (n - m) := by
      rw [← pow_add]
      congr 1
      omega
    rw [h] at h2
    have h3 : g ^ m * 1 = g ^ m * g ^ (n - m) := by
      rw [mul_one]
      exact h2
    exact (mul_left_cancel h3).symm
  exact orderOf_dvd_iff_pow_eq_one.mpr h1



/-- **Uniqueness of the transferred discrete logarithm.** If `Q = n • P = m • P` and
the self-pairing `g = e P P` has order `r`, then `r ∣ n - m`. -/
theorem transfer_unique (r : ℕ) (P Q : G) (n m : ℕ) (hmn : m ≤ n)
    (hQn : Q = n • P) (hQm : Q = m • P) (hord : orderOf (e.toFun P P) = r) :
    r ∣ n - m := by
  have hn : e.toFun Q P = (e.toFun P P) ^ n := transfer e n P Q hQn
  have hm : e.toFun Q P = (e.toFun P P) ^ m := transfer e m P Q hQm
  have h : (e.toFun P P) ^ n = (e.toFun P P) ^ m := hn.symm.trans hm
  have hd := exponent_consistent (e.toFun P P) n m hmn h
  rwa [hord] at hd

end BilinPair

end Pairing
