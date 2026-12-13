import Mathlib

namespace FrobV

/-- Vandermonde product of the three Frobenius conjugates. -/
def vand {K : Type*} [Field K] (q : ℕ) (α : K) : K :=
  (α - α ^ q) * (α - α ^ (q ^ 2)) * (α ^ q - α ^ (q ^ 2))

/-- Frobenius is additive on subtraction for q = p^n. -/
theorem frob_sub {K : Type*} [Field K] (p : ℕ) [Fact p.Prime] [CharP K p]
    (n : ℕ) (x y : K) : (x - y) ^ (p ^ n) = x ^ (p ^ n) - y ^ (p ^ n) :=
  sub_pow_char_pow x y n

/-- If alpha^(q^3) = alpha with q = p^n, then the Vandermonde product is fixed by q-th power. -/
theorem vand_pow_card {K : Type*} [Field K] (p : ℕ) [Fact p.Prime] [CharP K p]
    (n : ℕ) (α : K) (h : α ^ ((p ^ n) ^ 3) = α) :
    (vand (p ^ n) α) ^ (p ^ n) = vand (p ^ n) α := by
  unfold vand
  have hB : (α ^ (p ^ n)) ^ (p ^ n) = α ^ ((p ^ n) ^ 2) := by
    rw [← pow_mul]; ring_nf
  have hC : (α ^ ((p ^ n) ^ 2)) ^ (p ^ n) = α := by
    rw [← pow_mul]
    have e : (p ^ n) ^ 2 * p ^ n = (p ^ n) ^ 3 := by ring
    rw [e]; exact h
  rw [mul_pow, mul_pow, frob_sub p n, frob_sub p n, frob_sub p n, hB, hC]
  ring

end FrobV
