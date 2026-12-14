import Mathlib

namespace SqrtCore

/-- Euler criterion: a nonzero `a` is a square in `ZMod p` iff `a^((p-1)/2) = 1`. -/
theorem euler_sq_iff (p : ℕ) [Fact p.Prime] (hp : p ≠ 2) (a : ZMod p) (ha : a ≠ 0) :
    IsSquare a ↔ a ^ (p / 2) = 1 :=
  ZMod.euler_criterion p ha

/-- For `p = 3 mod 4` and `a` a nonzero square, `a^((p+1)/4)` is a square root of `a`. -/
theorem sqrt_three_mod_four (p : ℕ) [Fact p.Prime] (hp : p % 4 = 3) (a : ZMod p) (ha : a ≠ 0)
    (hsq : IsSquare a) : (a ^ ((p + 1) / 4)) ^ 2 = a := by
  have hp2 : p ≠ 2 := by rintro rfl; norm_num at hp
  have heul : a ^ (p / 2) = 1 := (ZMod.euler_criterion p ha).1 hsq
  have h1 : (a ^ ((p + 1) / 4)) ^ 2 = a ^ (((p + 1) / 4) * 2) := by rw [← pow_mul]
  have h2 : ((p + 1) / 4) * 2 = p / 2 + 1 := by omega
  rw [h1, h2, pow_succ, heul, one_mul]

/-- Both square roots of a nonzero square are distinct and exactly two exist. -/
theorem two_roots (p : ℕ) [Fact p.Prime] (hp : p ≠ 2) (a x : ZMod p) (ha : a ≠ 0) (hx : x ^ 2 = a) :
    ∀ y : ZMod p, y ^ 2 = a ↔ (y = x ∨ y = -x) := by
  intro y
  have hx2 : x ^ 2 = a := hx
  constructor
  · intro hy
    have : (y - x) * (y + x) = 0 := by ring_nf; rw [hy, ← hx2]; ring
    rcases mul_eq_zero.1 this with h | h
    · left; exact sub_eq_zero.1 h
    · right; exact eq_neg_of_add_eq_zero_left h
  · rintro (rfl | rfl) <;> [exact hx2; (rw [neg_sq]; exact hx2)]

end SqrtCore
