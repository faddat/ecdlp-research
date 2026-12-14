import Mathlib

namespace Eisenstein

/-- Eisenstein norm of `a + b*omega` with `omega^2 + omega + 1 = 0`. -/
def N (a b : ℤ) : ℤ := a ^ 2 - a * b + b ^ 2

/-- Multiplication matching `(a + b*omega)(c + d*omega)` under `omega^2 = -omega - 1`. -/
theorem N_mul (a b c d : ℤ) :
    N (a * c - b * d) (a * d + b * c - b * d) = N a b * N c d := by
  unfold N; ring

theorem N_nonneg (a b : ℤ) : 0 ≤ N a b := by
  have key : 4 * N a b = (2 * a - b) ^ 2 + 3 * b ^ 2 := by unfold N; ring
  nlinarith [sq_nonneg (2 * a - b), sq_nonneg b, key]

theorem N_eq_zero_iff (a b : ℤ) : N a b = 0 ↔ a = 0 ∧ b = 0 := by
  constructor
  · intro h
    have key : 4 * N a b = (2 * a - b) ^ 2 + 3 * b ^ 2 := by unfold N; ring
    rw [h] at key
    have hb2 : b ^ 2 = 0 := by nlinarith [sq_nonneg (2 * a - b), sq_nonneg b]
    have hb : b = 0 := by nlinarith [sq_nonneg b, hb2, sq_abs b]
    have ha2 : (2 * a - b) ^ 2 = 0 := by nlinarith [sq_nonneg (2 * a - b)]
    have ha' : 2 * a - b = 0 := by nlinarith [sq_nonneg (2 * a - b), ha2]
    constructor
    · omega
    · exact hb
  · rintro ⟨ha, hb⟩; unfold N; rw [ha, hb]; ring

/-- Exact classification of the 6 norm-1 elements (the Eisenstein unit group). -/
theorem N_eq_one_iff (a b : ℤ) :
    N a b = 1 ↔
      (a = 1 ∧ b = 0) ∨ (a = -1 ∧ b = 0) ∨ (a = 0 ∧ b = 1) ∨ (a = 0 ∧ b = -1) ∨
        (a = 1 ∧ b = 1) ∨ (a = -1 ∧ b = -1) := by
  constructor
  · intro h
    have key : (2 * a - b) ^ 2 + 3 * b ^ 2 = 4 := by unfold N at h; nlinarith [h]
    have hb_ub : b ≤ 1 := by nlinarith [sq_nonneg (2 * a - b), key]
    have hb_lb : -1 ≤ b := by nlinarith [sq_nonneg (2 * a - b), key]
    have ha_ub : a ≤ 1 := by nlinarith [sq_nonneg b, key]
    have ha_lb : -1 ≤ a := by nlinarith [sq_nonneg b, key]
    interval_cases a <;> interval_cases b <;> simp_all <;> omega
  · rintro (⟨ha, hb⟩ | ⟨ha, hb⟩ | ⟨ha, hb⟩ | ⟨ha, hb⟩ | ⟨ha, hb⟩ | ⟨ha, hb⟩) <;>
      (subst ha; subst hb; unfold N; ring)

/-- `N` is invariant under multiplication by any norm-1 (unit) element, in particular
under the order-6 unit group `{±1, ±ω, ±ω²}` classified above. -/
theorem N_invariant_of_unit (a b c d : ℤ) (hcd : N c d = 1) :
    N (a * c - b * d) (a * d + b * c - b * d) = N a b := by
  rw [N_mul, hcd, mul_one]

/-- If `a + b * lam = 0` in `ZMod r` with `lam^2 + lam + 1 = 0`, then `r ∣ N a b`. -/
theorem dvd_N_of_eq_zero {r : ℕ} (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0)
    (a b : ℤ) (heq : (a : ZMod r) + (b : ZMod r) * lam = 0) : (r : ℤ) ∣ N a b := by
  have ha : (a : ZMod r) = -((b : ZMod r) * lam) := by linear_combination heq
  have hcast : ((N a b : ℤ) : ZMod r) = b ^ 2 * (lam ^ 2 + lam + 1) := by
    unfold N
    push_cast
    rw [ha]
    ring
  rw [hlam, mul_zero] at hcast
  exact (ZMod.intCast_zmod_eq_zero_iff_dvd _ _).mp hcast

/-- Every nonzero lattice vector of `L_GLV = {(a,b) : a + b*lam = 0 in ZMod r}` has norm `≥ r`. -/
theorem N_ge_of_eq_zero {r : ℕ} (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0)
    (a b : ℤ) (heq : (a : ZMod r) + (b : ZMod r) * lam = 0) (hab : ¬ (a = 0 ∧ b = 0)) :
    (r : ℤ) ≤ N a b := by
  have hdvd := dvd_N_of_eq_zero lam hlam a b heq
  have hpos : 0 < N a b :=
    lt_of_le_of_ne (N_nonneg a b) (fun h => hab ((N_eq_zero_iff a b).mp h.symm))
  exact Int.le_of_dvd hpos hdvd

/-- The exact GLV ideal-lattice lower bound `3*(a^2+b^2) ≥ 2*r` for every nonzero `(a,b) ∈ L_GLV`. -/
theorem glv_bound {r : ℕ} (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0)
    (a b : ℤ) (heq : (a : ZMod r) + (b : ZMod r) * lam = 0) (hab : ¬ (a = 0 ∧ b = 0)) :
    2 * (r : ℤ) ≤ 3 * (a ^ 2 + b ^ 2) := by
  have h1 := N_ge_of_eq_zero lam hlam a b heq hab
  have h2 : 3 * (a ^ 2 + b ^ 2) = 2 * N a b + (a + b) ^ 2 := by unfold N; ring
  nlinarith [sq_nonneg (a + b), h1, h2]

end Eisenstein
