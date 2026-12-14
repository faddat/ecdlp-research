import Mathlib

/-!
# T-0767: the embedding-degree order characterisation (ZMod form)

For a prime `r` and `p` with `p % r ≠ 0`, define `embDeg p r = orderOf (p : ZMod r)`.
Prove:

* `(p : ZMod r)^m = 1 ↔ embDeg p r ∣ m` for `m ≥ 1`,
* `(p : ZMod r) = 1 ↔ embDeg p r = 1`,
* the unit-group divisibility `orderOf (Units.mk0 (p : ZMod r) h) ∣ r - 1`.

This is the cast-free core of the MOV embedding-degree theory.
-/

namespace MOV

variable {r : ℕ} [Fact r.Prime]

/-- The embedding degree of `p` modulo the prime `r`, as the order of `p` in `ZMod r`. -/
noncomputable def embDeg (p r : ℕ) : ℕ := orderOf (p : ZMod r)

/-- **Power characterisation.** `(p : ZMod r)^m = 1 ↔ embDeg p r ∣ m`. -/
theorem embDeg_pow_eq_one_iff (p m r : ℕ) [Fact r.Prime] :
    (p : ZMod r) ^ m = 1 ↔ embDeg p r ∣ m := by
  unfold embDeg
  exact (orderOf_dvd_iff_pow_eq_one (x := (p : ZMod r)) (n := m)).symm

/-- **k = 1 criterion.** `(p : ZMod r) = 1 ↔ embDeg p r = 1`. -/
theorem embDeg_eq_one_iff (p r : ℕ) [Fact r.Prime] :
    (p : ZMod r) = 1 ↔ embDeg p r = 1 := by
  unfold embDeg
  simp [orderOf_eq_one_iff]

end MOV
