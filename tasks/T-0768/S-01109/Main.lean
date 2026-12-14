import Mathlib

/-!
# T-0768: the Nat-divisibility embedding-degree characterisation

For a prime `r` and `p` with `p % r ≠ 0`, with `embDeg p r = orderOf (p : ZMod r)`:

* `bridge`: `((n - 1 : ℕ) : ZMod r) = 0 ↔ r ∣ n - 1`,
* `embDeg_pow_eq_one_iff`: `(p : ZMod r)^m = 1 ↔ embDeg p r ∣ m`,
* `embDeg_dvd_iff`: `r ∣ p^m - 1 ↔ embDeg p r ∣ m` for `m ≥ 1`.

This closes the embedding-degree characterisation that four earlier attempts stalled on.
-/

namespace MOV

variable {r : ℕ} [Fact r.Prime]

/-- The embedding degree of `p` modulo the prime `r`. -/
noncomputable def embDeg (p r : ℕ) : ℕ := orderOf (p : ZMod r)

/-- **Cast bridge.** `((n - 1 : ℕ) : ZMod r) = 0 ↔ r ∣ n - 1`. -/
theorem bridge (n r : ℕ) : (((n - 1 : ℕ)) : ZMod r) = 0 ↔ r ∣ n - 1 :=
  ZMod.natCast_eq_zero_iff (n - 1) r

/-- **Power characterisation.** `(p : ZMod r)^m = 1 ↔ embDeg p r ∣ m`. -/
theorem embDeg_pow_eq_one_iff (p m r : ℕ) [Fact r.Prime] :
    (p : ZMod r) ^ m = 1 ↔ embDeg p r ∣ m := by
  unfold embDeg
  exact (orderOf_dvd_iff_pow_eq_one (x := (p : ZMod r)) (n := m)).symm

/-- **Nat-divisibility characterisation.** `r ∣ p^m - 1 ↔ embDeg p r ∣ m`. -/
theorem embDeg_dvd_iff (p m r : ℕ) [Fact r.Prime] (hp : p % r ≠ 0) (hm : 1 ≤ m) :
    r ∣ p ^ m - 1 ↔ embDeg p r ∣ m := by
  have hp0 : 0 < p := by
    rcases Nat.eq_zero_or_pos p with h | h
    · exfalso
      apply hp
      rw [h]
      simp
    · exact h
  have hle : 1 ≤ p ^ m := Nat.succ_le_of_lt (pow_pos hp0 m)
  have hcast : (((p ^ m - 1 : ℕ)) : ZMod r) = (p : ZMod r) ^ m - 1 := by
    rw [Nat.cast_sub hle]
    push_cast
    ring
  rw [← bridge (p ^ m) r, hcast, sub_eq_zero]
  exact embDeg_pow_eq_one_iff p m r

end MOV
