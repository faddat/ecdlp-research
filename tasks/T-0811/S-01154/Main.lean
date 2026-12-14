import Mathlib

/-!
# T-0811: the exact small-k embedding-degree criteria

For a prime `r` and integer `p`, with `k = orderOf (p : ZMod r)`:

* `r | p + 1` and `r ≥ 3` force `k = 2`;
* `r | p^2 + p + 1` and `r ≥ 5` force `k = 3`;
* `r | p^2 - p + 1` and `r ≥ 5` force `k = 6`.
-/

namespace MOVSmallK

variable {r : ℕ} [Fact r.Prime]

/-- **k = 2 criterion.** `r | p + 1`, `r ≥ 3` implies `orderOf (p : ZMod r) = 2`. -/
theorem embDeg_two (p : ℕ) (hr : 3 ≤ r) (h : r ∣ p + 1) :
    orderOf (p : ZMod r) = 2 := by
  have hzero : ((p + 1 : ℕ) : ZMod r) = 0 := (ZMod.natCast_eq_zero_iff (p + 1) r).mpr h
  push_cast at hzero
  have hneg : (p : ZMod r) = -1 := by linear_combination hzero
  rw [hneg]
  have h2 : (-1 : ZMod r) ^ 2 = 1 := by norm_num
  have hne : (-1 : ZMod r) ≠ 1 := by
    intro hh
    have htwo : (-1 : ZMod r) - 1 = 0 := by linear_combination hh
    have h2' : ((2 : ℕ) : ZMod r) = 0 := by
      push_cast
      linear_combination -htwo
    have hd : r ∣ 2 := (ZMod.natCast_eq_zero_iff 2 r).mp h2'
    have hle : r ≤ 2 := Nat.le_of_dvd (by norm_num) hd
    omega
  have hd : orderOf (-1 : ZMod r) ∣ 2 := orderOf_dvd_iff_pow_eq_one.mpr h2
  rcases (Nat.dvd_prime Nat.prime_two).mp hd with h1 | h1
  · exfalso
    apply hne
    rw [← orderOf_eq_one_iff]
    exact h1
  · exact h1

/-- **k = 3 criterion.** `r | p^2 + p + 1`, `r ≥ 5` implies `orderOf (p : ZMod r) = 3`. -/
theorem embDeg_three (p : ℕ) (hr : 5 ≤ r) (h : r ∣ p ^ 2 + p + 1) :
    orderOf (p : ZMod r) = 3 := by
  have hzero : ((p ^ 2 + p + 1 : ℕ) : ZMod r) = 0 := (ZMod.natCast_eq_zero_iff _ r).mpr h
  push_cast at hzero
  have hp3 : (p : ZMod r) ^ 3 = 1 := by
    have h1 : (p : ZMod r) ^ 3 - 1 = ((p : ZMod r) - 1) * ((p : ZMod r) ^ 2 + (p : ZMod r) + 1) := by ring
    have h2 : (p : ZMod r) ^ 3 - 1 = 0 := by rw [h1, hzero, mul_zero]
    linear_combination h2
  have hp1 : (p : ZMod r) ≠ 1 := by
    intro hh
    rw [hh] at hzero
    have h3 : ((3 : ℕ) : ZMod r) = 0 := by
      push_cast
      linear_combination hzero
    have hd : r ∣ 3 := (ZMod.natCast_eq_zero_iff 3 r).mp h3
    have hle : r ≤ 3 := Nat.le_of_dvd (by norm_num) hd
    omega
  have hd : orderOf (p : ZMod r) ∣ 3 := orderOf_dvd_iff_pow_eq_one.mpr hp3
  rcases (Nat.dvd_prime Nat.prime_three).mp hd with h1 | h1
  · exfalso
    apply hp1
    rw [← orderOf_eq_one_iff]
    exact h1
  · exact h1

/-- **k = 6 criterion.** `r | p^2 - p + 1`, `r ≥ 5` implies `orderOf (p : ZMod r) = 6`. -/
theorem embDeg_six (p : ℕ) (hr : 5 ≤ r) (h : r ∣ p ^ 2 - p + 1) :
    orderOf (p : ZMod r) = 6 := by
  have hp_le : p ≤ p ^ 2 := by
    rcases Nat.eq_zero_or_pos p with hp0 | hp0
    · subst hp0
      norm_num
    · nlinarith
  have hzero : ((p ^ 2 - p + 1 : ℕ) : ZMod r) = 0 := (ZMod.natCast_eq_zero_iff _ r).mpr h
  rw [Nat.cast_add, Nat.cast_sub hp_le] at hzero
  push_cast at hzero
  have hp3 : (p : ZMod r) ^ 3 = -1 := by
    have h1 : (p : ZMod r) ^ 3 + 1 = ((p : ZMod r) + 1) * ((p : ZMod r) ^ 2 - (p : ZMod r) + 1) := by ring
    have h2 : (p : ZMod r) ^ 3 + 1 = 0 := by rw [h1, hzero, mul_zero]
    linear_combination h2
  have hp6 : (p : ZMod r) ^ 6 = 1 := by
    have : (p : ZMod r) ^ 6 = ((p : ZMod r) ^ 3) ^ 2 := by ring
    rw [this, hp3]
    norm_num
  have hp1 : (p : ZMod r) ≠ 1 := by
    intro hh
    rw [hh] at hzero
    norm_num at hzero
  have hp2 : (p : ZMod r) ≠ -1 := by
    intro hh
    rw [hh] at hzero
    norm_num at hzero
    have h3 : ((3 : ℕ) : ZMod r) = 0 := by
      push_cast
      linear_combination hzero
    have hd : r ∣ 3 := (ZMod.natCast_eq_zero_iff 3 r).mp h3
    have hle : r ≤ 3 := Nat.le_of_dvd (by norm_num) hd
    omega
  have hd : orderOf (p : ZMod r) ∣ 6 := orderOf_dvd_iff_pow_eq_one.mpr hp6
  have hle : orderOf (p : ZMod r) ≤ 6 := Nat.le_of_dvd (by norm_num) hd
  have hcases : orderOf (p : ZMod r) = 0 ∨ orderOf (p : ZMod r) = 1 ∨ orderOf (p : ZMod r) = 2 ∨
      orderOf (p : ZMod r) = 3 ∨ orderOf (p : ZMod r) = 4 ∨ orderOf (p : ZMod r) = 5 ∨
      orderOf (p : ZMod r) = 6 := by omega
  rcases hcases with h0 | h1 | h2 | h3 | h4 | h5 | h6
  · exfalso; rw [h0] at hd; norm_num at hd
  · exfalso; apply hp1; rw [← orderOf_eq_one_iff]; exact h1
  · exfalso
    have hd2 : orderOf (p : ZMod r) ∣ 2 := by rw [h2]
    have hp2 : (p : ZMod r) ^ 2 = 1 := orderOf_dvd_iff_pow_eq_one.mp hd2
    rw [hp2] at hzero
    have hp_eq : (p : ZMod r) = 2 := by linear_combination -hzero
    rw [hp_eq] at hp2
    have h3' : ((3 : ℕ) : ZMod r) = 0 := by
      linear_combination hp2
    have hd3 : r ∣ 3 := (ZMod.natCast_eq_zero_iff 3 r).mp h3'
    have hle3 : r ≤ 3 := Nat.le_of_dvd (by norm_num) hd3
    omega
  · exfalso
    have hd3 : orderOf (p : ZMod r) ∣ 3 := by rw [h3]
    have hp3' : (p : ZMod r) ^ 3 = 1 := orderOf_dvd_iff_pow_eq_one.mp hd3
    rw [hp3'] at hp3
    have htwo : ((2 : ℕ) : ZMod r) = 0 := by
      push_cast
      linear_combination hp3
    have hd2 : r ∣ 2 := (ZMod.natCast_eq_zero_iff 2 r).mp htwo
    have hle2 : r ≤ 2 := Nat.le_of_dvd (by norm_num) hd2
    omega
  · exfalso; rw [h4] at hd; norm_num at hd
  · exfalso; rw [h5] at hd; norm_num at hd
  · exact h6

end MOVSmallK
