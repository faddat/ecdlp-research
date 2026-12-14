import Mathlib.Data.ZMod.Basic
import Mathlib.FieldTheory.Finite.Basic
import Mathlib.GroupTheory.OrderOfElement
import Mathlib.Tactic

/-!
# Exact MOV Embedding-Degree Characterisation via the Corrected Cast Route
# (Task T-0758)

Self-contained, zero-sorry Lean 4 formalization following the exact cast route of `T-0758`:
1. `pos_of_mod_ne_zero`: derives `0 < p` (hence `1 ≤ p ^ m` via `pow_pos`) from `p % r ≠ 0`.
2. `natCast_pow_sub_one_eq`: proves `((p ^ m - 1 : ℕ) : ZMod r) = (p : ZMod r) ^ m - 1` via
   `Nat.cast_sub` and `Nat.one_le_pow` / `pow_pos`.
3. `natCast_pow_eq_one_iff_dvd`: proves `(p : ZMod r) ^ m = 1 ↔ r ∣ (p ^ m - 1)` using
   `ZMod.natCast_eq_zero_iff (p ^ m - 1) r` explicitly.
4. `embDeg_dvd_iff`: for `p % r ≠ 0` and `m ≥ 1`, `r ∣ (p ^ m - 1) ↔ embDeg p r ∣ m`
   (with `embDeg p r := orderOf (p : ZMod r)`), via `orderOf_dvd_iff_pow_eq_one`.
5. `embDeg_eq_one_of_dvd_pred` & `embDeg_eq_one_iff`: exact `k = 1` criterion
   `r ∣ (p - 1) ↔ embDeg p r = 1` (under `p % r ≠ 0`).
6. `embDeg_dvd_pred`, `embDeg_pos`, `embDeg_minimal`, and `embDeg_pow_modEq_one_iff`:
   `embDeg p r ∣ (r - 1)` for prime `r` (via `ZMod.pow_card_sub_one_eq_one`), positivity,
   minimality, and equivalence with `p ^ m ≡ 1 [MOD r]`.
-/

namespace MOVEmbeddingCastRoute

/-- The MOV embedding degree `embDeg p r := orderOf (p : ZMod r)`. -/
noncomputable def embDeg (p r : ℕ) : ℕ :=
  orderOf (p : ZMod r)

/-- From `p % r ≠ 0`, deduce `0 < p` and `¬ r ∣ p`. -/
lemma pos_and_not_dvd_of_mod_ne_zero {p r : ℕ} (hmod : p % r ≠ 0) :
    0 < p ∧ ¬ r ∣ p := by
  constructor
  · by_contra h0
    have hp0 : p = 0 := by omega
    subst hp0
    simp at hmod
  · intro hdvd
    exact hmod (Nat.mod_eq_zero_of_dvd hdvd)

/-- From `p % r ≠ 0`, deduce `1 ≤ p ^ m` via `pow_pos`. -/
lemma one_le_pow_of_mod_ne_zero {p r m : ℕ} (hmod : p % r ≠ 0) :
    1 ≤ p ^ m :=
  Nat.succ_le_of_lt (pow_pos (pos_and_not_dvd_of_mod_ne_zero hmod).1 m)

/-- Corrected cast identity: `((p ^ m - 1 : ℕ) : ZMod r) = (p : ZMod r) ^ m - 1`. -/
theorem natCast_pow_sub_one_eq {p r m : ℕ} (hmod : p % r ≠ 0) :
    ((p ^ m - 1 : ℕ) : ZMod r) = (p : ZMod r) ^ m - 1 := by
  rw [Nat.cast_sub (one_le_pow_of_mod_ne_zero hmod), Nat.cast_pow, Nat.cast_one]

/-- Exact cast-to-divisibility equivalence: `(p : ZMod r) ^ m = 1 ↔ r ∣ (p ^ m - 1)`. -/
theorem natCast_pow_eq_one_iff_dvd {p r m : ℕ} (hmod : p % r ≠ 0) :
    (p : ZMod r) ^ m = 1 ↔ r ∣ (p ^ m - 1) := by
  have hcast := natCast_pow_sub_one_eq (p := p) (r := r) (m := m) hmod
  have hzero : ((p ^ m - 1 : ℕ) : ZMod r) = 0 ↔ r ∣ (p ^ m - 1) :=
    ZMod.natCast_eq_zero_iff (p ^ m - 1) r
  rw [← hzero, hcast, sub_eq_zero]

/-- **Core Characterisation:** for `p % r ≠ 0` and `m ≥ 1`,
    `r ∣ (p ^ m - 1) ↔ embDeg p r ∣ m`. -/
theorem embDeg_dvd_iff {p r m : ℕ} (hmod : p % r ≠ 0) (_hm : 1 ≤ m) :
    r ∣ (p ^ m - 1) ↔ embDeg p r ∣ m := by
  rw [← natCast_pow_eq_one_iff_dvd hmod, embDeg, orderOf_dvd_iff_pow_eq_one]

/-- **Exact `k = 1` Criterion (direction `→`):** for `p % r ≠ 0`, `r ∣ (p - 1) → embDeg p r = 1`. -/
theorem embDeg_eq_one_of_dvd_pred {p r : ℕ} (hmod : p % r ≠ 0) (hdvd : r ∣ (p - 1)) :
    embDeg p r = 1 := by
  have h1 : embDeg p r ∣ 1 := by
    have hiff := embDeg_dvd_iff (p := p) (r := r) (m := 1) hmod (le_refl 1)
    rw [pow_one] at hiff
    exact hiff.mp hdvd
  exact Nat.eq_one_of_dvd_one h1

/-- **Exact `k = 1` Equivalence:** for `p % r ≠ 0`, `embDeg p r = 1 ↔ r ∣ (p - 1)`. -/
theorem embDeg_eq_one_iff {p r : ℕ} (hmod : p % r ≠ 0) :
    embDeg p r = 1 ↔ r ∣ (p - 1) := by
  have hiff := embDeg_dvd_iff (p := p) (r := r) (m := 1) hmod (le_refl 1)
  rw [pow_one] at hiff
  constructor
  · intro h1
    exact hiff.mpr (by rw [h1])
  · exact embDeg_eq_one_of_dvd_pred hmod

/-- **Divisibility of `r - 1`:** for prime `r` and `p % r ≠ 0`, `embDeg p r ∣ (r - 1)`. -/
theorem embDeg_dvd_pred {p r : ℕ} (hr : r.Prime) (hmod : p % r ≠ 0) :
    embDeg p r ∣ (r - 1) := by
  haveI : Fact r.Prime := ⟨hr⟩
  have hne : (p : ZMod r) ≠ 0 := by
    intro h0
    exact (pos_and_not_dvd_of_mod_ne_zero hmod).2 ((ZMod.natCast_eq_zero_iff p r).mp h0)
  rw [embDeg, orderOf_dvd_iff_pow_eq_one]
  exact ZMod.pow_card_sub_one_eq_one hne

/-- Positivity of the embedding degree: `0 < embDeg p r` for prime `r` and `p % r ≠ 0`. -/
theorem embDeg_pos {p r : ℕ} (hr : r.Prime) (hmod : p % r ≠ 0) :
    0 < embDeg p r := by
  have hdvd := embDeg_dvd_pred hr hmod
  have hpos : 0 < r - 1 := Nat.sub_pos_of_lt hr.one_lt
  exact Nat.pos_of_dvd_of_pos hdvd hpos

/-- Minimality: `r ∣ (p ^ embDeg p r - 1)` and no `0 < d < embDeg p r` divides `p ^ d - 1`. -/
theorem embDeg_minimal {p r : ℕ} (hr : r.Prime) (hmod : p % r ≠ 0) :
    r ∣ (p ^ embDeg p r - 1) ∧ ∀ d, 0 < d → d < embDeg p r → ¬ r ∣ (p ^ d - 1) := by
  have hpos := embDeg_pos hr hmod
  constructor
  · exact (embDeg_dvd_iff hmod hpos).mpr (dvd_refl _)
  · intro d hd_pos hd_lt hdvd
    have h1 : embDeg p r ∣ d := (embDeg_dvd_iff hmod hd_pos).mp hdvd
    have h2 : embDeg p r ≤ d := Nat.le_of_dvd hd_pos h1
    omega

/-- Modular-congruence equivalence: `p ^ m ≡ 1 [MOD r] ↔ embDeg p r ∣ m` for `p % r ≠ 0, m ≥ 1`. -/
theorem embDeg_pow_modEq_one_iff {p r m : ℕ} (hmod : p % r ≠ 0) (hm : 1 ≤ m) :
    p ^ m ≡ 1 [MOD r] ↔ embDeg p r ∣ m := by
  have h1 := one_le_pow_of_mod_ne_zero (m := m) hmod
  rw [Nat.ModEq.comm, Nat.modEq_iff_dvd' h1, embDeg_dvd_iff hmod hm]

end MOVEmbeddingCastRoute
