import Mathlib.Data.ZMod.Basic
import Mathlib.FieldTheory.Finite.Basic
import Mathlib.GroupTheory.OrderOfElement
import Mathlib.Tactic

/-!
# Exact MOV Embedding-Degree Characterisation via Annotated Casts, `Nat.ModEq`,
# and Unit-Group Order Transport (Task T-0760)

Zero-sorry Lean 4 formalization delivering all requested characterisations of
`embDeg p r := orderOf (p : ZMod r)` for `p % r ≠ 0` and `m ≥ 1`:
1. **Annotated-Cast Route (`natCast_pow_sub_one_annotated`, `natCast_pow_eq_one_iff_annotated`):**
   explicitly annotating `((p ^ m - 1 : ℕ) : ZMod r) = 0 ↔ r ∣ (p ^ m - 1)` via
   `ZMod.natCast_eq_zero_iff (p ^ m - 1) r` and `Nat.cast_sub`.
2. **Independent `Nat.ModEq` Route (`natCast_pow_eq_one_iff_modEq`, `embDeg_dvd_iff_via_modEq`):**
   proving `(p : ZMod r) ^ m = 1 ↔ p ^ m ≡ 1 [MOD r] ↔ r ∣ (p ^ m - 1)` through
   `ZMod.natCast_eq_natCast_iff` and `Nat.modEq_iff_dvd'`.
3. **Unit-Group Order Agreement (`embDeg_eq_orderOf_unit`, `embDeg_dvd_pred_via_units`):**
   for `[Fact r.Prime]` and `h : (p : ZMod r) ≠ 0`, proving
   `embDeg p r = orderOf (Units.mk0 (p : ZMod r) h)` and deriving `embDeg p r ∣ (r - 1)`
   directly via `orderOf_dvd_card` and `ZMod.card_units`.
4. **Core Characterisation & `k = 1` Criterion (`embDeg_dvd_iff`, `embDeg_eq_one_of_dvd_pred`,
   `embDeg_eq_one_iff`, `embDeg_minimal`):**
   `r ∣ (p ^ m - 1) ↔ embDeg p r ∣ m` and `r ∣ (p - 1) ↔ embDeg p r = 1`.
-/

namespace MOVEmbeddingAnnotatedCast

/-- MOV embedding degree `embDeg p r := orderOf (p : ZMod r)`. -/
noncomputable def embDeg (p r : ℕ) : ℕ :=
  orderOf (p : ZMod r)

lemma pos_and_not_dvd_of_mod_ne_zero {p r : ℕ} (hmod : p % r ≠ 0) :
    0 < p ∧ ¬ r ∣ p := by
  constructor
  · by_contra h0
    have hp0 : p = 0 := by omega
    subst hp0
    simp at hmod
  · intro hdvd
    exact hmod (Nat.mod_eq_zero_of_dvd hdvd)

lemma one_le_pow_of_mod_ne_zero {p r m : ℕ} (hmod : p % r ≠ 0) :
    1 ≤ p ^ m :=
  Nat.succ_le_of_lt (pow_pos (pos_and_not_dvd_of_mod_ne_zero hmod).1 m)

/-- Route 1 (Annotated Cast): `((p ^ m - 1 : ℕ) : ZMod r) = (p : ZMod r) ^ m - 1`. -/
theorem natCast_pow_sub_one_annotated {p r m : ℕ} (hmod : p % r ≠ 0) :
    ((p ^ m - 1 : ℕ) : ZMod r) = (p : ZMod r) ^ m - 1 := by
  rw [Nat.cast_sub (one_le_pow_of_mod_ne_zero hmod), Nat.cast_pow, Nat.cast_one]

/-- Route 1 (Annotated Cast): `(p : ZMod r) ^ m = 1 ↔ r ∣ (p ^ m - 1)` via explicit
    `((p ^ m - 1 : ℕ) : ZMod r) = 0` annotation. -/
theorem natCast_pow_eq_one_iff_annotated {p r m : ℕ} (hmod : p % r ≠ 0) :
    (p : ZMod r) ^ m = 1 ↔ r ∣ (p ^ m - 1) := by
  have hcast : ((p ^ m - 1 : ℕ) : ZMod r) = (p : ZMod r) ^ m - 1 :=
    natCast_pow_sub_one_annotated hmod
  have hzero : ((p ^ m - 1 : ℕ) : ZMod r) = 0 ↔ r ∣ (p ^ m - 1) :=
    ZMod.natCast_eq_zero_iff (p ^ m - 1) r
  constructor
  · intro hpow
    have hz : ((p ^ m - 1 : ℕ) : ZMod r) = 0 := by rw [hcast, hpow, sub_self]
    exact hzero.mp hz
  · intro hdvd
    have hz : ((p ^ m - 1 : ℕ) : ZMod r) = 0 := hzero.mpr hdvd
    rw [hcast, sub_eq_zero] at hz
    exact hz

/-- Route 2 (`Nat.ModEq`): `(p : ZMod r) ^ m = 1 ↔ p ^ m ≡ 1 [MOD r]`. -/
theorem natCast_pow_eq_one_iff_modEq {p r m : ℕ} :
    (p : ZMod r) ^ m = 1 ↔ p ^ m ≡ 1 [MOD r] := by
  have hcast : ((p ^ m : ℕ) : ZMod r) = (p : ZMod r) ^ m := Nat.cast_pow p m
  have h1 : ((1 : ℕ) : ZMod r) = 1 := Nat.cast_one
  rw [← hcast, ← h1, ZMod.natCast_eq_natCast_iff]

/-- Route 2 (`Nat.ModEq`): independent proof of `r ∣ (p ^ m - 1) ↔ embDeg p r ∣ m`. -/
theorem embDeg_dvd_iff_via_modEq {p r m : ℕ} (hmod : p % r ≠ 0) (_hm : 1 ≤ m) :
    r ∣ (p ^ m - 1) ↔ embDeg p r ∣ m := by
  have h1 : 1 ≤ p ^ m := one_le_pow_of_mod_ne_zero hmod
  rw [← Nat.modEq_iff_dvd' h1, Nat.ModEq.comm, ← natCast_pow_eq_one_iff_modEq,
      embDeg, orderOf_dvd_iff_pow_eq_one]

/-- **Core Characterisation (Annotated-Cast Route):** for `p % r ≠ 0` and `m ≥ 1`,
    `r ∣ (p ^ m - 1) ↔ embDeg p r ∣ m`. -/
theorem embDeg_dvd_iff {p r m : ℕ} (hmod : p % r ≠ 0) (_hm : 1 ≤ m) :
    r ∣ (p ^ m - 1) ↔ embDeg p r ∣ m := by
  rw [← natCast_pow_eq_one_iff_annotated hmod, embDeg, orderOf_dvd_iff_pow_eq_one]

/-- **Exact `k = 1` Criterion:** for `p % r ≠ 0`, `r ∣ (p - 1) → embDeg p r = 1`. -/
theorem embDeg_eq_one_of_dvd_pred {p r : ℕ} (hmod : p % r ≠ 0) (hdvd : r ∣ (p - 1)) :
    embDeg p r = 1 := by
  have h1 : embDeg p r ∣ 1 := by
    have hiff := embDeg_dvd_iff (p := p) (r := r) (m := 1) hmod (le_refl 1)
    rw [pow_one] at hiff
    exact hiff.mp hdvd
  exact Nat.eq_one_of_dvd_one h1

/-- Exact `k = 1` equivalence: `embDeg p r = 1 ↔ r ∣ (p - 1)` for `p % r ≠ 0`. -/
theorem embDeg_eq_one_iff {p r : ℕ} (hmod : p % r ≠ 0) :
    embDeg p r = 1 ↔ r ∣ (p - 1) := by
  have hiff := embDeg_dvd_iff (p := p) (r := r) (m := 1) hmod (le_refl 1)
  rw [pow_one] at hiff
  constructor
  · intro h1; exact hiff.mpr (by rw [h1])
  · exact embDeg_eq_one_of_dvd_pred hmod

/-- Route 3 (Unit-Group Transport): `embDeg p r` equals the order of `Units.mk0 (p : ZMod r) h`
    inside `(ZMod r)ˣ`. -/
theorem embDeg_eq_orderOf_unit {p r : ℕ} [Fact r.Prime] (h : (p : ZMod r) ≠ 0) :
    embDeg p r = orderOf (Units.mk0 (p : ZMod r) h) := by
  rw [embDeg, ← orderOf_units]
  rfl

/-- Divisibility `embDeg p r ∣ (r - 1)` proved directly via `orderOf_dvd_card` on `(ZMod r)ˣ`
    and `ZMod.card_units`. -/
theorem embDeg_dvd_pred_via_units {p r : ℕ} (hr : r.Prime) (hmod : p % r ≠ 0) :
    embDeg p r ∣ (r - 1) := by
  haveI : Fact r.Prime := ⟨hr⟩
  have hne : (p : ZMod r) ≠ 0 := by
    intro h0
    exact (pos_and_not_dvd_of_mod_ne_zero hmod).2 ((ZMod.natCast_eq_zero_iff p r).mp h0)
  rw [embDeg_eq_orderOf_unit hne]
  have hdvd : orderOf (Units.mk0 (p : ZMod r) hne) ∣ Fintype.card (ZMod r)ˣ :=
    orderOf_dvd_card
  rwa [ZMod.card_units] at hdvd

/-- Minimality: `r ∣ (p ^ embDeg p r - 1)` and no `0 < d < embDeg p r` divides `p ^ d - 1`. -/
theorem embDeg_minimal {p r : ℕ} (hr : r.Prime) (hmod : p % r ≠ 0) :
    r ∣ (p ^ embDeg p r - 1) ∧ ∀ d, 0 < d → d < embDeg p r → ¬ r ∣ (p ^ d - 1) := by
  have hdvd := embDeg_dvd_pred_via_units hr hmod
  have hpos : 0 < embDeg p r := Nat.pos_of_dvd_of_pos hdvd (Nat.sub_pos_of_lt hr.one_lt)
  constructor
  · exact (embDeg_dvd_iff hmod hpos).mpr (dvd_refl _)
  · intro d hd_pos hd_lt hdiv
    have h1 : embDeg p r ∣ d := (embDeg_dvd_iff hmod hd_pos).mp hdiv
    have h2 : embDeg p r ≤ d := Nat.le_of_dvd hd_pos h1
    omega

end MOVEmbeddingAnnotatedCast
