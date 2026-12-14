import Mathlib.Data.ZMod.Basic
import Mathlib.FieldTheory.Finite.Basic
import Mathlib.GroupTheory.OrderOfElement
import Mathlib.Tactic

/-!
# Exact MOV Embedding-Degree Characterisation (Have-Wrapped Cast Route + Extension Scaling Laws)
# (Task T-0763)

Zero-sorry Lean 4 formalization resolving the `T-0763` have-wrapped cast route and
divisibility-witness branch (`ZMod.natCast_self`), plus extension-field scaling laws:
1. `natCast_eq_zero_of_dvd_witness`: proves `r ∣ n → ((n : ℕ) : ZMod r) = 0` via the
   divisibility witness `obtain ⟨c, hc⟩ := h; rw [hc]; push_cast; rw [ZMod.natCast_self, zero_mul]`.
2. `natCast_pow_eq_one_iff_have_wrapped`: proves `(p : ZMod r) ^ m = 1 ↔ r ∣ (p ^ m - 1)`
   via the have-wrapped `(ZMod.natCast_eq_zero_iff (p ^ m - 1) r).mpr h` application.
3. `embDeg_dvd_iff`: for `p % r ≠ 0` and `m ≥ 1`, `r ∣ (p ^ m - 1) ↔ embDeg p r ∣ m`
   (where `embDeg p r := orderOf (p : ZMod r)`).
4. `embDeg_eq_one_of_dvd_pred` & `embDeg_eq_one_iff`: `r ∣ (p - 1) ↔ embDeg p r = 1`.
5. `embDeg_dvd_pred`, `embDeg_pos`, and extension-field base-change scaling laws:
   - `embDeg_pow_eq_div_gcd`: `embDeg (p ^ d) r = embDeg p r / Nat.gcd (embDeg p r) d`
     (exact embedding degree over an extension base field `F_{p^d}`!).
   - `embDeg_pow_dvd`: `embDeg (p ^ d) r ∣ embDeg p r`.
   - `embDeg_pow_eq_one_iff`: `embDeg (p ^ d) r = 1 ↔ embDeg p r ∣ d`.
-/

namespace MOVEmbeddingHaveWrap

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

/-- Divisibility-witness route using `ZMod.natCast_self` (fixing `T-0763` handoff point 2). -/
theorem natCast_eq_zero_of_dvd_witness {n r : ℕ} (h : r ∣ n) :
    ((n : ℕ) : ZMod r) = 0 := by
  obtain ⟨c, hc⟩ := h
  rw [hc]
  push_cast
  rw [ZMod.natCast_self, zero_mul]

/-- Have-wrapped cast-to-divisibility equivalence for `p % r ≠ 0`. -/
theorem natCast_pow_eq_one_iff_have_wrapped {p r m : ℕ} (hmod : p % r ≠ 0) :
    (p : ZMod r) ^ m = 1 ↔ r ∣ (p ^ m - 1) := by
  have hp : 0 < p := (pos_and_not_dvd_of_mod_ne_zero hmod).1
  have h1 : 1 ≤ p ^ m := Nat.one_le_pow m p hp
  have hcast : ((p ^ m - 1 : ℕ) : ZMod r) = (p : ZMod r) ^ m - 1 := by
    rw [Nat.cast_sub h1, Nat.cast_pow, Nat.cast_one]
  constructor
  · intro hpow
    have hz : ((p ^ m - 1 : ℕ) : ZMod r) = 0 := by rw [hcast, hpow, sub_self]
    exact (ZMod.natCast_eq_zero_iff (p ^ m - 1) r).mp hz
  · intro h
    have hz : ((p ^ m - 1 : ℕ) : ZMod r) = 0 :=
      (ZMod.natCast_eq_zero_iff (p ^ m - 1) r).mpr h
    rw [hcast, sub_eq_zero] at hz
    exact hz

/-- **Core Characterisation:** for `p % r ≠ 0` and `m ≥ 1`,
    `r ∣ (p ^ m - 1) ↔ embDeg p r ∣ m`. -/
theorem embDeg_dvd_iff {p r m : ℕ} (hmod : p % r ≠ 0) (_hm : 1 ≤ m) :
    r ∣ (p ^ m - 1) ↔ embDeg p r ∣ m := by
  have hiff := natCast_pow_eq_one_iff_have_wrapped (p := p) (r := r) (m := m) hmod
  rw [← hiff, embDeg, orderOf_dvd_iff_pow_eq_one]

/-- **Exact `k = 1` Criterion:** for `p % r ≠ 0`, `r ∣ (p - 1) → embDeg p r = 1`. -/
theorem embDeg_eq_one_of_dvd_pred {p r : ℕ} (hmod : p % r ≠ 0) (hdvd : r ∣ (p - 1)) :
    embDeg p r = 1 := by
  have hiff := embDeg_dvd_iff (p := p) (r := r) (m := 1) hmod (le_refl 1)
  rw [pow_one] at hiff
  exact Nat.eq_one_of_dvd_one (hiff.mp hdvd)

/-- Exact `k = 1` equivalence: `embDeg p r = 1 ↔ r ∣ (p - 1)` for `p % r ≠ 0`. -/
theorem embDeg_eq_one_iff {p r : ℕ} (hmod : p % r ≠ 0) :
    embDeg p r = 1 ↔ r ∣ (p - 1) := by
  have hiff := embDeg_dvd_iff (p := p) (r := r) (m := 1) hmod (le_refl 1)
  rw [pow_one] at hiff
  constructor
  · intro h1; exact hiff.mpr (by rw [h1])
  · exact embDeg_eq_one_of_dvd_pred hmod

/-- Divisibility `embDeg p r ∣ (r - 1)` for prime `r` and `p % r ≠ 0`. -/
theorem embDeg_dvd_pred {p r : ℕ} (hr : r.Prime) (hmod : p % r ≠ 0) :
    embDeg p r ∣ (r - 1) := by
  haveI : Fact r.Prime := ⟨hr⟩
  have hne : (p : ZMod r) ≠ 0 := by
    intro h0
    exact (pos_and_not_dvd_of_mod_ne_zero hmod).2 ((ZMod.natCast_eq_zero_iff p r).mp h0)
  rw [embDeg, orderOf_dvd_iff_pow_eq_one]
  exact ZMod.pow_card_sub_one_eq_one hne

/-- Positivity: `0 < embDeg p r` for prime `r` and `p % r ≠ 0`. -/
theorem embDeg_pos {p r : ℕ} (hr : r.Prime) (hmod : p % r ≠ 0) :
    0 < embDeg p r :=
  Nat.pos_of_dvd_of_pos (embDeg_dvd_pred hr hmod) (Nat.sub_pos_of_lt hr.one_lt)

/-- **Extension-Field Base-Change Formula:** for prime `r` and `p % r ≠ 0`, replacing `F_p` by
    `F_{p^d}` shrinks the embedding degree by exactly `gcd(embDeg p r, d)`:
    `embDeg (p ^ d) r = embDeg p r / Nat.gcd (embDeg p r) d`. -/
theorem embDeg_pow_eq_div_gcd {p r : ℕ} (hr : r.Prime) (hmod : p % r ≠ 0) (d : ℕ) :
    embDeg (p ^ d) r = embDeg p r / Nat.gcd (embDeg p r) d := by
  set k := embDeg p r
  set g := Nat.gcd k d
  have hk_pos : 0 < k := embDeg_pos hr hmod
  have hg_pos : 0 < g := Nat.gcd_pos_of_pos_left d hk_pos
  have hgk : g ∣ k := Nat.gcd_dvd_left k d
  have hgd : g ∣ d := Nat.gcd_dvd_right k d
  have hcop : Nat.Coprime (k / g) (d / g) := Nat.coprime_div_gcd_div_gcd hg_pos
  have hmul_eq : d * (k / g) = k * (d / g) := by
    have h1 : g * (k / g) = k := Nat.mul_div_cancel' hgk
    have h2 : g * (d / g) = d := Nat.mul_div_cancel' hgd
    calc d * (k / g) = (g * (d / g)) * (k / g) := by rw [h2]
      _ = (g * (k / g)) * (d / g) := by ring
      _ = k * (d / g) := by rw [h1]
  have hdvd1 : embDeg (p ^ d) r ∣ k / g := by
    rw [embDeg, orderOf_dvd_iff_pow_eq_one, Nat.cast_pow, ← pow_mul, hmul_eq, pow_mul]
    have hpk : (p : ZMod r) ^ k = 1 := (orderOf_dvd_iff_pow_eq_one).mp (dvd_refl k)
    rw [hpk, one_pow]
  have hdvd2 : k / g ∣ embDeg (p ^ d) r := by
    have hpow1 : ((p ^ d : ℕ) : ZMod r) ^ embDeg (p ^ d) r = 1 :=
      (orderOf_dvd_iff_pow_eq_one).mp (dvd_refl _)
    rw [Nat.cast_pow, ← pow_mul] at hpow1
    have hkd : k ∣ d * embDeg (p ^ d) r := (orderOf_dvd_iff_pow_eq_one).mpr hpow1
    have hdiv : k / g ∣ (d / g) * embDeg (p ^ d) r := by
      have h1 : g * (k / g) ∣ g * ((d / g) * embDeg (p ^ d) r) := by
        rw [Nat.mul_div_cancel' hgk, ← mul_assoc, Nat.mul_div_cancel' hgd]
        exact hkd
      exact (Nat.mul_dvd_mul_iff_left hg_pos).mp h1
    exact hcop.dvd_of_dvd_mul_left hdiv
  exact Nat.dvd_antisymm hdvd1 hdvd2

/-- Base-change divisibility: `embDeg (p ^ d) r ∣ embDeg p r`. -/
theorem embDeg_pow_dvd {p r : ℕ} (hr : r.Prime) (hmod : p % r ≠ 0) (d : ℕ) :
    embDeg (p ^ d) r ∣ embDeg p r := by
  rw [embDeg_pow_eq_div_gcd hr hmod d]
  exact Nat.div_dvd_of_dvd (Nat.gcd_dvd_left _ _)

/-- Base-change splitting criterion: for prime `r` and `p % r ≠ 0`, `μ_r ⊆ F_{p^d}ˣ`
    (i.e. `embDeg (p ^ d) r = 1`) if and only if `embDeg p r ∣ d`. -/
theorem embDeg_pow_eq_one_iff {p r d : ℕ} (hr : r.Prime) (hmod : p % r ≠ 0) :
    embDeg (p ^ d) r = 1 ↔ embDeg p r ∣ d := by
  have hpos : 0 < embDeg p r := embDeg_pos hr hmod
  rw [embDeg_pow_eq_div_gcd hr hmod d]
  have hdvd_g : Nat.gcd (embDeg p r) d ∣ embDeg p r := Nat.gcd_dvd_left _ _
  constructor
  · intro h1
    have hmul : embDeg p r = Nat.gcd (embDeg p r) d := by
      have := Nat.mul_div_cancel' hdvd_g
      rw [h1, mul_one] at this
      exact this.symm
    rw [hmul]
    exact Nat.gcd_dvd_right _ _
  · intro hd
    have hgcd : Nat.gcd (embDeg p r) d = embDeg p r := Nat.gcd_eq_left hd
    rw [hgcd, Nat.div_self hpos]

end MOVEmbeddingHaveWrap
