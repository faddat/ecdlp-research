import Mathlib.Data.ZMod.Basic
import Mathlib.FieldTheory.Finite.Basic
import Mathlib.GroupTheory.OrderOfElement
import Mathlib.Tactic

/-!
# Exact MOV Embedding-Degree Characterisation (`r ∣ p^m - 1 ↔ embDeg p r ∣ m`)
# (Task T-0757)

Zero-sorry Lean 4 formalization proving for prime `r` and `p` with `p % r ≠ 0`
(equivalently `¬ r ∣ p`), with `embDeg p r := orderOf (p : ZMod r)`:
1. `embedding_degree_dvd_iff` & `embedding_degree_dvd_iff_mod`:
   `r ∣ (p ^ m - 1) ↔ embDeg p r ∣ m` (for all `m ≥ 1`, deriving `0 < p` directly from `p % r ≠ 0`).
2. `embedding_degree_dvd_pred` & `embedding_degree_pos`:
   `embDeg p r ∣ (r - 1)` and `0 < embDeg p r` (via Fermat's little theorem in `ZMod r`).
3. `embedding_degree_minimal`:
   `r ∣ (p ^ embDeg p r - 1)` and no `0 < d < embDeg p r` satisfies `r ∣ (p ^ d - 1)`.
4. `embDeg_eq_one_iff` & `embDeg_eq_one_of_dvd_pred`:
   exact `k = 1` criterion `embDeg p r = 1 ↔ r ∣ (p - 1)`.
5. Bonus exact small-`k` criteria & anomalous impossibility:
   - `anomalous_never_embeds`: prime `p` never divides `p ^ m - 1` for `m ≥ 1`.
   - `supersingular_trace_zero_emb_eq_two`: `r ∣ (p + 1)` (`r ≥ 3`) implies `embDeg p r = 2`.
   - `embDeg_eq_three_of_dvd_phi3`: `r ∣ (p ^ 2 + p + 1)` (`r ≥ 5`) implies `embDeg p r = 3`.
   - `embDeg_eq_four_of_dvd_phi4`: `r ∣ (p ^ 2 + 1)` (`r ≥ 3`) implies `embDeg p r = 4`.
   - `embDeg_eq_six_of_dvd_phi6`: `r ∣ (p ^ 2 - p + 1)` (`r ≥ 5`) implies `embDeg p r = 6`.
-/

namespace MOVEmbeddingDegree

/-- The MOV embedding degree `embDeg p r` is the multiplicative order of `p` in `ZMod r`. -/
noncomputable def embDeg (p r : ℕ) : ℕ :=
  orderOf (p : ZMod r)

/-- Deriving `0 < p` and `¬ r ∣ p` directly from `p % r ≠ 0`. -/
lemma pos_and_not_dvd_of_mod_ne_zero {p r : ℕ} (hmod : p % r ≠ 0) :
    0 < p ∧ ¬ r ∣ p := by
  constructor
  · by_contra h0
    have hp0 : p = 0 := by omega
    subst hp0
    simp at hmod
  · intro hdvd
    exact hmod (Nat.mod_eq_zero_of_dvd hdvd)

/-- Cast characterisation: for `0 < p`, `(p : ZMod r) ^ m = 1 ↔ r ∣ (p ^ m - 1)`. -/
theorem zmod_pow_eq_one_iff_dvd {p r m : ℕ} (hp : 0 < p) :
    (p : ZMod r) ^ m = 1 ↔ r ∣ (p ^ m - 1) := by
  have h1 : 1 ≤ p ^ m := Nat.one_le_pow m p hp
  rw [← ZMod.natCast_eq_zero_iff (p ^ m - 1) r, Nat.cast_sub h1, Nat.cast_pow, Nat.cast_one,
      sub_eq_zero]

/-- **Core Embedding-Degree Characterisation:** for `0 < p` and any `m`,
    `r ∣ (p ^ m - 1) ↔ embDeg p r ∣ m`. -/
theorem embedding_degree_dvd_iff {p r m : ℕ} (hp : 0 < p) :
    r ∣ (p ^ m - 1) ↔ embDeg p r ∣ m := by
  rw [← zmod_pow_eq_one_iff_dvd hp, embDeg, orderOf_dvd_iff_pow_eq_one]

/-- **Exact Characterisation from `p % r ≠ 0`:** for `p % r ≠ 0` and `m ≥ 1`,
    `r ∣ (p ^ m - 1) ↔ embDeg p r ∣ m`. -/
theorem embedding_degree_dvd_iff_mod {p r m : ℕ} (hmod : p % r ≠ 0) (_hm : 1 ≤ m) :
    r ∣ (p ^ m - 1) ↔ embDeg p r ∣ m :=
  embedding_degree_dvd_iff (pos_and_not_dvd_of_mod_ne_zero hmod).1

/-- **Divisibility of `r - 1`:** for prime `r` and `¬ r ∣ p`, `embDeg p r ∣ (r - 1)`. -/
theorem embedding_degree_dvd_pred {p r : ℕ} [Fact r.Prime] (hndvd : ¬ r ∣ p) :
    embDeg p r ∣ (r - 1) := by
  have hne : (p : ZMod r) ≠ 0 := by
    intro h0
    exact hndvd ((ZMod.natCast_eq_zero_iff p r).mp h0)
  rw [embDeg, orderOf_dvd_iff_pow_eq_one]
  exact ZMod.pow_card_sub_one_eq_one hne

/-- Divisibility of `r - 1` stated directly with `r.Prime` and `p % r ≠ 0`. -/
theorem embedding_degree_dvd_pred_mod {p r : ℕ} (hr : r.Prime) (hmod : p % r ≠ 0) :
    embDeg p r ∣ (r - 1) := by
  haveI : Fact r.Prime := ⟨hr⟩
  exact embedding_degree_dvd_pred (pos_and_not_dvd_of_mod_ne_zero hmod).2

/-- Positivity: for prime `r` and `¬ r ∣ p`, `0 < embDeg p r`. -/
theorem embedding_degree_pos {p r : ℕ} [Fact r.Prime] (hndvd : ¬ r ∣ p) :
    0 < embDeg p r := by
  have hdvd := embedding_degree_dvd_pred (p := p) (r := r) hndvd
  have hpos : 0 < r - 1 := Nat.sub_pos_of_lt (Fact.out : r.Prime).one_lt
  exact Nat.pos_of_dvd_of_pos hdvd hpos

/-- Minimality: `r ∣ (p ^ embDeg p r - 1)` and no `0 < d < embDeg p r` satisfies `r ∣ (p ^ d - 1)`. -/
theorem embedding_degree_minimal {p r : ℕ} [Fact r.Prime] (hp : 0 < p) (hndvd : ¬ r ∣ p) :
    r ∣ (p ^ embDeg p r - 1) ∧ ∀ d, 0 < d → d < embDeg p r → ¬ r ∣ (p ^ d - 1) := by
  constructor
  · exact (embedding_degree_dvd_iff hp).mpr (dvd_refl _)
  · intro d hd_pos hd_lt hdvd
    have h1 : embDeg p r ∣ d := (embedding_degree_dvd_iff hp).mp hdvd
    have h2 : embDeg p r ≤ d := Nat.le_of_dvd hd_pos h1
    omega

/-- **Exact `k = 1` Criterion:** for prime `r`, `0 < p`, `¬ r ∣ p`: `embDeg p r = 1 ↔ r ∣ (p - 1)`. -/
theorem embDeg_eq_one_iff {p r : ℕ} [Fact r.Prime] (hp : 0 < p) (_hndvd : ¬ r ∣ p) :
    embDeg p r = 1 ↔ r ∣ (p - 1) := by
  have hiff := embedding_degree_dvd_iff (p := p) (r := r) (m := 1) hp
  rw [pow_one] at hiff
  constructor
  · intro h1
    exact hiff.mpr (by rw [h1])
  · intro hdvd
    exact Nat.eq_one_of_dvd_one (hiff.mp hdvd)

/-- Direct `k = 1` criterion from `p % r ≠ 0`: `r ∣ (p - 1) → embDeg p r = 1`. -/
theorem embDeg_eq_one_of_dvd_pred {p r : ℕ} (hr : r.Prime) (hmod : p % r ≠ 0)
    (hdvd : r ∣ (p - 1)) :
    embDeg p r = 1 := by
  haveI : Fact r.Prime := ⟨hr⟩
  rcases pos_and_not_dvd_of_mod_ne_zero hmod with ⟨hp, hndvd⟩
  exact (embDeg_eq_one_iff hp hndvd).mpr hdvd

/-- Anomalous impossibility: prime `p` never divides `p ^ m - 1` for any `m ≥ 1`. -/
theorem anomalous_never_embeds {p m : ℕ} (hp : p.Prime) (hm : 1 ≤ m) :
    ¬ p ∣ (p ^ m - 1) := by
  intro hdvd
  have hpm : p ∣ p ^ m := dvd_pow_self p (by omega)
  have h1le : 1 ≤ p ^ m := Nat.one_le_pow m p hp.pos
  have h1 : p ∣ 1 := by
    have hsub : p ^ m - (p ^ m - 1) = 1 := by omega
    rw [← hsub]
    exact Nat.dvd_sub hpm hdvd
  exact hp.not_dvd_one h1

/-- Supersingular trace-0 criterion (`r ∣ p + 1`, `r ≥ 3`): `¬ r ∣ p` and `embDeg p r = 2`. -/
theorem supersingular_trace_zero_emb_eq_two {p r : ℕ} [Fact r.Prime]
    (hp : 0 < p) (hr3 : 3 ≤ r) (hdvd : r ∣ (p + 1)) :
    ¬ r ∣ p ∧ embDeg p r = 2 := by
  have hndvd : ¬ r ∣ p := by
    intro hdiv
    have h1 : r ∣ 1 := by
      have h := Nat.dvd_sub hdvd hdiv
      simpa using h
    exact (Fact.out : r.Prime).not_dvd_one h1
  have hp_neg : (p : ZMod r) = -1 := by
    have h0 : ((p + 1 : ℕ) : ZMod r) = 0 := (ZMod.natCast_eq_zero_iff (p + 1) r).mpr hdvd
    push_cast at h0
    exact eq_neg_of_add_eq_zero_left h0
  have hdvd2 : embDeg p r ∣ 2 := by
    rw [embDeg, orderOf_dvd_iff_pow_eq_one, hp_neg]
    norm_num
  have hpos := embedding_degree_pos (p := p) (r := r) hndvd
  have hne1 : embDeg p r ≠ 1 := by
    intro h1
    have hp1 : (p : ZMod r) = 1 := by
      have := (embDeg_eq_one_iff hp hndvd).mp h1
      have h0 : ((p - 1 : ℕ) : ZMod r) = 0 := (ZMod.natCast_eq_zero_iff (p - 1) r).mpr this
      rw [Nat.cast_sub hp, Nat.cast_one, sub_eq_zero] at h0
      exact h0
    have h2zero : (2 : ZMod r) = 0 := by
      have : (1 : ZMod r) + 1 = 0 := by
        calc (1 : ZMod r) + 1 = (p : ZMod r) + 1 := by rw [hp1]
          _ = -1 + 1 := by rw [hp_neg]
          _ = 0 := neg_add_cancel 1
      simpa [one_add_one_eq_two] using this
    have hr2 : r ∣ 2 := (ZMod.natCast_eq_zero_iff 2 r).mp (by simpa using h2zero)
    have hle : r ≤ 2 := Nat.le_of_dvd (by norm_num) hr2
    omega
  refine ⟨hndvd, ?_⟩
  have hle2 : embDeg p r ≤ 2 := Nat.le_of_dvd (by norm_num) hdvd2
  omega

/-- Exact `k = 3` criterion (`r ∣ p^2 + p + 1`, `r ≥ 5`): `¬ r ∣ p` and `embDeg p r = 3`. -/
theorem embDeg_eq_three_of_dvd_phi3 {p r : ℕ} [Fact r.Prime]
    (hp : 0 < p) (hr5 : 5 ≤ r) (hdvd : r ∣ (p ^ 2 + p + 1)) :
    ¬ r ∣ p ∧ embDeg p r = 3 := by
  have hndvd : ¬ r ∣ p := by
    intro hdiv
    have h1 : r ∣ 1 := by
      have hpp : r ∣ (p ^ 2 + p) := dvd_add (dvd_pow hdiv (by norm_num : 2 ≠ 0)) hdiv
      have h := Nat.dvd_sub hdvd hpp
      simpa using h
    exact (Fact.out : r.Prime).not_dvd_one h1
  have hphi : (p : ZMod r) ^ 2 + (p : ZMod r) + 1 = 0 := by
    have h0 : ((p ^ 2 + p + 1 : ℕ) : ZMod r) = 0 := (ZMod.natCast_eq_zero_iff _ r).mpr hdvd
    push_cast at h0
    exact h0
  have hdvd3 : embDeg p r ∣ 3 := by
    rw [embDeg, orderOf_dvd_iff_pow_eq_one]
    linear_combination ((p : ZMod r) - 1) * hphi
  have hne1 : embDeg p r ≠ 1 := by
    intro h1
    have hp1 : (p : ZMod r) = 1 := by
      have := (embDeg_eq_one_iff hp hndvd).mp h1
      have h0 : ((p - 1 : ℕ) : ZMod r) = 0 := (ZMod.natCast_eq_zero_iff (p - 1) r).mpr this
      rw [Nat.cast_sub hp, Nat.cast_one, sub_eq_zero] at h0
      exact h0
    have h3zero : (3 : ZMod r) = 0 := by
      rw [hp1] at hphi
      norm_num at hphi
      exact hphi
    have hr3 : r ∣ 3 := (ZMod.natCast_eq_zero_iff 3 r).mp (by simpa using h3zero)
    have hle : r ≤ 3 := Nat.le_of_dvd (by norm_num) hr3
    omega
  refine ⟨hndvd, ?_⟩
  rcases (Nat.prime_three.eq_one_or_self_of_dvd _ hdvd3) with h1 | h3
  · exact absurd h1 hne1
  · exact h3

/-- Exact `k = 4` criterion (`r ∣ p^2 + 1`, `r ≥ 3`): `¬ r ∣ p` and `embDeg p r = 4`. -/
theorem embDeg_eq_four_of_dvd_phi4 {p r : ℕ} [Fact r.Prime]
    (hp : 0 < p) (hr3 : 3 ≤ r) (hdvd : r ∣ (p ^ 2 + 1)) :
    ¬ r ∣ p ∧ embDeg p r = 4 := by
  have hndvd : ¬ r ∣ p := by
    intro hdiv
    have h1 : r ∣ 1 := by
      have hp2 : r ∣ p ^ 2 := dvd_pow hdiv (by norm_num : 2 ≠ 0)
      have h := Nat.dvd_sub hdvd hp2
      simpa using h
    exact (Fact.out : r.Prime).not_dvd_one h1
  have hphi : (p : ZMod r) ^ 2 + 1 = 0 := by
    have h0 : ((p ^ 2 + 1 : ℕ) : ZMod r) = 0 := (ZMod.natCast_eq_zero_iff _ r).mpr hdvd
    push_cast at h0
    exact h0
  have hdvd4 : embDeg p r ∣ 4 := by
    rw [embDeg, orderOf_dvd_iff_pow_eq_one]
    linear_combination ((p : ZMod r) ^ 2 - 1) * hphi
  have hpos := embedding_degree_pos (p := p) (r := r) hndvd
  have hndvd2 : ¬ embDeg p r ∣ 2 := by
    intro h2
    have hp2 : (p : ZMod r) ^ 2 = 1 := (orderOf_dvd_iff_pow_eq_one).mp h2
    have h2zero : (2 : ZMod r) = 0 := by
      have : (1 : ZMod r) + 1 = 0 := by rwa [hp2] at hphi
      simpa [one_add_one_eq_two] using this
    have hr2 : r ∣ 2 := (ZMod.natCast_eq_zero_iff 2 r).mp (by simpa using h2zero)
    have hle : r ≤ 2 := Nat.le_of_dvd (by norm_num) hr2
    omega
  refine ⟨hndvd, ?_⟩
  have hle4 : embDeg p r ≤ 4 := Nat.le_of_dvd (by norm_num) hdvd4
  have hcases : embDeg p r = 1 ∨ embDeg p r = 2 ∨ embDeg p r = 3 ∨ embDeg p r = 4 := by omega
  rcases hcases with h1 | h2 | h3 | h4
  · exfalso; exact hndvd2 (by rw [h1]; norm_num)
  · exfalso; exact hndvd2 (by rw [h2])
  · exfalso; rw [h3] at hdvd4; norm_num at hdvd4
  · exact h4

/-- Exact `k = 6` criterion (`r ∣ p^2 - p + 1`, `r ≥ 5`): `¬ r ∣ p` and `embDeg p r = 6`. -/
theorem embDeg_eq_six_of_dvd_phi6 {p r : ℕ} [Fact r.Prime]
    (hp : 0 < p) (hr5 : 5 ≤ r) (hdvd : r ∣ (p ^ 2 - p + 1)) :
    ¬ r ∣ p ∧ embDeg p r = 6 := by
  have hp_le_sq : p ≤ p ^ 2 := by nlinarith
  have hndvd : ¬ r ∣ p := by
    intro hdiv
    have h1 : r ∣ 1 := by
      have hpp : r ∣ (p ^ 2 - p) := Nat.dvd_sub (dvd_pow hdiv (by norm_num : 2 ≠ 0)) hdiv
      have h := Nat.dvd_sub hdvd hpp
      simpa using h
    exact (Fact.out : r.Prime).not_dvd_one h1
  have hphi : (p : ZMod r) ^ 2 - (p : ZMod r) + 1 = 0 := by
    have h0 : ((p ^ 2 - p + 1 : ℕ) : ZMod r) = 0 := (ZMod.natCast_eq_zero_iff _ r).mpr hdvd
    rw [Nat.cast_add, Nat.cast_sub hp_le_sq, Nat.cast_pow, Nat.cast_one] at h0
    exact h0
  have hp3_neg : (p : ZMod r) ^ 3 = -1 := by
    linear_combination ((p : ZMod r) + 1) * hphi
  have hp3_add : (p : ZMod r) ^ 3 + 1 = 0 := by
    linear_combination hp3_neg
  have hdvd6 : embDeg p r ∣ 6 := by
    rw [embDeg, orderOf_dvd_iff_pow_eq_one]
    linear_combination ((p : ZMod r) ^ 3 - 1) * hp3_add
  have hpos := embedding_degree_pos (p := p) (r := r) hndvd
  have hndvd3 : ¬ embDeg p r ∣ 3 := by
    intro h3
    have hp3 : (p : ZMod r) ^ 3 = 1 := (orderOf_dvd_iff_pow_eq_one).mp h3
    have h2zero : (2 : ZMod r) = 0 := by
      have : (1 : ZMod r) + 1 = 0 := by
        calc (1 : ZMod r) + 1 = (p : ZMod r) ^ 3 + 1 := by rw [hp3]
          _ = -1 + 1 := by rw [hp3_neg]
          _ = 0 := neg_add_cancel 1
      simpa [one_add_one_eq_two] using this
    have hr2 : r ∣ 2 := (ZMod.natCast_eq_zero_iff 2 r).mp (by simpa using h2zero)
    have hle : r ≤ 2 := Nat.le_of_dvd (by norm_num) hr2
    omega
  have hndvd2 : ¬ embDeg p r ∣ 2 := by
    intro h2
    have hp2 : (p : ZMod r) ^ 2 = 1 := (orderOf_dvd_iff_pow_eq_one).mp h2
    have hp_neg1 : (p : ZMod r) = -1 := by
      have hmul : (p : ZMod r) * (p : ZMod r) ^ 2 = (p : ZMod r) ^ 3 := by ring
      rw [hp2, mul_one, hp3_neg] at hmul
      exact hmul
    have h3zero : (3 : ZMod r) = 0 := by
      rw [hp_neg1] at hphi
      norm_num at hphi
      exact hphi
    have hr3 : r ∣ 3 := (ZMod.natCast_eq_zero_iff 3 r).mp (by simpa using h3zero)
    have hle : r ≤ 3 := Nat.le_of_dvd (by norm_num) hr3
    omega
  refine ⟨hndvd, ?_⟩
  have hle6 : embDeg p r ≤ 6 := Nat.le_of_dvd (by norm_num) hdvd6
  have hcases : embDeg p r = 1 ∨ embDeg p r = 2 ∨ embDeg p r = 3 ∨
      embDeg p r = 4 ∨ embDeg p r = 5 ∨ embDeg p r = 6 := by omega
  rcases hcases with h1 | h2 | h3 | h4 | h5 | h6
  · exfalso; exact hndvd2 (by rw [h1]; norm_num)
  · exfalso; exact hndvd2 (by rw [h2])
  · exfalso; exact hndvd3 (by rw [h3])
  · exfalso; rw [h4] at hdvd6; norm_num at hdvd6
  · exfalso; rw [h5] at hdvd6; norm_num at hdvd6
  · exact h6

end MOVEmbeddingDegree
