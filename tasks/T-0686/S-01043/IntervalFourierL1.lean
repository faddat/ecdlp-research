import Mathlib.Analysis.Fourier.ZMod
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.Convex.SpecificFunctions.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic

/-!
# Geometric-Sum Formula and Interval Fourier L1 Norm Bound `Λ(1_{[0,c)}) ≤ ln p + 3` (Task T-0686)

Unconditional Lean 4 formalization of Theorem 3 of S-01002 (Parent `T-0680`, R1):
for any prime `p` and `1 ≤ c < p`, let `phi : ZMod p → ℂ` be the indicator of `{0, ..., c - 1}`
and define its additive Fourier coefficients using `ZMod.stdAddChar`:

  `hatPhi p c lam := (p : ℂ)⁻¹ * ∑ u : ZMod p, intervalInd p c u * (ZMod.stdAddChar (-(lam * u)) : ℂ)`.

We prove unconditionally (no character-sum hypothesis needed):
- **(a)** `hatPhi_geom_sum`: For `lam ≠ 0`, `hatPhi p c lam = (p : ℂ)⁻¹ * (z ^ c - 1) / (z - 1)`
  with `z = (ZMod.stdAddChar (-lam) : ℂ)`.
- **(b)** `norm_hatPhi_le_min`: Pointwise bound
  `‖hatPhi p c lam‖ ≤ min (c : ℝ) (2 / ‖(1 : ℂ) - ZMod.stdAddChar (-lam)‖) / p`,
  plus `norm_hatPhi_zero`: `‖hatPhi p c 0‖ = (c : ℝ) / p ≤ 1`.
- **(c)** `norm_one_sub_circle_exp`: Exact chord identity `‖(1 : ℂ) - Circle.exp t‖ = 2 * |Real.sin (t / 2)|`,
  Jordan's inequality `two_mul_le_sin_pi_mul` (`2 * x ≤ Real.sin (Real.pi * x)` on `[0, 1/2]`),
  and `norm_one_sub_stdAddChar_ge`: `4 * (k : ℝ) / p ≤ ‖(1 : ℂ) - ZMod.stdAddChar (-(k : ZMod p))‖`
  for `1 ≤ k ≤ (p - 1) / 2`, yielding `norm_hatPhi_le_inv_two_mul` (`‖hatPhi p c k‖ ≤ 1 / (2 * k)`).
- **(d)** `sum_inv_le_one_add_log`: Harmonic bound `∑ k ∈ Finset.range m, 1 / (k + 1 : ℝ) ≤ 1 + Real.log m`,
  symmetry `norm_hatPhi_neg` (`‖hatPhi p c (-lam)‖ = ‖hatPhi p c lam‖`), and the final theorem
  `interval_fourier_l1_le_log_add_three`:
  `∑ lam : ZMod p, ‖hatPhi p c lam‖ ≤ Real.log p + 3`.
-/

open scoped BigOperators
open Complex

namespace IntervalFourierL1

/-- Indicator function of the discrete interval `{0, ..., c - 1} ⊆ ZMod p`. -/
def intervalInd (p c : ℕ) [NeZero p] (u : ZMod p) : ℂ :=
  if u.val < c then 1 else 0

/-- Additive Fourier coefficient of `intervalInd p c` at frequency `lam : ZMod p`
    using `ZMod.stdAddChar` from `Mathlib.Analysis.Fourier.ZMod`. -/
noncomputable def hatPhi (p c : ℕ) [NeZero p] (lam : ZMod p) : ℂ :=
  (p : ℂ)⁻¹ * ∑ u : ZMod p, intervalInd p c u * (ZMod.stdAddChar (-(lam * u)) : ℂ)

/-! ## Step (a): Reindexing and Geometric-Sum Formula -/

/-- The additive character `ZMod.stdAddChar` has complex norm `1`. -/
lemma norm_stdAddChar {p : ℕ} [NeZero p] (x : ZMod p) :
    ‖(ZMod.stdAddChar x : ℂ)‖ = 1 := by
  rw [ZMod.stdAddChar_apply]
  exact Circle.norm_coe _

/-- Complex conjugation of `ZMod.stdAddChar x` equals `ZMod.stdAddChar (-x)`. -/
lemma conj_stdAddChar {p : ℕ} [NeZero p] (x : ZMod p) :
    starRingEnd ℂ (ZMod.stdAddChar x : ℂ) = (ZMod.stdAddChar (-x) : ℂ) := by
  have hmul : (ZMod.stdAddChar x : ℂ) * (ZMod.stdAddChar (-x) : ℂ) = 1 := by
    rw [← AddChar.map_add_eq_mul, add_neg_cancel, AddChar.map_zero_eq_one]
  have hnorm : (ZMod.stdAddChar x : ℂ) * starRingEnd ℂ (ZMod.stdAddChar x : ℂ) = 1 := by
    rw [Complex.mul_conj, Complex.normSq_eq_norm_sq, norm_stdAddChar]
    norm_num
  have hne : (ZMod.stdAddChar x : ℂ) ≠ 0 := by
    intro h0; rw [h0, zero_mul] at hmul; exact zero_ne_one hmul
  exact mul_left_cancel₀ hne (hnorm.trans hmul.symm)

/-- Reindex any sum over `ZMod p` as a sum over `Finset.range p`. -/
lemma sum_zmod_eq_sum_range {α : Type*} [AddCommMonoid α] {p : ℕ} [NeZero p]
    (f : ZMod p → α) :
    (∑ u : ZMod p, f u) = ∑ i ∈ Finset.range p, f (i : ZMod p) := by
  rcases Nat.exists_eq_succ_of_ne_zero (NeZero.ne p) with ⟨m, rfl⟩
  rw [← Fin.sum_univ_eq_sum_range (fun i : ℕ => f (i : ZMod (m + 1))) (m + 1)]
  refine Finset.sum_congr rfl fun (u : ZMod (m + 1)) _ => ?_
  congr 1
  exact (ZMod.natCast_zmod_val u).symm

/-- Reindex the interval Fourier sum over `Finset.range c` as a geometric sum. -/
lemma hatPhi_eq_geom_sum_range {p c : ℕ} [NeZero p] (hc : c ≤ p) (lam : ZMod p) :
    hatPhi p c lam =
      (p : ℂ)⁻¹ * ∑ i ∈ Finset.range c, ((ZMod.stdAddChar (-lam) : ℂ)) ^ i := by
  unfold hatPhi
  congr 1
  rw [sum_zmod_eq_sum_range]
  have hsub : Finset.range c ⊆ Finset.range p := Finset.range_mono hc
  rw [← Finset.sum_subset hsub]
  · refine Finset.sum_congr rfl fun i hi => ?_
    have hi_lt_c : i < c := Finset.mem_range.mp hi
    have hi_lt_p : i < p := lt_of_lt_of_le hi_lt_c hc
    have hval : ((i : ZMod p)).val = i := ZMod.val_natCast_of_lt hi_lt_p
    unfold intervalInd
    rw [if_pos (by omega : ((i : ZMod p)).val < c), one_mul]
    have hpow : (ZMod.stdAddChar (-(lam * (i : ZMod p))) : ℂ) =
        ((ZMod.stdAddChar (-lam) : ℂ)) ^ i := by
      have harg : -(lam * (i : ZMod p)) = i • (-lam) := by
        simp [nsmul_eq_mul, mul_comm]
      rw [harg, AddChar.map_nsmul_eq_pow]
    exact hpow
  · intro i hi hni
    have hi_lt_p : i < p := Finset.mem_range.mp hi
    have hge : ¬ i < c := fun h => hni (Finset.mem_range.mpr h)
    have hval : ((i : ZMod p)).val = i := ZMod.val_natCast_of_lt hi_lt_p
    unfold intervalInd
    rw [if_neg (by omega : ¬ ((i : ZMod p)).val < c), zero_mul]

/-- Exact chord identity on the unit circle: `‖1 - exp(t * I)‖ = 2 * |Real.sin (t / 2)|`. -/
theorem norm_one_sub_exp_mul_I (t : ℝ) :
    ‖(1 : ℂ) - Complex.exp ((t : ℂ) * Complex.I)‖ = 2 * |Real.sin (t / 2)| := by
  rw [Complex.exp_mul_I]
  have hsq : ‖(1 : ℂ) - (Complex.cos t + Complex.sin t * Complex.I)‖ ^ 2 =
      (2 * |Real.sin (t / 2)|) ^ 2 := by
    have hre : ((1 : ℂ) - (Complex.cos t + Complex.sin t * Complex.I)).re = 1 - Real.cos t := by
      simp [← Complex.ofReal_cos, ← Complex.ofReal_sin]
    have him : ((1 : ℂ) - (Complex.cos t + Complex.sin t * Complex.I)).im = -Real.sin t := by
      simp [← Complex.ofReal_cos, ← Complex.ofReal_sin]
    rw [← Complex.normSq_eq_norm_sq, Complex.normSq_apply, hre, him]
    have htrig : Real.sin t ^ 2 + Real.cos t ^ 2 = 1 := Real.sin_sq_add_cos_sq t
    have hcos : Real.cos t = 1 - 2 * Real.sin (t / 2) ^ 2 := by
      have h := Real.cos_two_mul' (t / 2)
      rw [show 2 * (t / 2) = t by ring] at h
      have hsc := Real.sin_sq_add_cos_sq (t / 2)
      linarith
    have habs : |Real.sin (t / 2)| ^ 2 = Real.sin (t / 2) ^ 2 := sq_abs _
    nlinarith
  have hnn1 : 0 ≤ ‖(1 : ℂ) - (Complex.cos t + Complex.sin t * Complex.I)‖ := norm_nonneg _
  have hnn2 : 0 ≤ 2 * |Real.sin (t / 2)| := mul_nonneg (by norm_num) (abs_nonneg _)
  nlinarith [sq_nonneg (‖(1 : ℂ) - (Complex.cos t + Complex.sin t * Complex.I)‖ - 2 * |Real.sin (t / 2)|)]

/-- Exact chord identity on `Circle`: `‖1 - Circle.exp t‖ = 2 * |Real.sin (t / 2)|`. -/
theorem norm_one_sub_circle_exp (t : ℝ) :
    ‖(1 : ℂ) - (Circle.exp t : ℂ)‖ = 2 * |Real.sin (t / 2)| := by
  rw [Circle.coe_exp]
  exact norm_one_sub_exp_mul_I t

/-- Exact chord identity for `ZMod.stdAddChar (k : ZMod p)` when `k < p`. -/
lemma norm_one_sub_stdAddChar_nat {p k : ℕ} [NeZero p] (hk : k < p) :
    ‖(1 : ℂ) - (ZMod.stdAddChar (k : ZMod p) : ℂ)‖ =
      2 * |Real.sin (Real.pi * (k : ℝ) / (p : ℝ))| := by
  have hexp : (ZMod.stdAddChar (k : ZMod p) : ℂ) =
      Complex.exp (((2 * Real.pi * (k : ℝ) / (p : ℝ) : ℝ) : ℂ) * Complex.I) := by
    have hcast : (k : ZMod p) = ((k : ℤ) : ZMod p) := by simp
    rw [hcast, ZMod.stdAddChar_coe]
    congr 1
    push_cast
    ring
  rw [hexp, norm_one_sub_exp_mul_I]
  rw [show (2 * Real.pi * (k : ℝ) / (p : ℝ)) / 2 = Real.pi * (k : ℝ) / (p : ℝ) by ring]

/-- Symmetry of chord length under negation: `‖1 - stdAddChar (-x)‖ = ‖1 - stdAddChar x‖`. -/
lemma norm_one_sub_stdAddChar_neg {p : ℕ} [NeZero p] (x : ZMod p) :
    ‖(1 : ℂ) - (ZMod.stdAddChar (-x) : ℂ)‖ = ‖(1 : ℂ) - (ZMod.stdAddChar x : ℂ)‖ := by
  have h : (1 : ℂ) - (ZMod.stdAddChar (-x) : ℂ) =
      starRingEnd ℂ ((1 : ℂ) - (ZMod.stdAddChar x : ℂ)) := by
    rw [map_sub, map_one, conj_stdAddChar]
  rw [h, Complex.norm_conj]

/-- For any nonzero `lam : ZMod p`, `ZMod.stdAddChar (-lam) ≠ 1`. -/
lemma stdAddChar_neg_ne_one {p : ℕ} [NeZero p] {lam : ZMod p} (hlam : lam ≠ 0) :
    (ZMod.stdAddChar (-lam) : ℂ) ≠ 1 := by
  intro h1
  have h0 : ‖(1 : ℂ) - (ZMod.stdAddChar (-lam) : ℂ)‖ = 0 := by rw [h1, sub_self, norm_zero]
  rw [norm_one_sub_stdAddChar_neg] at h0
  have hcast : ((lam.val : ℕ) : ZMod p) = lam := ZMod.natCast_zmod_val lam
  have hlt : lam.val < p := ZMod.val_lt lam
  have hpos : 0 < lam.val :=
    Nat.pos_of_ne_zero (fun h => hlam (by rw [← hcast, h]; simp))
  rw [← hcast, norm_one_sub_stdAddChar_nat hlt] at h0
  have hsin0 : Real.sin (Real.pi * (lam.val : ℝ) / (p : ℝ)) = 0 := by
    have h2 : |Real.sin (Real.pi * (lam.val : ℝ) / (p : ℝ))| = 0 := by linarith
    exact abs_eq_zero.mp h2
  have hr_pos : (0 : ℝ) < (p : ℝ) := Nat.cast_pos.mpr (NeZero.pos p)
  have hgt0 : 0 < Real.pi * (lam.val : ℝ) / (p : ℝ) :=
    div_pos (mul_pos Real.pi_pos (Nat.cast_pos.mpr hpos)) hr_pos
  have hltpi : Real.pi * (lam.val : ℝ) / (p : ℝ) < Real.pi := by
    rw [div_lt_iff₀ hr_pos]
    have hltR : (lam.val : ℝ) < (p : ℝ) := by exact_mod_cast hlt
    nlinarith [Real.pi_pos]
  exact ne_of_gt (Real.sin_pos_of_pos_of_lt_pi hgt0 hltpi) hsin0

/-- Step (a) Main Theorem: Geometric-sum formula for `hatPhi p c lam` at `lam ≠ 0`. -/
theorem hatPhi_geom_sum {p c : ℕ} [NeZero p] (hc : c ≤ p) {lam : ZMod p} (hlam : lam ≠ 0) :
    hatPhi p c lam =
      (p : ℂ)⁻¹ * (((ZMod.stdAddChar (-lam) : ℂ) ^ c - 1) / ((ZMod.stdAddChar (-lam) : ℂ) - 1)) := by
  rw [hatPhi_eq_geom_sum_range hc lam, geom_sum_eq (stdAddChar_neg_ne_one hlam)]

/-! ## Step (b): Pointwise Bounds and Conjugation Symmetry -/

/-- Exact DC coefficient at `lam = 0`: `‖hatPhi p c 0‖ = c / p`. -/
theorem norm_hatPhi_zero {p c : ℕ} [NeZero p] (hc : c ≤ p) :
    ‖hatPhi p c 0‖ = (c : ℝ) / (p : ℝ) := by
  rw [hatPhi_eq_geom_sum_range hc 0]
  simp [div_eq_inv_mul, Complex.norm_natCast]

/-- Pointwise triangle-inequality bound: `‖hatPhi p c lam‖ ≤ c / p`. -/
theorem norm_hatPhi_le_card_div {p c : ℕ} [NeZero p] (hc : c ≤ p) (lam : ZMod p) :
    ‖hatPhi p c lam‖ ≤ (c : ℝ) / (p : ℝ) := by
  rw [hatPhi_eq_geom_sum_range hc lam, norm_mul, norm_inv, Complex.norm_natCast, div_eq_inv_mul]
  gcongr
  calc ‖∑ i ∈ Finset.range c, ((ZMod.stdAddChar (-lam) : ℂ)) ^ i‖
      ≤ ∑ i ∈ Finset.range c, ‖((ZMod.stdAddChar (-lam) : ℂ)) ^ i‖ := norm_sum_le _ _
    _ = ∑ _i ∈ Finset.range c, (1 : ℝ) := by
        refine Finset.sum_congr rfl fun i _ => ?_
        rw [norm_pow, norm_stdAddChar, one_pow]
    _ = (c : ℝ) := by simp

/-- Pointwise geometric-sum chord bound: `‖hatPhi p c lam‖ ≤ (2 / ‖1 - stdAddChar (-lam)‖) / p`. -/
theorem norm_hatPhi_le_two_div_chord {p c : ℕ} [NeZero p] (hc : c ≤ p)
    {lam : ZMod p} (hlam : lam ≠ 0) :
    ‖hatPhi p c lam‖ ≤ (2 / ‖(1 : ℂ) - (ZMod.stdAddChar (-lam) : ℂ)‖) / (p : ℝ) := by
  rw [hatPhi_geom_sum hc hlam, norm_mul, norm_inv, Complex.norm_natCast, norm_div]
  have hnum : ‖(ZMod.stdAddChar (-lam) : ℂ) ^ c - 1‖ ≤ 2 := by
    calc ‖(ZMod.stdAddChar (-lam) : ℂ) ^ c - 1‖
        ≤ ‖(ZMod.stdAddChar (-lam) : ℂ) ^ c‖ + ‖(1 : ℂ)‖ := norm_sub_le _ _
      _ = 1 + 1 := by rw [norm_pow, norm_stdAddChar, one_pow, norm_one]
      _ = 2 := by norm_num
  have hden : ‖(ZMod.stdAddChar (-lam) : ℂ) - 1‖ = ‖(1 : ℂ) - (ZMod.stdAddChar (-lam) : ℂ)‖ :=
    norm_sub_rev _ _
  rw [hden, div_eq_inv_mul (2 / _)]
  have hp_nn : (0 : ℝ) ≤ (p : ℝ)⁻¹ := inv_nonneg.mpr (Nat.cast_nonneg p)
  have hch_nn : 0 ≤ ‖(1 : ℂ) - (ZMod.stdAddChar (-lam) : ℂ)‖ := norm_nonneg _
  exact mul_le_mul_of_nonneg_left (div_le_div_of_nonneg_right hnum hch_nn) hp_nn

/-- Combined Step (b) pointwise bound: `‖hatPhi p c lam‖ ≤ min c (2 / ‖1 - z‖) / p`. -/
theorem norm_hatPhi_le_min {p c : ℕ} [NeZero p] (hc : c ≤ p) {lam : ZMod p} (hlam : lam ≠ 0) :
    ‖hatPhi p c lam‖ ≤
      min (c : ℝ) (2 / ‖(1 : ℂ) - (ZMod.stdAddChar (-lam) : ℂ)‖) / (p : ℝ) := by
  rcases le_total (c : ℝ) (2 / ‖(1 : ℂ) - (ZMod.stdAddChar (-lam) : ℂ)‖) with h | h
  · rw [min_eq_left h]
    exact norm_hatPhi_le_card_div hc lam
  · rw [min_eq_right h]
    exact norm_hatPhi_le_two_div_chord hc hlam

/-- Conjugation symmetry: `‖hatPhi p c (-lam)‖ = ‖hatPhi p c lam‖`. -/
lemma norm_hatPhi_neg {p c : ℕ} [NeZero p] (hc : c ≤ p) (lam : ZMod p) :
    ‖hatPhi p c (-lam)‖ = ‖hatPhi p c lam‖ := by
  have hconj : hatPhi p c (-lam) = starRingEnd ℂ (hatPhi p c lam) := by
    rw [hatPhi_eq_geom_sum_range hc (-lam), hatPhi_eq_geom_sum_range hc lam]
    simp only [map_mul, map_inv₀, map_natCast, map_sum, map_pow, conj_stdAddChar, neg_neg]
  rw [hconj, Complex.norm_conj]

/-! ## Step (c): Jordan's Inequality and Half-Range Frequency Bound -/

/-- Jordan's inequality on `[0, 1/2]`: `2 * x ≤ Real.sin (Real.pi * x)`. -/
theorem two_mul_le_sin_pi_mul {x : ℝ} (hx0 : 0 ≤ x) (hx1 : x ≤ 1 / 2) :
    2 * x ≤ Real.sin (Real.pi * x) := by
  have h1 : 0 ≤ Real.pi * x := mul_nonneg (le_of_lt Real.pi_pos) hx0
  have h2 : Real.pi * x ≤ Real.pi / 2 := by nlinarith [Real.pi_pos]
  have h3 := Real.mul_le_sin h1 h2
  have hcancel : 2 / Real.pi * (Real.pi * x) = 2 * x := by
    field_simp [Real.pi_ne_zero]
  rw [hcancel] at h3
  exact h3

/-- Step (c) chord lower bound: for `1 ≤ k` and `2 * k ≤ p`,
    `4 * k / p ≤ ‖1 - ZMod.stdAddChar (-k)‖`. -/
theorem norm_one_sub_stdAddChar_ge {p k : ℕ} [NeZero p] (hk1 : 1 ≤ k) (hk2 : 2 * k ≤ p) :
    4 * (k : ℝ) / (p : ℝ) ≤ ‖(1 : ℂ) - (ZMod.stdAddChar (-(k : ZMod p)) : ℂ)‖ := by
  have hk_lt : k < p := by omega
  rw [norm_one_sub_stdAddChar_neg, norm_one_sub_stdAddChar_nat hk_lt]
  have hp_pos : (0 : ℝ) < (p : ℝ) := Nat.cast_pos.mpr (NeZero.pos p)
  have hx0 : 0 ≤ (k : ℝ) / (p : ℝ) := div_nonneg (Nat.cast_nonneg k) (le_of_lt hp_pos)
  have hx1 : (k : ℝ) / (p : ℝ) ≤ 1 / 2 := by
    rw [div_le_div_iff₀ hp_pos (by norm_num : (0 : ℝ) < 2)]
    have : (2 * k : ℝ) ≤ (p : ℝ) := by exact_mod_cast hk2
    linarith
  have hj := two_mul_le_sin_pi_mul hx0 hx1
  have harg : Real.pi * ((k : ℝ) / (p : ℝ)) = Real.pi * (k : ℝ) / (p : ℝ) := by ring
  rw [harg] at hj
  have hsin_nn : 0 ≤ Real.sin (Real.pi * (k : ℝ) / (p : ℝ)) := le_trans (by linarith) hj
  rw [abs_of_nonneg hsin_nn]
  have halg : 4 * (k : ℝ) / (p : ℝ) = 2 * (2 * ((k : ℝ) / (p : ℝ))) := by ring
  linarith

/-- Step (c) frequency decay bound: for `1 ≤ k` and `2 * k ≤ p`,
    `‖hatPhi p c (k : ZMod p)‖ ≤ 1 / (2 * k)`. -/
theorem norm_hatPhi_le_inv_two_mul {p c k : ℕ} [NeZero p] (hc : c ≤ p)
    (hk1 : 1 ≤ k) (hk2 : 2 * k ≤ p) :
    ‖hatPhi p c (k : ZMod p)‖ ≤ 1 / (2 * (k : ℝ)) := by
  have hk_lt : k < p := by omega
  have hne : (k : ZMod p) ≠ 0 := by
    intro h0
    have hval := ZMod.val_natCast_of_lt hk_lt
    rw [h0, ZMod.val_zero] at hval
    omega
  have h1 := norm_hatPhi_le_two_div_chord hc hne
  have hchord := norm_one_sub_stdAddChar_ge (p := p) hk1 hk2
  have hp_pos : (0 : ℝ) < (p : ℝ) := Nat.cast_pos.mpr (NeZero.pos p)
  have hk_pos : (0 : ℝ) < (k : ℝ) := Nat.cast_pos.mpr (by omega)
  have hlb_pos : 0 < 4 * (k : ℝ) / (p : ℝ) := div_pos (by linarith) hp_pos
  have h2 : 2 / ‖(1 : ℂ) - (ZMod.stdAddChar (-(k : ZMod p)) : ℂ)‖ ≤
      2 / (4 * (k : ℝ) / (p : ℝ)) :=
    div_le_div_of_nonneg_left (by norm_num) hlb_pos hchord
  have h3 : (2 / (4 * (k : ℝ) / (p : ℝ))) / (p : ℝ) = 1 / (2 * (k : ℝ)) := by
    field_simp [ne_of_gt hp_pos, ne_of_gt hk_pos]
    ring
  calc ‖hatPhi p c (k : ZMod p)‖
      ≤ (2 / ‖(1 : ℂ) - (ZMod.stdAddChar (-(k : ZMod p)) : ℂ)‖) / (p : ℝ) := h1
    _ ≤ (2 / (4 * (k : ℝ) / (p : ℝ))) / (p : ℝ) :=
        div_le_div_of_nonneg_right h2 (le_of_lt hp_pos)
    _ = 1 / (2 * (k : ℝ)) := h3

/-! ## Step (d): Harmonic Bound and Final Interval Fourier L1 Theorem -/

/-- Harmonic upper bound: for `m ≥ 1`, `∑ k ∈ Finset.range m, 1 / (k + 1 : ℝ) ≤ 1 + Real.log m`. -/
theorem sum_inv_le_one_add_log {m : ℕ} (hm : 1 ≤ m) :
    (∑ k ∈ Finset.range m, (1 : ℝ) / ((k : ℝ) + 1)) ≤ 1 + Real.log (m : ℝ) := by
  induction m with
  | zero => omega
  | succ m ih =>
    cases m with
    | zero => simp
    | succ n =>
      have hm1 : 1 ≤ n + 1 := by omega
      have hih := ih hm1
      rw [Finset.sum_range_succ]
      set a : ℝ := ((n + 1 : ℕ) : ℝ)
      have ha_pos : 0 < a := Nat.cast_pos.mpr (by omega)
      have ha1_pos : 0 < a + 1 := by linarith
      have hexp := Real.add_one_le_exp (-(1 / (a + 1)))
      have hlhs : -(1 / (a + 1)) + 1 = a / (a + 1) := by
        field_simp [ne_of_gt ha1_pos]
        ring
      rw [hlhs] at hexp
      have hlog : Real.log (a / (a + 1)) ≤ -(1 / (a + 1)) := by
        calc Real.log (a / (a + 1))
            ≤ Real.log (Real.exp (-(1 / (a + 1)))) :=
              Real.log_le_log (div_pos ha_pos ha1_pos) hexp
          _ = -(1 / (a + 1)) := Real.log_exp _
      rw [Real.log_div (ne_of_gt ha_pos) (ne_of_gt ha1_pos)] at hlog
      have hstep : 1 / (a + 1) ≤ Real.log (a + 1) - Real.log a := by linarith
      have hcast1 : ((n + 1 : ℕ) : ℝ) + 1 = a + 1 := rfl
      have hcast2 : ((n + 1 + 1 : ℕ) : ℝ) = a + 1 := by push_cast [a]; ring
      rw [hcast1, hcast2]
      linarith

/-- Helper: split a sum over `range (2 * m + 1)` into `g 0`, the lower half `1..m`,
    and the upper half `2m+1 - k` for `k = 1..m`. -/
private lemma sum_range_two_mul_add_one (g : ℕ → ℝ) (m : ℕ) :
    (∑ i ∈ Finset.range (2 * m + 1), g i) =
      g 0 + (∑ k ∈ Finset.range m, g (k + 1)) +
      (∑ k ∈ Finset.range m, g (2 * m + 1 - (k + 1))) := by
  rw [Finset.sum_range_succ']
  have hsplit : (∑ i ∈ Finset.range (2 * m), g (i + 1)) =
      (∑ k ∈ Finset.range m, g (k + 1)) +
      (∑ k ∈ Finset.range m, g (2 * m + 1 - (k + 1))) := by
    rw [show 2 * m = m + m by ring, Finset.sum_range_add]
    congr 1
    refine Finset.sum_bij (fun k _ => m - 1 - k) ?_ ?_ ?_ ?_
    · intro k hk
      have hk' : k < m := Finset.mem_range.mp hk
      exact Finset.mem_range.mpr (by omega)
    · intro k1 hk1 k2 hk2 hEq
      have h1 : k1 < m := Finset.mem_range.mp hk1
      have h2 : k2 < m := Finset.mem_range.mp hk2
      omega
    · intro b hb
      have hb' : b < m := Finset.mem_range.mp hb
      exact ⟨m - 1 - b, Finset.mem_range.mpr (by omega), by omega⟩
    · intro k hk
      have hk' : k < m := Finset.mem_range.mp hk
      congr 1
      omega
  linarith

/-- Final Theorem (T-0686): For any prime `p` and `1 ≤ c < p`, the additive Fourier `ℓ¹` norm
    of the interval indicator `1_{[0,c)}` satisfies `∑ lam : ZMod p, ‖hatPhi p c lam‖ ≤ Real.log p + 3`
    (in fact `≤ Real.log p + 2`). -/
theorem interval_fourier_l1_le_log_add_three {p c : ℕ} (hp : Nat.Prime p)
    (_hc1 : 1 ≤ c) (hcp : c < p) :
    haveI : NeZero p := ⟨hp.ne_zero⟩
    (∑ lam : ZMod p, ‖hatPhi p c lam‖) ≤ Real.log (p : ℝ) + 3 := by
  haveI : NeZero p := ⟨hp.ne_zero⟩
  have hc : c ≤ p := le_of_lt hcp
  have hp_pos : (0 : ℝ) < (p : ℝ) := Nat.cast_pos.mpr hp.pos
  -- Handle `p = 2` directly (`c = 1`, total `ℓ¹` norm is `≤ 1 ≤ log 2 + 3`).
  by_cases hp2 : p = 2
  · subst hp2
    have hterm : ∀ lam : ZMod 2, ‖hatPhi 2 c lam‖ ≤ (c : ℝ) / (2 : ℝ) :=
      fun lam => norm_hatPhi_le_card_div hc lam
    have hsum : (∑ lam : ZMod 2, ‖hatPhi 2 c lam‖) ≤ (2 : ℝ) * ((c : ℝ) / 2) := by
      calc (∑ lam : ZMod 2, ‖hatPhi 2 c lam‖)
          ≤ ∑ _lam : ZMod 2, (c : ℝ) / 2 := Finset.sum_le_sum fun lam _ => hterm lam
        _ = (2 : ℝ) * ((c : ℝ) / 2) := by simp
    have hc_le1 : (c : ℝ) ≤ 1 := by exact_mod_cast (show c ≤ 1 by omega)
    have hlog_nn : 0 ≤ Real.log (2 : ℝ) := Real.log_nonneg (by norm_num)
    rw [Nat.cast_ofNat]
    linarith
  -- Odd prime `p ≥ 3`: write `p = 2 * m + 1` with `m = (p - 1) / 2 ≥ 1`.
  · have hp_odd : Odd p := hp.odd_of_ne_two hp2
    rcases hp_odd with ⟨m, hm_eq⟩
    have hm1 : 1 ≤ m := by
      have hp3 : 3 ≤ p := by have := hp.two_le; omega
      omega
    -- Split `∑_{lam : ZMod p} = ‖hatPhi 0‖ + ∑_{k=1}^m ‖hatPhi k‖ + ∑_{k=1}^m ‖hatPhi (p - k)‖`.
    rw [sum_zmod_eq_sum_range]
    have hrange : (∑ i ∈ Finset.range p, ‖hatPhi p c (i : ZMod p)‖) =
        ‖hatPhi p c 0‖ +
        (∑ k ∈ Finset.range m, ‖hatPhi p c ((k + 1 : ℕ) : ZMod p)‖) +
        (∑ k ∈ Finset.range m, ‖hatPhi p c ((p - (k + 1) : ℕ) : ZMod p)‖) := by
      have h := sum_range_two_mul_add_one (fun i => ‖hatPhi p c (i : ZMod p)‖) m
      simpa [hm_eq] using h
    rw [hrange]
    -- Bound each of the three pieces
    have h0 : ‖hatPhi p c 0‖ ≤ 1 := by
      rw [norm_hatPhi_zero hc, div_le_one hp_pos]
      exact_mod_cast hc
    have hsymm : (∑ k ∈ Finset.range m, ‖hatPhi p c ((p - (k + 1) : ℕ) : ZMod p)‖) =
        ∑ k ∈ Finset.range m, ‖hatPhi p c ((k + 1 : ℕ) : ZMod p)‖ := by
      refine Finset.sum_congr rfl fun k hk => ?_
      have hk_lt : k < m := Finset.mem_range.mp hk
      have hneg : ((p - (k + 1) : ℕ) : ZMod p) = -((k + 1 : ℕ) : ZMod p) := by
        have hle : k + 1 ≤ p := by omega
        rw [Nat.cast_sub hle, ZMod.natCast_self, zero_sub]
      rw [hneg, norm_hatPhi_neg hc]
    rw [hsymm]
    have hhalf : (∑ k ∈ Finset.range m, ‖hatPhi p c ((k + 1 : ℕ) : ZMod p)‖) ≤
        (1 / 2 : ℝ) * ∑ k ∈ Finset.range m, (1 : ℝ) / ((k : ℝ) + 1) := by
      rw [Finset.mul_sum]
      refine Finset.sum_le_sum fun k hk => ?_
      have hk_lt : k < m := Finset.mem_range.mp hk
      have hbound := norm_hatPhi_le_inv_two_mul (p := p) (c := c) (k := k + 1) hc (by omega) (by omega)
      have hcast : (1 : ℝ) / (2 * ((k + 1 : ℕ) : ℝ)) = (1 / 2 : ℝ) * (1 / ((k : ℝ) + 1)) := by
        push_cast
        have hkpos : (0 : ℝ) < (k : ℝ) + 1 := by positivity
        field_simp [ne_of_gt hkpos]
      rw [hcast] at hbound
      exact hbound
    have hharm := sum_inv_le_one_add_log hm1
    have hlog_le : Real.log (m : ℝ) ≤ Real.log (p : ℝ) :=
      Real.log_le_log (Nat.cast_pos.mpr (by omega)) (by exact_mod_cast (show m ≤ p by omega))
    linarith

end IntervalFourierL1
