import Mathlib.Analysis.Fourier.ZMod
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.Convex.SpecificFunctions.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic

/-!
# Interval Fourier L1 Bound and Master 1-Probe Bound Modulo Artin–Schreier Unit (Task T-0680)

Self-contained, zero-sorry Lean 4 formalization synthesizing the elementary analytic part of the
interval-probe barrier for subgroup Fourier analysis on finite abelian groups `G ≃ Q × ZMod r`:

## Part 1: Additive Fourier Analysis of `[0, c) ⊆ ZMod p` (synthesizing verified T-0686)
- `hatPhi_geom_sum`: For `lam ≠ 0`, `hatPhi p c lam = (p : ℂ)⁻¹ * (z^c - 1) / (z - 1)` with
  `z = (ZMod.stdAddChar (-lam) : ℂ)`.
- `norm_hatPhi_le_min`: `‖hatPhi p c lam‖ ≤ min c (2 / ‖1 - z‖) / p`.
- `norm_one_sub_exp_mul_I`, `two_mul_le_sin_pi_mul`, `norm_one_sub_stdAddChar_ge`,
  `norm_hatPhi_le_inv_two_mul`: Exact chord identity, Jordan's inequality, and `1/(2k)` decay.
- `sum_inv_le_one_add_log` and `interval_fourier_l1_le_log_add_three`:
  `∑ lam : ZMod p, ‖hatPhi p c lam‖ ≤ Real.log p + 3` (and non-DC sum `≤ Real.log p + 1`).

## Part 2: Character Orthogonality and Fourier Inversion on `ZMod`
- `sum_stdAddChar_mul_eq`: `∑ x : ZMod n, ZMod.stdAddChar (a * x) = if a = 0 then n else 0`.
- `fourier_inversion_zmod` and `intervalInd_fourier_inversion`:
  `intervalInd p c v = ∑ lam : ZMod p, hatPhi p c lam * ZMod.stdAddChar (lam * v)`.

## Part 3: Subgroup Fourier Bound Modulo Explicit Artin–Schreier Shift-Unit Hypothesis
- `ArtinSchreierShiftUnit Q r`: Explicit structure packaging a complex observable `F : Q × ZMod r → ℂ`
  with `‖F x‖ ≤ 1` and the off-diagonal shift-autocorrelation bound
  `∀ d ≠ 0, ‖∑ q, ∑ n, F (q, n + d) * conj (F (q, n))‖ ≤ B`.
- `coset_dft_sq_sum_eq_shift_sum`: Exact Plancherel/autocorrelation identity over all cosets `q : Q`.
- `subgroup_fourier_bound_exact` and `subgroup_fourier_bound`:
  `‖cosetDFT u.F q₀ ξ‖ ≤ Real.sqrt ((|Q| + u.B) / r)`.

## Part 4: Master 1-Probe Bound for Reading Functions and Pole Truncation
- `ReadingFunctionASUnit Q r p`: Explicit structure packaging a reading function `f : Q × ZMod r → ZMod p`
  and the Artin–Schreier shift-sum bound
  `∀ lam ≠ 0, ∀ d ≠ 0, ‖∑ q, ∑ n, ZMod.stdAddChar (lam * (f (q, n + d) - f (q, n)))‖ ≤ B`.
- `master_weighted_probe_bound`: For any readout `φ : ZMod p → ℂ` with Fourier coefficients `c`
  and any nonzero subgroup frequency `ξ ≠ 0`,
  `‖cosetDFT (fun x => φ (u.f x)) q₀ ξ‖ ≤ (∑ lam ≠ 0, ‖c lam‖) * Real.sqrt ((|Q| + u.B) / r)`.
- `master_interval_probe_bound`: For any prime `p`, `1 ≤ c < p`, `u : ReadingFunctionASUnit Q r p`,
  coset `q₀ : Q`, and `ξ ≠ 0`,
  `‖cosetDFT (fun x => intervalInd p c (u.f x)) q₀ ξ‖ ≤ (Real.log p + 3) * Real.sqrt ((|Q| + u.B) / r)`.
- `subgroupDFT_diff_bound` and `master_interval_probe_bound_with_poles`:
  Truncation bound when an actual curve probe sequence differs on a finite pole/exception set `S`.
-/

open scoped BigOperators
open Complex

namespace IntervalMasterProbeBound

/-! ## Part 1: Geometric-Sum Formula and Interval Fourier L1 Bound -/

/-- Indicator function of the discrete interval `{0, ..., c - 1} ⊆ ZMod p`. -/
def intervalInd (p c : ℕ) [NeZero p] (u : ZMod p) : ℂ :=
  if u.val < c then 1 else 0

/-- Additive Fourier coefficient of `intervalInd p c` at frequency `lam : ZMod p`
    using `ZMod.stdAddChar` from `Mathlib.Analysis.Fourier.ZMod`. -/
noncomputable def hatPhi (p c : ℕ) [NeZero p] (lam : ZMod p) : ℂ :=
  (p : ℂ)⁻¹ * ∑ u : ZMod p, intervalInd p c u * (ZMod.stdAddChar (-(lam * u)) : ℂ)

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
    have harg : -(lam * (i : ZMod p)) = i • (-lam) := by
      simp [nsmul_eq_mul, mul_comm]
    rw [harg, AddChar.map_nsmul_eq_pow]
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

/-- For any nonzero `a : ZMod n`, `ZMod.stdAddChar a ≠ 1`. -/
lemma stdAddChar_ne_one {n : ℕ} [NeZero n] {a : ZMod n} (ha : a ≠ 0) :
    (ZMod.stdAddChar a : ℂ) ≠ 1 := by
  have hneg : -a ≠ 0 := neg_ne_zero.mpr ha
  simpa using stdAddChar_neg_ne_one hneg

/-- Geometric-sum formula for `hatPhi p c lam` at `lam ≠ 0`. -/
theorem hatPhi_geom_sum {p c : ℕ} [NeZero p] (hc : c ≤ p) {lam : ZMod p} (hlam : lam ≠ 0) :
    hatPhi p c lam =
      (p : ℂ)⁻¹ * (((ZMod.stdAddChar (-lam) : ℂ) ^ c - 1) / ((ZMod.stdAddChar (-lam) : ℂ) - 1)) := by
  rw [hatPhi_eq_geom_sum_range hc lam, geom_sum_eq (stdAddChar_neg_ne_one hlam)]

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

/-- Combined pointwise bound: `‖hatPhi p c lam‖ ≤ min c (2 / ‖1 - z‖) / p`. -/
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

/-- Chord lower bound: for `1 ≤ k` and `2 * k ≤ p`, `4 * k / p ≤ ‖1 - ZMod.stdAddChar (-k)‖`. -/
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

/-- Frequency decay bound: for `1 ≤ k` and `2 * k ≤ p`, `‖hatPhi p c (k : ZMod p)‖ ≤ 1 / (2 * k)`. -/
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

/-- Helper: split a sum over `range (2 * m + 1)` into `g 0`, `1..m`, and `(2m+1)-k` for `1..m`. -/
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

/-- Sharp interval Fourier `ℓ¹` bound: for any prime `p` and `1 ≤ c < p`,
    `∑ lam : ZMod p, ‖hatPhi p c lam‖ ≤ Real.log p + 2`. -/
theorem interval_fourier_l1_le_log_add_two {p c : ℕ} (hp : Nat.Prime p)
    (_hc1 : 1 ≤ c) (hcp : c < p) :
    haveI : NeZero p := ⟨hp.ne_zero⟩
    (∑ lam : ZMod p, ‖hatPhi p c lam‖) ≤ Real.log (p : ℝ) + 2 := by
  haveI : NeZero p := ⟨hp.ne_zero⟩
  have hc : c ≤ p := le_of_lt hcp
  have hp_pos : (0 : ℝ) < (p : ℝ) := Nat.cast_pos.mpr hp.pos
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
  · have hp_odd : Odd p := hp.odd_of_ne_two hp2
    rcases hp_odd with ⟨m, hm_eq⟩
    have hm1 : 1 ≤ m := by
      have hp3 : 3 ≤ p := by have := hp.two_le; omega
      omega
    rw [sum_zmod_eq_sum_range]
    have hrange : (∑ i ∈ Finset.range p, ‖hatPhi p c (i : ZMod p)‖) =
        ‖hatPhi p c 0‖ +
        (∑ k ∈ Finset.range m, ‖hatPhi p c ((k + 1 : ℕ) : ZMod p)‖) +
        (∑ k ∈ Finset.range m, ‖hatPhi p c ((p - (k + 1) : ℕ) : ZMod p)‖) := by
      have h := sum_range_two_mul_add_one (fun i => ‖hatPhi p c (i : ZMod p)‖) m
      simpa [hm_eq] using h
    rw [hrange]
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

/-- Interval Fourier `ℓ¹` bound (task statement): for any prime `p` and `1 ≤ c < p`,
    `∑ lam : ZMod p, ‖hatPhi p c lam‖ ≤ Real.log p + 3`. -/
theorem interval_fourier_l1_le_log_add_three {p c : ℕ} (hp : Nat.Prime p)
    (hc1 : 1 ≤ c) (hcp : c < p) :
    haveI : NeZero p := ⟨hp.ne_zero⟩
    (∑ lam : ZMod p, ‖hatPhi p c lam‖) ≤ Real.log (p : ℝ) + 3 := by
  haveI : NeZero p := ⟨hp.ne_zero⟩
  have h := interval_fourier_l1_le_log_add_two hp hc1 hcp
  linarith

/-! ## Part 2: Character Orthogonality and Fourier Inversion on `ZMod` -/

/-- Additive character orthogonality on `ZMod n`:
    `∑ x : ZMod n, ZMod.stdAddChar (a * x) = if a = 0 then n else 0`. -/
theorem sum_stdAddChar_mul_eq {n : ℕ} [NeZero n] (a : ZMod n) :
    (∑ x : ZMod n, (ZMod.stdAddChar (a * x) : ℂ)) = if a = 0 then (n : ℂ) else 0 := by
  by_cases ha : a = 0
  · subst ha
    simp [ZMod.card]
  · rw [if_neg ha, sum_zmod_eq_sum_range]
    have hpow : (∑ i ∈ Finset.range n, (ZMod.stdAddChar (a * (i : ZMod n)) : ℂ)) =
        ∑ i ∈ Finset.range n, ((ZMod.stdAddChar a : ℂ)) ^ i := by
      refine Finset.sum_congr rfl fun i _ => ?_
      have harg : a * (i : ZMod n) = i • a := by simp [nsmul_eq_mul, mul_comm]
      rw [harg, AddChar.map_nsmul_eq_pow]
    rw [hpow, geom_sum_eq (stdAddChar_ne_one ha)]
    have hpow_n : ((ZMod.stdAddChar a : ℂ)) ^ n = 1 := by
      rw [← AddChar.map_nsmul_eq_pow]
      have hzero : n • a = 0 := by simp [nsmul_eq_mul]
      rw [hzero, AddChar.map_zero_eq_one]
    rw [hpow_n, sub_self, zero_div]

/-- Additive Fourier inversion on `ZMod p` for any function `g : ZMod p → ℂ`. -/
theorem fourier_inversion_zmod {p : ℕ} [NeZero p] (g : ZMod p → ℂ) (v : ZMod p) :
    g v = ∑ lam : ZMod p,
      ((p : ℂ)⁻¹ * ∑ u : ZMod p, g u * (ZMod.stdAddChar (-(lam * u)) : ℂ)) *
        (ZMod.stdAddChar (lam * v) : ℂ) := by
  have hp_ne : (p : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr (NeZero.ne p)
  have h1 : (∑ lam : ZMod p,
      ((p : ℂ)⁻¹ * ∑ u : ZMod p, g u * (ZMod.stdAddChar (-(lam * u)) : ℂ)) *
        (ZMod.stdAddChar (lam * v) : ℂ)) =
      (p : ℂ)⁻¹ * ∑ u : ZMod p,
        g u * ∑ lam : ZMod p, (ZMod.stdAddChar ((v - u) * lam) : ℂ) := by
    calc (∑ lam : ZMod p,
            ((p : ℂ)⁻¹ * ∑ u : ZMod p, g u * (ZMod.stdAddChar (-(lam * u)) : ℂ)) *
              (ZMod.stdAddChar (lam * v) : ℂ))
        = (p : ℂ)⁻¹ * ∑ lam : ZMod p,
            (∑ u : ZMod p, g u * (ZMod.stdAddChar (-(lam * u)) : ℂ)) *
              (ZMod.stdAddChar (lam * v) : ℂ) := by
          rw [Finset.mul_sum]
          refine Finset.sum_congr rfl fun lam _ => by ring
      _ = (p : ℂ)⁻¹ * ∑ lam : ZMod p, ∑ u : ZMod p,
            g u * (ZMod.stdAddChar ((v - u) * lam) : ℂ) := by
          congr 1
          refine Finset.sum_congr rfl fun lam _ => ?_
          rw [Finset.sum_mul]
          refine Finset.sum_congr rfl fun u _ => ?_
          rw [mul_assoc, ← AddChar.map_add_eq_mul]
          congr 2
          ring
      _ = (p : ℂ)⁻¹ * ∑ u : ZMod p, ∑ lam : ZMod p,
            g u * (ZMod.stdAddChar ((v - u) * lam) : ℂ) := by
          rw [Finset.sum_comm]
      _ = (p : ℂ)⁻¹ * ∑ u : ZMod p,
            g u * ∑ lam : ZMod p, (ZMod.stdAddChar ((v - u) * lam) : ℂ) := by
          congr 1
          refine Finset.sum_congr rfl fun u _ => ?_
          rw [Finset.mul_sum]
  rw [h1]
  have hinner : (∑ u : ZMod p, g u * ∑ lam : ZMod p, (ZMod.stdAddChar ((v - u) * lam) : ℂ)) =
      g v * (p : ℂ) := by
    have hrew : (∑ u : ZMod p, g u * ∑ lam : ZMod p, (ZMod.stdAddChar ((v - u) * lam) : ℂ)) =
        ∑ u : ZMod p, if u = v then g u * (p : ℂ) else 0 := by
      refine Finset.sum_congr rfl fun u _ => ?_
      rw [sum_stdAddChar_mul_eq (v - u)]
      by_cases huv : u = v
      · subst huv; simp
      · have hne : v - u ≠ 0 := sub_ne_zero.mpr (Ne.symm huv)
        simp [huv, hne]
    rw [hrew, Finset.sum_ite_eq' Finset.univ v]
    simp
  rw [hinner]
  field_simp [hp_ne]

/-- Fourier inversion specialized to the interval indicator `intervalInd p c`. -/
theorem intervalInd_fourier_inversion {p c : ℕ} [NeZero p] (v : ZMod p) :
    intervalInd p c v = ∑ lam : ZMod p, hatPhi p c lam * (ZMod.stdAddChar (lam * v) : ℂ) := by
  simpa [hatPhi] using fourier_inversion_zmod (intervalInd p c) v

/-! ## Part 3: Subgroup Fourier Bound Modulo Explicit Artin–Schreier Shift Unit -/

/-- Normalized subgroup discrete Fourier transform of `a : ZMod r → ℂ` at frequency `ξ : ZMod r`. -/
noncomputable def subgroupDFT {r : ℕ} [NeZero r] (a : ZMod r → ℂ) (ξ : ZMod r) : ℂ :=
  (r : ℂ)⁻¹ * ∑ n : ZMod r, a n * (ZMod.stdAddChar (-(ξ * n)) : ℂ)

/-- Normalized subgroup DFT restricted to coset `q : Q` of a group-indexed function `F : Q × ZMod r → ℂ`. -/
noncomputable def cosetDFT {Q : Type*} {r : ℕ} [NeZero r]
    (F : Q × ZMod r → ℂ) (q : Q) (ξ : ZMod r) : ℂ :=
  subgroupDFT (fun n => F (q, n)) ξ

/-- Explicit Artin–Schreier character-sum shift-unit hypothesis for a bounded observable `F` on
    a finite abelian group decomposed as cosets `Q` of a cyclic subgroup `ZMod r`:
    every nontrivial subgroup shift `d ≠ 0` has global shift-autocorrelation norm at most `B`. -/
structure ArtinSchreierShiftUnit (Q : Type*) [Fintype Q] (r : ℕ) [NeZero r] where
  /-- Complex observable on the group `Q × ZMod r`. -/
  F : Q × ZMod r → ℂ
  /-- Uniform character-sum upper bound `B ≥ 0` on nontrivial subgroup shifts `d ≠ 0`. -/
  B : ℝ
  B_nonneg : 0 ≤ B
  /-- Pointwise unit-disk bound `‖F x‖ ≤ 1`. -/
  norm_le_one : ∀ x : Q × ZMod r, ‖F x‖ ≤ 1
  /-- Off-diagonal shift autocorrelation bound (the Artin–Schreier character-sum unit). -/
  shift_sum_bound : ∀ d : ZMod r, d ≠ 0 →
    ‖∑ q : Q, ∑ n : ZMod r, F (q, n + d) * starRingEnd ℂ (F (q, n))‖ ≤ B

/-- Exact coset-summed squared-Fourier autocorrelation identity:
    `∑ q, ‖cosetDFT F q ξ‖^2 = r⁻² ∑ d, ψ(-ξ d) ∑ q, ∑ n, F(q, n+d) conj(F(q, n))`. -/
theorem coset_dft_sq_sum_eq_shift_sum {Q : Type*} [Fintype Q] {r : ℕ} [NeZero r]
    (F : Q × ZMod r → ℂ) (ξ : ZMod r) :
    ((∑ q : Q, ‖cosetDFT F q ξ‖ ^ 2 : ℝ) : ℂ) =
      ((r : ℂ) ^ 2)⁻¹ * ∑ d : ZMod r,
        (ZMod.stdAddChar (-(ξ * d)) : ℂ) *
          (∑ q : Q, ∑ n : ZMod r, F (q, n + d) * starRingEnd ℂ (F (q, n))) := by
  have hsingle : ∀ q : Q,
      ((‖cosetDFT F q ξ‖ ^ 2 : ℝ) : ℂ) =
        ((r : ℂ) ^ 2)⁻¹ * ∑ d : ZMod r,
          (ZMod.stdAddChar (-(ξ * d)) : ℂ) *
            ∑ n : ZMod r, F (q, n + d) * starRingEnd ℂ (F (q, n)) := by
    intro q
    have hnorm : ((‖cosetDFT F q ξ‖ ^ 2 : ℝ) : ℂ) =
        cosetDFT F q ξ * starRingEnd ℂ (cosetDFT F q ξ) := by
      rw [Complex.mul_conj, Complex.normSq_eq_norm_sq]
    rw [hnorm]
    unfold cosetDFT subgroupDFT
    have hconj : starRingEnd ℂ
        ((r : ℂ)⁻¹ * ∑ n : ZMod r, F (q, n) * (ZMod.stdAddChar (-(ξ * n)) : ℂ)) =
        (r : ℂ)⁻¹ * ∑ n : ZMod r, starRingEnd ℂ (F (q, n)) * (ZMod.stdAddChar (ξ * n) : ℂ) := by
      simp only [map_mul, map_inv₀, map_natCast, map_sum, conj_stdAddChar, neg_neg]
    rw [hconj]
    have hfact :
        ((r : ℂ)⁻¹ * ∑ m : ZMod r, F (q, m) * (ZMod.stdAddChar (-(ξ * m)) : ℂ)) *
        ((r : ℂ)⁻¹ * ∑ n : ZMod r, starRingEnd ℂ (F (q, n)) * (ZMod.stdAddChar (ξ * n) : ℂ)) =
        ((r : ℂ) ^ 2)⁻¹ *
          ((∑ m : ZMod r, F (q, m) * (ZMod.stdAddChar (-(ξ * m)) : ℂ)) *
           (∑ n : ZMod r, starRingEnd ℂ (F (q, n)) * (ZMod.stdAddChar (ξ * n) : ℂ))) := by
      ring
    rw [hfact]
    congr 1
    rw [Finset.sum_mul_sum, Finset.sum_comm]
    have hshift : (∑ n : ZMod r, ∑ m : ZMod r,
        F (q, m) * (ZMod.stdAddChar (-(ξ * m)) : ℂ) *
          (starRingEnd ℂ (F (q, n)) * (ZMod.stdAddChar (ξ * n) : ℂ))) =
        ∑ n : ZMod r, ∑ d : ZMod r,
          (ZMod.stdAddChar (-(ξ * d)) : ℂ) * (F (q, n + d) * starRingEnd ℂ (F (q, n))) := by
      refine Finset.sum_congr rfl fun n _ => ?_
      rw [← Equiv.sum_comp (Equiv.addLeft n)]
      refine Finset.sum_congr rfl fun d _ => ?_
      change F (q, n + d) * (ZMod.stdAddChar (-(ξ * (n + d))) : ℂ) *
          (starRingEnd ℂ (F (q, n)) * (ZMod.stdAddChar (ξ * n) : ℂ)) =
        (ZMod.stdAddChar (-(ξ * d)) : ℂ) * (F (q, n + d) * starRingEnd ℂ (F (q, n)))
      have hchar : (ZMod.stdAddChar (-(ξ * (n + d))) : ℂ) * (ZMod.stdAddChar (ξ * n) : ℂ) =
          (ZMod.stdAddChar (-(ξ * d)) : ℂ) := by
        rw [← AddChar.map_add_eq_mul]
        congr 1
        ring
      calc F (q, n + d) * (ZMod.stdAddChar (-(ξ * (n + d))) : ℂ) *
              (starRingEnd ℂ (F (q, n)) * (ZMod.stdAddChar (ξ * n) : ℂ))
          = ((ZMod.stdAddChar (-(ξ * (n + d))) : ℂ) * (ZMod.stdAddChar (ξ * n) : ℂ)) *
              (F (q, n + d) * starRingEnd ℂ (F (q, n))) := by ring
        _ = (ZMod.stdAddChar (-(ξ * d)) : ℂ) * (F (q, n + d) * starRingEnd ℂ (F (q, n))) := by
            rw [hchar]
    rw [hshift, Finset.sum_comm]
    refine Finset.sum_congr rfl fun d _ => ?_
    rw [Finset.mul_sum]
  rw [Complex.ofReal_sum]
  calc (∑ q : Q, ((‖cosetDFT F q ξ‖ ^ 2 : ℝ) : ℂ))
      = ∑ q : Q, ((r : ℂ) ^ 2)⁻¹ * ∑ d : ZMod r,
          (ZMod.stdAddChar (-(ξ * d)) : ℂ) *
            ∑ n : ZMod r, F (q, n + d) * starRingEnd ℂ (F (q, n)) :=
        Finset.sum_congr rfl fun q _ => hsingle q
    _ = ((r : ℂ) ^ 2)⁻¹ * ∑ q : Q, ∑ d : ZMod r,
          (ZMod.stdAddChar (-(ξ * d)) : ℂ) *
            ∑ n : ZMod r, F (q, n + d) * starRingEnd ℂ (F (q, n)) := by
        rw [Finset.mul_sum]
    _ = ((r : ℂ) ^ 2)⁻¹ * ∑ d : ZMod r, ∑ q : Q,
          (ZMod.stdAddChar (-(ξ * d)) : ℂ) *
            ∑ n : ZMod r, F (q, n + d) * starRingEnd ℂ (F (q, n)) := by
        rw [Finset.sum_comm]
    _ = ((r : ℂ) ^ 2)⁻¹ * ∑ d : ZMod r,
          (ZMod.stdAddChar (-(ξ * d)) : ℂ) *
            (∑ q : Q, ∑ n : ZMod r, F (q, n + d) * starRingEnd ℂ (F (q, n))) := by
        congr 1
        refine Finset.sum_congr rfl fun d _ => ?_
        rw [Finset.mul_sum]

/-- Exact squared-norm bound summed over all cosets `q : Q`:
    `∑ q, ‖cosetDFT u.F q ξ‖^2 ≤ (|Q| * r + (r - 1) * u.B) / r^2`. -/
theorem coset_dft_sq_sum_le_exact {Q : Type*} [Fintype Q] {r : ℕ} [NeZero r]
    (u : ArtinSchreierShiftUnit Q r) (ξ : ZMod r) :
    (∑ q : Q, ‖cosetDFT u.F q ξ‖ ^ 2) ≤
      ((Fintype.card Q : ℝ) * (r : ℝ) + ((r : ℝ) - 1) * u.B) / (r : ℝ) ^ 2 := by
  have hsum_nn : 0 ≤ ∑ q : Q, ‖cosetDFT u.F q ξ‖ ^ 2 :=
    Finset.sum_nonneg fun q _ => sq_nonneg _
  have hnorm_eq : (∑ q : Q, ‖cosetDFT u.F q ξ‖ ^ 2) =
      ‖((∑ q : Q, ‖cosetDFT u.F q ξ‖ ^ 2 : ℝ) : ℂ)‖ := by
    rw [Complex.norm_real, Real.norm_of_nonneg hsum_nn]
  rw [hnorm_eq, coset_dft_sq_sum_eq_shift_sum, norm_mul, norm_inv, norm_pow, Complex.norm_natCast]
  set A : ZMod r → ℂ := fun d =>
    ∑ q : Q, ∑ n : ZMod r, u.F (q, n + d) * starRingEnd ℂ (u.F (q, n))
  have hsplit : (∑ d : ZMod r, (ZMod.stdAddChar (-(ξ * d)) : ℂ) * A d) =
      A 0 + ∑ d ∈ Finset.univ.erase (0 : ZMod r), (ZMod.stdAddChar (-(ξ * d)) : ℂ) * A d := by
    rw [← Finset.add_sum_erase _ _ (Finset.mem_univ (0 : ZMod r))]
    simp
  have hA0 : ‖A 0‖ ≤ (Fintype.card Q : ℝ) * (r : ℝ) := by
    calc ‖A 0‖
        ≤ ∑ q : Q, ‖∑ n : ZMod r, u.F (q, n + 0) * starRingEnd ℂ (u.F (q, n))‖ := norm_sum_le _ _
      _ ≤ ∑ q : Q, ∑ n : ZMod r, ‖u.F (q, n + 0) * starRingEnd ℂ (u.F (q, n))‖ :=
          Finset.sum_le_sum fun q _ => norm_sum_le _ _
      _ ≤ ∑ _q : Q, ∑ _n : ZMod r, (1 : ℝ) := by
          refine Finset.sum_le_sum fun q _ => Finset.sum_le_sum fun n _ => ?_
          rw [add_zero, norm_mul, Complex.norm_conj]
          have h1 : ‖u.F (q, n)‖ ≤ 1 := u.norm_le_one (q, n)
          have h0 : 0 ≤ ‖u.F (q, n)‖ := norm_nonneg _
          nlinarith
      _ = (Fintype.card Q : ℝ) * (r : ℝ) := by
          simp [ZMod.card]
  have hAoff : ‖∑ d ∈ Finset.univ.erase (0 : ZMod r), (ZMod.stdAddChar (-(ξ * d)) : ℂ) * A d‖ ≤
      ((r : ℝ) - 1) * u.B := by
    calc ‖∑ d ∈ Finset.univ.erase (0 : ZMod r), (ZMod.stdAddChar (-(ξ * d)) : ℂ) * A d‖
        ≤ ∑ d ∈ Finset.univ.erase (0 : ZMod r), ‖(ZMod.stdAddChar (-(ξ * d)) : ℂ) * A d‖ :=
          norm_sum_le _ _
      _ ≤ ∑ _d ∈ Finset.univ.erase (0 : ZMod r), u.B := by
          refine Finset.sum_le_sum fun d hd => ?_
          have hd0 : d ≠ 0 := (Finset.mem_erase.mp hd).1
          rw [norm_mul, norm_stdAddChar, one_mul]
          exact u.shift_sum_bound d hd0
      _ = ((Finset.univ.erase (0 : ZMod r)).card : ℝ) * u.B := by simp
      _ = ((r : ℝ) - 1) * u.B := by
          have hcard : (Finset.univ.erase (0 : ZMod r)).card = r - 1 := by
            rw [Finset.card_erase_of_mem (Finset.mem_univ _), Finset.card_univ, ZMod.card]
          have hr1 : 1 ≤ r := Nat.succ_le_of_lt (NeZero.pos r)
          rw [hcard, Nat.cast_sub hr1, Nat.cast_one]
  have htot : ‖∑ d : ZMod r, (ZMod.stdAddChar (-(ξ * d)) : ℂ) * A d‖ ≤
      (Fintype.card Q : ℝ) * (r : ℝ) + ((r : ℝ) - 1) * u.B := by
    rw [hsplit]
    calc ‖A 0 + ∑ d ∈ Finset.univ.erase (0 : ZMod r), (ZMod.stdAddChar (-(ξ * d)) : ℂ) * A d‖
        ≤ ‖A 0‖ + ‖∑ d ∈ Finset.univ.erase (0 : ZMod r), (ZMod.stdAddChar (-(ξ * d)) : ℂ) * A d‖ :=
          norm_add_le _ _
      _ ≤ (Fintype.card Q : ℝ) * (r : ℝ) + ((r : ℝ) - 1) * u.B := add_le_add hA0 hAoff
  rw [div_eq_inv_mul]
  exact mul_le_mul_of_nonneg_left htot (inv_nonneg.mpr (sq_nonneg _))

/-- Simplified coset-summed squared-norm bound:
    `∑ q, ‖cosetDFT u.F q ξ‖^2 ≤ (|Q| + u.B) / r`. -/
theorem coset_dft_sq_sum_le {Q : Type*} [Fintype Q] {r : ℕ} [NeZero r]
    (u : ArtinSchreierShiftUnit Q r) (ξ : ZMod r) :
    (∑ q : Q, ‖cosetDFT u.F q ξ‖ ^ 2) ≤ ((Fintype.card Q : ℝ) + u.B) / (r : ℝ) := by
  have h1 := coset_dft_sq_sum_le_exact u ξ
  have hr_pos : (0 : ℝ) < (r : ℝ) := Nat.cast_pos.mpr (NeZero.pos r)
  have hnum : (Fintype.card Q : ℝ) * (r : ℝ) + ((r : ℝ) - 1) * u.B ≤
      ((Fintype.card Q : ℝ) + u.B) * (r : ℝ) := by
    nlinarith [u.B_nonneg]
  calc (∑ q : Q, ‖cosetDFT u.F q ξ‖ ^ 2)
      ≤ ((Fintype.card Q : ℝ) * (r : ℝ) + ((r : ℝ) - 1) * u.B) / (r : ℝ) ^ 2 := h1
    _ ≤ (((Fintype.card Q : ℝ) + u.B) * (r : ℝ)) / (r : ℝ) ^ 2 :=
        div_le_div_of_nonneg_right hnum (sq_nonneg _)
    _ = ((Fintype.card Q : ℝ) + u.B) / (r : ℝ) := by
        field_simp [ne_of_gt hr_pos]

/-- Exact subgroup Fourier bound for a single coset `q₀ : Q`:
    `‖cosetDFT u.F q₀ ξ‖ ≤ Real.sqrt ((|Q| * r + (r - 1) * u.B) / r^2)`. -/
theorem subgroup_fourier_bound_exact {Q : Type*} [Fintype Q] {r : ℕ} [NeZero r]
    (u : ArtinSchreierShiftUnit Q r) (q₀ : Q) (ξ : ZMod r) :
    ‖cosetDFT u.F q₀ ξ‖ ≤
      Real.sqrt (((Fintype.card Q : ℝ) * (r : ℝ) + ((r : ℝ) - 1) * u.B) / (r : ℝ) ^ 2) := by
  have hsingle : ‖cosetDFT u.F q₀ ξ‖ ^ 2 ≤ ∑ q : Q, ‖cosetDFT u.F q ξ‖ ^ 2 :=
    Finset.single_le_sum (f := fun q => ‖cosetDFT u.F q ξ‖ ^ 2)
      (fun q _ => sq_nonneg _) (Finset.mem_univ q₀)
  have hsq : ‖cosetDFT u.F q₀ ξ‖ ^ 2 ≤
      ((Fintype.card Q : ℝ) * (r : ℝ) + ((r : ℝ) - 1) * u.B) / (r : ℝ) ^ 2 :=
    le_trans hsingle (coset_dft_sq_sum_le_exact u ξ)
  calc ‖cosetDFT u.F q₀ ξ‖
      = Real.sqrt (‖cosetDFT u.F q₀ ξ‖ ^ 2) := (Real.sqrt_sq (norm_nonneg _)).symm
    _ ≤ Real.sqrt (((Fintype.card Q : ℝ) * (r : ℝ) + ((r : ℝ) - 1) * u.B) / (r : ℝ) ^ 2) :=
        Real.sqrt_le_sqrt hsq

/-- Subgroup Fourier bound for a single coset `q₀ : Q`:
    `‖cosetDFT u.F q₀ ξ‖ ≤ Real.sqrt ((|Q| + u.B) / r)`. -/
theorem subgroup_fourier_bound {Q : Type*} [Fintype Q] {r : ℕ} [NeZero r]
    (u : ArtinSchreierShiftUnit Q r) (q₀ : Q) (ξ : ZMod r) :
    ‖cosetDFT u.F q₀ ξ‖ ≤ Real.sqrt (((Fintype.card Q : ℝ) + u.B) / (r : ℝ)) := by
  have hsingle : ‖cosetDFT u.F q₀ ξ‖ ^ 2 ≤ ∑ q : Q, ‖cosetDFT u.F q ξ‖ ^ 2 :=
    Finset.single_le_sum (f := fun q => ‖cosetDFT u.F q ξ‖ ^ 2)
      (fun q _ => sq_nonneg _) (Finset.mem_univ q₀)
  have hsq : ‖cosetDFT u.F q₀ ξ‖ ^ 2 ≤ ((Fintype.card Q : ℝ) + u.B) / (r : ℝ) :=
    le_trans hsingle (coset_dft_sq_sum_le u ξ)
  calc ‖cosetDFT u.F q₀ ξ‖
      = Real.sqrt (‖cosetDFT u.F q₀ ξ‖ ^ 2) := (Real.sqrt_sq (norm_nonneg _)).symm
    _ ≤ Real.sqrt (((Fintype.card Q : ℝ) + u.B) / (r : ℝ)) := Real.sqrt_le_sqrt hsq

/-! ## Part 4: Master 1-Probe Bound for Reading Functions and Pole Truncation -/

/-- Explicit Artin–Schreier character-sum unit for a reading function `f : Q × ZMod r → ZMod p`:
    for every nontrivial additive frequency `lam ≠ 0` in `ZMod p` and nontrivial subgroup shift
    `d ≠ 0` in `ZMod r`, the global Artin–Schreier shift sum is bounded by `B`. -/
structure ReadingFunctionASUnit (Q : Type*) [Fintype Q] (r p : ℕ) [NeZero r] [NeZero p] where
  /-- Reading function taking group elements in `Q × ZMod r` to field residues in `ZMod p`. -/
  f : Q × ZMod r → ZMod p
  /-- Uniform Artin–Schreier character-sum upper bound `B ≥ 0` (e.g. `2 d √p` or `4 D √p`). -/
  B : ℝ
  B_nonneg : 0 ≤ B
  /-- Artin–Schreier character-sum hypothesis on shifted differences `f(q, n + d) - f(q, n)`. -/
  shift_sum_bound : ∀ lam : ZMod p, lam ≠ 0 → ∀ d : ZMod r, d ≠ 0 →
    ‖∑ q : Q, ∑ n : ZMod r,
      (ZMod.stdAddChar (lam * (f (q, n + d) - f (q, n))) : ℂ)‖ ≤ B

/-- Each nonzero additive frequency `lam : ZMod p` induces an `ArtinSchreierShiftUnit Q r`. -/
noncomputable def ReadingFunctionASUnit.toShiftUnit {Q : Type*} [Fintype Q] {r p : ℕ}
    [NeZero r] [NeZero p] (u : ReadingFunctionASUnit Q r p)
    {lam : ZMod p} (hlam : lam ≠ 0) : ArtinSchreierShiftUnit Q r where
  F := fun x => (ZMod.stdAddChar (lam * u.f x) : ℂ)
  B := u.B
  B_nonneg := u.B_nonneg
  norm_le_one := fun x => le_of_eq (norm_stdAddChar _)
  shift_sum_bound := fun d hd => by
    have hrew : (∑ q : Q, ∑ n : ZMod r,
        (ZMod.stdAddChar (lam * u.f (q, n + d)) : ℂ) *
          starRingEnd ℂ (ZMod.stdAddChar (lam * u.f (q, n)) : ℂ)) =
        ∑ q : Q, ∑ n : ZMod r,
          (ZMod.stdAddChar (lam * (u.f (q, n + d) - u.f (q, n))) : ℂ) := by
      refine Finset.sum_congr rfl fun q _ => Finset.sum_congr rfl fun n _ => ?_
      rw [conj_stdAddChar, ← AddChar.map_add_eq_mul]
      congr 1
      ring
    rw [hrew]
    exact u.shift_sum_bound lam hlam d hd

/-- The subgroup DFT of a constant function vanishes at every nonzero frequency `ξ ≠ 0`. -/
lemma subgroupDFT_const_eq_zero {r : ℕ} [NeZero r] (c : ℂ) {ξ : ZMod r} (hξ : ξ ≠ 0) :
    subgroupDFT (fun _ : ZMod r => c) ξ = 0 := by
  unfold subgroupDFT
  have hsum : (∑ n : ZMod r, c * (ZMod.stdAddChar (-(ξ * n)) : ℂ)) =
      c * ∑ n : ZMod r, (ZMod.stdAddChar ((-ξ) * n) : ℂ) := by
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun n _ => ?_
    congr 2
    ring
  rw [hsum, sum_stdAddChar_mul_eq (-ξ), if_neg (neg_ne_zero.mpr hξ), mul_zero, mul_zero]

/-- Master weighted-probe bound: for any readout `φ : ZMod p → ℂ` expanded in the additive
    Fourier basis with coefficients `coeff : ZMod p → ℂ` and any nonzero frequency `ξ ≠ 0`,
    `‖cosetDFT (fun x => φ (u.f x)) q₀ ξ‖ ≤ (∑ lam ≠ 0, ‖coeff lam‖) * √((|Q| + u.B) / r)`. -/
theorem master_weighted_probe_bound {Q : Type*} [Fintype Q] {r p : ℕ} [NeZero r] [NeZero p]
    (u : ReadingFunctionASUnit Q r p)
    (φ : ZMod p → ℂ) (coeff : ZMod p → ℂ)
    (hφ : ∀ v : ZMod p, φ v = ∑ lam : ZMod p, coeff lam * (ZMod.stdAddChar (lam * v) : ℂ))
    (q₀ : Q) {ξ : ZMod r} (hξ : ξ ≠ 0) :
    ‖cosetDFT (fun x => φ (u.f x)) q₀ ξ‖ ≤
      (∑ lam ∈ Finset.univ.erase (0 : ZMod p), ‖coeff lam‖) *
        Real.sqrt (((Fintype.card Q : ℝ) + u.B) / (r : ℝ)) := by
  have hexpand : cosetDFT (fun x => φ (u.f x)) q₀ ξ =
      ∑ lam : ZMod p,
        coeff lam * cosetDFT (fun x => (ZMod.stdAddChar (lam * u.f x) : ℂ)) q₀ ξ := by
    unfold cosetDFT subgroupDFT
    calc (r : ℂ)⁻¹ * ∑ n : ZMod r, φ (u.f (q₀, n)) * (ZMod.stdAddChar (-(ξ * n)) : ℂ)
        = (r : ℂ)⁻¹ * ∑ n : ZMod r,
            (∑ lam : ZMod p, coeff lam * (ZMod.stdAddChar (lam * u.f (q₀, n)) : ℂ)) *
              (ZMod.stdAddChar (-(ξ * n)) : ℂ) := by
          congr 1
          refine Finset.sum_congr rfl fun n _ => by rw [hφ]
      _ = (r : ℂ)⁻¹ * ∑ n : ZMod r, ∑ lam : ZMod p,
            coeff lam * ((ZMod.stdAddChar (lam * u.f (q₀, n)) : ℂ) *
              (ZMod.stdAddChar (-(ξ * n)) : ℂ)) := by
          congr 1
          refine Finset.sum_congr rfl fun n _ => ?_
          rw [Finset.sum_mul]
          refine Finset.sum_congr rfl fun lam _ => by ring
      _ = (r : ℂ)⁻¹ * ∑ lam : ZMod p, ∑ n : ZMod r,
            coeff lam * ((ZMod.stdAddChar (lam * u.f (q₀, n)) : ℂ) *
              (ZMod.stdAddChar (-(ξ * n)) : ℂ)) := by
          rw [Finset.sum_comm]
      _ = ∑ lam : ZMod p, coeff lam *
            ((r : ℂ)⁻¹ * ∑ n : ZMod r,
              (ZMod.stdAddChar (lam * u.f (q₀, n)) : ℂ) *
                (ZMod.stdAddChar (-(ξ * n)) : ℂ)) := by
          rw [Finset.mul_sum]
          refine Finset.sum_congr rfl fun lam _ => ?_
          rw [← Finset.mul_sum]
          ring
  rw [hexpand, ← Finset.add_sum_erase _ _ (Finset.mem_univ (0 : ZMod p))]
  have hzero : cosetDFT (fun x : Q × ZMod r => (ZMod.stdAddChar ((0 : ZMod p) * u.f x) : ℂ)) q₀ ξ = 0 := by
    have hfun : (fun n : ZMod r => (ZMod.stdAddChar ((0 : ZMod p) * u.f (q₀, n)) : ℂ)) =
        fun _ => (1 : ℂ) := by
      ext n
      simp
    unfold cosetDFT
    rw [hfun]
    exact subgroupDFT_const_eq_zero 1 hξ
  rw [hzero, mul_zero, zero_add]
  calc ‖∑ lam ∈ Finset.univ.erase (0 : ZMod p),
          coeff lam * cosetDFT (fun x => (ZMod.stdAddChar (lam * u.f x) : ℂ)) q₀ ξ‖
      ≤ ∑ lam ∈ Finset.univ.erase (0 : ZMod p),
          ‖coeff lam * cosetDFT (fun x => (ZMod.stdAddChar (lam * u.f x) : ℂ)) q₀ ξ‖ :=
        norm_sum_le _ _
    _ ≤ ∑ lam ∈ Finset.univ.erase (0 : ZMod p),
          ‖coeff lam‖ * Real.sqrt (((Fintype.card Q : ℝ) + u.B) / (r : ℝ)) := by
        refine Finset.sum_le_sum fun lam hlam => ?_
        have hlam0 : lam ≠ 0 := (Finset.mem_erase.mp hlam).1
        rw [norm_mul]
        exact mul_le_mul_of_nonneg_left
          (subgroup_fourier_bound (u.toShiftUnit hlam0) q₀ ξ) (norm_nonneg _)
    _ = (∑ lam ∈ Finset.univ.erase (0 : ZMod p), ‖coeff lam‖) *
          Real.sqrt (((Fintype.card Q : ℝ) + u.B) / (r : ℝ)) := by
        rw [Finset.sum_mul]

/-- Master 1-Probe Interval Bound (Task T-0680 Main Theorem):
    For any prime `p`, interval length `1 ≤ c < p`, reading function `u : ReadingFunctionASUnit Q r p`,
    coset `q₀ : Q`, and nonzero subgroup frequency `ξ ≠ 0`:
    `‖cosetDFT (fun x => intervalInd p c (u.f x)) q₀ ξ‖ ≤ (Real.log p + 3) * √((|Q| + u.B) / r)`. -/
theorem master_interval_probe_bound {Q : Type*} [Fintype Q] {r p c : ℕ}
    [NeZero r] [NeZero p] (hp : Nat.Prime p) (hc1 : 1 ≤ c) (hcp : c < p)
    (u : ReadingFunctionASUnit Q r p)
    (q₀ : Q) {ξ : ZMod r} (hξ : ξ ≠ 0) :
    ‖cosetDFT (fun x => intervalInd p c (u.f x)) q₀ ξ‖ ≤
      (Real.log (p : ℝ) + 3) * Real.sqrt (((Fintype.card Q : ℝ) + u.B) / (r : ℝ)) := by
  have hmaster := master_weighted_probe_bound u (intervalInd p c) (hatPhi p c)
    (intervalInd_fourier_inversion (p := p) (c := c)) q₀ hξ
  have herase : (∑ lam ∈ Finset.univ.erase (0 : ZMod p), ‖hatPhi p c lam‖) ≤
      ∑ lam : ZMod p, ‖hatPhi p c lam‖ :=
    Finset.sum_le_sum_of_subset_of_nonneg (Finset.erase_subset _ _) fun _ _ _ => norm_nonneg _
  have hl1 : (∑ lam : ZMod p, ‖hatPhi p c lam‖) ≤ Real.log (p : ℝ) + 3 :=
    interval_fourier_l1_le_log_add_three hp hc1 hcp
  have hsqrt_nn : 0 ≤ Real.sqrt (((Fintype.card Q : ℝ) + u.B) / (r : ℝ)) := Real.sqrt_nonneg _
  exact le_trans hmaster (mul_le_mul_of_nonneg_right (le_trans herase hl1) hsqrt_nn)

/-- Pole / exception truncation lemma: if two subgroup sequences `a, a' : ZMod r → ℂ` agree
    outside a finite set `S : Finset (ZMod r)` and satisfy `‖a n - a' n‖ ≤ M` on `S`, then
    `‖subgroupDFT a ξ - subgroupDFT a' ξ‖ ≤ M * |S| / r`. -/
theorem subgroupDFT_diff_bound {r : ℕ} [NeZero r] (a a' : ZMod r → ℂ)
    (S : Finset (ZMod r)) (M : ℝ)
    (hagree : ∀ n : ZMod r, n ∉ S → a n = a' n)
    (hdiff : ∀ n ∈ S, ‖a n - a' n‖ ≤ M) (ξ : ZMod r) :
    ‖subgroupDFT a ξ - subgroupDFT a' ξ‖ ≤ M * (S.card : ℝ) / (r : ℝ) := by
  have hsub : subgroupDFT a ξ - subgroupDFT a' ξ =
      (r : ℂ)⁻¹ * ∑ n ∈ S, (a n - a' n) * (ZMod.stdAddChar (-(ξ * n)) : ℂ) := by
    unfold subgroupDFT
    rw [← mul_sub, ← Finset.sum_sub_distrib]
    congr 1
    rw [← Finset.sum_subset (Finset.subset_univ S)]
    · refine Finset.sum_congr rfl fun n _ => by ring
    · intro n _ hnS
      rw [hagree n hnS, sub_self]
  rw [hsub, norm_mul, norm_inv, Complex.norm_natCast]
  have hsum : ‖∑ n ∈ S, (a n - a' n) * (ZMod.stdAddChar (-(ξ * n)) : ℂ)‖ ≤ (S.card : ℝ) * M := by
    calc ‖∑ n ∈ S, (a n - a' n) * (ZMod.stdAddChar (-(ξ * n)) : ℂ)‖
        ≤ ∑ n ∈ S, ‖(a n - a' n) * (ZMod.stdAddChar (-(ξ * n)) : ℂ)‖ := norm_sum_le _ _
      _ ≤ ∑ _n ∈ S, M := by
          refine Finset.sum_le_sum fun n hn => ?_
          rw [norm_mul, norm_stdAddChar, mul_one]
          exact hdiff n hn
      _ = (S.card : ℝ) * M := by simp
  have hr_nn : (0 : ℝ) ≤ (r : ℝ)⁻¹ := inv_nonneg.mpr (Nat.cast_nonneg r)
  have hmul : (r : ℝ)⁻¹ * ‖∑ n ∈ S, (a n - a' n) * (ZMod.stdAddChar (-(ξ * n)) : ℂ)‖ ≤
      (r : ℝ)⁻¹ * ((S.card : ℝ) * M) := mul_le_mul_of_nonneg_left hsum hr_nn
  have halg : (r : ℝ)⁻¹ * ((S.card : ℝ) * M) = M * (S.card : ℝ) / (r : ℝ) := by ring
  linarith

/-- Master 1-Probe Interval Bound with Pole Truncation:
    If a bounded probe sequence `a : ZMod r → ℂ` (`‖a n‖ ≤ 1`) agrees with
    `n ↦ intervalInd p c (u.f (q₀, n))` outside a finite set `S` of poles/exceptions, then
    `‖subgroupDFT a ξ‖ ≤ (Real.log p + 3) * √((|Q| + u.B) / r) + 2 * |S| / r`. -/
theorem master_interval_probe_bound_with_poles {Q : Type*} [Fintype Q] {r p c : ℕ}
    [NeZero r] [NeZero p] (hp : Nat.Prime p) (hc1 : 1 ≤ c) (hcp : c < p)
    (u : ReadingFunctionASUnit Q r p)
    (q₀ : Q) (a : ZMod r → ℂ) (S : Finset (ZMod r))
    (ha_le : ∀ n : ZMod r, ‖a n‖ ≤ 1)
    (hagree : ∀ n : ZMod r, n ∉ S → a n = intervalInd p c (u.f (q₀, n)))
    {ξ : ZMod r} (hξ : ξ ≠ 0) :
    ‖subgroupDFT a ξ‖ ≤
      (Real.log (p : ℝ) + 3) * Real.sqrt (((Fintype.card Q : ℝ) + u.B) / (r : ℝ)) +
        2 * (S.card : ℝ) / (r : ℝ) := by
  set a' : ZMod r → ℂ := fun n => intervalInd p c (u.f (q₀, n))
  have ha'_le : ∀ n : ZMod r, ‖a' n‖ ≤ 1 := by
    intro n
    dsimp [a', intervalInd]
    split_ifs <;> simp
  have hdiff : ∀ n ∈ S, ‖a n - a' n‖ ≤ 2 := by
    intro n _
    calc ‖a n - a' n‖
        ≤ ‖a n‖ + ‖a' n‖ := norm_sub_le _ _
      _ ≤ 1 + 1 := add_le_add (ha_le n) (ha'_le n)
      _ = 2 := by norm_num
  have htrunc := subgroupDFT_diff_bound a a' S 2 hagree hdiff ξ
  have hmain := master_interval_probe_bound hp hc1 hcp u q₀ hξ
  have htri : ‖subgroupDFT a ξ‖ ≤ ‖subgroupDFT a' ξ‖ + ‖subgroupDFT a ξ - subgroupDFT a' ξ‖ := by
    have hrew : subgroupDFT a ξ = subgroupDFT a' ξ + (subgroupDFT a ξ - subgroupDFT a' ξ) := by ring
    conv_lhs => rw [hrew]
    exact norm_add_le _ _
  have ha'_eq : subgroupDFT a' ξ = cosetDFT (fun x => intervalInd p c (u.f x)) q₀ ξ := rfl
  rw [ha'_eq] at htri htrunc
  exact le_trans htri (add_le_add hmain htrunc)

end IntervalMasterProbeBound
