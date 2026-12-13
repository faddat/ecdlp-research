import Mathlib.Data.ZMod.Basic
import Mathlib.Analysis.SpecialFunctions.Complex.Circle
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic

/-!
# Fourier L1 Norm Upper and Lower Bounds for Indicator Probes on `ZMod r` (Task T-0700)

This file formalizes both the **refutation** of the unrestricted `T-0700` hypothesis (which omits
a non-degeneracy / constant-density lower bound on the interval probe) and the **repaired**
Parseval–Hölder lower bound for balanced interval probes.

## Fourier Convention (Probability / Wiener Normalization, matching `T-0686` / `T-0687`)
For `r > 0` (`[NeZero r]`), let `eChar x := Complex.exp (2 * π * I * (x.val / r))` be the
standard primitive additive character on `ZMod r`. For `g : ZMod r → ℂ`, define:
- `dft g ξ := (r : ℂ)⁻¹ * ∑ k : ZMod r, g k * eChar (-(ξ * k))`
- `l1Norm g := ∑ ξ : ZMod r, ‖dft g ξ‖`

For a subset `S : Finset (ZMod r)`, let `ind S : ZMod r → ℂ := fun k => if k ∈ S then 1 else 0`
and `α := (S.card : ℝ) / r`.

## Main Kernel-Checked Results
1. `parseval_dft`: Exact Parseval identity `∑ ξ, ‖dft g ξ‖ ^ 2 = (r : ℝ)⁻¹ * ∑ k, ‖g k‖ ^ 2`.
2. `parseval_ind_non_dc`: Non-DC energy `∑ ξ ∈ univ.erase 0, ‖dft (ind S) ξ‖ ^ 2 = α * (1 - α)`.
3. `l1Norm_ind_le_sqrt_card`: Universal upper bound `l1Norm (ind S) ≤ √(S.card)`.
4. `l1Norm_ind_le_refined`: Refined bound `l1Norm (ind S) ≤ α + √((r - 1) * α * (1 - α))`.
5. `l1Norm_ind_le_one_add_sqrt_compl`: Complement bound `l1Norm (ind S) ≤ 1 + √(r - S.card)`.
6. `l1Norm_ind_erase_zero`: Exact value `l1Norm (ind (univ.erase 0)) = 2 * (r - 1) / r < 2`
   (realized by `f = x` and the full interval `I = [0, p)`).
7. `refute_unrestricted_l1_lower_bound`: For every `c > 0` and `d ≥ 1`, there exists `R₀` such
   that for all `r > max (16 * d^2) R₀` and every fiber `S : Finset (ZMod r)` with `S.card ≤ d`
   (e.g., a singleton interval `I = {f(P)}` for any degree-`d` rational map `f`),
   `l1Norm (ind S) < c * √r / d`.
8. `l1Norm_ind_ge_of_non_dc_bound`: Repaired Parseval–Hölder lower bound: if `M > 0` and
   `∀ ξ ≠ 0, ‖dft (ind S) ξ‖ ≤ M`, then `α + α * (1 - α) / M ≤ l1Norm (ind S)`.
-/

open scoped BigOperators
open Complex

namespace FourierL1Barrier

section CharacterOrthogonality

variable {r : ℕ} [NeZero r]

/-- Standard primitive additive character `e(x) = exp(2πi · x.val / r)` on `ZMod r`. -/
noncomputable def eChar (x : ZMod r) : ℂ :=
  Complex.exp (2 * Real.pi * Complex.I * ((x.val : ℝ) / (r : ℝ)))

@[simp]
lemma eChar_zero : eChar (0 : ZMod r) = 1 := by
  unfold eChar
  simp

lemma eChar_add (x y : ZMod r) : eChar (x + y) = eChar x * eChar y := by
  unfold eChar
  rw [← Complex.exp_add]
  have hr_ne : (r : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr (NeZero.ne r)
  have hmod : (x + y).val = (x.val + y.val) % r := ZMod.val_add x y
  set q : ℕ := (x.val + y.val) / r
  have hdiv : (x + y).val + r * q = x.val + y.val := by
    rw [hmod]
    simpa [q, add_comm] using Nat.div_add_mod (x.val + y.val) r
  have hdivC : ((x + y).val : ℂ) + (r : ℂ) * (q : ℂ) = (x.val : ℂ) + (y.val : ℂ) := by
    exact_mod_cast hdiv
  have hexp : 2 * Real.pi * Complex.I * (((x.val : ℝ) / (r : ℝ)) : ℂ) +
      2 * Real.pi * Complex.I * (((y.val : ℝ) / (r : ℝ)) : ℂ) =
      2 * Real.pi * Complex.I * ((((x + y).val : ℝ) / (r : ℝ)) : ℂ) +
      (q : ℂ) * (2 * Real.pi * Complex.I) := by
    push_cast
    have hmul : (x.val : ℂ) / (r : ℂ) + (y.val : ℂ) / (r : ℂ) =
        ((x + y).val : ℂ) / (r : ℂ) + (q : ℂ) := by
      field_simp [hr_ne]
      linear_combination -hdivC
    linear_combination (2 * (Real.pi : ℂ) * Complex.I) * hmul
  rw [hexp, Complex.exp_add, Complex.exp_nat_mul_two_pi_mul_I, mul_one]

/-- The additive character `eChar` has complex norm `1` at every point. -/
lemma norm_eChar (x : ZMod r) : ‖eChar x‖ = 1 := by
  unfold eChar
  have h : 2 * (Real.pi : ℂ) * Complex.I * (((x.val : ℝ) / (r : ℝ)) : ℂ) =
      ((2 * Real.pi * ((x.val : ℝ) / (r : ℝ)) : ℝ) : ℂ) * Complex.I := by
    push_cast; ring
  rw [h, Complex.norm_exp_ofReal_mul_I]

/-- Complex conjugation of `eChar x` equals `eChar (-x)`. -/
lemma conj_eChar (x : ZMod r) :
    starRingEnd ℂ (eChar x) = eChar (-x) := by
  have hmul : eChar x * eChar (-x) = 1 := by
    rw [← eChar_add, add_neg_cancel, eChar_zero]
  have hnorm : eChar x * starRingEnd ℂ (eChar x) = 1 := by
    rw [Complex.mul_conj, Complex.normSq_eq_norm_sq, norm_eChar]
    norm_num
  have hne : eChar x ≠ 0 := by
    intro h0
    rw [h0, zero_mul] at hmul
    exact zero_ne_one hmul
  exact mul_left_cancel₀ hne (hnorm.trans hmul.symm)

/-- Orthogonality of `eChar`: `∑ ξ : ZMod r, eChar (ξ * a) = if a = 0 then r else 0`. -/
theorem sum_eChar_mul (a : ZMod r) :
    (∑ ξ : ZMod r, eChar (ξ * a)) = if a = 0 then (r : ℂ) else 0 := by
  by_cases ha : a = 0
  · subst ha
    simp [ZMod.card]
  · rw [if_neg ha]
    have hshift : eChar a * (∑ ξ : ZMod r, eChar (ξ * a)) =
        ∑ ξ : ZMod r, eChar (ξ * a) := by
      rw [Finset.mul_sum]
      have h1 : (∑ ξ : ZMod r, eChar a * eChar (ξ * a)) =
          ∑ ξ : ZMod r, eChar ((ξ + 1) * a) := by
        refine Finset.sum_congr rfl fun ξ _ => ?_
        rw [← eChar_add]
        congr 1
        ring
      rw [h1]
      exact Fintype.sum_equiv (Equiv.addRight (1 : ZMod r)) _ _ (fun _ => rfl)
    have hne1 : eChar a ≠ 1 := by
      intro h1
      unfold eChar at h1
      rcases Complex.exp_eq_one_iff.mp h1 with ⟨n, hn⟩
      have h2piI : (2 : ℂ) * Real.pi * Complex.I ≠ 0 := by
        simp [Real.pi_ne_zero, Complex.I_ne_zero]
      have hcast : ((a.val : ℝ) / (r : ℝ) : ℂ) = (n : ℂ) := by
        apply mul_left_cancel₀ h2piI
        calc (2 : ℂ) * Real.pi * Complex.I * (((a.val : ℝ) / (r : ℝ)) : ℂ)
            = (n : ℂ) * (2 * Real.pi * Complex.I) := hn
          _ = (2 : ℂ) * Real.pi * Complex.I * (n : ℂ) := by ring
      have hreal : (a.val : ℝ) / (r : ℝ) = (n : ℝ) := by
        exact_mod_cast hcast
      have hr_pos : (0 : ℝ) < (r : ℝ) := Nat.cast_pos.mpr (NeZero.pos r)
      have ha_pos : 0 < a.val :=
        Nat.pos_of_ne_zero (fun h0 => ha (by rw [← ZMod.natCast_zmod_val a, h0]; simp))
      have ha_lt : a.val < r := ZMod.val_lt a
      have h0_lt : (0 : ℝ) < (n : ℝ) := by
        rw [← hreal]; exact div_pos (Nat.cast_pos.mpr ha_pos) hr_pos
      have h_lt1 : (n : ℝ) < 1 := by
        rw [← hreal, div_lt_one hr_pos]; exact_mod_cast ha_lt
      have hn0 : (0 : ℤ) < n := by exact_mod_cast h0_lt
      have hn1 : n < 1 := by exact_mod_cast h_lt1
      omega
    have hfac : (eChar a - 1) * (∑ ξ : ZMod r, eChar (ξ * a)) = 0 := by
      linear_combination hshift
    exact (mul_eq_zero.mp hfac).resolve_left (sub_ne_zero.mpr hne1)

end CharacterOrthogonality

section DiscreteFourier

variable {r : ℕ} [NeZero r]

/-- Probability / Wiener-normalized DFT on `ZMod r`. -/
noncomputable def dft (g : ZMod r → ℂ) (ξ : ZMod r) : ℂ :=
  (r : ℂ)⁻¹ * ∑ k : ZMod r, g k * eChar (-(ξ * k))

/-- Fourier `L^1` (Wiener) norm `∑ ξ, ‖dft g ξ‖`. -/
noncomputable def l1Norm (g : ZMod r → ℂ) : ℝ :=
  ∑ ξ : ZMod r, ‖dft g ξ‖

/-- Complex-valued indicator function of a subset `S : Finset (ZMod r)`. -/
def ind (S : Finset (ZMod r)) (k : ZMod r) : ℂ :=
  if k ∈ S then 1 else 0

lemma dft_sub (f g : ZMod r → ℂ) (ξ : ZMod r) :
    dft (fun k => f k - g k) ξ = dft f ξ - dft g ξ := by
  unfold dft
  rw [← mul_sub, ← Finset.sum_sub_distrib]
  congr 1
  refine Finset.sum_congr rfl fun k _ => ?_
  ring

lemma dft_const_one (ξ : ZMod r) :
    dft (fun _ : ZMod r => (1 : ℂ)) ξ = if ξ = 0 then 1 else 0 := by
  unfold dft
  have hsum : (∑ k : ZMod r, (1 : ℂ) * eChar (-(ξ * k))) =
      ∑ k : ZMod r, eChar (k * (-ξ)) := by
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [one_mul]
    congr 1
    ring
  rw [hsum, sum_eChar_mul (-ξ)]
  have hr0 : (r : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr (NeZero.ne r)
  by_cases hξ : ξ = 0
  · subst hξ
    simp [inv_mul_cancel₀ hr0]
  · have hnξ : -ξ ≠ 0 := neg_ne_zero.mpr hξ
    simp [hξ, hnξ]

lemma dft_ind_zero (S : Finset (ZMod r)) :
    dft (ind S) 0 = (S.card : ℂ) / (r : ℂ) := by
  unfold dft ind
  simp [div_eq_inv_mul]

lemma norm_dft_ind_zero (S : Finset (ZMod r)) :
    ‖dft (ind S) 0‖ = (S.card : ℝ) / (r : ℝ) := by
  rw [dft_ind_zero, norm_div, Complex.norm_natCast, Complex.norm_natCast]

/-- Exact Parseval identity for the probability-normalized DFT on `ZMod r`. -/
theorem parseval_dft (g : ZMod r → ℂ) :
    (∑ ξ : ZMod r, ‖dft g ξ‖ ^ 2) = (r : ℝ)⁻¹ * ∑ k : ZMod r, ‖g k‖ ^ 2 := by
  have hr_ne : (r : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr (NeZero.ne r)
  suffices hC : ((∑ ξ : ZMod r, ‖dft g ξ‖ ^ 2 : ℝ) : ℂ) =
      (((r : ℝ)⁻¹ * ∑ k : ZMod r, ‖g k‖ ^ 2 : ℝ) : ℂ) by
    exact Complex.ofReal_injective hC
  have hlhs : ((∑ ξ : ZMod r, ‖dft g ξ‖ ^ 2 : ℝ) : ℂ) =
      ∑ ξ : ZMod r, dft g ξ * starRingEnd ℂ (dft g ξ) := by
    push_cast
    refine Finset.sum_congr rfl fun ξ _ => ?_
    rw [Complex.mul_conj, Complex.normSq_eq_norm_sq]
    norm_cast
  rw [hlhs]
  have hterm : ∀ ξ : ZMod r, dft g ξ * starRingEnd ℂ (dft g ξ) =
      ((r : ℂ)⁻¹ * (r : ℂ)⁻¹) *
        ∑ k : ZMod r, ∑ l : ZMod r,
          (g k * starRingEnd ℂ (g l)) * eChar (ξ * (l - k)) := by
    intro ξ
    unfold dft
    simp only [map_mul, map_inv₀, map_natCast, map_sum, conj_eChar]
    rw [show (r : ℂ)⁻¹ * (∑ k : ZMod r, g k * eChar (-(ξ * k))) *
        ((r : ℂ)⁻¹ * ∑ l : ZMod r, starRingEnd ℂ (g l) * eChar (-(-(ξ * l)))) =
        ((r : ℂ)⁻¹ * (r : ℂ)⁻¹) *
        ((∑ k : ZMod r, g k * eChar (-(ξ * k))) *
         (∑ l : ZMod r, starRingEnd ℂ (g l) * eChar (ξ * l))) by
      simp only [neg_neg]; ring]
    congr 1
    rw [Finset.sum_mul]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun l _ => ?_
    calc g k * eChar (-(ξ * k)) * (starRingEnd ℂ (g l) * eChar (ξ * l))
        = (g k * starRingEnd ℂ (g l)) * (eChar (-(ξ * k)) * eChar (ξ * l)) := by ring
      _ = (g k * starRingEnd ℂ (g l)) * eChar (ξ * (l - k)) := by
          rw [← eChar_add]
          congr 2
          ring
  simp_rw [hterm]
  rw [← Finset.mul_sum]
  rw [Finset.sum_comm]
  have hinner : ∀ k : ZMod r,
      (∑ ξ : ZMod r, ∑ l : ZMod r,
        (g k * starRingEnd ℂ (g l)) * eChar (ξ * (l - k))) =
      (g k * starRingEnd ℂ (g k)) * (r : ℂ) := by
    intro k
    rw [Finset.sum_comm]
    have h1 : ∀ l : ZMod r,
        (∑ ξ : ZMod r, (g k * starRingEnd ℂ (g l)) * eChar (ξ * (l - k))) =
        if l = k then (g k * starRingEnd ℂ (g k)) * (r : ℂ) else 0 := by
      intro l
      rw [← Finset.mul_sum, sum_eChar_mul (l - k)]
      by_cases hlk : l = k
      · subst hlk; simp
      · have hsub : l - k ≠ 0 := sub_ne_zero.mpr hlk
        simp [hlk, hsub]
    simp_rw [h1]
    simp
  simp_rw [hinner]
  rw [← Finset.sum_mul]
  have hcancel : (r : ℂ)⁻¹ * (r : ℂ)⁻¹ * ((∑ k : ZMod r, g k * starRingEnd ℂ (g k)) * (r : ℂ)) =
      (r : ℂ)⁻¹ * ∑ k : ZMod r, g k * starRingEnd ℂ (g k) := by
    field_simp [hr_ne]
  rw [hcancel]
  push_cast
  congr 1
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [Complex.mul_conj, Complex.normSq_eq_norm_sq]
  norm_cast

/-- Parseval energy of an indicator function `ind S` equals `S.card / r`. -/
theorem parseval_ind (S : Finset (ZMod r)) :
    (∑ ξ : ZMod r, ‖dft (ind S) ξ‖ ^ 2) = (S.card : ℝ) / (r : ℝ) := by
  rw [parseval_dft]
  have hsum : (∑ k : ZMod r, ‖ind S k‖ ^ 2) = (S.card : ℝ) := by
    unfold ind
    have h1 : ∀ k : ZMod r, ‖(if k ∈ S then (1 : ℂ) else 0)‖ ^ 2 = if k ∈ S then (1 : ℝ) else 0 := by
      intro k
      split_ifs <;> simp
    simp_rw [h1]
    simp
  rw [hsum, div_eq_inv_mul]

/-- Non-DC Parseval energy of `ind S` equals `α * (1 - α)` where `α = S.card / r`. -/
theorem parseval_ind_non_dc (S : Finset (ZMod r)) :
    (∑ ξ ∈ Finset.univ.erase (0 : ZMod r), ‖dft (ind S) ξ‖ ^ 2) =
      ((S.card : ℝ) / (r : ℝ)) * (1 - (S.card : ℝ) / (r : ℝ)) := by
  have hsplit := Finset.add_sum_erase Finset.univ (fun ξ : ZMod r => ‖dft (ind S) ξ‖ ^ 2)
    (Finset.mem_univ (0 : ZMod r))
  rw [parseval_ind, norm_dft_ind_zero] at hsplit
  linarith

/-- Universal Parseval–Cauchy–Schwarz upper bound: `l1Norm (ind S) ≤ √(S.card)`. -/
theorem l1Norm_ind_le_sqrt_card (S : Finset (ZMod r)) :
    l1Norm (ind S) ≤ Real.sqrt (S.card : ℝ) := by
  have hr_pos : (0 : ℝ) < r := Nat.cast_pos.mpr (NeZero.pos r)
  have hcs := Finset.sum_mul_sq_le_sq_mul_sq (Finset.univ : Finset (ZMod r))
    (fun _ => (1 : ℝ)) (fun ξ => ‖dft (ind S) ξ‖)
  simp only [one_mul, one_pow, Finset.sum_const, Finset.card_univ, ZMod.card, nsmul_eq_mul,
    mul_one] at hcs
  rw [parseval_ind] at hcs
  have hsq : l1Norm (ind S) ^ 2 ≤ (S.card : ℝ) := by
    unfold l1Norm
    calc (∑ ξ : ZMod r, ‖dft (ind S) ξ‖) ^ 2
        ≤ (r : ℝ) * ((S.card : ℝ) / (r : ℝ)) := hcs
      _ = (S.card : ℝ) := mul_div_cancel₀ _ (ne_of_gt hr_pos)
  have hnn : 0 ≤ l1Norm (ind S) := Finset.sum_nonneg fun _ _ => norm_nonneg _
  rw [← Real.sqrt_sq hnn]
  exact Real.sqrt_le_sqrt hsq

/-- Refined Parseval–Cauchy–Schwarz upper bound separating the DC term:
    `l1Norm (ind S) ≤ α + √((r - 1) * α * (1 - α))`. -/
theorem l1Norm_ind_le_refined (S : Finset (ZMod r)) :
    l1Norm (ind S) ≤ (S.card : ℝ) / (r : ℝ) +
      Real.sqrt (((r : ℝ) - 1) * ((S.card : ℝ) / (r : ℝ)) * (1 - (S.card : ℝ) / (r : ℝ))) := by
  have hsplit := Finset.add_sum_erase Finset.univ (fun ξ : ZMod r => ‖dft (ind S) ξ‖)
    (Finset.mem_univ (0 : ZMod r))
  have hcs := Finset.sum_mul_sq_le_sq_mul_sq (Finset.univ.erase (0 : ZMod r))
    (fun _ => (1 : ℝ)) (fun ξ => ‖dft (ind S) ξ‖)
  simp only [one_mul, one_pow, Finset.sum_const, nsmul_eq_mul, mul_one] at hcs
  have hcard : ((Finset.univ.erase (0 : ZMod r)).card : ℝ) = (r : ℝ) - 1 := by
    rw [Finset.card_erase_of_mem (Finset.mem_univ _), Finset.card_univ, ZMod.card,
      Nat.cast_sub (NeZero.one_le)]
    simp
  rw [hcard, parseval_ind_non_dc] at hcs
  have hnn : 0 ≤ ∑ ξ ∈ Finset.univ.erase (0 : ZMod r), ‖dft (ind S) ξ‖ :=
    Finset.sum_nonneg fun _ _ => norm_nonneg _
  have hbound : ∑ ξ ∈ Finset.univ.erase (0 : ZMod r), ‖dft (ind S) ξ‖ ≤
      Real.sqrt (((r : ℝ) - 1) * ((S.card : ℝ) / (r : ℝ)) * (1 - (S.card : ℝ) / (r : ℝ))) := by
    rw [← Real.sqrt_sq hnn]
    apply Real.sqrt_le_sqrt
    linarith
  unfold l1Norm
  rw [← hsplit, norm_dft_ind_zero]
  linarith

/-- Complement upper bound: `l1Norm (ind S) ≤ 1 + √(r - S.card)`. -/
theorem l1Norm_ind_le_one_add_sqrt_compl (S : Finset (ZMod r)) :
    l1Norm (ind S) ≤ 1 + Real.sqrt ((r - S.card : ℕ) : ℝ) := by
  have hind : ind S = fun k => (1 : ℂ) - ind Sᶜ k := by
    ext k
    unfold ind
    by_cases hk : k ∈ S <;> simp [hk]
  have htri : l1Norm (ind S) ≤ l1Norm (fun _ : ZMod r => (1 : ℂ)) + l1Norm (ind Sᶜ) := by
    unfold l1Norm
    rw [hind, ← Finset.sum_add_distrib]
    refine Finset.sum_le_sum fun ξ _ => ?_
    rw [dft_sub]
    exact norm_sub_le _ _
  have hone : l1Norm (fun _ : ZMod r => (1 : ℂ)) = 1 := by
    unfold l1Norm
    simp_rw [dft_const_one]
    have h : ∀ ξ : ZMod r, ‖(if ξ = 0 then (1 : ℂ) else 0)‖ = if ξ = 0 then (1 : ℝ) else 0 := by
      intro ξ; split_ifs <;> simp
    simp_rw [h]
    simp
  have hcompl_card : Sᶜ.card = r - S.card := by
    rw [Finset.card_compl, ZMod.card]
  calc l1Norm (ind S)
      ≤ l1Norm (fun _ : ZMod r => (1 : ℂ)) + l1Norm (ind Sᶜ) := htri
    _ = 1 + l1Norm (ind Sᶜ) := by rw [hone]
    _ ≤ 1 + Real.sqrt (Sᶜ.card : ℝ) := by linarith [l1Norm_ind_le_sqrt_card Sᶜ]
    _ = 1 + Real.sqrt ((r - S.card : ℕ) : ℝ) := by rw [hcompl_card]

/-- Exact closed form for the full finite-coordinate interval `I = [0, p)` on `f = x`,
    where `S = univ.erase 0` excludes only the pole at `𝒪`: `l1Norm (ind S) = 2 * (r - 1) / r < 2`. -/
theorem l1Norm_ind_erase_zero :
    l1Norm (ind (Finset.univ.erase (0 : ZMod r))) = 2 * ((r : ℝ) - 1) / (r : ℝ) := by
  have hr_pos : (0 : ℝ) < r := Nat.cast_pos.mpr (NeZero.pos r)
  have h1 : ∀ ξ : ZMod r, dft (ind (Finset.univ.erase (0 : ZMod r))) ξ =
      (if ξ = 0 then (1 : ℂ) else 0) - (r : ℂ)⁻¹ := by
    intro ξ
    have hind : ind (Finset.univ.erase (0 : ZMod r)) = fun k => (1 : ℂ) - ind ({0} : Finset (ZMod r)) k := by
      ext k
      unfold ind
      by_cases hk : k = 0 <;> simp [hk]
    rw [hind, dft_sub, dft_const_one]
    congr 1
    unfold dft ind
    simp
  have hsplit := Finset.add_sum_erase Finset.univ
    (fun ξ : ZMod r => ‖dft (ind (Finset.univ.erase (0 : ZMod r))) ξ‖)
    (Finset.mem_univ (0 : ZMod r))
  unfold l1Norm
  rw [← hsplit]
  have h0 : ‖dft (ind (Finset.univ.erase (0 : ZMod r))) 0‖ = ((r : ℝ) - 1) / (r : ℝ) := by
    rw [norm_dft_ind_zero, Finset.card_erase_of_mem (Finset.mem_univ _), Finset.card_univ,
      ZMod.card, Nat.cast_sub (NeZero.one_le), Nat.cast_one]
  have hrest : ∑ ξ ∈ Finset.univ.erase (0 : ZMod r),
      ‖dft (ind (Finset.univ.erase (0 : ZMod r))) ξ‖ = ((r : ℝ) - 1) / (r : ℝ) := by
    have hterm : ∀ ξ ∈ Finset.univ.erase (0 : ZMod r),
        ‖dft (ind (Finset.univ.erase (0 : ZMod r))) ξ‖ = (r : ℝ)⁻¹ := by
      intro ξ hξ
      have hne : ξ ≠ 0 := (Finset.mem_erase.mp hξ).1
      rw [h1 ξ, if_neg hne, zero_sub, norm_neg, norm_inv, Complex.norm_natCast]
    rw [Finset.sum_congr rfl hterm, Finset.sum_const, nsmul_eq_mul,
      Finset.card_erase_of_mem (Finset.mem_univ _), Finset.card_univ, ZMod.card,
      Nat.cast_sub (NeZero.one_le)]
    simp [div_eq_mul_inv]
  rw [h0, hrest]
  ring

/-- Corollary: `l1Norm (ind (univ.erase 0)) < 2` for every `r ≥ 1`. -/
theorem l1Norm_ind_erase_zero_lt_two :
    l1Norm (ind (Finset.univ.erase (0 : ZMod r))) < 2 := by
  have hr_pos : (0 : ℝ) < r := Nat.cast_pos.mpr (NeZero.pos r)
  rw [l1Norm_ind_erase_zero, div_lt_iff₀ hr_pos]
  linarith

/-- Explicit asymptotic refutation of the unrestricted `T-0700` hypothesis:
    for any constant `c > 0` and degree `d ≥ 1`, there exists `R₀` such that for every
    `r > max (16 * d^2) R₀` and every subset `S : Finset (ZMod r)` of size `S.card ≤ d`
    (such as a singleton interval probe `I = {f(P)}` of any degree-`d` rational function `f`),
    `l1Norm (ind S) < c * √r / d`. -/
theorem refute_unrestricted_l1_lower_bound (c : ℝ) (hc : 0 < c) (d : ℕ) (hd : 1 ≤ d) :
    ∃ R₀ : ℕ, ∀ (r : ℕ) [NeZero r],
      max (16 * d ^ 2) R₀ < r →
      ∀ S : Finset (ZMod r), S.card ≤ d →
        l1Norm (ind S) < c * Real.sqrt (r : ℝ) / (d : ℝ) := by
  have hd_pos : (0 : ℝ) < (d : ℝ) := Nat.cast_pos.mpr (by omega)
  obtain ⟨R₀, hR₀⟩ := exists_nat_gt ((d : ℝ) ^ 3 / c ^ 2)
  refine ⟨R₀, fun r _ hr S hS => ?_⟩
  have hr_gt : (R₀ : ℝ) < (r : ℝ) := by
    have : R₀ < r := lt_of_le_of_lt (le_max_right _ _) hr
    exact_mod_cast this
  have h1 : (d : ℝ) ^ 3 / c ^ 2 < (r : ℝ) := lt_trans hR₀ hr_gt
  have hc2 : 0 < c ^ 2 := sq_pos_of_pos hc
  have h2 : (d : ℝ) ^ 3 < c ^ 2 * (r : ℝ) := by
    have h2' := (div_lt_iff₀ hc2).mp h1
    linarith
  have h3 : (S.card : ℝ) ≤ (d : ℝ) := by exact_mod_cast hS
  have h4 : l1Norm (ind S) ≤ Real.sqrt (d : ℝ) :=
    le_trans (l1Norm_ind_le_sqrt_card S) (Real.sqrt_le_sqrt h3)
  have h5 : Real.sqrt (d : ℝ) < c * Real.sqrt (r : ℝ) / (d : ℝ) := by
    rw [lt_div_iff₀ hd_pos]
    have hnn_l : 0 ≤ Real.sqrt (d : ℝ) * (d : ℝ) := mul_nonneg (Real.sqrt_nonneg _) (le_of_lt hd_pos)
    have hnn_r : 0 ≤ c * Real.sqrt (r : ℝ) := mul_nonneg (le_of_lt hc) (Real.sqrt_nonneg _)
    have hr_nn : (0 : ℝ) ≤ (r : ℝ) := Nat.cast_nonneg r
    have hsq : (Real.sqrt (d : ℝ) * (d : ℝ)) ^ 2 < (c * Real.sqrt (r : ℝ)) ^ 2 := by
      rw [mul_pow, mul_pow, Real.sq_sqrt (le_of_lt hd_pos), Real.sq_sqrt hr_nn]
      linarith
    nlinarith [sq_nonneg (Real.sqrt (d : ℝ) * (d : ℝ) - c * Real.sqrt (r : ℝ))]
  exact lt_of_le_of_lt h4 h5

/-- Repaired Parseval–Hölder lower bound for balanced probes:
    if `M > 0` bounds every non-DC Fourier coefficient `‖dft (ind S) ξ‖ ≤ M` (`ξ ≠ 0`),
    then `α + α * (1 - α) / M ≤ l1Norm (ind S)` where `α = S.card / r`. -/
theorem l1Norm_ind_ge_of_non_dc_bound (S : Finset (ZMod r)) (M : ℝ) (hM : 0 < M)
    (hbound : ∀ ξ : ZMod r, ξ ≠ 0 → ‖dft (ind S) ξ‖ ≤ M) :
    ((S.card : ℝ) / (r : ℝ)) +
      (((S.card : ℝ) / (r : ℝ)) * (1 - (S.card : ℝ) / (r : ℝ))) / M ≤ l1Norm (ind S) := by
  have hsplit := Finset.add_sum_erase Finset.univ (fun ξ : ZMod r => ‖dft (ind S) ξ‖)
    (Finset.mem_univ (0 : ZMod r))
  have hholder : (∑ ξ ∈ Finset.univ.erase (0 : ZMod r), ‖dft (ind S) ξ‖ ^ 2) ≤
      M * (∑ ξ ∈ Finset.univ.erase (0 : ZMod r), ‖dft (ind S) ξ‖) := by
    rw [Finset.mul_sum]
    refine Finset.sum_le_sum fun ξ hξ => ?_
    have hne : ξ ≠ 0 := (Finset.mem_erase.mp hξ).1
    have hle : ‖dft (ind S) ξ‖ ≤ M := hbound ξ hne
    rw [sq]
    exact mul_le_mul_of_nonneg_right hle (norm_nonneg _)
  rw [parseval_ind_non_dc] at hholder
  have hdiv : (((S.card : ℝ) / (r : ℝ)) * (1 - (S.card : ℝ) / (r : ℝ))) / M ≤
      ∑ ξ ∈ Finset.univ.erase (0 : ZMod r), ‖dft (ind S) ξ‖ :=
    (div_le_iff₀ hM).mpr (calc
      ((S.card : ℝ) / (r : ℝ)) * (1 - (S.card : ℝ) / (r : ℝ))
          ≤ M * ∑ ξ ∈ Finset.univ.erase (0 : ZMod r), ‖dft (ind S) ξ‖ := hholder
      _ = (∑ ξ ∈ Finset.univ.erase (0 : ZMod r), ‖dft (ind S) ξ‖) * M := mul_comm _ _)
  unfold l1Norm
  rw [← hsplit, norm_dft_ind_zero]
  linarith

end DiscreteFourier

end FourierL1Barrier
