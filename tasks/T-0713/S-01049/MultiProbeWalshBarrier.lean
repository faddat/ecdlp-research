import Mathlib.Analysis.Fourier.ZMod
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.Convex.SpecificFunctions.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic

/-!
# k-Probe Walsh–Hadamard Boolean Combiner and Interval/MSB Correlation Barrier (Task T-0713)

Self-contained, zero-sorry Lean 4 formalization extending `T-0680` (1-probe interval Fourier bound)
to arbitrary `k`-probe bounded combiners `C : (Fin k → Bool) → ℝ` (`|C x| ≤ 1`) and interval/MSB
distinguishing-advantage barriers over prime-order cyclic subgroups `ZMod r`:

## Part 1: Walsh–Hadamard Harmonic Analysis on `(Fin k → Bool)` (Unconditional)
- `walshChar s x`: Walsh character `∏ i : Fin k, if s i then boolSign (x i) else 1`.
- `walshChar_mul`, `walshChar_comm`, `sum_walshChar`, `sum_walshChar_mul`: Exact character
  orthogonality via coordinate-flip involution.
- `walsh_inversion`: Exact Walsh–Hadamard Fourier inversion on `(Fin k → Bool)`.
- `walsh_parseval`: Exact Parseval identity `∑ s, (walshHat C s)^2 = 2^(-k) ∑ x, (C x)^2`.
- `walsh_l1_le_sqrt_two_pow`: `∑ s, |walshHat C s| ≤ Real.sqrt (2 ^ k)` whenever `∀ x, |C x| ≤ 1`.

## Part 2: Subgroup Fourier Transform, Plancherel Identity, and Multi-Probe Combiner Bound
- `MultiProbeFourierUnit k r`: Explicit hypothesis structure packaging `k` Boolean probes
  `a : Fin k → ZMod r → Bool` and uniform subgroup Fourier bound `Δ ≥ 0` on all nonempty Walsh
  products at every nonzero frequency `ξ ≠ 0`.
- `multi_probe_combiner_dft_bound`: `‖subgroupDFT (C ∘ a) ξ‖ ≤ √(2^k) * u.Δ` for `ξ ≠ 0`.
- `subgroup_plancherel`: Exact Plancherel identity `subgroupInner f g = ∑ ξ, f̂(ξ) conj(ĝ(ξ))`.
- `subgroup_centered_correlation_le` and `multi_probe_predicate_correlation_barrier`:
  Centered correlation against any predicate `P : ZMod r → ℂ` is at most
  `(∑ ξ ≠ 0, ‖subgroupDFT P ξ‖) * √(2^k) * u.Δ`.

## Part 3: Interval / MSB Fourier L1 Bound on `ZMod r` and Distinguishing-Advantage Barrier
- `interval_dft_l1_le_log_add_three`: For prime `r` and `1 ≤ c < r`,
  `∑ ξ : ZMod r, ‖subgroupDFT (intervalInd r c) ξ‖ ≤ Real.log r + 3`.
- `multi_probe_interval_msb_barrier`: Centered correlation of any bounded `k`-probe combiner
  against `intervalInd r c` (including MSB `c = (r + 1) / 2`) is at most
  `(Real.log r + 3) * √(2^k) * u.Δ`.
- `multi_probe_complexity_lower_bound`: If centered correlation is `≥ ε > 0` and
  `u.Δ ≤ Λ * √(B / r)`, then `ε^2 * r ≤ (Real.log r + 3)^2 * 2^k * Λ^2 * B`.
-/

open scoped BigOperators
open Complex

namespace MultiProbeWalshBarrier

/-! ## Part 1: Walsh–Hadamard Analysis on `(Fin k → Bool)` -/

/-- Sign map `{false, true} → {+1, -1}` in `ℝ`. -/
def boolSign (b : Bool) : ℝ :=
  if b then -1 else 1

/-- Walsh–Hadamard character indexed by bitmask `s : Fin k → Bool` evaluated at `x : Fin k → Bool`. -/
def walshChar {k : ℕ} (s x : Fin k → Bool) : ℝ :=
  ∏ i : Fin k, if s i then boolSign (x i) else 1

/-- Normalized Walsh–Hadamard Fourier coefficient of `C : (Fin k → Bool) → ℝ`. -/
noncomputable def walshHat {k : ℕ} (C : (Fin k → Bool) → ℝ) (s : Fin k → Bool) : ℝ :=
  ((2 : ℝ) ^ k)⁻¹ * ∑ x : Fin k → Bool, C x * walshChar s x

lemma boolSign_mul_self (b : Bool) : boolSign b * boolSign b = 1 := by
  cases b <;> simp [boolSign]

lemma boolSign_not (b : Bool) : boolSign (!b) = -boolSign b := by
  cases b <;> simp [boolSign]

lemma walshChar_zero {k : ℕ} (x : Fin k → Bool) :
    walshChar (fun _ => false) x = 1 := by
  simp [walshChar]

lemma walshChar_comm {k : ℕ} (s x : Fin k → Bool) :
    walshChar s x = walshChar x s := by
  unfold walshChar
  refine Finset.prod_congr rfl fun i _ => ?_
  cases s i <;> cases x i <;> simp [boolSign]

private lemma walshFactor_mul (a b c : Bool) :
    (if a then boolSign c else 1) * (if b then boolSign c else 1) =
      if xor a b then boolSign c else 1 := by
  cases a <;> cases b <;> cases c <;> simp [boolSign]

lemma walshChar_mul {k : ℕ} (s t x : Fin k → Bool) :
    walshChar s x * walshChar t x = walshChar (fun i => xor (s i) (t i)) x := by
  unfold walshChar
  rw [← Finset.prod_mul_distrib]
  refine Finset.prod_congr rfl fun i _ => walshFactor_mul (s i) (t i) (x i)

lemma xor_eq_false_iff {k : ℕ} (s t : Fin k → Bool) :
    (fun i => xor (s i) (t i)) = (fun _ => false) ↔ s = t := by
  constructor
  · intro h
    funext i
    have hi := congrFun h i
    cases hs : s i <;> cases ht : t i <;> simp_all
  · intro h
    subst h
    funext i
    cases s i <;> rfl

/-- Coordinate-flip involution on `Fin k → Bool` at index `j`. -/
def flipCoord {k : ℕ} (j : Fin k) : (Fin k → Bool) ≃ (Fin k → Bool) where
  toFun := fun x => Function.update x j (!(x j))
  invFun := fun x => Function.update x j (!(x j))
  left_inv := fun x => by
    funext i
    by_cases hi : i = j
    · subst hi; simp
    · simp [Function.update, hi]
  right_inv := fun x => by
    funext i
    by_cases hi : i = j
    · subst hi; simp
    · simp [Function.update, hi]

lemma walshChar_flipCoord {k : ℕ} {s : Fin k → Bool} {j : Fin k} (hj : s j = true)
    (x : Fin k → Bool) :
    walshChar s (flipCoord j x) = -walshChar s x := by
  unfold walshChar
  rw [← Finset.mul_prod_erase _ _ (Finset.mem_univ j)]
  symm
  rw [← Finset.mul_prod_erase _ _ (Finset.mem_univ j)]
  have hhead : (if s j then boolSign ((flipCoord j x) j) else 1) =
      -(if s j then boolSign (x j) else 1) := by
    simp [flipCoord, hj, boolSign_not]
  have htail : (∏ i ∈ Finset.univ.erase j, if s i then boolSign ((flipCoord j x) i) else 1) =
      ∏ i ∈ Finset.univ.erase j, if s i then boolSign (x i) else 1 := by
    refine Finset.prod_congr rfl fun i hi => ?_
    have hij : i ≠ j := (Finset.mem_erase.mp hi).1
    simp [flipCoord, Function.update, hij]
  rw [hhead, htail]
  ring

/-- Orthogonality of a single Walsh character on `Fin k → Bool`. -/
theorem sum_walshChar {k : ℕ} (s : Fin k → Bool) :
    (∑ x : Fin k → Bool, walshChar s x) = if s = (fun _ => false) then (2 : ℝ) ^ k else 0 := by
  by_cases hs : s = (fun _ => false)
  · subst hs
    simp [walshChar_zero]
  · rw [if_neg hs]
    have hex : ∃ j : Fin k, s j = true := by
      by_contra hall
      push_neg at hall
      apply hs
      funext j
      cases h : s j
      · rfl
      · exact False.elim (hall j h)
    obtain ⟨j, hj⟩ := hex
    have hflip : (∑ x : Fin k → Bool, walshChar s x) =
        ∑ x : Fin k → Bool, walshChar s (flipCoord j x) :=
      (Equiv.sum_comp (flipCoord j) (fun x => walshChar s x)).symm
    have hneg : (∑ x : Fin k → Bool, walshChar s (flipCoord j x)) =
        -(∑ x : Fin k → Bool, walshChar s x) := by
      rw [← Finset.sum_neg_distrib]
      refine Finset.sum_congr rfl fun x _ => walshChar_flipCoord hj x
    linarith

/-- Pairwise orthogonality of Walsh characters on `Fin k → Bool`. -/
theorem sum_walshChar_mul {k : ℕ} (s t : Fin k → Bool) :
    (∑ x : Fin k → Bool, walshChar s x * walshChar t x) = if s = t then (2 : ℝ) ^ k else 0 := by
  have hrew : (∑ x : Fin k → Bool, walshChar s x * walshChar t x) =
      ∑ x : Fin k → Bool, walshChar (fun i => xor (s i) (t i)) x :=
    Finset.sum_congr rfl fun x _ => walshChar_mul s t x
  rw [hrew, sum_walshChar]
  by_cases hst : s = t
  · rw [if_pos ((xor_eq_false_iff s t).mpr hst), if_pos hst]
  · rw [if_neg (fun h => hst ((xor_eq_false_iff s t).mp h)), if_neg hst]

/-- Exact Walsh–Hadamard Fourier inversion on `Fin k → Bool`. -/
theorem walsh_inversion {k : ℕ} (C : (Fin k → Bool) → ℝ) (x : Fin k → Bool) :
    C x = ∑ s : Fin k → Bool, walshHat C s * walshChar s x := by
  have h2k_ne : ((2 : ℝ) ^ k) ≠ 0 := by positivity
  unfold walshHat
  have h1 : (∑ s : Fin k → Bool, (((2 : ℝ) ^ k)⁻¹ * ∑ y : Fin k → Bool, C y * walshChar s y) * walshChar s x) =
      ((2 : ℝ) ^ k)⁻¹ * ∑ y : Fin k → Bool, C y * ∑ s : Fin k → Bool, walshChar y s * walshChar x s := by
    calc (∑ s : Fin k → Bool, (((2 : ℝ) ^ k)⁻¹ * ∑ y : Fin k → Bool, C y * walshChar s y) * walshChar s x)
        = ((2 : ℝ) ^ k)⁻¹ * ∑ s : Fin k → Bool, (∑ y : Fin k → Bool, C y * walshChar s y) * walshChar s x := by
          rw [Finset.mul_sum]
          refine Finset.sum_congr rfl fun s _ => by ring
      _ = ((2 : ℝ) ^ k)⁻¹ * ∑ s : Fin k → Bool, ∑ y : Fin k → Bool,
            C y * (walshChar y s * walshChar x s) := by
          congr 1
          refine Finset.sum_congr rfl fun s _ => ?_
          rw [Finset.sum_mul]
          refine Finset.sum_congr rfl fun y _ => by
            rw [walshChar_comm s y, walshChar_comm s x]
            ring
      _ = ((2 : ℝ) ^ k)⁻¹ * ∑ y : Fin k → Bool, ∑ s : Fin k → Bool,
            C y * (walshChar y s * walshChar x s) := by
          rw [Finset.sum_comm]
      _ = ((2 : ℝ) ^ k)⁻¹ * ∑ y : Fin k → Bool,
            C y * ∑ s : Fin k → Bool, walshChar y s * walshChar x s := by
          congr 1
          refine Finset.sum_congr rfl fun y _ => by rw [Finset.mul_sum]
  rw [h1]
  have hinner : (∑ y : Fin k → Bool, C y * ∑ s : Fin k → Bool, walshChar y s * walshChar x s) =
      C x * (2 : ℝ) ^ k := by
    have hrew : (∑ y : Fin k → Bool, C y * ∑ s : Fin k → Bool, walshChar y s * walshChar x s) =
        ∑ y : Fin k → Bool, if y = x then C y * (2 : ℝ) ^ k else 0 := by
      refine Finset.sum_congr rfl fun y _ => ?_
      rw [sum_walshChar_mul y x]
      split_ifs <;> ring
    rw [hrew, Finset.sum_ite_eq' Finset.univ x]
    simp
  rw [hinner]
  field_simp [h2k_ne]

/-- Exact Walsh–Hadamard Parseval identity on `Fin k → Bool`. -/
theorem walsh_parseval {k : ℕ} (C : (Fin k → Bool) → ℝ) :
    (∑ s : Fin k → Bool, (walshHat C s) ^ 2) =
      ((2 : ℝ) ^ k)⁻¹ * ∑ x : Fin k → Bool, (C x) ^ 2 := by
  have h2k_ne : ((2 : ℝ) ^ k) ≠ 0 := by positivity
  have h1 : (∑ s : Fin k → Bool, (walshHat C s) ^ 2) =
      (((2 : ℝ) ^ k) ^ 2)⁻¹ * ∑ x : Fin k → Bool, ∑ y : Fin k → Bool,
        C x * C y * ∑ s : Fin k → Bool, walshChar x s * walshChar y s := by
    unfold walshHat
    calc (∑ s : Fin k → Bool, (((2 : ℝ) ^ k)⁻¹ * ∑ x : Fin k → Bool, C x * walshChar s x) ^ 2)
        = (((2 : ℝ) ^ k) ^ 2)⁻¹ * ∑ s : Fin k → Bool,
            (∑ x : Fin k → Bool, C x * walshChar s x) *
            (∑ y : Fin k → Bool, C y * walshChar s y) := by
          rw [Finset.mul_sum]
          refine Finset.sum_congr rfl fun s _ => by ring
      _ = (((2 : ℝ) ^ k) ^ 2)⁻¹ * ∑ s : Fin k → Bool, ∑ x : Fin k → Bool, ∑ y : Fin k → Bool,
            C x * C y * (walshChar x s * walshChar y s) := by
          congr 1
          refine Finset.sum_congr rfl fun s _ => ?_
          rw [Finset.sum_mul_sum]
          refine Finset.sum_congr rfl fun x _ => Finset.sum_congr rfl fun y _ => ?_
          rw [walshChar_comm s x, walshChar_comm s y]
          ring
      _ = (((2 : ℝ) ^ k) ^ 2)⁻¹ * ∑ x : Fin k → Bool, ∑ s : Fin k → Bool, ∑ y : Fin k → Bool,
            C x * C y * (walshChar x s * walshChar y s) := by
          rw [Finset.sum_comm]
      _ = (((2 : ℝ) ^ k) ^ 2)⁻¹ * ∑ x : Fin k → Bool, ∑ y : Fin k → Bool, ∑ s : Fin k → Bool,
            C x * C y * (walshChar x s * walshChar y s) := by
          congr 1
          refine Finset.sum_congr rfl fun x _ => Finset.sum_comm
      _ = (((2 : ℝ) ^ k) ^ 2)⁻¹ * ∑ x : Fin k → Bool, ∑ y : Fin k → Bool,
            C x * C y * ∑ s : Fin k → Bool, walshChar x s * walshChar y s := by
          congr 1
          refine Finset.sum_congr rfl fun x _ => Finset.sum_congr rfl fun y _ => ?_
          rw [Finset.mul_sum]
  rw [h1]
  have hinner : (∑ x : Fin k → Bool, ∑ y : Fin k → Bool,
      C x * C y * ∑ s : Fin k → Bool, walshChar x s * walshChar y s) =
      (∑ x : Fin k → Bool, (C x) ^ 2) * (2 : ℝ) ^ k := by
    rw [Finset.sum_mul]
    refine Finset.sum_congr rfl fun x _ => ?_
    have hrew : (∑ y : Fin k → Bool, C x * C y * ∑ s : Fin k → Bool, walshChar x s * walshChar y s) =
        ∑ y : Fin k → Bool, if y = x then (C x) ^ 2 * (2 : ℝ) ^ k else 0 := by
      refine Finset.sum_congr rfl fun y _ => ?_
      rw [sum_walshChar_mul x y]
      by_cases hyx : y = x
      · subst hyx; simp [sq]
      · have hxy : x ≠ y := Ne.symm hyx
        simp [hyx, hxy]
    rw [hrew, Finset.sum_ite_eq' Finset.univ x]
    simp
  rw [hinner]
  field_simp [h2k_ne]

/-- Walsh–Hadamard `ℓ¹` bound: for any `C : (Fin k → Bool) → ℝ` with `∀ x, |C x| ≤ 1`,
    `∑ s, |walshHat C s| ≤ √(2^k)`. -/
theorem walsh_l1_le_sqrt_two_pow {k : ℕ} (C : (Fin k → Bool) → ℝ)
    (hC : ∀ x : Fin k → Bool, |C x| ≤ 1) :
    (∑ s : Fin k → Bool, |walshHat C s|) ≤ Real.sqrt ((2 : ℝ) ^ k) := by
  have hcs := Finset.sum_mul_sq_le_sq_mul_sq (Finset.univ : Finset (Fin k → Bool))
    (fun _ => (1 : ℝ)) (fun s => |walshHat C s|)
  have hcard : (∑ _s : Fin k → Bool, (1 : ℝ) ^ 2) = (2 : ℝ) ^ k := by simp
  have hsq_abs : (∑ s : Fin k → Bool, |walshHat C s| ^ 2) =
      ∑ s : Fin k → Bool, (walshHat C s) ^ 2 :=
    Finset.sum_congr rfl fun s _ => sq_abs _
  have h1 : (∑ s : Fin k → Bool, (1 : ℝ) * |walshHat C s|) = ∑ s : Fin k → Bool, |walshHat C s| := by
    simp
  rw [h1, hcard, hsq_abs, walsh_parseval] at hcs
  have h2k_ne : ((2 : ℝ) ^ k) ≠ 0 := by positivity
  have hcancel : (2 : ℝ) ^ k * (((2 : ℝ) ^ k)⁻¹ * ∑ x : Fin k → Bool, (C x) ^ 2) =
      ∑ x : Fin k → Bool, (C x) ^ 2 := by
    field_simp [h2k_ne]
  rw [hcancel] at hcs
  have hCsq : (∑ x : Fin k → Bool, (C x) ^ 2) ≤ (2 : ℝ) ^ k := by
    calc (∑ x : Fin k → Bool, (C x) ^ 2)
        ≤ ∑ _x : Fin k → Bool, (1 : ℝ) := by
          refine Finset.sum_le_sum fun x _ => ?_
          have habs := hC x
          have hsq : |C x| ^ 2 ≤ 1 ^ 2 := by nlinarith [abs_nonneg (C x)]
          rwa [sq_abs, one_pow] at hsq
      _ = (2 : ℝ) ^ k := by simp
  have htot : (∑ s : Fin k → Bool, |walshHat C s|) ^ 2 ≤ (2 : ℝ) ^ k := le_trans hcs hCsq
  have hnn : 0 ≤ ∑ s : Fin k → Bool, |walshHat C s| :=
    Finset.sum_nonneg fun _ _ => abs_nonneg _
  calc (∑ s : Fin k → Bool, |walshHat C s|)
      = Real.sqrt ((∑ s : Fin k → Bool, |walshHat C s|) ^ 2) := (Real.sqrt_sq hnn).symm
    _ ≤ Real.sqrt ((2 : ℝ) ^ k) := Real.sqrt_le_sqrt htot

/-! ## Part 2: Subgroup DFT, Plancherel Identity, and Multi-Probe Combiner Bound -/

/-- Normalized subgroup discrete Fourier transform on `ZMod r`. -/
noncomputable def subgroupDFT {r : ℕ} [NeZero r] (a : ZMod r → ℂ) (ξ : ZMod r) : ℂ :=
  (r : ℂ)⁻¹ * ∑ n : ZMod r, a n * (ZMod.stdAddChar (-(ξ * n)) : ℂ)

/-- Normalized Hermitian inner product on `ZMod r`. -/
noncomputable def subgroupInner {r : ℕ} [NeZero r] (f g : ZMod r → ℂ) : ℂ :=
  (r : ℂ)⁻¹ * ∑ n : ZMod r, f n * starRingEnd ℂ (g n)

/-- Indicator function of `{0, ..., c - 1} ⊆ ZMod r`. -/
def intervalInd (r c : ℕ) [NeZero r] (u : ZMod r) : ℂ :=
  if u.val < c then 1 else 0

lemma norm_stdAddChar {r : ℕ} [NeZero r] (x : ZMod r) :
    ‖(ZMod.stdAddChar x : ℂ)‖ = 1 := by
  rw [ZMod.stdAddChar_apply]
  exact Circle.norm_coe _

lemma conj_stdAddChar {r : ℕ} [NeZero r] (x : ZMod r) :
    starRingEnd ℂ (ZMod.stdAddChar x : ℂ) = (ZMod.stdAddChar (-x) : ℂ) := by
  have hmul : (ZMod.stdAddChar x : ℂ) * (ZMod.stdAddChar (-x) : ℂ) = 1 := by
    rw [← AddChar.map_add_eq_mul, add_neg_cancel, AddChar.map_zero_eq_one]
  have hnorm : (ZMod.stdAddChar x : ℂ) * starRingEnd ℂ (ZMod.stdAddChar x : ℂ) = 1 := by
    rw [Complex.mul_conj, Complex.normSq_eq_norm_sq, norm_stdAddChar]
    norm_num
  have hne : (ZMod.stdAddChar x : ℂ) ≠ 0 := by
    intro h0; rw [h0, zero_mul] at hmul; exact zero_ne_one hmul
  exact mul_left_cancel₀ hne (hnorm.trans hmul.symm)

lemma sum_zmod_eq_sum_range {α : Type*} [AddCommMonoid α] {r : ℕ} [NeZero r]
    (f : ZMod r → α) :
    (∑ u : ZMod r, f u) = ∑ i ∈ Finset.range r, f (i : ZMod r) := by
  rcases Nat.exists_eq_succ_of_ne_zero (NeZero.ne r) with ⟨m, rfl⟩
  rw [← Fin.sum_univ_eq_sum_range (fun i : ℕ => f (i : ZMod (m + 1))) (m + 1)]
  refine Finset.sum_congr rfl fun (u : ZMod (m + 1)) _ => ?_
  congr 1
  exact (ZMod.natCast_zmod_val u).symm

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

lemma norm_one_sub_stdAddChar_nat {r k : ℕ} [NeZero r] (hk : k < r) :
    ‖(1 : ℂ) - (ZMod.stdAddChar (k : ZMod r) : ℂ)‖ =
      2 * |Real.sin (Real.pi * (k : ℝ) / (r : ℝ))| := by
  have hexp : (ZMod.stdAddChar (k : ZMod r) : ℂ) =
      Complex.exp (((2 * Real.pi * (k : ℝ) / (r : ℝ) : ℝ) : ℂ) * Complex.I) := by
    have hcast : (k : ZMod r) = ((k : ℤ) : ZMod r) := by simp
    rw [hcast, ZMod.stdAddChar_coe]
    congr 1
    push_cast
    ring
  rw [hexp, norm_one_sub_exp_mul_I]
  rw [show (2 * Real.pi * (k : ℝ) / (r : ℝ)) / 2 = Real.pi * (k : ℝ) / (r : ℝ) by ring]

lemma norm_one_sub_stdAddChar_neg {r : ℕ} [NeZero r] (x : ZMod r) :
    ‖(1 : ℂ) - (ZMod.stdAddChar (-x) : ℂ)‖ = ‖(1 : ℂ) - (ZMod.stdAddChar x : ℂ)‖ := by
  have h : (1 : ℂ) - (ZMod.stdAddChar (-x) : ℂ) =
      starRingEnd ℂ ((1 : ℂ) - (ZMod.stdAddChar x : ℂ)) := by
    rw [map_sub, map_one, conj_stdAddChar]
  rw [h, Complex.norm_conj]

lemma stdAddChar_neg_ne_one {r : ℕ} [NeZero r] {lam : ZMod r} (hlam : lam ≠ 0) :
    (ZMod.stdAddChar (-lam) : ℂ) ≠ 1 := by
  intro h1
  have h0 : ‖(1 : ℂ) - (ZMod.stdAddChar (-lam) : ℂ)‖ = 0 := by rw [h1, sub_self, norm_zero]
  rw [norm_one_sub_stdAddChar_neg] at h0
  have hcast : ((lam.val : ℕ) : ZMod r) = lam := ZMod.natCast_zmod_val lam
  have hlt : lam.val < r := ZMod.val_lt lam
  have hpos : 0 < lam.val :=
    Nat.pos_of_ne_zero (fun h => hlam (by rw [← hcast, h]; simp))
  rw [← hcast, norm_one_sub_stdAddChar_nat hlt] at h0
  have hsin0 : Real.sin (Real.pi * (lam.val : ℝ) / (r : ℝ)) = 0 := by
    have h2 : |Real.sin (Real.pi * (lam.val : ℝ) / (r : ℝ))| = 0 := by linarith
    exact abs_eq_zero.mp h2
  have hr_pos : (0 : ℝ) < (r : ℝ) := Nat.cast_pos.mpr (NeZero.pos r)
  have hgt0 : 0 < Real.pi * (lam.val : ℝ) / (r : ℝ) :=
    div_pos (mul_pos Real.pi_pos (Nat.cast_pos.mpr hpos)) hr_pos
  have hltpi : Real.pi * (lam.val : ℝ) / (r : ℝ) < Real.pi := by
    rw [div_lt_iff₀ hr_pos]
    have hltR : (lam.val : ℝ) < (r : ℝ) := by exact_mod_cast hlt
    nlinarith [Real.pi_pos]
  exact ne_of_gt (Real.sin_pos_of_pos_of_lt_pi hgt0 hltpi) hsin0

lemma stdAddChar_ne_one {r : ℕ} [NeZero r] {a : ZMod r} (ha : a ≠ 0) :
    (ZMod.stdAddChar a : ℂ) ≠ 1 := by
  simpa using stdAddChar_neg_ne_one (neg_ne_zero.mpr ha)

theorem sum_stdAddChar_mul_eq {r : ℕ} [NeZero r] (a : ZMod r) :
    (∑ x : ZMod r, (ZMod.stdAddChar (a * x) : ℂ)) = if a = 0 then (r : ℂ) else 0 := by
  by_cases ha : a = 0
  · subst ha; simp [ZMod.card]
  · rw [if_neg ha, sum_zmod_eq_sum_range]
    have hpow : (∑ i ∈ Finset.range r, (ZMod.stdAddChar (a * (i : ZMod r)) : ℂ)) =
        ∑ i ∈ Finset.range r, ((ZMod.stdAddChar a : ℂ)) ^ i := by
      refine Finset.sum_congr rfl fun i _ => ?_
      have harg : a * (i : ZMod r) = i • a := by simp [nsmul_eq_mul, mul_comm]
      rw [harg, AddChar.map_nsmul_eq_pow]
    rw [hpow, geom_sum_eq (stdAddChar_ne_one ha)]
    have hpow_r : ((ZMod.stdAddChar a : ℂ)) ^ r = 1 := by
      rw [← AddChar.map_nsmul_eq_pow]
      have hzero : r • a = 0 := by simp [nsmul_eq_mul]
      rw [hzero, AddChar.map_zero_eq_one]
    rw [hpow_r, sub_self, zero_div]

lemma subgroupDFT_const_eq_zero {r : ℕ} [NeZero r] (c : ℂ) {ξ : ZMod r} (hξ : ξ ≠ 0) :
    subgroupDFT (fun _ : ZMod r => c) ξ = 0 := by
  unfold subgroupDFT
  have hsum : (∑ n : ZMod r, c * (ZMod.stdAddChar (-(ξ * n)) : ℂ)) =
      c * ∑ n : ZMod r, (ZMod.stdAddChar ((-ξ) * n) : ℂ) := by
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun n _ => by congr 2; ring
  rw [hsum, sum_stdAddChar_mul_eq (-ξ), if_neg (neg_ne_zero.mpr hξ), mul_zero, mul_zero]

/-- Explicit multi-probe subgroup Fourier hypothesis: every nonempty Walsh product of the `k`
    Boolean probes `a_1, ..., a_k : ZMod r → Bool` has subgroup DFT norm at most `Δ` at every `ξ ≠ 0`. -/
structure MultiProbeFourierUnit (k r : ℕ) [NeZero r] where
  /-- `k` Boolean-valued probes evaluated along the cyclic subgroup `ZMod r`. -/
  a : Fin k → ZMod r → Bool
  /-- Uniform Fourier bound `Δ ≥ 0` on nonempty Walsh products of the probes. -/
  Δ : ℝ
  Δ_nonneg : 0 ≤ Δ
  /-- Multi-probe character-sum hypothesis at all nonzero masks `s` and frequencies `ξ ≠ 0`. -/
  walsh_prod_dft_bound : ∀ s : Fin k → Bool, s ≠ (fun _ => false) →
    ∀ ξ : ZMod r, ξ ≠ 0 →
      ‖subgroupDFT (fun n => (walshChar s (fun i => a i n) : ℂ)) ξ‖ ≤ Δ

/-- Multi-probe combiner subgroup Fourier bound: for any bounded combiner `C` (`|C x| ≤ 1`),
    `‖subgroupDFT (C ∘ a) ξ‖ ≤ √(2^k) * u.Δ` at every nonzero frequency `ξ ≠ 0`. -/
theorem multi_probe_combiner_dft_bound {k r : ℕ} [NeZero r]
    (u : MultiProbeFourierUnit k r) (C : (Fin k → Bool) → ℝ)
    (hC : ∀ x : Fin k → Bool, |C x| ≤ 1)
    {ξ : ZMod r} (hξ : ξ ≠ 0) :
    ‖subgroupDFT (fun n => (C (fun i => u.a i n) : ℂ)) ξ‖ ≤
      Real.sqrt ((2 : ℝ) ^ k) * u.Δ := by
  have hexpand : subgroupDFT (fun n => (C (fun i => u.a i n) : ℂ)) ξ =
      ∑ s : Fin k → Bool, (walshHat C s : ℂ) *
        subgroupDFT (fun n => (walshChar s (fun i => u.a i n) : ℂ)) ξ := by
    unfold subgroupDFT
    calc (r : ℂ)⁻¹ * ∑ n : ZMod r, (C (fun i => u.a i n) : ℂ) * (ZMod.stdAddChar (-(ξ * n)) : ℂ)
        = (r : ℂ)⁻¹ * ∑ n : ZMod r,
            ((∑ s : Fin k → Bool, (walshHat C s : ℂ) * (walshChar s (fun i => u.a i n) : ℂ))) *
              (ZMod.stdAddChar (-(ξ * n)) : ℂ) := by
          congr 1
          refine Finset.sum_congr rfl fun n _ => ?_
          have hinv := walsh_inversion C (fun i => u.a i n)
          rw [hinv]
          push_cast
          rfl
      _ = (r : ℂ)⁻¹ * ∑ n : ZMod r, ∑ s : Fin k → Bool,
            (walshHat C s : ℂ) * ((walshChar s (fun i => u.a i n) : ℂ) *
              (ZMod.stdAddChar (-(ξ * n)) : ℂ)) := by
          congr 1
          refine Finset.sum_congr rfl fun n _ => ?_
          rw [Finset.sum_mul]
          refine Finset.sum_congr rfl fun s _ => by ring
      _ = (r : ℂ)⁻¹ * ∑ s : Fin k → Bool, ∑ n : ZMod r,
            (walshHat C s : ℂ) * ((walshChar s (fun i => u.a i n) : ℂ) *
              (ZMod.stdAddChar (-(ξ * n)) : ℂ)) := by
          rw [Finset.sum_comm]
      _ = ∑ s : Fin k → Bool, (walshHat C s : ℂ) *
            ((r : ℂ)⁻¹ * ∑ n : ZMod r,
              (walshChar s (fun i => u.a i n) : ℂ) * (ZMod.stdAddChar (-(ξ * n)) : ℂ)) := by
          rw [Finset.mul_sum]
          refine Finset.sum_congr rfl fun s _ => ?_
          rw [← Finset.mul_sum]
          ring
  rw [hexpand, ← Finset.add_sum_erase _ _ (Finset.mem_univ (fun _ : Fin k => false))]
  have hzero : subgroupDFT (fun n : ZMod r => (walshChar (fun _ => false) (fun i => u.a i n) : ℂ)) ξ = 0 := by
    have hfun : (fun n : ZMod r => (walshChar (fun _ => false) (fun i => u.a i n) : ℂ)) =
        fun _ => (1 : ℂ) := by
      ext n
      simp [walshChar_zero]
    rw [hfun]
    exact subgroupDFT_const_eq_zero 1 hξ
  rw [hzero, mul_zero, zero_add]
  have h1 : ‖∑ s ∈ Finset.univ.erase (fun _ : Fin k => false),
      (walshHat C s : ℂ) * subgroupDFT (fun n => (walshChar s (fun i => u.a i n) : ℂ)) ξ‖ ≤
      (∑ s ∈ Finset.univ.erase (fun _ : Fin k => false), |walshHat C s|) * u.Δ := by
    calc ‖∑ s ∈ Finset.univ.erase (fun _ : Fin k => false),
            (walshHat C s : ℂ) * subgroupDFT (fun n => (walshChar s (fun i => u.a i n) : ℂ)) ξ‖
        ≤ ∑ s ∈ Finset.univ.erase (fun _ : Fin k => false),
            ‖(walshHat C s : ℂ) * subgroupDFT (fun n => (walshChar s (fun i => u.a i n) : ℂ)) ξ‖ :=
          norm_sum_le _ _
      _ ≤ ∑ s ∈ Finset.univ.erase (fun _ : Fin k => false), |walshHat C s| * u.Δ := by
          refine Finset.sum_le_sum fun s hs => ?_
          have hs0 : s ≠ (fun _ => false) := (Finset.mem_erase.mp hs).1
          rw [norm_mul, Complex.norm_real, Real.norm_eq_abs]
          exact mul_le_mul_of_nonneg_left (u.walsh_prod_dft_bound s hs0 ξ hξ) (abs_nonneg _)
      _ = (∑ s ∈ Finset.univ.erase (fun _ : Fin k => false), |walshHat C s|) * u.Δ := by
          rw [Finset.sum_mul]
  have herase : (∑ s ∈ Finset.univ.erase (fun _ : Fin k => false), |walshHat C s|) ≤
      ∑ s : Fin k → Bool, |walshHat C s| :=
    Finset.sum_le_sum_of_subset_of_nonneg (Finset.erase_subset _ _) fun _ _ _ => abs_nonneg _
  have hl1 := walsh_l1_le_sqrt_two_pow C hC
  exact le_trans h1 (mul_le_mul_of_nonneg_right (le_trans herase hl1) u.Δ_nonneg)

private lemma sum_comm_three {α β γ M : Type*} [AddCommMonoid M]
    (A : Finset α) (B : Finset β) (C : Finset γ) (F : α → β → γ → M) :
    (∑ a ∈ A, ∑ b ∈ B, ∑ c ∈ C, F a b c) = ∑ b ∈ B, ∑ c ∈ C, ∑ a ∈ A, F a b c := by
  rw [Finset.sum_comm]
  exact Finset.sum_congr rfl fun b _ => Finset.sum_comm

/-- Exact Plancherel identity on `ZMod r`:
    `subgroupInner f g = ∑ ξ : ZMod r, subgroupDFT f ξ * conj (subgroupDFT g ξ)`. -/
theorem subgroup_plancherel {r : ℕ} [NeZero r] (f g : ZMod r → ℂ) :
    subgroupInner f g = ∑ ξ : ZMod r, subgroupDFT f ξ * starRingEnd ℂ (subgroupDFT g ξ) := by
  have hr_ne : (r : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr (NeZero.ne r)
  have h1 : (∑ ξ : ZMod r, subgroupDFT f ξ * starRingEnd ℂ (subgroupDFT g ξ)) =
      ((r : ℂ) ^ 2)⁻¹ * ∑ n : ZMod r, ∑ m : ZMod r,
        f n * starRingEnd ℂ (g m) * ∑ ξ : ZMod r, (ZMod.stdAddChar ((m - n) * ξ) : ℂ) := by
    unfold subgroupDFT
    have hconj : ∀ ξ : ZMod r,
        starRingEnd ℂ ((r : ℂ)⁻¹ * ∑ m : ZMod r, g m * (ZMod.stdAddChar (-(ξ * m)) : ℂ)) =
        (r : ℂ)⁻¹ * ∑ m : ZMod r, starRingEnd ℂ (g m) * (ZMod.stdAddChar (ξ * m) : ℂ) := by
      intro ξ
      simp only [map_mul, map_inv₀, map_natCast, map_sum, conj_stdAddChar, neg_neg]
    have hstep1 : (∑ ξ : ZMod r,
          ((r : ℂ)⁻¹ * ∑ n : ZMod r, f n * (ZMod.stdAddChar (-(ξ * n)) : ℂ)) *
          starRingEnd ℂ ((r : ℂ)⁻¹ * ∑ m : ZMod r, g m * (ZMod.stdAddChar (-(ξ * m)) : ℂ))) =
        ((r : ℂ) ^ 2)⁻¹ * ∑ ξ : ZMod r,
          (∑ n : ZMod r, f n * (ZMod.stdAddChar (-(ξ * n)) : ℂ)) *
          (∑ m : ZMod r, starRingEnd ℂ (g m) * (ZMod.stdAddChar (ξ * m) : ℂ)) := by
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun ξ _ => by rw [hconj ξ]; ring
    have hstep2 : (∑ ξ : ZMod r,
          (∑ n : ZMod r, f n * (ZMod.stdAddChar (-(ξ * n)) : ℂ)) *
          (∑ m : ZMod r, starRingEnd ℂ (g m) * (ZMod.stdAddChar (ξ * m) : ℂ))) =
        ∑ ξ : ZMod r, ∑ n : ZMod r, ∑ m : ZMod r,
          f n * starRingEnd ℂ (g m) * (ZMod.stdAddChar ((m - n) * ξ) : ℂ) := by
      refine Finset.sum_congr rfl fun ξ _ => ?_
      rw [Finset.sum_mul_sum]
      refine Finset.sum_congr rfl fun n _ => Finset.sum_congr rfl fun m _ => ?_
      have hchar : (ZMod.stdAddChar (-(ξ * n)) : ℂ) * (ZMod.stdAddChar (ξ * m) : ℂ) =
          (ZMod.stdAddChar ((m - n) * ξ) : ℂ) := by
        rw [← AddChar.map_add_eq_mul]
        exact congrArg (fun z : ZMod r => (ZMod.stdAddChar z : ℂ)) (by ring)
      calc f n * (ZMod.stdAddChar (-(ξ * n)) : ℂ) *
            (starRingEnd ℂ (g m) * (ZMod.stdAddChar (ξ * m) : ℂ))
          = f n * starRingEnd ℂ (g m) *
              ((ZMod.stdAddChar (-(ξ * n)) : ℂ) * (ZMod.stdAddChar (ξ * m) : ℂ)) := by ring
        _ = f n * starRingEnd ℂ (g m) * (ZMod.stdAddChar ((m - n) * ξ) : ℂ) := by rw [hchar]
    have hstep3 := sum_comm_three (Finset.univ : Finset (ZMod r)) Finset.univ Finset.univ
      (fun ξ n m => f n * starRingEnd ℂ (g m) * (ZMod.stdAddChar ((m - n) * ξ) : ℂ))
    have hstep4 : (∑ n : ZMod r, ∑ m : ZMod r, ∑ ξ : ZMod r,
          f n * starRingEnd ℂ (g m) * (ZMod.stdAddChar ((m - n) * ξ) : ℂ)) =
        ∑ n : ZMod r, ∑ m : ZMod r,
          f n * starRingEnd ℂ (g m) * ∑ ξ : ZMod r, (ZMod.stdAddChar ((m - n) * ξ) : ℂ) := by
      refine Finset.sum_congr rfl fun n _ => Finset.sum_congr rfl fun m _ => ?_
      rw [Finset.mul_sum]
    rw [hstep1, hstep2, hstep3, hstep4]
  rw [h1]
  have hinner : (∑ n : ZMod r, ∑ m : ZMod r,
      f n * starRingEnd ℂ (g m) * ∑ ξ : ZMod r, (ZMod.stdAddChar ((m - n) * ξ) : ℂ)) =
      (∑ n : ZMod r, f n * starRingEnd ℂ (g n)) * (r : ℂ) := by
    rw [Finset.sum_mul]
    refine Finset.sum_congr rfl fun n _ => ?_
    have hrew : (∑ m : ZMod r, f n * starRingEnd ℂ (g m) *
        ∑ ξ : ZMod r, (ZMod.stdAddChar ((m - n) * ξ) : ℂ)) =
        ∑ m : ZMod r, if m = n then f n * starRingEnd ℂ (g n) * (r : ℂ) else 0 := by
      refine Finset.sum_congr rfl fun m _ => ?_
      rw [sum_stdAddChar_mul_eq (m - n)]
      by_cases hmn : m = n
      · subst hmn; simp
      · have hne : m - n ≠ 0 := sub_ne_zero.mpr hmn
        simp [hmn, hne]
    rw [hrew, Finset.sum_ite_eq' Finset.univ n]
    simp
  rw [hinner]
  unfold subgroupInner
  field_simp [hr_ne]

/-- General centered Plancherel correlation bound on `ZMod r`:
    if `‖subgroupDFT f ξ‖ ≤ M` for all `ξ ≠ 0`, then
    `‖subgroupInner f g - f̂(0) conj(ĝ(0))‖ ≤ (∑ ξ ≠ 0, ‖ĝ(ξ)‖) * M`. -/
theorem subgroup_centered_correlation_le {r : ℕ} [NeZero r] (f g : ZMod r → ℂ) (M : ℝ)
    (hf : ∀ ξ : ZMod r, ξ ≠ 0 → ‖subgroupDFT f ξ‖ ≤ M) :
    ‖subgroupInner f g - subgroupDFT f 0 * starRingEnd ℂ (subgroupDFT g 0)‖ ≤
      (∑ ξ ∈ Finset.univ.erase (0 : ZMod r), ‖subgroupDFT g ξ‖) * M := by
  rw [subgroup_plancherel, ← Finset.add_sum_erase _ _ (Finset.mem_univ (0 : ZMod r)), add_sub_cancel_left]
  calc ‖∑ ξ ∈ Finset.univ.erase (0 : ZMod r), subgroupDFT f ξ * starRingEnd ℂ (subgroupDFT g ξ)‖
      ≤ ∑ ξ ∈ Finset.univ.erase (0 : ZMod r), ‖subgroupDFT f ξ * starRingEnd ℂ (subgroupDFT g ξ)‖ :=
        norm_sum_le _ _
    _ ≤ ∑ ξ ∈ Finset.univ.erase (0 : ZMod r), ‖subgroupDFT g ξ‖ * M := by
        refine Finset.sum_le_sum fun ξ hξ => ?_
        have hξ0 : ξ ≠ 0 := (Finset.mem_erase.mp hξ).1
        rw [norm_mul, Complex.norm_conj, mul_comm]
        exact mul_le_mul_of_nonneg_left (hf ξ hξ0) (norm_nonneg _)
    _ = (∑ ξ ∈ Finset.univ.erase (0 : ZMod r), ‖subgroupDFT g ξ‖) * M := by
        rw [Finset.sum_mul]

/-- General multi-probe predicate correlation barrier on `ZMod r`. -/
theorem multi_probe_predicate_correlation_barrier {k r : ℕ} [NeZero r]
    (u : MultiProbeFourierUnit k r) (C : (Fin k → Bool) → ℝ)
    (hC : ∀ x : Fin k → Bool, |C x| ≤ 1) (P : ZMod r → ℂ) :
    ‖subgroupInner (fun n => (C (fun i => u.a i n) : ℂ)) P -
      subgroupDFT (fun n => (C (fun i => u.a i n) : ℂ)) 0 * starRingEnd ℂ (subgroupDFT P 0)‖ ≤
      (∑ ξ ∈ Finset.univ.erase (0 : ZMod r), ‖subgroupDFT P ξ‖) *
        (Real.sqrt ((2 : ℝ) ^ k) * u.Δ) :=
  subgroup_centered_correlation_le _ P _ fun _ hξ => multi_probe_combiner_dft_bound u C hC hξ

/-! ## Part 3: Interval / MSB Fourier L1 Bound on `ZMod r` and Distinguishing Barrier -/

lemma interval_dft_eq_geom_sum {r c : ℕ} [NeZero r] (hc : c ≤ r) (ξ : ZMod r) :
    subgroupDFT (intervalInd r c) ξ =
      (r : ℂ)⁻¹ * ∑ i ∈ Finset.range c, ((ZMod.stdAddChar (-ξ) : ℂ)) ^ i := by
  unfold subgroupDFT
  congr 1
  rw [sum_zmod_eq_sum_range]
  rw [← Finset.sum_subset (Finset.range_mono hc)]
  · refine Finset.sum_congr rfl fun i hi => ?_
    have hi_lt_c : i < c := Finset.mem_range.mp hi
    have hi_lt_r : i < r := lt_of_lt_of_le hi_lt_c hc
    have hval : ((i : ZMod r)).val = i := ZMod.val_natCast_of_lt hi_lt_r
    unfold intervalInd
    rw [if_pos (by omega : ((i : ZMod r)).val < c), one_mul]
    have harg : -(ξ * (i : ZMod r)) = i • (-ξ) := by simp [nsmul_eq_mul, mul_comm]
    rw [harg, AddChar.map_nsmul_eq_pow]
  · intro i hi hni
    have hi_lt_r : i < r := Finset.mem_range.mp hi
    have hge : ¬ i < c := fun h => hni (Finset.mem_range.mpr h)
    have hval : ((i : ZMod r)).val = i := ZMod.val_natCast_of_lt hi_lt_r
    unfold intervalInd
    rw [if_neg (by omega : ¬ ((i : ZMod r)).val < c), zero_mul]

lemma norm_interval_dft_le_card_div {r c : ℕ} [NeZero r] (hc : c ≤ r) (ξ : ZMod r) :
    ‖subgroupDFT (intervalInd r c) ξ‖ ≤ (c : ℝ) / (r : ℝ) := by
  rw [interval_dft_eq_geom_sum hc ξ, norm_mul, norm_inv, Complex.norm_natCast, div_eq_inv_mul]
  gcongr
  calc ‖∑ i ∈ Finset.range c, ((ZMod.stdAddChar (-ξ) : ℂ)) ^ i‖
      ≤ ∑ i ∈ Finset.range c, ‖((ZMod.stdAddChar (-ξ) : ℂ)) ^ i‖ := norm_sum_le _ _
    _ = ∑ _i ∈ Finset.range c, (1 : ℝ) := by
        refine Finset.sum_congr rfl fun i _ => by rw [norm_pow, norm_stdAddChar, one_pow]
    _ = (c : ℝ) := by simp

lemma norm_interval_dft_neg {r c : ℕ} [NeZero r] (hc : c ≤ r) (ξ : ZMod r) :
    ‖subgroupDFT (intervalInd r c) (-ξ)‖ = ‖subgroupDFT (intervalInd r c) ξ‖ := by
  have hconj : subgroupDFT (intervalInd r c) (-ξ) = starRingEnd ℂ (subgroupDFT (intervalInd r c) ξ) := by
    rw [interval_dft_eq_geom_sum hc (-ξ), interval_dft_eq_geom_sum hc ξ]
    simp only [map_mul, map_inv₀, map_natCast, map_sum, map_pow, conj_stdAddChar, neg_neg]
  rw [hconj, Complex.norm_conj]

lemma norm_interval_dft_le_inv_two_mul {r c k : ℕ} [NeZero r] (hc : c ≤ r)
    (hk1 : 1 ≤ k) (hk2 : 2 * k ≤ r) :
    ‖subgroupDFT (intervalInd r c) (k : ZMod r)‖ ≤ 1 / (2 * (k : ℝ)) := by
  have hk_lt : k < r := by omega
  have hne : (k : ZMod r) ≠ 0 := by
    intro h0
    have hval := ZMod.val_natCast_of_lt hk_lt
    rw [h0, ZMod.val_zero] at hval
    omega
  have hgeom : subgroupDFT (intervalInd r c) (k : ZMod r) =
      (r : ℂ)⁻¹ * (((ZMod.stdAddChar (-(k : ZMod r)) : ℂ) ^ c - 1) /
        ((ZMod.stdAddChar (-(k : ZMod r)) : ℂ) - 1)) := by
    rw [interval_dft_eq_geom_sum hc _, geom_sum_eq (stdAddChar_neg_ne_one hne)]
  have h1 : ‖subgroupDFT (intervalInd r c) (k : ZMod r)‖ ≤
      (2 / ‖(1 : ℂ) - (ZMod.stdAddChar (-(k : ZMod r)) : ℂ)‖) / (r : ℝ) := by
    rw [hgeom, norm_mul, norm_inv, Complex.norm_natCast, norm_div]
    have hnum : ‖(ZMod.stdAddChar (-(k : ZMod r)) : ℂ) ^ c - 1‖ ≤ 2 := by
      calc ‖(ZMod.stdAddChar (-(k : ZMod r)) : ℂ) ^ c - 1‖
          ≤ ‖(ZMod.stdAddChar (-(k : ZMod r)) : ℂ) ^ c‖ + ‖(1 : ℂ)‖ := norm_sub_le _ _
        _ = 2 := by rw [norm_pow, norm_stdAddChar, one_pow, norm_one]; norm_num
    have hden : ‖(ZMod.stdAddChar (-(k : ZMod r)) : ℂ) - 1‖ =
        ‖(1 : ℂ) - (ZMod.stdAddChar (-(k : ZMod r)) : ℂ)‖ := norm_sub_rev _ _
    rw [hden, div_eq_inv_mul (2 / _)]
    exact mul_le_mul_of_nonneg_left (div_le_div_of_nonneg_right hnum (norm_nonneg _))
      (inv_nonneg.mpr (Nat.cast_nonneg r))
  have hr_pos : (0 : ℝ) < (r : ℝ) := Nat.cast_pos.mpr (NeZero.pos r)
  have hk_pos : (0 : ℝ) < (k : ℝ) := Nat.cast_pos.mpr (by omega)
  have hchord : 4 * (k : ℝ) / (r : ℝ) ≤ ‖(1 : ℂ) - (ZMod.stdAddChar (-(k : ZMod r)) : ℂ)‖ := by
    rw [norm_one_sub_stdAddChar_neg, norm_one_sub_stdAddChar_nat hk_lt]
    have hx0 : 0 ≤ Real.pi * ((k : ℝ) / (r : ℝ)) := by positivity
    have hx1 : Real.pi * ((k : ℝ) / (r : ℝ)) ≤ Real.pi / 2 := by
      have hdiv : (k : ℝ) / (r : ℝ) ≤ 1 / 2 := by
        rw [div_le_div_iff₀ hr_pos (by norm_num : (0 : ℝ) < 2)]
        have : (2 * k : ℝ) ≤ (r : ℝ) := by exact_mod_cast hk2
        linarith
      nlinarith [Real.pi_pos]
    have hj := Real.mul_le_sin hx0 hx1
    have hcancel : 2 / Real.pi * (Real.pi * ((k : ℝ) / (r : ℝ))) = 2 * ((k : ℝ) / (r : ℝ)) := by
      field_simp [Real.pi_ne_zero]
    rw [hcancel, show Real.pi * ((k : ℝ) / (r : ℝ)) = Real.pi * (k : ℝ) / (r : ℝ) by ring] at hj
    have hsin_nn : 0 ≤ Real.sin (Real.pi * (k : ℝ) / (r : ℝ)) := le_trans (by positivity) hj
    rw [abs_of_nonneg hsin_nn]
    have halg : 4 * (k : ℝ) / (r : ℝ) = 2 * (2 * ((k : ℝ) / (r : ℝ))) := by ring
    linarith
  have hlb_pos : 0 < 4 * (k : ℝ) / (r : ℝ) := div_pos (by linarith) hr_pos
  have h2 : 2 / ‖(1 : ℂ) - (ZMod.stdAddChar (-(k : ZMod r)) : ℂ)‖ ≤ 2 / (4 * (k : ℝ) / (r : ℝ)) :=
    div_le_div_of_nonneg_left (by norm_num) hlb_pos hchord
  have h3 : (2 / (4 * (k : ℝ) / (r : ℝ))) / (r : ℝ) = 1 / (2 * (k : ℝ)) := by
    field_simp [ne_of_gt hr_pos, ne_of_gt hk_pos]
    ring
  calc ‖subgroupDFT (intervalInd r c) (k : ZMod r)‖
      ≤ (2 / ‖(1 : ℂ) - (ZMod.stdAddChar (-(k : ZMod r)) : ℂ)‖) / (r : ℝ) := h1
    _ ≤ (2 / (4 * (k : ℝ) / (r : ℝ))) / (r : ℝ) :=
        div_le_div_of_nonneg_right h2 (le_of_lt hr_pos)
    _ = 1 / (2 * (k : ℝ)) := h3

private lemma sum_inv_le_one_add_log {m : ℕ} (hm : 1 ≤ m) :
    (∑ k ∈ Finset.range m, (1 : ℝ) / ((k : ℝ) + 1)) ≤ 1 + Real.log (m : ℝ) := by
  induction m with
  | zero => omega
  | succ m ih =>
    cases m with
    | zero => simp
    | succ n =>
      have hih := ih (by omega)
      rw [Finset.sum_range_succ]
      set a : ℝ := ((n + 1 : ℕ) : ℝ)
      have ha_pos : 0 < a := Nat.cast_pos.mpr (by omega)
      have ha1_pos : 0 < a + 1 := by linarith
      have hexp := Real.add_one_le_exp (-(1 / (a + 1)))
      have hlhs : -(1 / (a + 1)) + 1 = a / (a + 1) := by field_simp [ne_of_gt ha1_pos]; ring
      rw [hlhs] at hexp
      have hlog : Real.log (a / (a + 1)) ≤ -(1 / (a + 1)) :=
        le_trans (Real.log_le_log (div_pos ha_pos ha1_pos) hexp) (by rw [Real.log_exp])
      rw [Real.log_div (ne_of_gt ha_pos) (ne_of_gt ha1_pos)] at hlog
      have hcast1 : ((n + 1 : ℕ) : ℝ) + 1 = a + 1 := rfl
      have hcast2 : ((n + 1 + 1 : ℕ) : ℝ) = a + 1 := by push_cast [a]; ring
      rw [hcast1, hcast2]
      linarith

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
    · intro k hk; have := Finset.mem_range.mp hk; exact Finset.mem_range.mpr (by omega)
    · intro k1 hk1 k2 hk2 hEq
      have := Finset.mem_range.mp hk1; have := Finset.mem_range.mp hk2; omega
    · intro b hb; have := Finset.mem_range.mp hb
      exact ⟨m - 1 - b, Finset.mem_range.mpr (by omega), by omega⟩
    · intro k hk; have := Finset.mem_range.mp hk; congr 1; omega
  linarith

/-- Interval Fourier `ℓ¹` norm bound on `ZMod r` (for prime `r`, `1 ≤ c < r`):
    `∑ ξ : ZMod r, ‖subgroupDFT (intervalInd r c) ξ‖ ≤ Real.log r + 3`. -/
theorem interval_dft_l1_le_log_add_three {r c : ℕ} [NeZero r] (hr : Nat.Prime r)
    (_hc1 : 1 ≤ c) (hcr : c < r) :
    (∑ ξ : ZMod r, ‖subgroupDFT (intervalInd r c) ξ‖) ≤ Real.log (r : ℝ) + 3 := by
  have hc : c ≤ r := le_of_lt hcr
  have hr_pos : (0 : ℝ) < (r : ℝ) := Nat.cast_pos.mpr hr.pos
  by_cases hr2 : r = 2
  · subst hr2
    have hsum : (∑ ξ : ZMod 2, ‖subgroupDFT (intervalInd 2 c) ξ‖) ≤ (2 : ℝ) * ((c : ℝ) / 2) := by
      calc (∑ ξ : ZMod 2, ‖subgroupDFT (intervalInd 2 c) ξ‖)
          ≤ ∑ _ξ : ZMod 2, (c : ℝ) / 2 :=
            Finset.sum_le_sum fun ξ _ => norm_interval_dft_le_card_div hc ξ
        _ = (2 : ℝ) * ((c : ℝ) / 2) := by simp
    have hc_le1 : (c : ℝ) ≤ 1 := by exact_mod_cast (show c ≤ 1 by omega)
    have hlog_nn : 0 ≤ Real.log (2 : ℝ) := Real.log_nonneg (by norm_num)
    rw [Nat.cast_ofNat]
    linarith
  · rcases hr.odd_of_ne_two hr2 with ⟨m, hm_eq⟩
    have hm1 : 1 ≤ m := by have := hr.two_le; omega
    rw [sum_zmod_eq_sum_range]
    have hrange : (∑ i ∈ Finset.range r, ‖subgroupDFT (intervalInd r c) (i : ZMod r)‖) =
        ‖subgroupDFT (intervalInd r c) 0‖ +
        (∑ k ∈ Finset.range m, ‖subgroupDFT (intervalInd r c) ((k + 1 : ℕ) : ZMod r)‖) +
        (∑ k ∈ Finset.range m, ‖subgroupDFT (intervalInd r c) ((r - (k + 1) : ℕ) : ZMod r)‖) := by
      have h := sum_range_two_mul_add_one (fun i => ‖subgroupDFT (intervalInd r c) (i : ZMod r)‖) m
      simpa [hm_eq] using h
    rw [hrange]
    have h0 : ‖subgroupDFT (intervalInd r c) 0‖ ≤ 1 := by
      calc ‖subgroupDFT (intervalInd r c) 0‖ ≤ (c : ℝ) / (r : ℝ) := norm_interval_dft_le_card_div hc 0
        _ ≤ 1 := (div_le_one hr_pos).mpr (by exact_mod_cast hc)
    have hsymm : (∑ k ∈ Finset.range m, ‖subgroupDFT (intervalInd r c) ((r - (k + 1) : ℕ) : ZMod r)‖) =
        ∑ k ∈ Finset.range m, ‖subgroupDFT (intervalInd r c) ((k + 1 : ℕ) : ZMod r)‖ := by
      refine Finset.sum_congr rfl fun k hk => ?_
      have hk_lt : k < m := Finset.mem_range.mp hk
      have hneg : ((r - (k + 1) : ℕ) : ZMod r) = -((k + 1 : ℕ) : ZMod r) := by
        rw [Nat.cast_sub (by omega : k + 1 ≤ r), ZMod.natCast_self, zero_sub]
      rw [hneg, norm_interval_dft_neg hc]
    rw [hsymm]
    have hhalf : (∑ k ∈ Finset.range m, ‖subgroupDFT (intervalInd r c) ((k + 1 : ℕ) : ZMod r)‖) ≤
        (1 / 2 : ℝ) * ∑ k ∈ Finset.range m, (1 : ℝ) / ((k : ℝ) + 1) := by
      rw [Finset.mul_sum]
      refine Finset.sum_le_sum fun k hk => ?_
      have hk_lt : k < m := Finset.mem_range.mp hk
      have hb := norm_interval_dft_le_inv_two_mul (r := r) (c := c) (k := k + 1) hc (by omega) (by omega)
      have hcast : (1 : ℝ) / (2 * ((k + 1 : ℕ) : ℝ)) = (1 / 2 : ℝ) * (1 / ((k : ℝ) + 1)) := by
        push_cast
        have hkpos : (0 : ℝ) < (k : ℝ) + 1 := by positivity
        field_simp [ne_of_gt hkpos]
      rw [hcast] at hb
      exact hb
    have hharm := sum_inv_le_one_add_log hm1
    have hlog_le : Real.log (m : ℝ) ≤ Real.log (r : ℝ) :=
      Real.log_le_log (Nat.cast_pos.mpr (by omega)) (by exact_mod_cast (show m ≤ r by omega))
    linarith

/-- Main Theorem (Task T-0713): Multi-Probe Interval / MSB Distinguishing-Advantage Barrier.
    For any prime `r`, interval threshold `1 ≤ c < r` (e.g. MSB `c = (r + 1) / 2`), bounded
    `k`-probe combiner `C : (Fin k → Bool) → ℝ` (`|C x| ≤ 1`), and `u : MultiProbeFourierUnit k r`:
    `‖subgroupInner (C ∘ a) (intervalInd r c) - (C ∘ a)^(0) conj(î(0))‖ ≤ (Real.log r + 3) * √(2^k) * u.Δ`. -/
theorem multi_probe_interval_msb_barrier {k r c : ℕ} [NeZero r]
    (hr : Nat.Prime r) (hc1 : 1 ≤ c) (hcr : c < r)
    (u : MultiProbeFourierUnit k r) (C : (Fin k → Bool) → ℝ)
    (hC : ∀ x : Fin k → Bool, |C x| ≤ 1) :
    ‖subgroupInner (fun n => (C (fun i => u.a i n) : ℂ)) (intervalInd r c) -
      subgroupDFT (fun n => (C (fun i => u.a i n) : ℂ)) 0 *
        starRingEnd ℂ (subgroupDFT (intervalInd r c) 0)‖ ≤
      (Real.log (r : ℝ) + 3) * Real.sqrt ((2 : ℝ) ^ k) * u.Δ := by
  have h1 := multi_probe_predicate_correlation_barrier u C hC (intervalInd r c)
  have herase : (∑ ξ ∈ Finset.univ.erase (0 : ZMod r), ‖subgroupDFT (intervalInd r c) ξ‖) ≤
      ∑ ξ : ZMod r, ‖subgroupDFT (intervalInd r c) ξ‖ :=
    Finset.sum_le_sum_of_subset_of_nonneg (Finset.erase_subset _ _) fun _ _ _ => norm_nonneg _
  have hl1 := interval_dft_l1_le_log_add_three hr hc1 hcr
  have hnn : 0 ≤ Real.sqrt ((2 : ℝ) ^ k) * u.Δ :=
    mul_nonneg (Real.sqrt_nonneg _) u.Δ_nonneg
  have h2 := mul_le_mul_of_nonneg_right (le_trans herase hl1) hnn
  calc ‖subgroupInner (fun n => (C (fun i => u.a i n) : ℂ)) (intervalInd r c) -
          subgroupDFT (fun n => (C (fun i => u.a i n) : ℂ)) 0 *
            starRingEnd ℂ (subgroupDFT (intervalInd r c) 0)‖
      ≤ (∑ ξ ∈ Finset.univ.erase (0 : ZMod r), ‖subgroupDFT (intervalInd r c) ξ‖) *
          (Real.sqrt ((2 : ℝ) ^ k) * u.Δ) := h1
    _ ≤ (Real.log (r : ℝ) + 3) * (Real.sqrt ((2 : ℝ) ^ k) * u.Δ) := h2
    _ = (Real.log (r : ℝ) + 3) * Real.sqrt ((2 : ℝ) ^ k) * u.Δ := by ring

/-- Explicit Quantitative Degree-Complexity Lower Bound:
    if a bounded `k`-probe combiner achieves centered correlation `≥ ε ≥ 0` against `intervalInd r c`
    under `u.Δ ≤ Λ * √(B / r)` (with `Λ ≥ 0, B ≥ 0`), then
    `ε^2 * r ≤ (Real.log r + 3)^2 * 2^k * Λ^2 * B`. -/
theorem multi_probe_complexity_lower_bound {k r c : ℕ} [NeZero r]
    (hr : Nat.Prime r) (hc1 : 1 ≤ c) (hcr : c < r)
    (u : MultiProbeFourierUnit k r) (C : (Fin k → Bool) → ℝ)
    (hC : ∀ x : Fin k → Bool, |C x| ≤ 1)
    {ε Λ B : ℝ} (hε : 0 ≤ ε) (hΛ : 0 ≤ Λ) (hB : 0 ≤ B)
    (hΔ : u.Δ ≤ Λ * Real.sqrt (B / (r : ℝ)))
    (hcorr : ε ≤ ‖subgroupInner (fun n => (C (fun i => u.a i n) : ℂ)) (intervalInd r c) -
      subgroupDFT (fun n => (C (fun i => u.a i n) : ℂ)) 0 *
        starRingEnd ℂ (subgroupDFT (intervalInd r c) 0)‖) :
    ε ^ 2 * (r : ℝ) ≤ (Real.log (r : ℝ) + 3) ^ 2 * (2 : ℝ) ^ k * Λ ^ 2 * B := by
  have hbar := multi_probe_interval_msb_barrier hr hc1 hcr u C hC
  have hlog_nn : 0 ≤ Real.log (r : ℝ) + 3 := by
    have hr1 : (1 : ℝ) ≤ (r : ℝ) := by exact_mod_cast le_of_lt hr.one_lt
    linarith [Real.log_nonneg hr1]
  have hr_pos : (0 : ℝ) < (r : ℝ) := Nat.cast_pos.mpr hr.pos
  have hstep : ε ≤ (Real.log (r : ℝ) + 3) * Real.sqrt ((2 : ℝ) ^ k) * (Λ * Real.sqrt (B / (r : ℝ))) :=
    le_trans (le_trans hcorr hbar)
      (mul_le_mul_of_nonneg_left hΔ (mul_nonneg hlog_nn (Real.sqrt_nonneg _)))
  have hsq : ε ^ 2 ≤ ((Real.log (r : ℝ) + 3) * Real.sqrt ((2 : ℝ) ^ k) *
      (Λ * Real.sqrt (B / (r : ℝ)))) ^ 2 := by
    have hrhs_nn : 0 ≤ (Real.log (r : ℝ) + 3) * Real.sqrt ((2 : ℝ) ^ k) *
        (Λ * Real.sqrt (B / (r : ℝ))) := by positivity
    nlinarith
  have hsimp : ((Real.log (r : ℝ) + 3) * Real.sqrt ((2 : ℝ) ^ k) *
      (Λ * Real.sqrt (B / (r : ℝ)))) ^ 2 =
      (Real.log (r : ℝ) + 3) ^ 2 * (2 : ℝ) ^ k * Λ ^ 2 * (B / (r : ℝ)) := by
    have h2k_sq : Real.sqrt ((2 : ℝ) ^ k) ^ 2 = (2 : ℝ) ^ k := Real.sq_sqrt (by positivity)
    have hBr_sq : Real.sqrt (B / (r : ℝ)) ^ 2 = B / (r : ℝ) :=
      Real.sq_sqrt (div_nonneg hB (le_of_lt hr_pos))
    calc ((Real.log (r : ℝ) + 3) * Real.sqrt ((2 : ℝ) ^ k) * (Λ * Real.sqrt (B / (r : ℝ)))) ^ 2
        = (Real.log (r : ℝ) + 3) ^ 2 * Real.sqrt ((2 : ℝ) ^ k) ^ 2 * Λ ^ 2 *
            Real.sqrt (B / (r : ℝ)) ^ 2 := by ring
      _ = (Real.log (r : ℝ) + 3) ^ 2 * (2 : ℝ) ^ k * Λ ^ 2 * (B / (r : ℝ)) := by
            rw [h2k_sq, hBr_sq]
  rw [hsimp] at hsq
  have hmul := mul_le_mul_of_nonneg_right hsq (le_of_lt hr_pos)
  have hcancel : (Real.log (r : ℝ) + 3) ^ 2 * (2 : ℝ) ^ k * Λ ^ 2 * (B / (r : ℝ)) * (r : ℝ) =
      (Real.log (r : ℝ) + 3) ^ 2 * (2 : ℝ) ^ k * Λ ^ 2 * B := by
    field_simp [ne_of_gt hr_pos]
  linarith

end MultiProbeWalshBarrier
