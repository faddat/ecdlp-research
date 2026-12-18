import Mathlib

open scoped BigOperators

namespace FullTailLasVegas

/-!
# Exact Full-Tail Las Vegas Generic-Group Lower Bound (R26.1)

Starting from the fixed-budget generic-group / orbit-equality oracle bound
`Pr[τ ≤ t] ≤ min 1 ((k * Nat.choose (t + 2) 2 + 1) / r)` (T-1196; R8/R9/R18/R19),
we formalize:
1. The exact discrete tail-sum expectation identity on any nonempty finite sample space `Ω`.
2. The full tail-sum lower bound `E[τ] ≥ fullTailSum r k` over the entire positive support
   `{t | k * C(t+2, 2) + 1 < r}` (characterized by the exact split threshold `supportLen r k`,
   with `t0 = supportLen r k - 1`), and its exact closed form
   `fullTailSum r k = (N0 * (r - 1) - k * C(N0 + 2, 3)) / r` via the hockey-stick identity.
3. Exact two-sided sharp asymptotics for `fullTailSum r k` (`k ≥ 1`, `2 * r ≥ k`):
   - Lower bound: `(2 * √2 / (3 * √k)) * √r - 1 - (2/3 + 2/k) / √(2r/k) - 1 / (6r/k) ≤ fullTailSum r k`
   - Upper bound: `fullTailSum r k ≤ (2 * √2 / (3 * √k)) * √r - 1 + 1 / (3 * √(2r/k)) + 1 / (6r/k)`
   proving both the sharp leading constant `2*√2 / (3*√k)` and the exact `O(1)` constant `-1`
   (tightening T-1196's `-(3 + 3c) = -9` additive loss at `c = 2`).
4. Explicit `k = 1, 2, 6` specializations and exact kernel-checked finite-`r` values at
   `r = 11` and `r = 23` for `k = 1, 2, 6`.
-/

/-- The fixed-budget upper bound term `min 1 ((k * C(t+2, 2) + 1) / r)`. -/
noncomputable def fixedBudgetBound (r k t : ℕ) : ℝ :=
  min (1 : ℝ) (((k * Nat.choose (t + 2) 2 + 1 : ℕ) : ℝ) / (r : ℝ))

/-- One tail-sum summand `1 - min 1 ((k * C(t+2, 2) + 1) / r) ≥ 0`. -/
noncomputable def tailTerm (r k t : ℕ) : ℝ :=
  1 - fixedBudgetBound r k t

lemma tailTerm_nonneg (r k t : ℕ) : 0 ≤ tailTerm r k t := by
  unfold tailTerm fixedBudgetBound
  linarith [min_le_left (1 : ℝ) (((k * Nat.choose (t + 2) 2 + 1 : ℕ) : ℝ) / (r : ℝ))]

/-- Monotonicity of `t ↦ k * C(t + 2, 2) + 1`. -/
lemma numer_mono (k : ℕ) {t1 t2 : ℕ} (h : t1 ≤ t2) :
    k * Nat.choose (t1 + 2) 2 + 1 ≤ k * Nat.choose (t2 + 2) 2 + 1 := by
  have hc : Nat.choose (t1 + 2) 2 ≤ Nat.choose (t2 + 2) 2 :=
    Nat.choose_le_choose 2 (Nat.add_le_add_right h 2)
  exact Nat.add_le_add_right (Nat.mul_le_mul_left k hc) 1

/-- Strict growth for `k ≥ 1`: `k * C(t + 2, 2) + 1 ≥ t + 1`, so it exceeds any `r` for `t = r`. -/
lemma numer_ge_succ {k : ℕ} (hk : 1 ≤ k) (t : ℕ) :
    t + 1 ≤ k * Nat.choose (t + 2) 2 + 1 := by
  have h1 : t + 1 ≤ Nat.choose (t + 2) 2 := by
    have hch : Nat.choose (t + 2) 2 = (t + 2) * (t + 1) / 2 := Nat.choose_two_right (t + 2)
    have h2 : 2 * (t + 1) ≤ (t + 2) * (t + 1) := Nat.mul_le_mul_right (t + 1) (by omega)
    omega
  have h2 : Nat.choose (t + 2) 2 ≤ k * Nat.choose (t + 2) 2 := Nat.le_mul_of_pos_left _ hk
  omega

/-- Exact support length `N0 = |{t < r | k * C(t + 2, 2) + 1 < r}|`, so the positive support is
    exactly `{0, 1, ..., N0 - 1}` (and `t0 = N0 - 1` when `N0 ≥ 1`). -/
def supportLen (r k : ℕ) : ℕ :=
  ((Finset.range r).filter fun t => k * Nat.choose (t + 2) 2 + 1 < r).card

/-- Exact characterization of the positive support: for `k ≥ 1`,
    `k * C(t + 2, 2) + 1 < r ↔ t < supportLen r k`. -/
lemma lt_supportLen_iff {r k : ℕ} (hk : 1 ≤ k) (t : ℕ) :
    t < supportLen r k ↔ k * Nat.choose (t + 2) 2 + 1 < r := by
  have hlt_r : ∀ s : ℕ, k * Nat.choose (s + 2) 2 + 1 < r → s < r := fun s hs => by
    have h1 := numer_ge_succ hk s; omega
  -- Prove the filtered finset is an initial segment `Finset.range (supportLen r k)`.
  let S := (Finset.range r).filter fun s => k * Nat.choose (s + 2) 2 + 1 < r
  have hdown : ∀ a b : ℕ, a ≤ b → b ∈ S → a ∈ S := by
    intro a b hab hb
    rw [Finset.mem_filter, Finset.mem_range] at hb ⊢
    have hm := numer_mono k hab
    exact ⟨lt_of_le_of_lt hab hb.1, lt_of_le_of_lt hm hb.2⟩
  have hS_eq : S = Finset.range S.card := by
    -- Every downward-closed finite subset of `ℕ` equals `Finset.range S.card`.
    suffices h : ∀ (n : ℕ) (A : Finset ℕ), A.card = n →
        (∀ a b, a ≤ b → b ∈ A → a ∈ A) → A = Finset.range n from h S.card S rfl hdown
    intro n
    induction n with
    | zero =>
      intro A hA _; rw [Finset.card_eq_zero.mp hA, Finset.range_zero]
    | succ m ih =>
      intro A hA hcl
      have hne : A.Nonempty := Finset.card_pos.mp (by omega)
      let mx := A.max' hne
      have hmx_mem : mx ∈ A := Finset.max'_mem A hne
      have hsub_range : A ⊆ Finset.range (mx + 1) := by
        intro x hx; rw [Finset.mem_range]
        exact Nat.lt_succ_of_le (Finset.le_max' A x hx)
      have hrange_sub : Finset.range (mx + 1) ⊆ A := by
        intro x hx; rw [Finset.mem_range] at hx
        exact hcl x mx (Nat.lt_succ_iff.mp hx) hmx_mem
      have hA_eq : A = Finset.range (mx + 1) := Finset.Subset.antisymm hsub_range hrange_sub
      have hcard : mx + 1 = m + 1 := by
        have := congr_arg Finset.card hA_eq
        rw [Finset.card_range] at this; omega
      rw [hA_eq, hcard]
  have hmem : t ∈ S ↔ t < supportLen r k := by
    unfold supportLen
    change t ∈ S ↔ t < S.card
    rw [← Finset.mem_range, ← hS_eq]
  rw [← hmem]
  simp only [S, Finset.mem_filter, Finset.mem_range]
  exact ⟨fun h => h.2, fun h => ⟨hlt_r t h, h⟩⟩

/-- Every term outside `supportLen r k` vanishes identically. -/
lemma tailTerm_eq_zero_of_ge {r k t : ℕ} (hr : 0 < r) (hk : 1 ≤ k)
    (ht : supportLen r k ≤ t) : tailTerm r k t = 0 := by
  have hge : r ≤ k * Nat.choose (t + 2) 2 + 1 := by
    by_contra hlt
    push Not at hlt
    have := (lt_supportLen_iff hk t).mpr hlt
    omega
  have hr_pos : (0 : ℝ) < (r : ℝ) := Nat.cast_pos.mpr hr
  have h1 : (1 : ℝ) ≤ ((k * Nat.choose (t + 2) 2 + 1 : ℕ) : ℝ) / (r : ℝ) := by
    rw [one_le_div hr_pos]
    exact_mod_cast hge
  unfold tailTerm fixedBudgetBound
  rw [min_eq_left h1, sub_self]

/-- Every term inside `supportLen r k` equals `1 - (k * C(t+2, 2) + 1) / r`. -/
lemma tailTerm_of_lt {r k t : ℕ} (hr : 0 < r) (hk : 1 ≤ k)
    (ht : t < supportLen r k) :
    tailTerm r k t = 1 - ((k * Nat.choose (t + 2) 2 + 1 : ℕ) : ℝ) / (r : ℝ) := by
  have hlt : k * Nat.choose (t + 2) 2 + 1 < r := (lt_supportLen_iff hk t).mp ht
  have hr_pos : (0 : ℝ) < (r : ℝ) := Nat.cast_pos.mpr hr
  have h1 : ((k * Nat.choose (t + 2) 2 + 1 : ℕ) : ℝ) / (r : ℝ) ≤ 1 := by
    rw [div_le_one hr_pos]
    exact_mod_cast le_of_lt hlt
  unfold tailTerm fixedBudgetBound
  rw [min_eq_right h1]

/-- The exact full tail sum over the entire positive support of the fixed-budget bound. -/
noncomputable def fullTailSum (r k : ℕ) : ℝ :=
  ∑ t ∈ Finset.range (supportLen r k), tailTerm r k t

/-- Summing `tailTerm r k` up to ANY `B ≥ supportLen r k` equals `fullTailSum r k`. -/
lemma sum_tailTerm_eq_fullTailSum {r k B : ℕ} (hr : 0 < r) (hk : 1 ≤ k)
    (hB : supportLen r k ≤ B) :
    ∑ t ∈ Finset.range B, tailTerm r k t = fullTailSum r k := by
  unfold fullTailSum
  symm
  refine Finset.sum_subset (Finset.range_mono hB) fun t _ ht => ?_
  rw [Finset.mem_range] at ht
  exact tailTerm_eq_zero_of_ge hr hk (Nat.le_of_not_lt ht)

/-- Hockey-stick identity: `∑ t ∈ range N, C(t + 2, 2) = C(N + 2, 3)`. -/
lemma sum_choose_two (N : ℕ) :
    ∑ t ∈ Finset.range N, Nat.choose (t + 2) 2 = Nat.choose (N + 2) 3 := by
  induction N with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ, ih]
    change Nat.choose (n + 2) 3 + Nat.choose (n + 2) 2 = Nat.choose ((n + 2) + 1) 3
    rw [Nat.choose_succ_succ (n + 2) 2]
    exact Nat.add_comm _ _

/-- **Exact Closed Form of the Full Tail Sum:**
    `fullTailSum r k = (N0 * (r - 1) - k * C(N0 + 2, 3)) / r` where `N0 = supportLen r k`. -/
theorem fullTailSum_closed_form {r k : ℕ} (hr : 0 < r) (hk : 1 ≤ k) :
    let N0 := supportLen r k
    fullTailSum r k =
      ((N0 : ℝ) * ((r : ℝ) - 1) - (k : ℝ) * (Nat.choose (N0 + 2) 3 : ℝ)) / (r : ℝ) := by
  intro N0
  have hr_ne : (r : ℝ) ≠ 0 := ne_of_gt (Nat.cast_pos.mpr hr)
  unfold fullTailSum
  have hcongr : ∑ t ∈ Finset.range N0, tailTerm r k t =
      ∑ t ∈ Finset.range N0, (1 - ((k * Nat.choose (t + 2) 2 + 1 : ℕ) : ℝ) / (r : ℝ)) :=
    Finset.sum_congr rfl fun t ht => tailTerm_of_lt hr hk (Finset.mem_range.mp ht)
  rw [hcongr, Finset.sum_sub_distrib, Finset.sum_const, Finset.card_range, nsmul_eq_mul, mul_one,
    ← Finset.sum_div]
  have hnum : (∑ t ∈ Finset.range N0, ((k * Nat.choose (t + 2) 2 + 1 : ℕ) : ℝ)) =
      (k : ℝ) * (Nat.choose (N0 + 2) 3 : ℝ) + (N0 : ℝ) := by
    have hnat : ∑ t ∈ Finset.range N0, (k * Nat.choose (t + 2) 2 + 1) =
        k * Nat.choose (N0 + 2) 3 + N0 := by
      rw [Finset.sum_add_distrib, ← Finset.mul_sum, sum_choose_two, Finset.sum_const,
        Finset.card_range, smul_eq_mul, mul_one]
    exact_mod_cast hnat
  rw [hnum]
  field_simp [hr_ne]
  ring

/-- **Optimality of the Split Point `N0`:** `fullTailSum r k` dominates the raw sum over
    `Finset.range T0` for EVERY `T0 : ℕ`! -/
theorem fullTailSum_ge_any_T0 {r k : ℕ} (hr : 0 < r) (hk : 1 ≤ k) (T0 : ℕ) :
    ((T0 : ℝ) * ((r : ℝ) - 1) - (k : ℝ) * (Nat.choose (T0 + 2) 3 : ℝ)) / (r : ℝ) ≤
      fullTailSum r k := by
  have hr_pos : (0 : ℝ) < (r : ℝ) := Nat.cast_pos.mpr hr
  have hr_ne : (r : ℝ) ≠ 0 := ne_of_gt hr_pos
  have hraw :
      ((T0 : ℝ) * ((r : ℝ) - 1) - (k : ℝ) * (Nat.choose (T0 + 2) 3 : ℝ)) / (r : ℝ) =
      ∑ t ∈ Finset.range T0, (1 - ((k * Nat.choose (t + 2) 2 + 1 : ℕ) : ℝ) / (r : ℝ)) := by
    rw [Finset.sum_sub_distrib, Finset.sum_const, Finset.card_range, nsmul_eq_mul, mul_one,
      ← Finset.sum_div]
    have hnum : (∑ t ∈ Finset.range T0, ((k * Nat.choose (t + 2) 2 + 1 : ℕ) : ℝ)) =
        (k : ℝ) * (Nat.choose (T0 + 2) 3 : ℝ) + (T0 : ℝ) := by
      have hnat : ∑ t ∈ Finset.range T0, (k * Nat.choose (t + 2) 2 + 1) =
          k * Nat.choose (T0 + 2) 3 + T0 := by
        rw [Finset.sum_add_distrib, ← Finset.mul_sum, sum_choose_two, Finset.sum_const,
          Finset.card_range, smul_eq_mul, mul_one]
      exact_mod_cast hnat
    rw [hnum]; field_simp [hr_ne]; ring
  rw [hraw]
  let B := max T0 (supportLen r k)
  rw [← sum_tailTerm_eq_fullTailSum hr hk (le_max_right T0 (supportLen r k))]
  calc ∑ t ∈ Finset.range T0, (1 - ((k * Nat.choose (t + 2) 2 + 1 : ℕ) : ℝ) / (r : ℝ))
      ≤ ∑ t ∈ Finset.range T0, tailTerm r k t := by
        refine Finset.sum_le_sum fun t _ => ?_
        unfold tailTerm fixedBudgetBound
        linarith [min_le_right (1 : ℝ) (((k * Nat.choose (t + 2) 2 + 1 : ℕ) : ℝ) / (r : ℝ))]
    _ ≤ ∑ t ∈ Finset.range B, tailTerm r k t :=
        Finset.sum_le_sum_of_subset_of_nonneg (Finset.range_mono (le_max_left _ _))
          (fun t _ _ => tailTerm_nonneg r k t)

/-! ## Section 2: Discrete Tail-Sum Identity & Full-Tail Las Vegas Lower Bound -/

/-- Discrete tail-sum identity on any finite sample space `Ω`:
    for any stopping time `τ : Ω → ℕ` and any `B` with `∀ ω, τ ω ≤ B`,
    `∑ ω, (τ ω : ℝ) = ∑ t ∈ range B, |{ω | t < τ ω}|`. -/
lemma discrete_tail_sum {Ω : Type*} [Fintype Ω] (τ : Ω → ℕ) (B : ℕ)
    (hB : ∀ ω : Ω, τ ω ≤ B) :
    (∑ ω : Ω, (τ ω : ℝ)) =
      ∑ t ∈ Finset.range B, ((Finset.univ.filter fun ω : Ω => t < τ ω).card : ℝ) := by
  have hnat : (∑ ω : Ω, τ ω) = ∑ t ∈ Finset.range B, (Finset.univ.filter fun ω : Ω => t < τ ω).card := by
    have hstep : ∀ ω : Ω, τ ω = ∑ t ∈ Finset.range B, if t < τ ω then 1 else 0 := by
      intro ω
      rw [← Finset.sum_filter, Finset.sum_const, smul_eq_mul, mul_one]
      have hfilt : ((Finset.range B).filter fun t => t < τ ω) = Finset.range (τ ω) := by
        ext t; simp only [Finset.mem_filter, Finset.mem_range]
        exact ⟨fun h => h.2, fun h => ⟨lt_of_lt_of_le h (hB ω), h⟩⟩
      rw [hfilt, Finset.card_range]
    calc (∑ ω : Ω, τ ω)
        = ∑ ω : Ω, ∑ t ∈ Finset.range B, (if t < τ ω then 1 else 0) :=
          Finset.sum_congr rfl fun ω _ => hstep ω
      _ = ∑ t ∈ Finset.range B, ∑ ω : Ω, (if t < τ ω then 1 else 0) := Finset.sum_comm
      _ = ∑ t ∈ Finset.range B, (Finset.univ.filter fun ω : Ω => t < τ ω).card :=
          Finset.sum_congr rfl fun t _ => (Finset.card_filter _ _).symm
  exact_mod_cast hnat

/-- Expected stopping time `E[τ] = (∑ ω, τ ω) / |Ω|` on a nonempty finite probability space. -/
noncomputable def expectedTime {Ω : Type*} [Fintype Ω] (τ : Ω → ℕ) : ℝ :=
  (∑ ω : Ω, (τ ω : ℝ)) / (Fintype.card Ω : ℝ)

/-- Fixed-budget success probability `Pr[τ ≤ t] = |{ω | τ ω ≤ t}| / |Ω|`. -/
noncomputable def probLe {Ω : Type*} [Fintype Ω] (τ : Ω → ℕ) (t : ℕ) : ℝ :=
  ((Finset.univ.filter fun ω : Ω => τ ω ≤ t).card : ℝ) / (Fintype.card Ω : ℝ)

/-- **Main Full-Tail Las Vegas Lower Bound:**
    If `τ : Ω → ℕ` on a nonempty finite sample space satisfies
    `Pr[τ ≤ t] ≤ min 1 ((k * C(t+2, 2) + 1) / r)` for all `t`, then
    `E[τ] ≥ fullTailSum r k` (the full tail sum over the entire positive support). -/
theorem expectedTime_ge_fullTailSum {Ω : Type*} [Fintype Ω] [Nonempty Ω]
    {r k : ℕ} (hr : 0 < r) (hk : 1 ≤ k) (τ : Ω → ℕ)
    (hbound : ∀ t : ℕ, probLe τ t ≤ fixedBudgetBound r k t) :
    fullTailSum r k ≤ expectedTime τ := by
  have hcard_pos : (0 : ℝ) < (Fintype.card Ω : ℝ) := Nat.cast_pos.mpr Fintype.card_pos
  have hcard_ne : (Fintype.card Ω : ℝ) ≠ 0 := ne_of_gt hcard_pos
  let B := max (Finset.univ.sup τ) (supportLen r k)
  have hB_tau : ∀ ω : Ω, τ ω ≤ B := fun ω =>
    le_trans (Finset.le_sup (f := τ) (Finset.mem_univ ω)) (le_max_left _ _)
  have hB_sup : supportLen r k ≤ B := le_max_right _ _
  rw [← sum_tailTerm_eq_fullTailSum hr hk hB_sup]
  unfold expectedTime
  rw [discrete_tail_sum τ B hB_tau, Finset.sum_div]
  refine Finset.sum_le_sum fun t _ => ?_
  have hcomp : ((Finset.univ.filter fun ω : Ω => t < τ ω).card : ℝ) / (Fintype.card Ω : ℝ) =
      1 - probLe τ t := by
    unfold probLe
    have hadd : (Finset.univ.filter fun ω : Ω => t < τ ω).card +
        (Finset.univ.filter fun ω : Ω => τ ω ≤ t).card = Fintype.card Ω := by
      rw [Finset.card_filter, Finset.card_filter, ← Finset.sum_add_distrib]
      have h1 : ∀ ω : Ω, (if t < τ ω then 1 else 0) + (if τ ω ≤ t then 1 else 0) = 1 := by
        intro ω; by_cases h : τ ω ≤ t <;> simp [h, not_lt.mpr, not_le.mp]
      simp [h1]
    have haddR : ((Finset.univ.filter fun ω : Ω => t < τ ω).card : ℝ) +
        ((Finset.univ.filter fun ω : Ω => τ ω ≤ t).card : ℝ) = (Fintype.card Ω : ℝ) := by
      exact_mod_cast hadd
    field_simp [hcard_ne]
    linarith
  rw [hcomp]
  unfold tailTerm
  linarith [hbound t]

/-! ## Section 3: Exact Two-Sided Sharp Asymptotics (Leading Constant & `-1` Next-Order Term) -/

/-- Exact real identity for `C(N + 2, 3) = ((N + 1)^3 - (N + 1)) / 6`. -/
lemma choose_three_real (N : ℕ) :
    (Nat.choose (N + 2) 3 : ℝ) = (((N : ℝ) + 1) ^ 3 - ((N : ℝ) + 1)) / 6 := by
  have hnat : 6 * Nat.choose (N + 2) 3 = (N + 2) * (N + 1) * N := by
    have h1 := Nat.descFactorial_eq_factorial_mul_choose (N + 2) 3
    have h2 : Nat.descFactorial (N + 2) 3 = (N + 2) * (N + 1) * N := by
      simp [Nat.descFactorial_succ, Nat.descFactorial_zero]; ring
    have h3 : Nat.factorial 3 = 6 := by decide
    rw [h2, h3] at h1
    omega
  have hreal : (6 : ℝ) * (Nat.choose (N + 2) 3 : ℝ) =
      (((N : ℝ) + 2) * ((N : ℝ) + 1) * (N : ℝ)) := by exact_mod_cast hnat
  linarith [show ((N : ℝ) + 2) * ((N : ℝ) + 1) * (N : ℝ) = ((N : ℝ) + 1) ^ 3 - ((N : ℝ) + 1) by ring]

/-- **Sharp Lower Bound on `fullTailSum r k` (Leading Constant `2*√2/(3*√k)` & Exact `-1` Term):**
    For all `k ≥ 1`, `r ≥ 1` with `k ≤ 2 * r`, setting `u = √(2r/k)`:
    `fullTailSum r k ≥ (2/3) * u - 1 - (2/3 + 2/k) / u - 1 / (3 * u^2)`. -/
theorem fullTailSum_sharp_lower {r k : ℕ} (hr : 1 ≤ r) (hk : 1 ≤ k) (hkr : k ≤ 2 * r) :
    let u := Real.sqrt (2 * (r : ℝ) / (k : ℝ))
    (2 / 3 : ℝ) * u - 1 - (2 / 3 + 2 / (k : ℝ)) / u - 1 / (3 * u ^ 2) ≤ fullTailSum r k := by
  intro u
  have hr_pos : (0 : ℝ) < (r : ℝ) := Nat.cast_pos.mpr hr
  have hk_pos : (0 : ℝ) < (k : ℝ) := Nat.cast_pos.mpr hk
  have h2rk_ge1 : (1 : ℝ) ≤ 2 * (r : ℝ) / (k : ℝ) := by
    rw [one_le_div hk_pos]; exact_mod_cast hkr
  have hu_ge1 : (1 : ℝ) ≤ u := by
    have h1 : Real.sqrt 1 ≤ u := Real.sqrt_le_sqrt h2rk_ge1
    rwa [Real.sqrt_one] at h1
  have hu_pos : (0 : ℝ) < u := lt_of_lt_of_le zero_lt_one hu_ge1
  have hu_sq : u ^ 2 = 2 * (r : ℝ) / (k : ℝ) := Real.sq_sqrt (by positivity)
  have hkr_eq : (k : ℝ) / (r : ℝ) = 2 / u ^ 2 := by
    have hu2_ne : u ^ 2 ≠ 0 := pow_ne_zero 2 (ne_of_gt hu_pos)
    field_simp [ne_of_gt hr_pos, ne_of_gt hk_pos, hu2_ne]
    linarith [show u ^ 2 * (k : ℝ) = 2 * (r : ℝ) by rw [hu_sq]; field_simp [ne_of_gt hk_pos]]
  -- Choose `T0 = ⌊u - 1⌋`, so `T0 + 1 = u - θ` with `0 ≤ θ < 1`.
  let T0 : ℕ := Nat.floor (u - 1)
  have hT0_le : (T0 : ℝ) ≤ u - 1 := Nat.floor_le (by linarith)
  have hT0_gt : u - 1 < (T0 : ℝ) + 1 := Nat.lt_floor_add_one (u - 1)
  let θ : ℝ := u - ((T0 : ℝ) + 1)
  have hθ_nn : 0 ≤ θ := by dsimp [θ]; linarith
  have hθ_lt : θ < 1 := by dsimp [θ]; linarith
  have hT0_eq : (T0 : ℝ) = u - 1 - θ := by dsimp [θ]; ring
  have hT0_add1 : (T0 : ℝ) + 1 = u - θ := by dsimp [θ]; ring
  have hge := fullTailSum_ge_any_T0 (r := r) (k := k) hr hk T0
  -- Rewrite the LHS of `hge` in terms of `u` and `θ`.
  have hlhs_eq :
      ((T0 : ℝ) * ((r : ℝ) - 1) - (k : ℝ) * (Nat.choose (T0 + 2) 3 : ℝ)) / (r : ℝ) =
      (2 / 3 : ℝ) * u - 1 + (1 - 3 * θ ^ 2) / (3 * u) + (θ ^ 3 - θ) / (3 * u ^ 2) -
      (T0 : ℝ) / (r : ℝ) := by
    rw [choose_three_real, hT0_add1]
    have hsplit :
        ((T0 : ℝ) * ((r : ℝ) - 1) - (k : ℝ) * (((u - θ) ^ 3 - (u - θ)) / 6)) / (r : ℝ) =
        (T0 : ℝ) - (T0 : ℝ) / (r : ℝ) - ((k : ℝ) / (r : ℝ)) * (((u - θ) ^ 3 - (u - θ)) / 6) := by
      field_simp [ne_of_gt hr_pos]
    rw [hsplit, hkr_eq, hT0_eq]
    have hu_ne : u ≠ 0 := ne_of_gt hu_pos
    field_simp [hu_ne, ne_of_gt hr_pos]
    ring
  rw [hlhs_eq] at hge
  -- Bound each small error term cleanly using `0 ≤ θ < 1` and `T0 ≤ u`.
  have h1 : (-2 : ℝ) / (3 * u) ≤ (1 - 3 * θ ^ 2) / (3 * u) := by
    refine div_le_div_of_nonneg_right ?_ (by positivity)
    nlinarith [sq_nonneg θ]
  have h2 : (-1 : ℝ) / (3 * u ^ 2) ≤ (θ ^ 3 - θ) / (3 * u ^ 2) := by
    refine div_le_div_of_nonneg_right ?_ (by positivity)
    have hθ3 : 0 ≤ θ ^ 3 := pow_nonneg hθ_nn 3
    linarith
  have h3 : (T0 : ℝ) / (r : ℝ) ≤ (2 / (k : ℝ)) / u := by
    have hT0_u : (T0 : ℝ) ≤ u := by linarith
    have hreq : (r : ℝ) = (k : ℝ) * u ^ 2 / 2 := by
      rw [hu_sq]; field_simp [ne_of_gt hk_pos]
    rw [hreq]
    have hden_pos : (0 : ℝ) < (k : ℝ) * u ^ 2 / 2 := by positivity
    calc (T0 : ℝ) / ((k : ℝ) * u ^ 2 / 2)
        ≤ u / ((k : ℝ) * u ^ 2 / 2) := div_le_div_of_nonneg_right hT0_u (le_of_lt hden_pos)
      _ = (2 / (k : ℝ)) / u := by
          field_simp [ne_of_gt hk_pos, ne_of_gt hu_pos]
  have halg1 : (2 / 3 + 2 / (k : ℝ)) / u = 2 / (3 * u) + (2 / (k : ℝ)) / u := by
    field_simp [ne_of_gt hu_pos, ne_of_gt hk_pos]
  have halg2 : (-2 : ℝ) / (3 * u) = -(2 / (3 * u)) := by ring
  have halg3 : (-1 : ℝ) / (3 * u ^ 2) = -(1 / (3 * u ^ 2)) := by ring
  linarith

/-- **Sharp Upper Bound on `fullTailSum r k` (Matching Leading Constant & `-1` Term):**
    Proves that `2*√2/(3*√k)` and `-1` are BOTH sharp for `fullTailSum r k`:
    for all `k ≥ 1`, `r ≥ 1`:
    `fullTailSum r k ≤ (2/3) * u - 1 + 1 / (3 * u) + 1 / (3 * u^2)`. -/
theorem fullTailSum_sharp_upper {r k : ℕ} (hr : 1 ≤ r) (hk : 1 ≤ k) :
    let u := Real.sqrt (2 * (r : ℝ) / (k : ℝ))
    fullTailSum r k ≤ (2 / 3 : ℝ) * u - 1 + 1 / (3 * u) + 1 / (3 * u ^ 2) := by
  intro u
  have hr_pos : (0 : ℝ) < (r : ℝ) := Nat.cast_pos.mpr hr
  have hk_pos : (0 : ℝ) < (k : ℝ) := Nat.cast_pos.mpr hk
  have hu_pos : (0 : ℝ) < u := Real.sqrt_pos.mpr (by positivity)
  have hu_sq : u ^ 2 = 2 * (r : ℝ) / (k : ℝ) := Real.sq_sqrt (by positivity)
  have hkr_eq : (k : ℝ) / (r : ℝ) = 2 / u ^ 2 := by
    have hu2_ne : u ^ 2 ≠ 0 := pow_ne_zero 2 (ne_of_gt hu_pos)
    field_simp [ne_of_gt hr_pos, ne_of_gt hk_pos, hu2_ne]
    linarith [show u ^ 2 * (k : ℝ) = 2 * (r : ℝ) by rw [hu_sq]; field_simp [ne_of_gt hk_pos]]
  set N0 := supportLen r k
  rw [fullTailSum_closed_form hr hk, choose_three_real]
  -- Show `N0 ≤ u`: if `N0 = 0` trivial; else `N0 - 1 < N0` gives `k * C(N0 + 1, 2) + 1 < r`,
  -- so `k * N0^2 / 2 ≤ k * (N0 + 1) * N0 / 2 < r`, hence `N0^2 < 2r/k = u^2`.
  have hN0_le_u : (N0 : ℝ) ≤ u := by
    by_cases h0 : N0 = 0
    · simp [h0, le_of_lt hu_pos]
    · have hlt := (lt_supportLen_iff hk (N0 - 1)).mp (by omega : N0 - 1 < N0)
      have hsub : N0 - 1 + 2 = N0 + 1 := by omega
      rw [hsub] at hlt
      have hch : Nat.choose (N0 + 1) 2 = (N0 + 1) * N0 / 2 := Nat.choose_two_right (N0 + 1)
      have hsq : N0 * N0 ≤ 2 * Nat.choose (N0 + 1) 2 := by
        rw [hch]
        have hmul : (N0 + 1) * N0 = 2 * ((N0 + 1) * N0 / 2) := by
          have heven : Even ((N0 + 1) * N0) := by
            rw [mul_comm]; exact Nat.even_mul_succ_self N0
          rcases heven with ⟨m, hm⟩
          omega
        nlinarith
      have hkn : k * (N0 * N0) < 2 * r := by nlinarith
      have hknR : (k : ℝ) * ((N0 : ℝ) ^ 2) < 2 * (r : ℝ) := by
        have : ((k * (N0 * N0) : ℕ) : ℝ) < ((2 * r : ℕ) : ℝ) := by exact_mod_cast hkn
        push_cast at this; linarith
      have hsq_lt : (N0 : ℝ) ^ 2 ≤ u ^ 2 := by
        rw [hu_sq, le_div_iff₀ hk_pos]; linarith
      nlinarith [Nat.cast_nonneg (α := ℝ) N0]
  -- Cubic AM-GM identity: for `x = N0 + 1 ≥ 0`, `x - x^3 / (3 u^2) ≤ (2/3) u`.
  let x : ℝ := (N0 : ℝ) + 1
  have hx_nn : 0 ≤ x := by positivity
  have hcubic : x - x ^ 3 / (3 * u ^ 2) ≤ (2 / 3 : ℝ) * u := by
    have hfac : 0 ≤ (x - u) ^ 2 * (x + 2 * u) := mul_nonneg (sq_nonneg _) (by linarith)
    have hpoly : 3 * u ^ 2 * ((2 / 3 : ℝ) * u - (x - x ^ 3 / (3 * u ^ 2))) =
        (x - u) ^ 2 * (x + 2 * u) := by
      field_simp [ne_of_gt hu_pos]; ring
    nlinarith [show (0 : ℝ) < 3 * u ^ 2 by positivity]
  have hmain :
      ((N0 : ℝ) * ((r : ℝ) - 1) - (k : ℝ) * ((x ^ 3 - x) / 6)) / (r : ℝ) =
      (x - x ^ 3 / (3 * u ^ 2)) - 1 + x / (3 * u ^ 2) - (N0 : ℝ) / (r : ℝ) := by
    have h1 : ((N0 : ℝ) * ((r : ℝ) - 1) - (k : ℝ) * ((x ^ 3 - x) / 6)) / (r : ℝ) =
        (N0 : ℝ) - (N0 : ℝ) / (r : ℝ) - ((k : ℝ) / (r : ℝ)) * ((x ^ 3 - x) / 6) := by
      field_simp [ne_of_gt hr_pos]
    rw [h1, hkr_eq]
    have hN : (N0 : ℝ) = x - 1 := by dsimp [x]; ring
    rw [hN]
    field_simp [ne_of_gt hu_pos, ne_of_gt hr_pos]
    ring
  rw [hmain]
  have hx_bound : x / (3 * u ^ 2) ≤ 1 / (3 * u) + 1 / (3 * u ^ 2) := by
    have h1 : x ≤ u + 1 := by dsimp [x]; linarith
    have h2 : x / (3 * u ^ 2) ≤ (u + 1) / (3 * u ^ 2) := div_le_div_of_nonneg_right h1 (by positivity)
    have h3 : (u + 1) / (3 * u ^ 2) = 1 / (3 * u) + 1 / (3 * u ^ 2) := by
      field_simp [ne_of_gt hu_pos]
    linarith
  have hNr_nn : 0 ≤ (N0 : ℝ) / (r : ℝ) := by positivity
  linarith

/-- Rewriting `(2/3) * √(2r/k)` in the canonical `(2*√2 / (3*√k)) * √r` form. -/
lemma leading_const_eq (r k : ℕ) :
    (2 / 3 : ℝ) * Real.sqrt (2 * (r : ℝ) / (k : ℝ)) =
      (2 * Real.sqrt 2 / (3 * Real.sqrt (k : ℝ))) * Real.sqrt (r : ℝ) := by
  have hr_nn : (0 : ℝ) ≤ (r : ℝ) := Nat.cast_nonneg r
  have hk_nn : (0 : ℝ) ≤ (k : ℝ) := Nat.cast_nonneg k
  rw [Real.sqrt_div (by positivity), Real.sqrt_mul (by norm_num)]
  ring

/-! ## Section 4: Explicit `k = 1, 2, 6` Specializations & Exact Finite-`r` Corollaries -/

theorem fullTail_k1 {Ω : Type*} [Fintype Ω] [Nonempty Ω] {r : ℕ} (hr : 1 ≤ r)
    (τ : Ω → ℕ) (hbound : ∀ t : ℕ, probLe τ t ≤ fixedBudgetBound r 1 t) :
    (2 * Real.sqrt 2 / 3) * Real.sqrt (r : ℝ) - 1 -
      (8 / 3 : ℝ) / Real.sqrt (2 * (r : ℝ)) - 1 / (6 * (r : ℝ)) ≤ expectedTime τ := by
  have h1 := expectedTime_ge_fullTailSum (r := r) (k := 1) hr (le_refl 1) τ hbound
  have h2 := fullTailSum_sharp_lower (r := r) (k := 1) hr (le_refl 1) (by omega)
  dsimp only at h2
  have h3 : Real.sqrt (2 * (r : ℝ) / ((1 : ℕ) : ℝ)) = Real.sqrt (2 * (r : ℝ)) := by simp
  have h4 : (2 / 3 : ℝ) * Real.sqrt (2 * (r : ℝ) / ((1 : ℕ) : ℝ)) =
      (2 * Real.sqrt 2 / 3) * Real.sqrt (r : ℝ) := by
    rw [leading_const_eq]; simp
  have h5 : Real.sqrt (2 * (r : ℝ)) ^ 2 = 2 * (r : ℝ) := Real.sq_sqrt (by positivity)
  rw [h4, h3, h5] at h2
  have halg : (2 / 3 + 2 / ((1 : ℕ) : ℝ)) / Real.sqrt (2 * (r : ℝ)) =
      (8 / 3 : ℝ) / Real.sqrt (2 * (r : ℝ)) := by norm_num
  have halg2 : (1 : ℝ) / (3 * (2 * (r : ℝ))) = 1 / (6 * (r : ℝ)) := by ring
  rw [halg, halg2] at h2
  linarith

theorem fullTail_k2 {Ω : Type*} [Fintype Ω] [Nonempty Ω] {r : ℕ} (hr : 1 ≤ r)
    (τ : Ω → ℕ) (hbound : ∀ t : ℕ, probLe τ t ≤ fixedBudgetBound r 2 t) :
    (2 / 3 : ℝ) * Real.sqrt (r : ℝ) - 1 -
      (5 / 3 : ℝ) / Real.sqrt (r : ℝ) - 1 / (3 * (r : ℝ)) ≤ expectedTime τ := by
  have h1 := expectedTime_ge_fullTailSum (r := r) (k := 2) hr (by omega) τ hbound
  have h2 := fullTailSum_sharp_lower (r := r) (k := 2) hr (by omega) (by omega)
  dsimp only at h2
  have h3 : (2 * (r : ℝ) / ((2 : ℕ) : ℝ)) = (r : ℝ) := by push_cast; ring
  have h4 : Real.sqrt (r : ℝ) ^ 2 = (r : ℝ) := Real.sq_sqrt (Nat.cast_nonneg r)
  rw [h3, h4] at h2
  have halg : (2 / 3 + 2 / ((2 : ℕ) : ℝ)) / Real.sqrt (r : ℝ) =
      (5 / 3 : ℝ) / Real.sqrt (r : ℝ) := by norm_num
  rw [halg] at h2
  linarith

theorem fullTail_k6 {Ω : Type*} [Fintype Ω] [Nonempty Ω] {r : ℕ} (hr : 3 ≤ r)
    (τ : Ω → ℕ) (hbound : ∀ t : ℕ, probLe τ t ≤ fixedBudgetBound r 6 t) :
    (2 / (3 * Real.sqrt 3)) * Real.sqrt (r : ℝ) - 1 -
      1 / Real.sqrt ((r : ℝ) / 3) - 1 / (r : ℝ) ≤ expectedTime τ := by
  have h1 := expectedTime_ge_fullTailSum (r := r) (k := 6) (by omega) (by omega) τ hbound
  have h2 := fullTailSum_sharp_lower (r := r) (k := 6) (by omega) (by omega) (by omega)
  dsimp only at h2
  have h3 : (2 * (r : ℝ) / ((6 : ℕ) : ℝ)) = (r : ℝ) / 3 := by push_cast; ring
  have h4 : Real.sqrt ((r : ℝ) / 3) ^ 2 = (r : ℝ) / 3 := Real.sq_sqrt (by positivity)
  have h5 : (2 / 3 : ℝ) * Real.sqrt ((r : ℝ) / 3) =
      (2 / (3 * Real.sqrt 3)) * Real.sqrt (r : ℝ) := by
    rw [Real.sqrt_div (Nat.cast_nonneg r)]; ring
  rw [h3] at h2
  rw [h4, h5] at h2
  have halg : (2 / 3 + 2 / ((6 : ℕ) : ℝ)) / Real.sqrt ((r : ℝ) / 3) =
      1 / Real.sqrt ((r : ℝ) / 3) := by norm_num
  have h6 : (1 : ℝ) / (3 * ((r : ℝ) / 3)) = 1 / (r : ℝ) := by
    have hr_ne : (r : ℝ) ≠ 0 := ne_of_gt (Nat.cast_pos.mpr (by omega))
    field_simp [hr_ne]
  rw [halg, h6] at h2
  linarith

/-- Exact kernel-checked finite-`r` values at `r = 11` for `k = 1, 2, 6`. -/
theorem exact_r11_k126 :
    supportLen 11 1 = 3 ∧ fullTailSum 11 1 = 20 / 11 ∧
    supportLen 11 2 = 2 ∧ fullTailSum 11 2 = 12 / 11 ∧
    supportLen 11 6 = 1 ∧ fullTailSum 11 6 = 4 / 11 := by
  have hs1 : supportLen 11 1 = 3 := by decide
  have hs2 : supportLen 11 2 = 2 := by decide
  have hs6 : supportLen 11 6 = 1 := by decide
  refine ⟨hs1, ?_, hs2, ?_, hs6, ?_⟩
  · rw [fullTailSum_closed_form (by decide) (by decide), hs1]
    norm_num [show Nat.choose 5 3 = 10 by decide]
  · rw [fullTailSum_closed_form (by decide) (by decide), hs2]
    norm_num [show Nat.choose 4 3 = 4 by decide]
  · rw [fullTailSum_closed_form (by decide) (by decide), hs6]
    norm_num [show Nat.choose 3 3 = 1 by decide]

/-- Exact kernel-checked finite-`r` values at `r = 23` for `k = 1, 2, 6`. -/
theorem exact_r23_k126 :
    supportLen 23 1 = 6 ∧ fullTailSum 23 1 = 76 / 23 ∧
    supportLen 23 2 = 4 ∧ fullTailSum 23 2 = 48 / 23 ∧
    supportLen 23 6 = 2 ∧ fullTailSum 23 6 = 20 / 23 := by
  have hs1 : supportLen 23 1 = 6 := by decide
  have hs2 : supportLen 23 2 = 4 := by decide
  have hs6 : supportLen 23 6 = 2 := by decide
  refine ⟨hs1, ?_, hs2, ?_, hs6, ?_⟩
  · rw [fullTailSum_closed_form (by decide) (by decide), hs1]
    norm_num [show Nat.choose 8 3 = 56 by decide]
  · rw [fullTailSum_closed_form (by decide) (by decide), hs2]
    norm_num [show Nat.choose 6 3 = 20 by decide]
  · rw [fullTailSum_closed_form (by decide) (by decide), hs6]
    norm_num [show Nat.choose 4 3 = 4 by decide]

end FullTailLasVegas
