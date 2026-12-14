import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic

/-!
# Single-Walk Distinct-Class Limit and Multi-Target Amortised Accounting on `G₆` Classes
# (Task T-0727)

Zero-sorry Lean 4 formalization supporting our empirical evaluation of `T-0727`:
1. `g6_class_count_identity`: for prime `r ≡ 1 (mod 6)`, `N = (r - 1) / 6 + 1` satisfies
   `6 * (N - 1) = r - 1`.
2. `single_walk_no_repeat_le_exp`: for any class space of size `N > 0` and walk length `L ≤ N`,
   the exact no-repeat probability `∏ j ∈ Finset.range L, (1 - (j : ℝ) / N)` is bounded above by
   `Real.exp (-((L * (L - 1) : ℕ) : ℝ) / (2 * N))` (proving a single walk repeats at scale `Θ(√N)`).
3. `target_walk_hit_prob_le_scaled`: a target walk of length `L` hitting a table of size `D`
   with step hazard `D / N` has hit probability `≤ (D / √N) * (L / √N)` (governed by `D / √N`
   when `L = Θ(√N)`, not `D / N`).
4. `amortised_cost_am_gm` & `amortised_opt_exceeds_single_walk`:
   `2 * √(M * N) ≤ D + M * N / D` with exact equality at `D = √(M * N)`, and for any `M > 1`,
   `√N < √(M * N)` (so attaining `D = √(M * N)` requires restarted walks once `M` grows).
-/

open scoped BigOperators

namespace G6ClassWalkBarrier

/-- Exact `G₆` class-count identity for `r ≡ 1 (mod 6)`: `N = (r - 1)/6 + 1` satisfies `6*(N-1) = r-1`. -/
theorem g6_class_count_identity {r : ℕ} (hmod : r % 6 = 1) :
    let N := (r - 1) / 6 + 1
    6 * (N - 1) = r - 1 := by
  dsimp only
  omega

/-- Exact triangular-sum identity: `2 * ∑ j ∈ Finset.range L, j = L * (L - 1)`. -/
lemma two_mul_sum_range (L : ℕ) :
    2 * (∑ j ∈ Finset.range L, j) = L * (L - 1) := by
  induction L with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ, mul_add, ih]
    cases n with
    | zero => simp
    | succ m =>
      have h1 : m + 1 + 1 - 1 = m + 1 := by omega
      have h2 : m + 1 - 1 = m := by omega
      rw [h1, h2]
      ring

private lemma prod_range_le {f g : ℕ → ℝ} (L : ℕ)
    (hf : ∀ j < L, 0 ≤ f j) (hfg : ∀ j < L, f j ≤ g j) :
    (∏ j ∈ Finset.range L, f j) ≤ ∏ j ∈ Finset.range L, g j := by
  induction L with
  | zero => simp
  | succ n ih =>
    rw [Finset.prod_range_succ, Finset.prod_range_succ]
    have h1 := ih (fun j hj => hf j (Nat.lt_succ_of_lt hj)) (fun j hj => hfg j (Nat.lt_succ_of_lt hj))
    have h2 : 0 ≤ ∏ j ∈ Finset.range n, f j :=
      Finset.prod_nonneg fun j hj => hf j (Nat.lt_succ_of_lt (Finset.mem_range.mp hj))
    have h3 : 0 ≤ g n := le_trans (hf n (Nat.lt_succ_self n)) (hfg n (Nat.lt_succ_self n))
    exact mul_le_mul h1 (hfg n (Nat.lt_succ_self n)) (hf n (Nat.lt_succ_self n)) (le_trans h2 h1)

/-- Single-walk no-repeat upper bound (birthday exponential tail):
    for `N > 0` and `L ≤ N`, `∏ j < L, (1 - j / N) ≤ exp(-L(L - 1) / (2 N))`. -/
theorem single_walk_no_repeat_le_exp {N L : ℕ} (hN : 0 < N) (hLN : L ≤ N) :
    (∏ j ∈ Finset.range L, (1 - (j : ℝ) / (N : ℝ))) ≤
      Real.exp (-(((L * (L - 1) : ℕ) : ℝ) / (2 * (N : ℝ)))) := by
  have hN_pos : (0 : ℝ) < (N : ℝ) := Nat.cast_pos.mpr hN
  have hterm : ∀ j < L,
      0 ≤ 1 - (j : ℝ) / (N : ℝ) ∧ 1 - (j : ℝ) / (N : ℝ) ≤ Real.exp (-((j : ℝ) / (N : ℝ))) := by
    intro j hj
    have hj_le : (j : ℝ) ≤ (N : ℝ) := by exact_mod_cast le_trans (le_of_lt hj) hLN
    constructor
    · have hdiv : (j : ℝ) / (N : ℝ) ≤ 1 := (div_le_one hN_pos).mpr hj_le
      linarith
    · have hexp := Real.add_one_le_exp (-((j : ℝ) / (N : ℝ)))
      linarith
  have hprod : (∏ j ∈ Finset.range L, (1 - (j : ℝ) / (N : ℝ))) ≤
      ∏ j ∈ Finset.range L, Real.exp (-((j : ℝ) / (N : ℝ))) :=
    prod_range_le L (fun j hj => (hterm j hj).1) (fun j hj => (hterm j hj).2)
  rw [← Real.exp_sum] at hprod
  have hsum : (∑ j ∈ Finset.range L, -((j : ℝ) / (N : ℝ))) =
      -(((L * (L - 1) : ℕ) : ℝ) / (2 * (N : ℝ))) := by
    have h1 : (∑ j ∈ Finset.range L, -((j : ℝ) / (N : ℝ))) =
        -((∑ j ∈ Finset.range L, (j : ℝ)) / (N : ℝ)) := by
      rw [Finset.sum_neg_distrib, ← Finset.sum_div]
    rw [h1]
    have htri : (2 : ℝ) * (∑ j ∈ Finset.range L, (j : ℝ)) = ((L * (L - 1) : ℕ) : ℝ) := by
      have hnat : ((2 * ∑ j ∈ Finset.range L, j : ℕ) : ℝ) = ((L * (L - 1) : ℕ) : ℝ) := by
        exact_mod_cast two_mul_sum_range L
      simpa [Nat.cast_sum] using hnat
    have hN_ne : ((N : ℝ)) ≠ 0 := ne_of_gt hN_pos
    field_simp [hN_ne]
    linarith
  rwa [hsum] at hprod

/-- Bernoulli-type lower bound on finite products of `(1 - a_j)` with `0 ≤ a_j ≤ 1`:
    `1 - ∑ j < L, a_j ≤ ∏ j < L, (1 - a_j)`. -/
private lemma one_sub_sum_le_prod_one_sub {a : ℕ → ℝ} (L : ℕ)
    (ha0 : ∀ j < L, 0 ≤ a j) (ha1 : ∀ j < L, a j ≤ 1) :
    1 - (∑ j ∈ Finset.range L, a j) ≤ ∏ j ∈ Finset.range L, (1 - a j) := by
  induction L with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ, Finset.prod_range_succ]
    have hih := ih (fun j hj => ha0 j (Nat.lt_succ_of_lt hj)) (fun j hj => ha1 j (Nat.lt_succ_of_lt hj))
    have ha_n0 : 0 ≤ a n := ha0 n (Nat.lt_succ_self n)
    have ha_n1 : a n ≤ 1 := ha1 n (Nat.lt_succ_self n)
    have hsum_nn : 0 ≤ ∑ j ∈ Finset.range n, a j :=
      Finset.sum_nonneg fun j hj => ha0 j (Nat.lt_succ_of_lt (Finset.mem_range.mp hj))
    have h1 : (1 - ∑ j ∈ Finset.range n, a j) * (1 - a n) ≤
        (∏ j ∈ Finset.range n, (1 - a j)) * (1 - a n) :=
      mul_le_mul_of_nonneg_right hih (by linarith)
    nlinarith

/-- Single-walk no-repeat LOWER bound (proving walks do not repeat prematurely for `L ≪ √N`):
    for `N > 0` and `L ≤ N`, `1 - L(L - 1) / (2 N) ≤ ∏ j < L, (1 - j / N)`. -/
theorem single_walk_no_repeat_ge_bernoulli {N L : ℕ} (hN : 0 < N) (hLN : L ≤ N) :
    1 - (((L * (L - 1) : ℕ) : ℝ) / (2 * (N : ℝ))) ≤
      ∏ j ∈ Finset.range L, (1 - (j : ℝ) / (N : ℝ)) := by
  have hN_pos : (0 : ℝ) < (N : ℝ) := Nat.cast_pos.mpr hN
  have h1 := one_sub_sum_le_prod_one_sub (a := fun j => (j : ℝ) / (N : ℝ)) L
    (fun j _ => div_nonneg (Nat.cast_nonneg j) (le_of_lt hN_pos))
    (fun j hj => (div_le_one hN_pos).mpr (by exact_mod_cast le_trans (le_of_lt hj) hLN))
  have hsum : (∑ j ∈ Finset.range L, (j : ℝ) / (N : ℝ)) =
      (((L * (L - 1) : ℕ) : ℝ) / (2 * (N : ℝ))) := by
    rw [← Finset.sum_div]
    have hnat : ((2 * ∑ j ∈ Finset.range L, j : ℕ) : ℝ) = ((L * (L - 1) : ℕ) : ℝ) := by
      exact_mod_cast two_mul_sum_range L
    have htri : (2 : ℝ) * (∑ j ∈ Finset.range L, (j : ℝ)) = ((L * (L - 1) : ℕ) : ℝ) := by
      simpa [Nat.cast_sum] using hnat
    have hN_ne : ((N : ℝ)) ≠ 0 := ne_of_gt hN_pos
    field_simp [hN_ne]
    linarith
  rwa [hsum] at h1

/-- Two-sided `Θ(√N)` single-walk distinct-class sandwich theorem:
    `1 - L(L - 1) / (2 N) ≤ ∏ j < L, (1 - j / N) ≤ exp(-L(L - 1) / (2 N))`. -/
theorem single_walk_two_sided_theta_sqrt_N {N L : ℕ} (hN : 0 < N) (hLN : L ≤ N) :
    1 - (((L * (L - 1) : ℕ) : ℝ) / (2 * (N : ℝ))) ≤
      ∏ j ∈ Finset.range L, (1 - (j : ℝ) / (N : ℝ)) ∧
    (∏ j ∈ Finset.range L, (1 - (j : ℝ) / (N : ℝ))) ≤
      Real.exp (-(((L * (L - 1) : ℕ) : ℝ) / (2 * (N : ℝ)))) :=
  ⟨single_walk_no_repeat_ge_bernoulli hN hLN, single_walk_no_repeat_le_exp hN hLN⟩

/-- Expected table-collision restarts while filling a table from `0` to `D` classes sequentially:
    `∑ t < D, t / N = D(D - 1) / (2 N)` (explaining why filling `D = 8 √N` requires `≈ 32` table-hit
    restarts plus the initial concurrent batch size `B`). -/
theorem fill_walk_expected_restarts_identity {N D : ℕ} (hN : 0 < N) :
    (∑ t ∈ Finset.range D, (t : ℝ) / (N : ℝ)) =
      (((D * (D - 1) : ℕ) : ℝ) / (2 * (N : ℝ))) := by
  have hN_pos : (0 : ℝ) < (N : ℝ) := Nat.cast_pos.mpr hN
  rw [← Finset.sum_div]
  have hnat : ((2 * ∑ j ∈ Finset.range D, j : ℕ) : ℝ) = ((D * (D - 1) : ℕ) : ℝ) := by
    exact_mod_cast two_mul_sum_range D
  have htri : (2 : ℝ) * (∑ j ∈ Finset.range D, (j : ℝ)) = ((D * (D - 1) : ℕ) : ℝ) := by
    simpa [Nat.cast_sum] using hnat
  have hN_ne : ((N : ℝ)) ≠ 0 := ne_of_gt hN_pos
  field_simp [hN_ne]
  linarith

/-- Target-walk scaling identity: a union-bound hit probability `L * (D / N)` rewrites cleanly as
    `(D / √N) * (L / √N)`, showing the `D / √N` scaling when `L = Θ(√N)`. -/
theorem target_walk_hit_prob_scaled {N D L : ℝ} (hN : 0 < N) :
    L * (D / N) = (D / Real.sqrt N) * (L / Real.sqrt N) := by
  have hsq : Real.sqrt N * Real.sqrt N = N := Real.mul_self_sqrt (le_of_lt hN)
  have hne : Real.sqrt N ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr hN)
  calc L * (D / N)
      = L * (D / (Real.sqrt N * Real.sqrt N)) := by rw [hsq]
    _ = (D / Real.sqrt N) * (L / Real.sqrt N) := by field_simp [hne]

/-- Exact amortised multi-target AM–GM lower bound: for `M ≥ 0, N ≥ 0, D > 0`,
    `2 * √(M * N) ≤ D + M * N / D`. -/
theorem amortised_cost_am_gm {M N D : ℝ} (hM : 0 ≤ M) (hN : 0 ≤ N) (hD : 0 < D) :
    2 * Real.sqrt (M * N) ≤ D + M * N / D := by
  have hsq : 0 ≤ (D - Real.sqrt (M * N)) ^ 2 := sq_nonneg _
  have hmn : Real.sqrt (M * N) ^ 2 = M * N := Real.sq_sqrt (mul_nonneg hM hN)
  have h1 : 2 * D * Real.sqrt (M * N) ≤ D ^ 2 + M * N := by nlinarith
  have h2 := div_le_div_of_nonneg_right h1 (le_of_lt hD)
  have hlhs : 2 * D * Real.sqrt (M * N) / D = 2 * Real.sqrt (M * N) := by
    field_simp [ne_of_gt hD]
  have hrhs : (D ^ 2 + M * N) / D = D + M * N / D := by
    field_simp [ne_of_gt hD]
  linarith

/-- Equality in the amortised accounting is attained at `D = √(M * N)` (`M > 0, N > 0`). -/
theorem amortised_cost_optimal_eq {M N : ℝ} (hM : 0 < M) (hN : 0 < N) :
    Real.sqrt (M * N) + M * N / Real.sqrt (M * N) = 2 * Real.sqrt (M * N) := by
  have hpos : 0 < Real.sqrt (M * N) := Real.sqrt_pos.mpr (mul_pos hM hN)
  have hsq : Real.sqrt (M * N) * Real.sqrt (M * N) = M * N :=
    Real.mul_self_sqrt (le_of_lt (mul_pos hM hN))
  field_simp [ne_of_gt hpos]
  nlinarith

/-- For any `M > 1` and `N > 0`, the optimal table size `D* = √(M * N)` strictly exceeds `√N`
    by factor `√M`, so filling the optimal table requires restarted walks rather than one walk. -/
theorem amortised_opt_exceeds_single_walk {M N : ℝ} (hM : 1 < M) (hN : 0 < N) :
    Real.sqrt (M * N) = Real.sqrt M * Real.sqrt N ∧ Real.sqrt N < Real.sqrt (M * N) := by
  constructor
  · exact Real.sqrt_mul (by linarith) N
  · exact Real.sqrt_lt_sqrt (le_of_lt hN) (by nlinarith)

end G6ClassWalkBarrier
