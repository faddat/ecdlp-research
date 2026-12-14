/-
T-0725 -- Rayleigh survival-function minimum scaling for parallel DP rho.

Model.  A single worker finds a distinguished-point repeat at time `T` whose
survival function is `S c t = exp (-(c * t ^ 2))` (a Rayleigh tail).

* `N` workers with *independent* step tables stop at `min (T_1, ..., T_N)`.
  Its survival function is `S c t ^ N`, and the theorem `S_min` shows this
  equals `S c (sqrt N * t)`: the minimum is distributed like `T / sqrt N`.
  Hence per-worker work scales as `1 / sqrt N` and the total work
  `N * (T / sqrt N)` scales as `sqrt N`.

* `N` workers sharing one step table walk the same functional graph, so each
  worker's search is `1 / N` of one search and the stopping time scales as
  `t / N`: `S_shared t = S c (N * t)`, per-worker work `1 / N` and total work
  flat in `N`.

* The unified factor `sqrt (N / (1 + theta * (N - 1)))` interpolates between
  `sqrt N` (theta = 0) and `1` (theta = 1), and is monotone decreasing in
  theta and increasing in N.
-/

import Mathlib

open Real

namespace ParallelRho

/-- Rayleigh survival function with rate `c`: `S c t = exp (-(c * t^2))`. -/
noncomputable def S (c t : ℝ) : ℝ := Real.exp (-(c * t ^ 2))

/-- Raising the survival function to the `N`-th power multiplies the rate by `N`. -/
theorem S_pow (c t : ℝ) (N : ℕ) : S c t ^ N = S ((N : ℝ) * c) t := by
  unfold S
  rw [← Real.exp_nat_mul]
  congr 1
  push_cast
  ring

/-- **Minimum identity.**  The minimum of `N` independent Rayleigh stopping times
has survival function `S c (sqrt N * t)`: per-worker time scales as `1/sqrt N`. -/
theorem S_min (c t : ℝ) (hc : 0 ≤ c) (N : ℕ) :
    S c t ^ N = S c (Real.sqrt (N : ℝ) * t) := by
  rw [S_pow]
  unfold S
  congr 1
  rw [mul_pow, Real.sq_sqrt (Nat.cast_nonneg N)]
  ring

/-- **Total work, independent tables.**  If one worker needs `q` steps, `N`
workers each need `q / sqrt N` and the total is `sqrt N * q`. -/
theorem total_work_indep (q : ℝ) (N : ℕ) (hN : 0 < (N : ℝ)) :
    (N : ℝ) * (q / Real.sqrt (N : ℝ)) = Real.sqrt (N : ℝ) * q := by
  have h : Real.sqrt (N : ℝ) ≠ 0 := ne_of_gt (Real.sqrt_pos.2 hN)
  have hsq : Real.sqrt (N : ℝ) * Real.sqrt (N : ℝ) = (N : ℝ) := by
    rw [← sq]
    exact Real.sq_sqrt (Nat.cast_nonneg N)
  have hdiv : (N : ℝ) / Real.sqrt (N : ℝ) = Real.sqrt (N : ℝ) := by
    rw [div_eq_iff h]
    exact hsq.symm
  calc (N : ℝ) * (q / Real.sqrt (N : ℝ))
      = ((N : ℝ) / Real.sqrt (N : ℝ)) * q := by ring
    _ = Real.sqrt (N : ℝ) * q := by rw [hdiv]

/-- **Total work, shared table.**  With one shared table each worker needs
`q / N` steps and the total is `q`, independent of `N`. -/
theorem total_work_shared (q : ℝ) (N : ℕ) (hN : 0 < (N : ℝ)) :
    (N : ℝ) * (q / (N : ℝ)) = q := by
  field_simp

/-- **Shared-table invariance.**  The shared-table stopping time is `N` times
faster, so its survival function is `S c (N * t)`. -/
theorem S_shared (c t : ℝ) (N : ℕ) :
    S c ((N : ℝ) * t) = S ((N : ℝ) ^ 2 * c) t := by
  unfold S
  congr 1
  ring

/-- Unified parallel factor `sqrt (N / (1 + theta * (N - 1)))`. -/
noncomputable def factor (N : ℕ) (theta : ℝ) : ℝ :=
  Real.sqrt ((N : ℝ) / (1 + theta * ((N : ℝ) - 1)))

/-- At `theta = 0` the factor is the independent-tables scaling `sqrt N`. -/
theorem factor_zero (N : ℕ) :
    factor N 0 = Real.sqrt (N : ℝ) := by
  unfold factor
  norm_num

/-- At `theta = 1` the factor is `1`: the shared-table (flat) scaling. -/
theorem factor_one (N : ℕ) (hN : 0 < (N : ℝ)) :
    factor N 1 = 1 := by
  unfold factor
  have h : (1 + 1 * ((N : ℝ) - 1)) = (N : ℝ) := by ring
  rw [h]
  rw [div_self (ne_of_gt hN)]
  exact Real.sqrt_one

/-- The factor is monotone non-increasing in `theta` on `[0, 1]`. -/
theorem factor_mono_theta (N : ℕ) (hN : 1 ≤ (N : ℝ)) {a b : ℝ}
    (ha : 0 ≤ a) (hab : a ≤ b) (hb : b ≤ 1) :
    factor N b ≤ factor N a := by
  unfold factor
  apply Real.sqrt_le_sqrt
  have hNpos : 0 < (N : ℝ) := lt_of_lt_of_le zero_lt_one hN
  have hNm1 : 0 ≤ (N : ℝ) - 1 := by linarith
  have hden_a : 0 < 1 + a * ((N : ℝ) - 1) := by
    have : 0 ≤ a * ((N : ℝ) - 1) := mul_nonneg ha hNm1
    linarith
  have hden_b : 0 < 1 + b * ((N : ℝ) - 1) := by
    have : 0 ≤ b * ((N : ℝ) - 1) := by
      exact mul_nonneg (le_trans ha hab) hNm1
    linarith
  have hle : 1 + a * ((N : ℝ) - 1) ≤ 1 + b * ((N : ℝ) - 1) := by
    have : a * ((N : ℝ) - 1) ≤ b * ((N : ℝ) - 1) :=
      mul_le_mul_of_nonneg_right hab hNm1
    linarith
  exact div_le_div_of_nonneg_left (le_of_lt hNpos) hden_a hle

/-- The factor is monotone non-decreasing in `N` for fixed `theta` in `[0, 1]`. -/
theorem factor_mono_N {N M : ℕ} (hNM : N ≤ M) (hN : 1 ≤ (N : ℝ))
    {theta : ℝ} (htheta0 : 0 ≤ theta) (htheta1 : theta ≤ 1) :
    factor N theta ≤ factor M theta := by
  unfold factor
  apply Real.sqrt_le_sqrt
  have hNpos : 0 < (N : ℝ) := lt_of_lt_of_le zero_lt_one hN
  have hNM' : (N : ℝ) ≤ (M : ℝ) := by exact_mod_cast hNM
  have hMpos : 0 < (M : ℝ) := lt_of_lt_of_le hNpos hNM'
  have hNm1 : 0 ≤ (N : ℝ) - 1 := by linarith
  have hMm1 : 0 ≤ (M : ℝ) - 1 := by linarith
  have hdenN : 0 < 1 + theta * ((N : ℝ) - 1) := by
    have h' : 0 ≤ theta * ((N : ℝ) - 1) := mul_nonneg htheta0 hNm1
    linarith
  have hdenM : 0 < 1 + theta * ((M : ℝ) - 1) := by
    have h' : 0 ≤ theta * ((M : ℝ) - 1) := mul_nonneg htheta0 hMm1
    linarith
  rw [← sub_nonneg]
  have h1 : (1 + theta * ((N : ℝ) - 1)) ≠ 0 := ne_of_gt hdenN
  have h2 : (1 + theta * ((M : ℝ) - 1)) ≠ 0 := ne_of_gt hdenM
  field_simp
  nlinarith [mul_nonneg (sub_nonneg.mpr hNM') (sub_nonneg.mpr htheta1),
    mul_nonneg htheta0 hNm1, mul_nonneg htheta0 hMm1]

end ParallelRho
