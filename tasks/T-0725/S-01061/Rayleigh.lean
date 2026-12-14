/-
Rayleigh survival-function identities behind the parallel collision-search scaling law.
-/
import Mathlib

open Real

namespace Rayleigh

/-- Rayleigh survival function with scale parameter `c`. -/
noncomputable def S (c t : ℝ) : ℝ := Real.exp (-c * t ^ 2)

/-- **Exact minimum identity.**  The survival of `N` independent searches equals the survival
of one search at the rescaled time `sqrt N * t`.  Consequently the quantile of the minimum of
`N` independent searches is the single-search quantile divided by `sqrt N` (per-worker work
scales as `1 / sqrt N`) and the total work `N` times that scales as `sqrt N`. -/
theorem S_pow (c t : ℝ) (N : ℕ) :
    S c t ^ N = S c (Real.sqrt (N : ℝ) * t) := by
  unfold S
  rw [← Real.exp_nat_mul]
  congr 1
  rw [mul_pow, Real.sq_sqrt (Nat.cast_nonneg N)]
  ring

/-- The rescaled time is the `1 / sqrt N` multiple of `t`. -/
theorem sqrt_mul_div (t : ℝ) {N : ℕ} (hN : 0 < N) :
    Real.sqrt (N : ℝ) * (t / Real.sqrt (N : ℝ)) = t := by
  have h : (Real.sqrt (N : ℝ)) ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr (by exact_mod_cast hN))
  field_simp

/-- Per-worker quantile scaling: the `N`-worker survival at the rescaled time `t / sqrt N`
equals the single-search survival at `t`. -/
theorem quantile_scaling (c t : ℝ) {N : ℕ} (hN : 0 < N) :
    S c (Real.sqrt (N : ℝ) * (t / Real.sqrt (N : ℝ))) = S c t := by
  rw [sqrt_mul_div t hN]

/-- Unified shared-table hazard factor: its square is the model quantity
`N / (1 + theta*(N-1))`, with endpoints `theta = 0` (independent tables, factor `sqrt N`)
and `theta = 1` (shared table, factor `1`). -/
noncomputable def factor (N theta : ℝ) : ℝ := Real.sqrt (N / (1 + theta * (N - 1)))

end Rayleigh
