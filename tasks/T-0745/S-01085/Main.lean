import Mathlib

/-!
# T-0745: the Rayleigh survival-function minimum scaling law

With survival `S(t) = exp(-c t^2)` for one worker, `N` independent workers have
minimum survival `S(t)^N = exp(-N c t^2) = S(sqrt N * t)`: the per-worker
stopping time falls like `1/sqrt N`, and the total work `N * (min time)` grows
like `sqrt N`.
-/

namespace DP

/-- Rayleigh survival function `S(t) = exp(-c t^2)`. -/
noncomputable def surv (c t : ℝ) : ℝ := Real.exp (-c * t ^ 2)

/-- **Minimum identity.** With `N ≥ 1` independent workers the survival of the
minimum is `S(t)^N = S(sqrt N * t)`. -/
theorem surv_pow_eq (c t : ℝ) (N : ℕ) (hN : 0 < N) :
    (surv c t) ^ N = surv c (Real.sqrt N * t) := by
  unfold surv
  rw [← Real.exp_nat_mul]
  congr 1
  rw [mul_pow, Real.sq_sqrt (Nat.cast_nonneg N)]
  push_cast
  ring

/-- **Per-worker scaling.** The quantile at which the minimum survival equals
`p` is the single-worker quantile scaled by `1/sqrt N`. -/
theorem quantile_scaling (c t : ℝ) (N : ℕ) (hN : 0 < N) (p : ℝ) :
    (surv c t) ^ N = p ↔ surv c (Real.sqrt N * t) = p := by
  rw [surv_pow_eq c t N hN]

/-- **Total-work scaling.** When the per-worker stopping time is `t / sqrt N`,
the total work over `N` workers is `sqrt N` times the single-worker time. -/
theorem total_work_scaling (t : ℝ) (N : ℕ) (hN : 0 < N) :
    (N : ℝ) * (t / Real.sqrt N) = t * Real.sqrt N := by
  have hpos : Real.sqrt (N : ℝ) ≠ 0 := by
    apply ne_of_gt
    exact Real.sqrt_pos.mpr (by exact_mod_cast hN)
  have h : (N : ℝ) / Real.sqrt (N : ℝ) = Real.sqrt (N : ℝ) := by
    rw [div_eq_iff hpos]
    nlinarith [Real.sq_sqrt (Nat.cast_nonneg N), Real.sqrt_nonneg (N : ℝ)]
  have hN' : (N : ℝ) * (t / Real.sqrt (N : ℝ)) = t * ((N : ℝ) / Real.sqrt (N : ℝ)) := by ring
  rw [hN', h]

end DP
