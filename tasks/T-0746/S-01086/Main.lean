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

/-- The shared-DP hazard factor: with `theta` the shared distinguished-point
hazard and `N` workers, the effective worker count is `N/(1 + theta*(N-1))`. -/
noncomputable def hazardFactor (theta : ℝ) (N : ℕ) : ℝ :=
  Real.sqrt ((N : ℝ) / (1 + theta * ((N : ℝ) - 1)))

/-- **Square identity.** The factor squares to the effective worker count. -/
theorem hazardFactor_sq (theta : ℝ) (N : ℕ) (hN : 1 ≤ N) (htheta : 0 ≤ theta) :
    hazardFactor theta N ^ 2 = (N : ℝ) / (1 + theta * ((N : ℝ) - 1)) := by
  unfold hazardFactor
  apply Real.sq_sqrt
  apply div_nonneg (Nat.cast_nonneg N)
  have h : (0 : ℝ) ≤ (N : ℝ) - 1 := by
    have : (1 : ℝ) ≤ (N : ℝ) := by exact_mod_cast hN
    linarith
  nlinarith [mul_nonneg htheta h]

/-- **No sharing.** With `theta = 0` the factor is exactly `sqrt N`. -/
theorem hazardFactor_zero (N : ℕ) (hN : 1 ≤ N) :
    hazardFactor 0 N = Real.sqrt (N : ℝ) := by
  unfold hazardFactor
  norm_num

/-- **Complete sharing.** With `theta = 1` the factor is exactly `1`: full
sharing of the distinguished points removes the parallel gain. -/
theorem hazardFactor_one (N : ℕ) (hN : 1 ≤ N) :
    hazardFactor 1 N = 1 := by
  unfold hazardFactor
  have h : (1 + 1 * ((N : ℝ) - 1)) = (N : ℝ) := by ring
  rw [h]
  have hN0 : (N : ℝ) ≠ 0 := by
    have : (1 : ℝ) ≤ (N : ℝ) := by exact_mod_cast hN
    linarith
  rw [div_self hN0]
  exact Real.sqrt_one

/-- **Monotonicity in `theta`.** The factor is nonincreasing in the shared-DP
hazard on `[0, 1]`. -/
theorem hazardFactor_antitone (N : ℕ) (hN : 1 ≤ N) :
    ∀ theta1 theta2 : ℝ, 0 ≤ theta1 → theta1 ≤ theta2 → theta2 ≤ 1 →
      hazardFactor theta2 N ≤ hazardFactor theta1 N := by
  intro t1 t2 h1 h12 h2
  unfold hazardFactor
  have hNge : (1 : ℝ) ≤ (N : ℝ) := by exact_mod_cast hN
  have hNpos : (0 : ℝ) < (N : ℝ) := by linarith
  have hN1 : (0 : ℝ) ≤ (N : ℝ) - 1 := by linarith
  have hden1 : 0 < 1 + t1 * ((N : ℝ) - 1) := by
    have : 0 ≤ t1 * ((N : ℝ) - 1) := mul_nonneg h1 hN1
    linarith
  have hden2 : 0 < 1 + t2 * ((N : ℝ) - 1) := by
    have : 0 ≤ t2 * ((N : ℝ) - 1) := by
      apply mul_nonneg _ hN1
      linarith
    linarith
  apply Real.sqrt_le_sqrt
  apply div_le_div_of_nonneg_left (le_of_lt hNpos) hden1
  nlinarith [mul_le_mul_of_nonneg_right h12 hN1]
