import Mathlib

/-!
# Shared-table multi-target rho: optimal density and the quotient hit-constant ratio

Part 1 (exact): for the cost model `W(D) = D + M*N/D` the minimum over `D > 0` is `2*sqrt(M*N)`,
attained exactly at `D = sqrt(M*N)`, and the overhead at normalised density `rho = D/sqrt(M*N)`
is `(rho + 1/rho)/2`.

Part 2 (exact consequence of an explicit model): for an unescaped walk on the quotient of the
group by an automorphism group of order `g`, with pre-trap capacity `T = g*L` and quotient size
`N = r/g`, the hit constant is defined as `c(g,L,r) = T / sqrt(N)`.  We prove
`c(g,L,r) = g^(3/2) * L / sqrt(r)` and `(c(6,L,r)/c(2,L,r))^2 = 27`, hence
`c(6,L,r)/c(2,L,r) = 3*sqrt(3)`, independent of `r` and `L`.
The model (capacity `g*L`, quotient size `r/g`) is an assumption; the theorems say nothing about
whether real walks follow it.
-/

namespace SharedTable

open Real

/-- Expected work of a shared table of size `D` for `M` targets in a space of size `N`. -/
noncomputable def W (M N D : ℝ) : ℝ := D + M * N / D

theorem W_ge (M N D : ℝ) (hM : 0 < M) (hN : 0 < N) (hD : 0 < D) :
    2 * Real.sqrt (M * N) ≤ W M N D := by
  have hMN : 0 < M * N := mul_pos hM hN
  have hs : Real.sqrt (M * N) ^ 2 = M * N := Real.sq_sqrt hMN.le
  have key : W M N D - 2 * Real.sqrt (M * N) = (D - Real.sqrt (M * N)) ^ 2 / D := by
    unfold W
    field_simp
    nlinarith [hs]
  have hnn : 0 ≤ (D - Real.sqrt (M * N)) ^ 2 / D := div_nonneg (sq_nonneg _) hD.le
  linarith

theorem W_eq_iff (M N D : ℝ) (hM : 0 < M) (hN : 0 < N) (hD : 0 < D) :
    W M N D = 2 * Real.sqrt (M * N) ↔ D = Real.sqrt (M * N) := by
  have hMN : 0 < M * N := mul_pos hM hN
  have hs : Real.sqrt (M * N) ^ 2 = M * N := Real.sq_sqrt hMN.le
  have key : W M N D - 2 * Real.sqrt (M * N) = (D - Real.sqrt (M * N)) ^ 2 / D := by
    unfold W
    field_simp
    nlinarith [hs]
  constructor
  · intro h
    have h0 : (D - Real.sqrt (M * N)) ^ 2 / D = 0 := by rw [← key]; linarith
    have h1 : (D - Real.sqrt (M * N)) ^ 2 = 0 := (div_eq_zero_iff.mp h0).resolve_right hD.ne'
    have h2 : D - Real.sqrt (M * N) = 0 := pow_eq_zero_iff (by norm_num) |>.mp h1
    linarith
  · intro h
    rw [h] at key ⊢
    have : W M N (Real.sqrt (M * N)) - 2 * Real.sqrt (M * N) = 0 := by
      rw [key]; simp
    linarith

/-- Overhead factor at normalised density `rho = D / sqrt(M*N)`. -/
theorem overhead (M N ρ : ℝ) (hM : 0 < M) (hN : 0 < N) (hρ : 0 < ρ) :
    W M N (ρ * Real.sqrt (M * N)) / (2 * Real.sqrt (M * N)) = (ρ + 1 / ρ) / 2 := by
  have hMN : 0 < M * N := mul_pos hM hN
  have hsp : 0 < Real.sqrt (M * N) := Real.sqrt_pos.mpr hMN
  have hs : Real.sqrt (M * N) ^ 2 = M * N := Real.sq_sqrt hMN.le
  unfold W
  field_simp
  nlinarith [hs]

/-- The minimiser is unique and equals `sqrt(M*N)`: normalised density `rho* = 1`. -/
theorem optimal_density (M N : ℝ) (hM : 0 < M) (hN : 0 < N) :
    (Real.sqrt (M * N)) / Real.sqrt (M * N) = 1 ∧
    ∀ D : ℝ, 0 < D → W M N D = 2 * Real.sqrt (M * N) → D / Real.sqrt (M * N) = 1 := by
  have hsp : 0 < Real.sqrt (M * N) := Real.sqrt_pos.mpr (mul_pos hM hN)
  refine ⟨div_self hsp.ne', ?_⟩
  intro D hD h
  rw [(W_eq_iff M N D hM hN hD).mp h]
  exact div_self hsp.ne'

/-- Hit constant of an unescaped walk on the quotient by a group of order `g`
with step-table size `L`: capacity `g*L` divided by `sqrt(N)`, `N = r/g`. -/
noncomputable def hitConst (g L r : ℝ) : ℝ := (g * L) / Real.sqrt (r / g)

theorem hitConst_closed (g L r : ℝ) (hg : 0 < g) (hr : 0 < r) :
    hitConst g L r = g * Real.sqrt g * L / Real.sqrt r := by
  unfold hitConst
  have hrg : 0 < r / g := div_pos hr hg
  rw [Real.sqrt_div hr.le, div_div_eq_mul_div]
  have : Real.sqrt g * Real.sqrt g = g := Real.mul_self_sqrt hg.le
  have hsg : 0 < Real.sqrt g := Real.sqrt_pos.mpr hg
  field_simp

theorem ratio_sq (L r : ℝ) (hL : 0 < L) (hr : 0 < r) :
    (hitConst 6 L r / hitConst 2 L r) ^ 2 = 27 := by
  rw [hitConst_closed 6 L r (by norm_num) hr, hitConst_closed 2 L r (by norm_num) hr]
  have hr' : 0 < Real.sqrt r := Real.sqrt_pos.mpr hr
  have h6 : Real.sqrt 6 ^ 2 = 6 := Real.sq_sqrt (by norm_num)
  have h2 : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have h6p : 0 < Real.sqrt 6 := Real.sqrt_pos.mpr (by norm_num)
  have h2p : 0 < Real.sqrt 2 := Real.sqrt_pos.mpr (by norm_num)
  rw [div_pow]
  have e1 : (6 * Real.sqrt 6 * L / Real.sqrt r) ^ 2 = 36 * 6 * L ^ 2 / Real.sqrt r ^ 2 := by
    rw [div_pow, mul_pow, mul_pow, h6]; ring
  have e2 : (2 * Real.sqrt 2 * L / Real.sqrt r) ^ 2 = 4 * 2 * L ^ 2 / Real.sqrt r ^ 2 := by
    rw [div_pow, mul_pow, mul_pow, h2]; ring
  rw [e1, e2]
  have hpos : 0 < L ^ 2 / Real.sqrt r ^ 2 := by positivity
  field_simp
  ring

theorem ratio_eq (L r : ℝ) (hL : 0 < L) (hr : 0 < r) :
    hitConst 6 L r / hitConst 2 L r = 3 * Real.sqrt 3 := by
  have hsq := ratio_sq L r hL hr
  have hpos : 0 < hitConst 6 L r / hitConst 2 L r := by
    rw [hitConst_closed 6 L r (by norm_num) hr, hitConst_closed 2 L r (by norm_num) hr]
    have hr' : 0 < Real.sqrt r := Real.sqrt_pos.mpr hr
    positivity
  have h3 : (3 * Real.sqrt 3) ^ 2 = 27 := by
    rw [mul_pow, Real.sq_sqrt (by norm_num)]; norm_num
  have hp3 : 0 < 3 * Real.sqrt 3 := by positivity
  nlinarith [sq_nonneg (hitConst 6 L r / hitConst 2 L r - 3 * Real.sqrt 3), hsq, h3]

end SharedTable
