import Mathlib

/-!
# T-0809: the NFS crossover barrier

If the NFS exponent `c (ln q)^(1/3) (ln ln q)^(2/3)` is below `(1/2) ln r` and `ln ln q ≥ 1`,
then the field size satisfies `ln q < (ln r / (2c))^3`.
-/

namespace NFS

/-- The NFS exponent `c * (ln q)^(1/3) * (ln ln q)^(2/3)`. -/
noncomputable def nfsExp (c q : ℝ) : ℝ :=
  c * (Real.log q) ^ (1 / 3 : ℝ) * (Real.log (Real.log q)) ^ (2 / 3 : ℝ)

/-- Cube identity for the first rpow. -/
theorem rpow_third_cube {x : ℝ} (hx : 0 ≤ x) : (x ^ (1 / 3 : ℝ)) ^ 3 = x := by
  rw [← Real.rpow_natCast, ← Real.rpow_mul hx]
  norm_num

/-- Cube identity for the 2/3 rpow. -/
theorem rpow_two_thirds_cube {x : ℝ} (hx : 0 ≤ x) : (x ^ (2 / 3 : ℝ)) ^ 3 = x ^ 2 := by
  rw [← Real.rpow_natCast, ← Real.rpow_mul hx]
  norm_num

/-- **NFS crossover barrier.** If `c > 0`, `q > 1`, `r > 1`, `ln ln q ≥ 1` and the NFS exponent
is below `(1/2) ln r`, then `ln q < (ln r / (2c))^3`. -/
theorem nfs_crossover {c q r : ℝ} (hc : 0 < c) (hq : 1 < q) (hr : 1 < r)
    (hll : 1 ≤ Real.log (Real.log q))
    (hlt : nfsExp c q < (1 / 2) * Real.log r) :
    Real.log q < (Real.log r / (2 * c)) ^ 3 := by
  set L := Real.log q with hL
  set M := Real.log (Real.log q) with hM
  set R := Real.log r with hR
  have hL0 : 0 < L := Real.log_pos hq
  have hM1 : 1 ≤ M := hll
  have hR0 : 0 < R := Real.log_pos hr
  have hL3 : 0 ≤ L ^ (1 / 3 : ℝ) := Real.rpow_nonneg (le_of_lt hL0) _
  have hM3 : 0 ≤ M ^ (2 / 3 : ℝ) := Real.rpow_nonneg (by linarith) _
  have hleft_nonneg : 0 ≤ c * L ^ (1 / 3 : ℝ) * M ^ (2 / 3 : ℝ) := by positivity
  -- cube both sides
  have hlt' : c * L ^ (1 / 3 : ℝ) * M ^ (2 / 3 : ℝ) < (1 / 2) * R := by
    simpa [nfsExp, ← hL, ← hM, ← hR] using hlt
  have hcube : (c * L ^ (1 / 3 : ℝ) * M ^ (2 / 3 : ℝ)) ^ 3 < ((1 / 2) * R) ^ 3 :=
    pow_lt_pow_left₀ hlt' hleft_nonneg (by norm_num : (3 : ℕ) ≠ 0)
  -- simplify the cube
  have hcube' : c ^ 3 * L * M ^ 2 < (R / 2) ^ 3 := by
    have h1 : (c * L ^ (1 / 3 : ℝ) * M ^ (2 / 3 : ℝ)) ^ 3 = c ^ 3 * L * M ^ 2 := by
      rw [mul_pow, mul_pow, rpow_third_cube (le_of_lt hL0), rpow_two_thirds_cube (by linarith : (0:ℝ) ≤ M)]
      try ring
    have h2 : ((1 / 2) * R) ^ 3 = (R / 2) ^ 3 := by ring
    rw [h1, h2] at hcube
    exact hcube
  -- M^2 >= 1
  have hM2 : (1 : ℝ) ≤ M ^ 2 := by nlinarith
  have hc3L_pos : 0 < c ^ 3 * L := by positivity
  have hle : c ^ 3 * L ≤ c ^ 3 * L * M ^ 2 := by nlinarith
  have hfinal : c ^ 3 * L < (R / 2) ^ 3 := lt_of_le_of_lt hle hcube'
  -- divide by c^3
  have hc3pos : 0 < c ^ 3 := by positivity
  have hdiv : L < (R / 2) ^ 3 / c ^ 3 := by
    rw [lt_div_iff₀ hc3pos]
    simpa [mul_comm] using hfinal
  have heq : (R / 2) ^ 3 / c ^ 3 = (R / (2 * c)) ^ 3 := by
    field_simp
    try ring
  rwa [heq] at hdiv

end NFS
