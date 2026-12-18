import Mathlib

namespace T1426

variable {K : Type*} [Field K]

/-- The affine x-coordinate of the chord addition of two points. -/
def xAdd (a b x1 y1 x2 y2 : K) : K :=
  ((y2 - y1) / (x2 - x1)) ^ 2 - x1 - x2

/-- The affine x-coordinate of the chord subtraction P-Q. -/
def xSub (a b x1 y1 x2 y2 : K) : K :=
  ((-y2 - y1) / (x2 - x1)) ^ 2 - x1 - x2

/-- x-only differential-addition (biquadratic) identity for a general short
Weierstrass curve y²=x³+a*x+b over a field (the hypotheses are the two point
equations and x1≠x2; these imply the relevant chord denominators are nonzero). -/
theorem xAdd_mul_xSub (a b x1 y1 x2 y2 : K)
    (h1 : y1 ^ 2 = x1 ^ 3 + a * x1 + b)
    (h2 : y2 ^ 2 = x2 ^ 3 + a * x2 + b)
    (hx : x1 ≠ x2) :
    xAdd a b x1 y1 x2 y2 * xSub a b x1 y1 x2 y2 =
      ((x1 * x2 - a) ^ 2 - 4 * b * (x1 + x2)) / (x1 - x2) ^ 2 := by
  unfold xAdd xSub
  have hx2 : x2 - x1 ≠ 0 := sub_ne_zero.mpr (Ne.symm hx)
  have hx1 : x1 - x2 ≠ 0 := sub_ne_zero.mpr hx
  have hmul : (y2 - y1) ^ 2 * (y2 + y1) ^ 2 =
      (x2 - x1) ^ 2 * (x1 ^ 2 + x1 * x2 + x2 ^ 2 + a) ^ 2 := by
    have hd : y2 ^ 2 - y1 ^ 2 = (x2 - x1) * (x1 ^ 2 + x1 * x2 + x2 ^ 2 + a) := by
      rw [h1, h2]; ring
    calc
      (y2 - y1) ^ 2 * (y2 + y1) ^ 2 = (y2 ^ 2 - y1 ^ 2) ^ 2 := by ring
      _ = ((x2 - x1) * (x1 ^ 2 + x1 * x2 + x2 ^ 2 + a)) ^ 2 := by rw [hd]
      _ = _ := by ring
  have hsum : (y2 - y1) ^ 2 + (y2 + y1) ^ 2 =
      2 * (x1 ^ 3 + x2 ^ 3 + a * (x1 + x2) + 2 * b) := by
    calc
      (y2 - y1) ^ 2 + (y2 + y1) ^ 2 = 2 * (y1 ^ 2 + y2 ^ 2) := by ring
      _ = _ := by rw [h1, h2]; ring
  have hneg : (-y2 - y1) ^ 2 = (y2 + y1) ^ 2 := by ring
  field_simp [hx2, hx1]
  rw [hneg]
  have hprod : ((y2 - y1) ^ 2 - x1 * (x2 - x1) ^ 2 - x2 * (x2 - x1) ^ 2) *
        ((y2 + y1) ^ 2 - x1 * (x2 - x1) ^ 2 - x2 * (x2 - x1) ^ 2) =
      (x2 - x1) ^ 2 * ((x1 * x2 - a) ^ 2 - 4 * b * (x1 + x2)) := by
    have hexp : ((y2 - y1) ^ 2 - x1 * (x2 - x1) ^ 2 - x2 * (x2 - x1) ^ 2) *
          ((y2 + y1) ^ 2 - x1 * (x2 - x1) ^ 2 - x2 * (x2 - x1) ^ 2) =
        (y2 - y1) ^ 2 * (y2 + y1) ^ 2 -
          (x1 * (x2 - x1) ^ 2 + x2 * (x2 - x1) ^ 2) *
            ((y2 - y1) ^ 2 + (y2 + y1) ^ 2) +
          (x1 * (x2 - x1) ^ 2 + x2 * (x2 - x1) ^ 2) ^ 2 := by ring
    rw [hexp, hmul, hsum]
    ring
  rw [hprod]
  ring

/-- The j=0 (a=0) specialization. -/
theorem xAdd_mul_xSub_a0 (b x1 y1 x2 y2 : K)
    (h1 : y1 ^ 2 = x1 ^ 3 + b)
    (h2 : y2 ^ 2 = x2 ^ 3 + b)
    (hx : x1 ≠ x2) :
    xAdd 0 b x1 y1 x2 y2 * xSub 0 b x1 y1 x2 y2 =
      ((x1 * x2) ^ 2 - 4 * b * (x1 + x2)) / (x1 - x2) ^ 2 := by
  simpa using xAdd_mul_xSub (0 : K) b x1 y1 x2 y2 (by simpa using h1) (by simpa using h2) hx

/-- Numeric check on y²=x³+2x+1 over ℚ: P=(0,1), Q=(8,23); the identity gives -7/16. -/
example : xAdd (2 : ℚ) 1 0 1 8 23 * xSub (2 : ℚ) 1 0 1 8 23 = -7 / 16 := by
  norm_num [xAdd, xSub]

/-- Numeric check of the a=0 corollary on y²=x³+1 over ℚ: P=(0,1), Q=(2,3). -/
example : xAdd (0 : ℚ) 1 0 1 2 3 * xSub (0 : ℚ) 1 0 1 2 3 = -2 := by
  norm_num [xAdd, xSub]

end T1426
