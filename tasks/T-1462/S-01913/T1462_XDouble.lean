import Mathlib

namespace T1462

variable {K : Type*} [Field K]

/-- The short Weierstrass curve equation y^2 = x^3 + a*x + b. -/
def onCurve (a b x y : K) : Prop := y ^ 2 = x ^ 3 + a * x + b

/-- Tangent slope m = (3x^2+a)/(2y); requires 2 != 0 and y != 0. -/
def dblSlope (a x y : K) : K := (3 * x ^ 2 + a) / (2 * y)

/-- The usual tangent doubling x-coordinate x(2P) = m^2 - 2x. -/
def xDouble (a x y : K) : K := dblSlope a x y ^ 2 - 2 * x

/-- The corresponding affine y-coordinate of 2P. -/
def yDouble (a x y : K) : K :=
  dblSlope a x y * (x - xDouble a x y) - y

/-- If y=0 then 2y=0: the point is 2-torsion (2P=O in the curve group),
so the tangent slope has a zero denominator and this affine formula is excluded. -/
theorem two_torsion_boundary (a b x y : K) (hy : y = 0) : (2 : K) * y = 0 := by
  rw [hy, mul_zero]

/-- The x-only doubling formula. -/
theorem xDouble_formula (a b x y : K) (h2 : (2 : K) ≠ 0) (hy : y ≠ 0)
    (hc : onCurve a b x y) :
    xDouble a x y =
      (x ^ 4 - 2 * a * x ^ 2 - 8 * b * x + a ^ 2) /
        (4 * (x ^ 3 + a * x + b)) := by
  unfold onCurve at hc
  unfold xDouble dblSlope
  have h2y : (2 : K) * y ≠ 0 := mul_ne_zero h2 hy
  have h4 : (4 : K) ≠ 0 := by
    have h22 : (2 : K) * 2 ≠ 0 := mul_ne_zero h2 h2
    rwa [show (2 : K) * 2 = (4 : K) by norm_num] at h22
  have hden : (4 : K) * y ^ 2 ≠ 0 := mul_ne_zero h4 (pow_ne_zero 2 hy)
  rw [show (4 : K) * (x ^ 3 + a * x + b) = 4 * y ^ 2 by rw [← hc]]
  field_simp [h2y, hden]
  rw [hc]
  ring

/-- a=0 (j=0) specialization. -/
theorem xDouble_formula_a0 (b x y : K) (h2 : (2 : K) ≠ 0) (hy : y ≠ 0)
    (hc : y ^ 2 = x ^ 3 + b) :
    xDouble 0 x y = (x ^ 4 - 8 * b * x) / (4 * (x ^ 3 + b)) := by
  have hc0 : onCurve (0 : K) b x y := by simpa [onCurve] using hc
  simpa using xDouble_formula (0 : K) b x y h2 hy hc0

/-- Numeric example on y^2 = x^3 + 2x + 1 over Q: P=(0,1), m=1, x(2P)=1. -/
example : xDouble (2 : ℚ) 0 1 = 1 ∧
    (0 : ℚ) ^ 4 - 2 * 2 * 0 ^ 2 - 8 * 1 * 0 + 2 ^ 2 = 4 := by
  constructor
  · norm_num [xDouble, dblSlope]
  · norm_num

/-- Numeric a=0 example on y^2 = x^3 + 1 over Q: P=(2,3), m=2, x(2P)=0. -/
example : xDouble (0 : ℚ) 2 3 = 0 := by
  norm_num [xDouble, dblSlope]

/-- The excluded y=0 boundary: on y^2=x^3+1, (-1,0) has 2y=0. -/
example : ((-1 : ℚ) ^ 3 + 1 = 0) ∧ (2 : ℚ) * 0 = 0 := by
  norm_num

end T1462
