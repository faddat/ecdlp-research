import Mathlib.Algebra.CubicDiscriminant

/-!
# Cubic-fiber discriminant collapse for the `psi = sqrt(-3)` CM fiber

On a prime-order `j = 0` curve `E : y^2 = x^3 + b` the degree-3 CM endomorphism
`psi = phi - phi^2` sends a point `R = (x_R, y_R)` to a point whose abscissa is a root of the
cubic `X^3 + 3 x_R X^2 + 4 b`.  This file formalizes the discriminant collapse for that cubic:

* `cubic_fiber_discr_alt`  : `Delta = -432 * b * (x_R^3 + b)`,
* `cubic_fiber_discr_sq`   : `Delta = (12 * sigma * y_R)^2 * b` when `sigma^2 = -3` and
  `y_R^2 = x_R^3 + b`,
* `cubic_fiber_discr_eq_zero` : over a field of characteristic different from `2` and `3`
  the discriminant vanishes exactly when `b = 0` or `x_R^3 + b = 0`.

Both identities are polynomial identities in the coefficients, so they hold over an arbitrary
commutative ring; no hypothesis on the characteristic is used for them.  The characteristic
hypotheses enter only in the last theorem, where they make the constant `432 = 2^4 * 3^3`
invertible and hence let us read off the vanishing locus.
-/

open Polynomial

namespace ECDLP

/-- The cubic attached to the fiber of `psi = sqrt(-3)` through a point `(x_R, y_R)`. -/
def psiFiberCubic (R : Type*) [CommRing R] (xR b : R) : Cubic R :=
  Cubic.mk 1 (3 * xR) 0 (4 * b)

/-- **Discriminant collapse, factored form.**  For the cubic `X^3 + 3 x_R X^2 + 4 b` the
discriminant equals `-432 b (x_R^3 + b)`, over an arbitrary commutative ring. -/
theorem cubic_fiber_discr_alt {R : Type*} [CommRing R] (xR b : R) :
    (psiFiberCubic R xR b).discr = -432 * b * (xR ^ 3 + b) := by
  unfold psiFiberCubic Cubic.discr
  ring

/-- **Discriminant collapse, square form.**  Using the curve equation `y_R^2 = x_R^3 + b` and a
square root `sigma` of `-3`, the discriminant equals `(12 sigma y_R)^2 b`. -/
theorem cubic_fiber_discr_sq {R : Type*} [CommRing R] (xR b sigma yR : R)
    (hsigma : sigma ^ 2 = -3) (hy : yR ^ 2 = xR ^ 3 + b) :
    (psiFiberCubic R xR b).discr = (12 * sigma * yR) ^ 2 * b := by
  rw [cubic_fiber_discr_alt]
  have h : (12 * sigma * yR) ^ 2 * b = 144 * (sigma ^ 2) * (yR ^ 2) * b := by ring
  rw [h, hsigma, hy]
  ring

/-- `432 = 2^4 * 3^3` is nonzero in a field of characteristic different from `2` and `3`. -/
theorem coe_432_ne_zero {K : Type*} [Field K] (h2 : (2 : K) ≠ 0) (h3 : (3 : K) ≠ 0) :
    (432 : K) ≠ 0 := by
  have h16 : (16 : K) ≠ 0 := by
    have h : (16 : K) = 2 ^ 4 := by norm_num
    rw [h]
    exact pow_ne_zero 4 h2
  have h27 : (27 : K) ≠ 0 := by
    have h : (27 : K) = 3 ^ 3 := by norm_num
    rw [h]
    exact pow_ne_zero 3 h3
  have h : (432 : K) = 16 * 27 := by norm_num
  rw [h]
  exact mul_ne_zero h16 h27

/-- **Vanishing locus.**  Over a field of characteristic different from `2` and `3`, the
discriminant of the fiber cubic vanishes exactly when `b = 0` or `x_R^3 + b = 0`. -/
theorem cubic_fiber_discr_eq_zero {K : Type*} [Field K] (h2 : (2 : K) ≠ 0) (h3 : (3 : K) ≠ 0)
    (xR b : K) :
    (psiFiberCubic K xR b).discr = 0 ↔ b = 0 ∨ xR ^ 3 + b = 0 := by
  rw [cubic_fiber_discr_alt]
  have h432 : (432 : K) ≠ 0 := coe_432_ne_zero h2 h3
  constructor
  · intro h
    rcases mul_eq_zero.mp h with h1 | h1
    · rcases mul_eq_zero.mp h1 with hneg | hb
      · exact absurd (neg_eq_zero.mp hneg) h432
      · exact Or.inl hb
    · exact Or.inr h1
  · rintro (hb | hx)
    · rw [hb]
      ring
    · rw [hx]
      ring

end ECDLP
