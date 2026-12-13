import Mathlib.Algebra.CubicDiscriminant
import Mathlib.FieldTheory.IsAlgClosed.AlgebraicClosure

/-!
# Separability and three-distinct-root splitting of the `psi`-fiber cubic

Follow-up to T-0674.  On `E : y^2 = x^3 + b` (`b != 0`, `char K != 2, 3`) the degree-3 CM
endomorphism `psi = phi - phi^2` has fiber polynomial `X^3 + 3 x_R X^2 + 4 b` through an affine
point `R = (x_R, y_R)`.  This file proves:

* the exact degeneracy dichotomy `Delta = 0 <-> b = 0 or y_R = 0`
  (`cubic_fiber_discr_eq_zero_iff`), which shows that `b != 0` alone is **not** enough:
  affine `2`-torsion points have `y_R = 0` and give a vanishing discriminant
  (`two_torsion_discr_zero`),
* separability for genuine affine points of odd order (`psiFiber_discr_ne_zero`),
* splitting into three distinct linear factors over the algebraic closure
  (`psiFiber_three_distinct_roots`).

The geometric reading is that for `b != 0` and `y_R != 0` the point `R` is a regular value of the
degree-3 map `psi`, so the fiber consists of three distinct geometric points.
-/

open Polynomial

namespace ECDLP

/-- The cubic attached to the fiber of `psi = sqrt(-3)` through a point `(x_R, y_R)`. -/
def psiFiberCubic (R : Type*) [CommRing R] (xR b : R) : Cubic R :=
  Cubic.mk 1 (3 * xR) 0 (4 * b)

/-- **Discriminant collapse** (T-0674): `Delta = -432 b (x_R^3 + b)`. -/
theorem cubic_fiber_discr_alt {R : Type*} [CommRing R] (xR b : R) :
    (psiFiberCubic R xR b).discr = -432 * b * (xR ^ 3 + b) := by
  unfold psiFiberCubic Cubic.discr
  ring

/-- **Discriminant collapse, square form**: `Delta = (12 sigma y_R)^2 b`. -/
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

/-- **Vanishing locus**: over a field with `2 != 0` and `3 != 0` the discriminant vanishes
exactly when `b = 0` or `x_R^3 + b = 0`. -/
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

/-- **Exact degeneracy dichotomy.**  Using the curve equation `y_R^2 = x_R^3 + b`, the fiber
cubic is singular exactly when `b = 0` or `y_R = 0`. -/
theorem cubic_fiber_discr_eq_zero_iff {K : Type*} [Field K] (h2 : (2 : K) ≠ 0)
    (h3 : (3 : K) ≠ 0) (xR b yR : K) (hy : yR ^ 2 = xR ^ 3 + b) :
    (psiFiberCubic K xR b).discr = 0 ↔ b = 0 ∨ yR = 0 := by
  rw [cubic_fiber_discr_eq_zero h2 h3]
  constructor
  · rintro (hb | hx)
    · exact Or.inl hb
    · refine Or.inr ?_
      have h : yR * yR = 0 := by
        rw [← pow_two, hy, hx]
      exact mul_self_eq_zero.mp h
  · rintro (hb | hy0)
    · exact Or.inl hb
    · refine Or.inr ?_
      rw [← hy, hy0]
      ring

/-- **Affine `2`-torsion is the obstruction.**  Over `Q`, with `b = 1 != 0` and the affine
point `(-1, 0)` on `y^2 = x^3 + 1`, the fiber cubic is singular: `b != 0` alone does not imply a
nonvanishing discriminant. -/
theorem two_torsion_discr_zero :
    (psiFiberCubic ℚ (-1) 1).discr = 0 ∧ ((-1 : ℚ) ^ 3 + 1) = 0 := by
  constructor
  · rw [cubic_fiber_discr_alt]
    norm_num
  · norm_num

/-- **Separability.**  For `b != 0`, `char K != 2, 3` and a genuine affine point of odd order
(`y_R != 0`), the fiber cubic has nonzero discriminant. -/
theorem psiFiber_discr_ne_zero {K : Type*} [Field K] (h2 : (2 : K) ≠ 0) (h3 : (3 : K) ≠ 0)
    (xR b yR : K) (hb : b ≠ 0) (hy : yR ^ 2 = xR ^ 3 + b) (hy0 : yR ≠ 0) :
    (psiFiberCubic K xR b).discr ≠ 0 := by
  intro h
  rcases (cubic_fiber_discr_eq_zero_iff h2 h3 xR b yR hy).mp h with h' | h'
  · exact hb h'
  · exact hy0 h'

/-- **Three distinct geometric roots.**  Over the algebraic closure the fiber cubic splits as a
product of three distinct linear factors when `b != 0` and `y_R != 0`. -/
theorem psiFiber_three_distinct_roots {K : Type*} [Field K] (h2 : (2 : K) ≠ 0)
    (h3 : (3 : K) ≠ 0) (xR b yR : K) (hb : b ≠ 0) (hy : yR ^ 2 = xR ^ 3 + b) (hy0 : yR ≠ 0) :
    ∃ x y z : AlgebraicClosure K,
      x ≠ y ∧ x ≠ z ∧ y ≠ z ∧
        (Cubic.map (algebraMap K (AlgebraicClosure K)) (psiFiberCubic K xR b)).toPoly =
          (X - C x) * (X - C y) * (X - C z) := by
  have ha : (psiFiberCubic K xR b).a ≠ 0 := by
    simp [psiFiberCubic]
  have hsplit :
      Polynomial.Splits (Polynomial.map (algebraMap K (AlgebraicClosure K))
        (psiFiberCubic K xR b).toPoly) := IsAlgClosed.splits _
  obtain ⟨x, y, z, h3eq⟩ :=
    (Cubic.splits_iff_roots_eq_three (P := psiFiberCubic K xR b)
      (φ := algebraMap K (AlgebraicClosure K)) ha).mp hsplit
  have hd := psiFiber_discr_ne_zero h2 h3 xR b yR hb hy hy0
  have hne :=
    (Cubic.discr_ne_zero_iff_roots_ne (P := psiFiberCubic K xR b)
      (φ := algebraMap K (AlgebraicClosure K)) ha h3eq).mp hd
  refine ⟨x, y, z, hne.1, hne.2.1, hne.2.2, ?_⟩
  have hprod :=
    Cubic.eq_prod_three_roots (P := psiFiberCubic K xR b)
      (φ := algebraMap K (AlgebraicClosure K)) ha h3eq
  simpa [psiFiberCubic] using hprod

end ECDLP
