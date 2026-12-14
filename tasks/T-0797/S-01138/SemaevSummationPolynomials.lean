import Mathlib.Algebra.Field.Basic
import Mathlib.Algebra.Polynomial.Degree.Lemmas
import Mathlib.Tactic

/-!
# Semaev Summation Polynomials (`S₂`, `S₃`, `S₄`): Complete Algebraic Characterization,
# Exact Factorization, Collinearity, Resultant Construction of `S₄`, and `j = 0` / `j = 1728` Symmetry

Self-contained, zero-`sorry` Lean 4 formalization over any field `K` (`(2 : K) ≠ 0`):

1. **Semaev `S₂` and `S₃` & Elementary-Symmetric Identity:**
   - `semaev3_eq_symm`: `S₃(A, B; x₁, x₂, x₃) = (e₂ - A)^2 - 4 * (e₃ + B) * e₁` where
     `e₁ = x₁ + x₂ + x₃`, `e₂ = x₁*x₂ + x₂*x₃ + x₃*x₁`, `e₃ = x₁*x₂*x₃`.
   - Complete `S₃` permutation symmetry (`semaev3_symm_12`, `semaev3_symm_23`, `semaev3_symm_13`,
     `semaev3_cyclic`).
2. **Exact Characterization via Elliptic-Curve Group Law:**
   - `semaev3_of_collinear`: if `x₁, x₂, x₃` are the roots of the line-intersection cubic
     `x^3 - λ^2*x^2 + (A - 2*λ*μ)*x + (B - μ^2)`, then `S₃(A, B; x₁, x₂, x₃) = 0`.
   - `semaev3_factor_add_sub` & `semaev3_eq_zero_iff`: for any two points `P₁ = (x₁, y₁)`,
     `P₂ = (x₂, y₂)` on `y^2 = x^3 + A*x + B` with `x₁ ≠ x₂`,
     `S₃(A, B; x₁, x₂, x₃) = (x₁ - x₂)^2 * (x₃ - x(P₁ + P₂)) * (x₃ - x(P₁ - P₂))`,
     so `S₃ = 0 ↔ x₃ = x(P₁ + P₂) ∨ x₃ = x(P₁ - P₂)`.
   - `semaev3_diag_eq_dbl` & `semaev3_diag_eq_zero_iff`: on the diagonal `x₁ = x₂ = x` (`y ≠ 0`),
     `S₃(A, B; x, x, x₃) = -4 * y^2 * (x₃ - x([2]P))`, so `S₃ = 0 ↔ x₃ = x([2]P)`.
   - `semaev3_at_two_torsion`: at a 2-torsion point `(r, 0)`, `S₃` is a perfect square
     `(x₂ - r)^2 * (x₃ - x(T + P₂))^2`.
3. **Exact Resultant Construction of Semaev `S₄`:**
   - Explicit quadratic Sylvester resultant `quadRes` and `quadRes_eq_zero_of_common_root`.
   - `semaev4 A B x₁ x₂ x₃ x₄ = Res_X(S₃(x₁, x₂, X), S₃(x₃, x₄, X))`: proves
     `semaev4_eq_zero_of_common_x` and `semaev4_eq_zero_of_four_sum` (vanishing whenever
     `x(P₁ ± P₂) = x(P₃ ± P₄)`).
4. **CM Automorphism Symmetries (`j = 0` and `j = 1728`):**
   - `semaev3_j0_omega_equivariant`: on `y^2 = x^3 + B` with `ω^3 = 1`,
     `S₃(0, B; ω*x₁, ω*x₂, ω*x₃) = ω * S₃(0, B; x₁, x₂, x₃)`.
   - `semaev3_j1728_neg_invariant`: on `y^2 = x^3 + A*x`, `S₃(A, 0; -x₁, -x₂, -x₃) = S₃(A, 0; x₁, x₂, x₃)`.
   - `semaev3_j1728_G4_compressed` & `semaev3_j1728_G4_symm`: the 4-sign orbit product
     `∏_{ε₂, ε₃ ∈ {±1}} S₃(A, 0; x₁, ε₂*x₂, ε₃*x₃)` equals the exact symmetric polynomial
     `semaev3G4 A (x₁^2) (x₂^2) (x₃^2)` in `G₄`-compressed coordinates `vᵢ = xᵢ^2`.
5. **Exact Univariate Degree Structure (`Polynomial K`):**
   - `semaev3Poly_natDegree_ne`: exact `natDegree = 2` whenever `x₁ ≠ x₂`.
   - `semaev3Poly_natDegree_diag`: exact `natDegree = 1` when `x₁ = x₂` and `x₁^3 + A*x₁ + B ≠ 0`.

All proofs use standard Lean 4 / Mathlib axioms only (`propext`, `Classical.choice`, `Quot.sound`),
with zero `sorry`, zero `axiom`, and zero `native_decide`.
-/

open Polynomial

namespace SemaevSummation

/-! ## Section 1: Semaev `S₂`, `S₃`, Elementary-Symmetric Form & Full `S₃` Symmetry -/

section Semaev3Core

variable {K : Type*} [Field K]

/-- Short-Weierstrass curve equation `y^2 = x^3 + A*x + B`. -/
def OnSW (A B x y : K) : Prop :=
  y ^ 2 = x ^ 3 + A * x + B

/-- Affine `x`-coordinate of `P₁ + P₂` on `y^2 = x^3 + A*x + B` (`x₁ ≠ x₂`). -/
def swAddX (x₁ y₁ x₂ y₂ : K) : K :=
  ((y₂ - y₁) / (x₂ - x₁)) ^ 2 - x₁ - x₂

/-- Affine `x`-coordinate of `[2](x, y)` on `y^2 = x^3 + A*x + B` (`y ≠ 0`). -/
def swDblX (A x y : K) : K :=
  ((3 * x ^ 2 + A) / (2 * y)) ^ 2 - 2 * x

/-- Semaev's 2nd summation polynomial `S₂(x₁, x₂) = x₁ - x₂`. -/
def semaev2 (x₁ x₂ : K) : K := x₁ - x₂

/-- Semaev's 3rd summation polynomial `S₃(A, B; x₁, x₂, x₃)` for `y^2 = x^3 + A*x + B`. -/
def semaev3 (A B x₁ x₂ x₃ : K) : K :=
  (x₁ - x₂) ^ 2 * x₃ ^ 2
  - 2 * ((x₁ + x₂) * (x₁ * x₂ + A) + 2 * B) * x₃
  + (x₁ * x₂ - A) ^ 2 - 4 * B * (x₁ + x₂)

/-- `S₂(x₁, x₂) = 0 ↔ x₁ = x₂`. -/
theorem semaev2_eq_zero_iff (x₁ x₂ : K) : semaev2 x₁ x₂ = 0 ↔ x₁ = x₂ :=
  sub_eq_zero

/-- **Elementary-Symmetric Representation of Semaev `S₃`:**
`S₃(A, B; x₁, x₂, x₃) = (e₂ - A)^2 - 4 * (e₃ + B) * e₁`. -/
theorem semaev3_eq_symm (A B x₁ x₂ x₃ : K) :
    semaev3 A B x₁ x₂ x₃ =
      (x₁ * x₂ + x₂ * x₃ + x₃ * x₁ - A) ^ 2 - 4 * (x₁ * x₂ * x₃ + B) * (x₁ + x₂ + x₃) := by
  unfold semaev3
  ring

/-- Complete `S₃` permutation symmetry of `semaev3`. -/
theorem semaev3_symm_12 (A B x₁ x₂ x₃ : K) :
    semaev3 A B x₁ x₂ x₃ = semaev3 A B x₂ x₁ x₃ := by
  rw [semaev3_eq_symm, semaev3_eq_symm]; ring

theorem semaev3_symm_23 (A B x₁ x₂ x₃ : K) :
    semaev3 A B x₁ x₂ x₃ = semaev3 A B x₁ x₃ x₂ := by
  rw [semaev3_eq_symm, semaev3_eq_symm]; ring

theorem semaev3_symm_13 (A B x₁ x₂ x₃ : K) :
    semaev3 A B x₁ x₂ x₃ = semaev3 A B x₃ x₂ x₁ := by
  rw [semaev3_eq_symm, semaev3_eq_symm]; ring

theorem semaev3_cyclic (A B x₁ x₂ x₃ : K) :
    semaev3 A B x₁ x₂ x₃ = semaev3 A B x₂ x₃ x₁ := by
  rw [semaev3_eq_symm, semaev3_eq_symm]; ring

/-- **Collinearity Characterization (`semaev3_of_collinear`):**
If `x₁, x₂, x₃` are the three roots (by Vieta's relations) of the intersection of line
`y = λ*x + μ` with `y^2 = x^3 + A*x + B` (`e₁ = λ^2`, `e₂ = A - 2*λ*μ`, `e₃ = μ^2 - B`),
then `S₃(A, B; x₁, x₂, x₃) = 0`. -/
theorem semaev3_of_collinear {A B x₁ x₂ x₃ lam mu : K}
    (he₁ : x₁ + x₂ + x₃ = lam ^ 2)
    (he₂ : x₁ * x₂ + x₂ * x₃ + x₃ * x₁ = A - 2 * lam * mu)
    (he₃ : x₁ * x₂ * x₃ = mu ^ 2 - B) :
    semaev3 A B x₁ x₂ x₃ = 0 := by
  rw [semaev3_eq_symm, he₁, he₂, he₃]
  ring

/-- **Exact Factorization of Semaev `S₃` Into `x(P₁ + P₂)` and `x(P₁ - P₂)`:**
For any two affine points `(x₁, y₁), (x₂, y₂)` on `y^2 = x^3 + A*x + B` with `x₁ ≠ x₂`,
`S₃(A, B; x₁, x₂, x₃) = (x₁ - x₂)^2 * (x₃ - x(P₁ + P₂)) * (x₃ - x(P₁ - P₂))`. -/
theorem semaev3_factor_add_sub {A B x₁ y₁ x₂ y₂ : K} (x₃ : K)
    (hne : x₁ ≠ x₂) (hP₁ : OnSW A B x₁ y₁) (hP₂ : OnSW A B x₂ y₂) :
    semaev3 A B x₁ x₂ x₃ =
      (x₁ - x₂) ^ 2 * (x₃ - swAddX x₁ y₁ x₂ y₂) * (x₃ - swAddX x₁ y₁ x₂ (-y₂)) := by
  have hd : x₂ - x₁ ≠ 0 := sub_ne_zero.mpr hne.symm
  have hd' : x₁ - x₂ ≠ 0 := sub_ne_zero.mpr hne
  have hsum : swAddX x₁ y₁ x₂ y₂ + swAddX x₁ y₁ x₂ (-y₂) =
      2 * (y₁ ^ 2 + y₂ ^ 2) / (x₂ - x₁) ^ 2 - 2 * (x₁ + x₂) := by
    unfold swAddX; field_simp [hd]; ring
  have hprod : swAddX x₁ y₁ x₂ y₂ * swAddX x₁ y₁ x₂ (-y₂) =
      (((y₁ ^ 2 + y₂ ^ 2) - (x₁ + x₂) * (x₂ - x₁) ^ 2) ^ 2 - 4 * y₁ ^ 2 * y₂ ^ 2) /
        (x₂ - x₁) ^ 4 := by
    unfold swAddX; field_simp [hd]; ring
  have hexp : (x₁ - x₂) ^ 2 * (x₃ - swAddX x₁ y₁ x₂ y₂) * (x₃ - swAddX x₁ y₁ x₂ (-y₂)) =
      (x₁ - x₂) ^ 2 * (x₃ ^ 2 - (swAddX x₁ y₁ x₂ y₂ + swAddX x₁ y₁ x₂ (-y₂)) * x₃
        + swAddX x₁ y₁ x₂ y₂ * swAddX x₁ y₁ x₂ (-y₂)) := by
    ring
  rw [hexp, hsum, hprod]
  unfold OnSW at hP₁ hP₂
  rw [hP₁, hP₂]
  unfold semaev3
  field_simp [hd, hd']
  ring

/-- **Fundamental Characterization of `S₃ = 0` (`semaev3_eq_zero_iff`):**
For `(x₁, y₁), (x₂, y₂) ∈ E` with `x₁ ≠ x₂`,
`S₃(A, B; x₁, x₂, x₃) = 0 ↔ x₃ = x(P₁ + P₂) ∨ x₃ = x(P₁ - P₂)`. -/
theorem semaev3_eq_zero_iff {A B x₁ y₁ x₂ y₂ : K} (x₃ : K)
    (hne : x₁ ≠ x₂) (hP₁ : OnSW A B x₁ y₁) (hP₂ : OnSW A B x₂ y₂) :
    semaev3 A B x₁ x₂ x₃ = 0 ↔ x₃ = swAddX x₁ y₁ x₂ y₂ ∨ x₃ = swAddX x₁ y₁ x₂ (-y₂) := by
  rw [semaev3_factor_add_sub x₃ hne hP₁ hP₂]
  have hd2 : (x₁ - x₂) ^ 2 ≠ 0 := pow_ne_zero 2 (sub_ne_zero.mpr hne)
  rw [mul_eq_zero, mul_eq_zero]
  simp only [hd2, false_or, sub_eq_zero]

/-- **Diagonal Specialization (`semaev3_diag_eq_dbl`):**
For any `(x, y) ∈ E` with `y ≠ 0` and `(2 : K) ≠ 0`,
`S₃(A, B; x, x, x₃) = -4 * y^2 * (x₃ - x([2]P))`. -/
theorem semaev3_diag_eq_dbl {A B x y : K} (x₃ : K)
    (h2 : (2 : K) ≠ 0) (hy : y ≠ 0) (hP : OnSW A B x y) :
    semaev3 A B x x x₃ = -4 * y ^ 2 * (x₃ - swDblX A x y) := by
  have h4 : (4 : K) ≠ 0 := by
    have : (4 : K) = 2 * 2 := by norm_num
    rw [this]; exact mul_ne_zero h2 h2
  have h2y : 2 * y ≠ 0 := mul_ne_zero h2 hy
  have h4y2 : 4 * y ^ 2 ≠ 0 := mul_ne_zero h4 (pow_ne_zero 2 hy)
  have hmul : -4 * y ^ 2 * (x₃ - swDblX A x y) =
      -4 * y ^ 2 * x₃ + (3 * x ^ 2 + A) ^ 2 - 8 * x * y ^ 2 := by
    unfold swDblX
    have hsq : -4 * y ^ 2 * -(((3 * x ^ 2 + A) / (2 * y)) ^ 2) = (3 * x ^ 2 + A) ^ 2 := by
      have hden : (2 * y) ^ 2 = 4 * y ^ 2 := by ring
      rw [div_pow, hden]
      calc
        -4 * y ^ 2 * -((3 * x ^ 2 + A) ^ 2 / (4 * y ^ 2))
            = (3 * x ^ 2 + A) ^ 2 / (4 * y ^ 2) * (4 * y ^ 2) := by ring
        _ = (3 * x ^ 2 + A) ^ 2 := div_mul_cancel₀ _ h4y2
    calc
      -4 * y ^ 2 * (x₃ - (((3 * x ^ 2 + A) / (2 * y)) ^ 2 - 2 * x))
          = -4 * y ^ 2 * x₃ + (-4 * y ^ 2 * -(((3 * x ^ 2 + A) / (2 * y)) ^ 2)) - 8 * x * y ^ 2 := by ring
      _ = -4 * y ^ 2 * x₃ + (3 * x ^ 2 + A) ^ 2 - 8 * x * y ^ 2 := by rw [hsq]
  rw [hmul]
  unfold OnSW at hP
  rw [hP]
  unfold semaev3
  ring

/-- On the diagonal `x₁ = x₂ = x` (`y ≠ 0`, `2 ≠ 0`), `S₃(A, B; x, x, x₃) = 0 ↔ x₃ = x([2]P)`. -/
theorem semaev3_diag_eq_zero_iff {A B x y : K} (x₃ : K)
    (h2 : (2 : K) ≠ 0) (hy : y ≠ 0) (hP : OnSW A B x y) :
    semaev3 A B x x x₃ = 0 ↔ x₃ = swDblX A x y := by
  rw [semaev3_diag_eq_dbl x₃ h2 hy hP]
  have hm4 : (-4 : K) ≠ 0 := by
    have : (-4 : K) = -(2 * 2) := by norm_num
    rw [this]; exact neg_ne_zero.mpr (mul_ne_zero h2 h2)
  have hne : -4 * y ^ 2 ≠ 0 := mul_ne_zero hm4 (pow_ne_zero 2 hy)
  rw [mul_eq_zero]
  simp only [hne, false_or, sub_eq_zero]

/-- **2-Torsion Double-Root Specialization:**
When `T = (r, 0) ∈ E` and `P₂ = (x₂, y₂) ∈ E` (`r ≠ x₂`), `S₃(A, B; r, x₂, x₃)` is the
perfect square `(r - x₂)^2 * (x₃ - x(T + P₂))^2`. -/
theorem semaev3_at_two_torsion {A B r x₂ y₂ : K} (x₃ : K)
    (hne : r ≠ x₂) (hT : OnSW A B r 0) (hP₂ : OnSW A B x₂ y₂) :
    semaev3 A B r x₂ x₃ = (r - x₂) ^ 2 * (x₃ - swAddX r 0 x₂ y₂) ^ 2 := by
  rw [semaev3_factor_add_sub x₃ hne hT hP₂]
  have heq : swAddX r 0 x₂ (-y₂) = swAddX r 0 x₂ y₂ := by
    unfold swAddX
    have : (-y₂ - 0) / (x₂ - r) = -((y₂ - 0) / (x₂ - r)) := by ring
    rw [this, neg_sq]
  rw [heq]
  ring

end Semaev3Core

/-! ## Section 2: Exact Resultant Construction of Semaev `S₄` -/

section Semaev4Resultant

variable {K : Type*} [Field K]

/-- Sylvester resultant of two quadratic polynomials `a₁*X^2 + b₁*X + c₁` and `a₂*X^2 + b₂*X + c₂`. -/
def quadRes (a₁ b₁ c₁ a₂ b₂ c₂ : K) : K :=
  (a₁ * c₂ - a₂ * c₁) ^ 2 - (a₁ * b₂ - a₂ * b₁) * (b₁ * c₂ - b₂ * c₁)

/-- **Common-Root Vanishing of the Quadratic Sylvester Resultant:**
If `X` is a common root of `a₁*X^2 + b₁*X + c₁ = 0` and `a₂*X^2 + b₂*X + c₂ = 0`, then
`quadRes a₁ b₁ c₁ a₂ b₂ c₂ = 0`. -/
theorem quadRes_eq_zero_of_common_root {a₁ b₁ c₁ a₂ b₂ c₂ X : K}
    (h1 : a₁ * X ^ 2 + b₁ * X + c₁ = 0) (h2 : a₂ * X ^ 2 + b₂ * X + c₂ = 0) :
    quadRes a₁ b₁ c₁ a₂ b₂ c₂ = 0 := by
  unfold quadRes
  have hc1 : c₁ = -(a₁ * X ^ 2 + b₁ * X) := by linear_combination h1
  have hc2 : c₂ = -(a₂ * X ^ 2 + b₂ * X) := by linear_combination h2
  rw [hc1, hc2]
  ring

/-- Coefficient `a` of `X^2` in `semaev3 A B x₁ x₂ X`. -/
def s3A (x₁ x₂ : K) : K := (x₁ - x₂) ^ 2

/-- Coefficient `b` of `X` in `semaev3 A B x₁ x₂ X`. -/
def s3B (A B x₁ x₂ : K) : K := -2 * ((x₁ + x₂) * (x₁ * x₂ + A) + 2 * B)

/-- Constant term `c` of `semaev3 A B x₁ x₂ X`. -/
def s3C (A B x₁ x₂ : K) : K := (x₁ * x₂ - A) ^ 2 - 4 * B * (x₁ + x₂)

theorem semaev3_as_quad (A B x₁ x₂ X : K) :
    semaev3 A B x₁ x₂ X = s3A x₁ x₂ * X ^ 2 + s3B A B x₁ x₂ * X + s3C A B x₁ x₂ := by
  unfold semaev3 s3A s3B s3C
  ring

/-- Semaev's 4th summation polynomial `S₄(A, B; x₁, x₂, x₃, x₄) = Res_X(S₃(x₁, x₂, X), S₃(x₃, x₄, X))`. -/
def semaev4 (A B x₁ x₂ x₃ x₄ : K) : K :=
  quadRes (s3A x₁ x₂) (s3B A B x₁ x₂) (s3C A B x₁ x₂)
          (s3A x₃ x₄) (s3B A B x₃ x₄) (s3C A B x₃ x₄)

/-- Symmetry of `semaev4` under swapping pairs `(x₁, x₂) ↔ (x₃, x₄)`. -/
theorem semaev4_symm_pairs (A B x₁ x₂ x₃ x₄ : K) :
    semaev4 A B x₁ x₂ x₃ x₄ = semaev4 A B x₃ x₄ x₁ x₂ := by
  unfold semaev4 quadRes
  ring

/-- **Resultant Vanishing of `S₄`:**
If there exists an intermediate abscissa `X` with `S₃(A, B; x₁, x₂, X) = 0` and
`S₃(A, B; x₃, x₄, X) = 0`, then `S₄(A, B; x₁, x₂, x₃, x₄) = 0`. -/
theorem semaev4_eq_zero_of_common_x {A B x₁ x₂ x₃ x₄ X : K}
    (h1 : semaev3 A B x₁ x₂ X = 0) (h2 : semaev3 A B x₃ x₄ X = 0) :
    semaev4 A B x₁ x₂ x₃ x₄ = 0 := by
  rw [semaev3_as_quad] at h1 h2
  exact quadRes_eq_zero_of_common_root h1 h2

/-- **4-Term Elliptic-Curve Sum Vanishing of `S₄`:**
For four points `P₁, P₂, P₃, P₄ ∈ E` (`x₁ ≠ x₂`, `x₃ ≠ x₄`), if `x(P₁ + P₂) = x(P₃ + P₄)`
(i.e. `P₁ + P₂ = ±(P₃ + P₄)`), then `S₄(A, B; x₁, x₂, x₃, x₄) = 0`. -/
theorem semaev4_eq_zero_of_four_sum {A B x₁ y₁ x₂ y₂ x₃ y₃ x₄ y₄ : K}
    (h12 : x₁ ≠ x₂) (h34 : x₃ ≠ x₄)
    (hP₁ : OnSW A B x₁ y₁) (hP₂ : OnSW A B x₂ y₂)
    (hP₃ : OnSW A B x₃ y₃) (hP₄ : OnSW A B x₄ y₄)
    (hsum : swAddX x₁ y₁ x₂ y₂ = swAddX x₃ y₃ x₄ y₄) :
    semaev4 A B x₁ x₂ x₃ x₄ = 0 := by
  set X := swAddX x₁ y₁ x₂ y₂
  have h1 : semaev3 A B x₁ x₂ X = 0 :=
    (semaev3_eq_zero_iff X h12 hP₁ hP₂).mpr (Or.inl rfl)
  have h2 : semaev3 A B x₃ x₄ X = 0 :=
    (semaev3_eq_zero_iff X h34 hP₃ hP₄).mpr (Or.inl hsum)
  exact semaev4_eq_zero_of_common_x h1 h2

end Semaev4Resultant

/-! ## Section 3: CM Automorphism Symmetries (`j = 0` and `j = 1728` `G₄`-Compression) -/

section CMSymmetries

variable {K : Type*} [Field K]

/-- **`j = 0` (`G₆`) Equivariance of Semaev `S₃`:**
For any curve `y^2 = x^3 + B` and cube root of unity `ω` (`ω^3 = 1`),
`S₃(0, B; ω*x₁, ω*x₂, ω*x₃) = ω * S₃(0, B; x₁, x₂, x₃)`. -/
theorem semaev3_j0_omega_equivariant {B ω : K} (hω : ω ^ 3 = 1) (x₁ x₂ x₃ : K) :
    semaev3 0 B (ω * x₁) (ω * x₂) (ω * x₃) = ω * semaev3 0 B x₁ x₂ x₃ := by
  rw [semaev3_eq_symm, semaev3_eq_symm]
  calc
    (ω * x₁ * (ω * x₂) + ω * x₂ * (ω * x₃) + ω * x₃ * (ω * x₁) - 0) ^ 2 -
        4 * (ω * x₁ * (ω * x₂) * (ω * x₃) + B) * (ω * x₁ + ω * x₂ + ω * x₃)
        = ω * ω ^ 3 * (x₁ * x₂ + x₂ * x₃ + x₃ * x₁) ^ 2
          - 4 * ω * (ω ^ 3 * (x₁ * x₂ * x₃) + B) * (x₁ + x₂ + x₃) := by ring
    _ = ω * ((x₁ * x₂ + x₂ * x₃ + x₃ * x₁ - 0) ^ 2 - 4 * (x₁ * x₂ * x₃ + B) * (x₁ + x₂ + x₃)) := by
          rw [hω]; ring

/-- **`j = 1728` Sign Invariance of Semaev `S₃`:**
On `y^2 = x^3 + A*x`, `S₃(A, 0; -x₁, -x₂, -x₃) = S₃(A, 0; x₁, x₂, x₃)`. -/
theorem semaev3_j1728_neg_invariant (A x₁ x₂ x₃ : K) :
    semaev3 A 0 (-x₁) (-x₂) (-x₃) = semaev3 A 0 x₁ x₂ x₃ := by
  rw [semaev3_eq_symm, semaev3_eq_symm]
  ring

/-- Explicit `G₄`-compressed Semaev `S₃` polynomial on `j = 1728` curves `y^2 = x^3 + A*x`
in squared coordinates `vᵢ = xᵢ^2`. -/
def semaev3G4 (A v₁ v₂ v₃ : K) : K :=
  let m0 := (v₁ * v₃ + v₂ * v₃ + v₁ * v₂ + A ^ 2) ^ 2 + 4 * v₁ * v₂ * (v₃ + A) ^ 2
            - 4 * (v₁ + v₂) * (v₁ * v₂ + A ^ 2) * v₃ - 16 * A * v₁ * v₂ * v₃
  let m1 := -4 * (v₁ * v₃ + v₂ * v₃ + v₁ * v₂ + A ^ 2) * (v₃ + A)
            - 8 * (v₁ * v₂ + A ^ 2) * v₃ - 8 * A * (v₁ + v₂) * v₃
  m0 ^ 2 - m1 ^ 2 * v₁ * v₂

/-- **Exact `j = 1728` `G₄`-Compression Theorem (`semaev3_j1728_G4_compressed`):**
The 4-sign orbit product over `{±1}^2` collapses identically into `semaev3G4 A (x₁^2) (x₂^2) (x₃^2)`. -/
theorem semaev3_j1728_G4_compressed (A x₁ x₂ x₃ : K) :
    semaev3 A 0 x₁ x₂ x₃ * semaev3 A 0 x₁ x₂ (-x₃) *
      semaev3 A 0 x₁ (-x₂) x₃ * semaev3 A 0 x₁ (-x₂) (-x₃) =
    semaev3G4 A (x₁ ^ 2) (x₂ ^ 2) (x₃ ^ 2) := by
  set v₁ := x₁ ^ 2
  set v₂ := x₂ ^ 2
  set v₃ := x₃ ^ 2
  set m0 := (v₁ * v₃ + v₂ * v₃ + v₁ * v₂ + A ^ 2) ^ 2 + 4 * v₁ * v₂ * (v₃ + A) ^ 2
            - 4 * (v₁ + v₂) * (v₁ * v₂ + A ^ 2) * v₃ - 16 * A * v₁ * v₂ * v₃
  set m1 := -4 * (v₁ * v₃ + v₂ * v₃ + v₁ * v₂ + A ^ 2) * (v₃ + A)
            - 8 * (v₁ * v₂ + A ^ 2) * v₃ - 8 * A * (v₁ + v₂) * v₃
  have hplus : semaev3 A 0 x₁ x₂ x₃ * semaev3 A 0 x₁ x₂ (-x₃) = m0 + m1 * (x₁ * x₂) := by
    unfold semaev3
    simp only [m0, m1, v₁, v₂, v₃]
    ring
  have hminus : semaev3 A 0 x₁ (-x₂) x₃ * semaev3 A 0 x₁ (-x₂) (-x₃) = m0 - m1 * (x₁ * x₂) := by
    unfold semaev3
    simp only [m0, m1, v₁, v₂, v₃]
    ring
  have hprod : semaev3 A 0 x₁ x₂ x₃ * semaev3 A 0 x₁ x₂ (-x₃) *
      semaev3 A 0 x₁ (-x₂) x₃ * semaev3 A 0 x₁ (-x₂) (-x₃) =
      (semaev3 A 0 x₁ x₂ x₃ * semaev3 A 0 x₁ x₂ (-x₃)) *
      (semaev3 A 0 x₁ (-x₂) x₃ * semaev3 A 0 x₁ (-x₂) (-x₃)) := by ring
  rw [hprod, hplus, hminus]
  unfold semaev3G4
  simp only [m0, m1, v₁, v₂, v₃]
  ring

/-- Complete symmetry of `semaev3G4` in `(v₁, v₂, v₃)`. -/
theorem semaev3_j1728_G4_symm_12 (A v₁ v₂ v₃ : K) :
    semaev3G4 A v₁ v₂ v₃ = semaev3G4 A v₂ v₁ v₃ := by
  unfold semaev3G4
  ring

theorem semaev3_j1728_G4_symm_23 (A v₁ v₂ v₃ : K) :
    semaev3G4 A v₁ v₂ v₃ = semaev3G4 A v₁ v₃ v₂ := by
  unfold semaev3G4
  ring

end CMSymmetries

/-! ## Section 4: Exact Univariate Polynomial Degree of `S₃` in `x₃` -/

section UnivariateDegree

variable {K : Type*} [Field K]

/-- Univariate polynomial `S₃(A, B; x₁, x₂, X) ∈ K[X]`. -/
noncomputable def semaev3Poly (A B x₁ x₂ : K) : Polynomial K :=
  C (s3A x₁ x₂) * X ^ 2 + C (s3B A B x₁ x₂) * X + C (s3C A B x₁ x₂)

/-- Evaluation of `semaev3Poly` recovers `semaev3`. -/
theorem semaev3Poly_eval (A B x₁ x₂ x₃ : K) :
    (semaev3Poly A B x₁ x₂).eval x₃ = semaev3 A B x₁ x₂ x₃ := by
  rw [semaev3_as_quad]
  unfold semaev3Poly
  simp [eval_add, eval_mul, eval_C, eval_X, eval_pow]

/-- Exact degree `2` of `semaev3Poly` whenever `x₁ ≠ x₂`. -/
theorem semaev3Poly_natDegree_ne {A B x₁ x₂ : K} (hne : x₁ ≠ x₂) :
    (semaev3Poly A B x₁ x₂).natDegree = 2 ∧
    (semaev3Poly A B x₁ x₂).leadingCoeff = (x₁ - x₂) ^ 2 := by
  have hlead : s3A x₁ x₂ ≠ 0 := pow_ne_zero 2 (sub_ne_zero.mpr hne)
  have hle : (semaev3Poly A B x₁ x₂).natDegree ≤ 2 := by
    unfold semaev3Poly
    refine le_trans (natDegree_add_le _ _) (max_le ?_ (by rw [natDegree_C]; exact Nat.zero_le _))
    refine le_trans (natDegree_add_le _ _) (max_le ?_ ?_)
    · exact le_trans natDegree_mul_le (by simp [natDegree_C, natDegree_X_pow])
    · exact le_trans natDegree_mul_le (by simp [natDegree_C, natDegree_X])
  have hc2 : (semaev3Poly A B x₁ x₂).coeff 2 = s3A x₁ x₂ := by
    unfold semaev3Poly
    simp only [coeff_add, coeff_C_mul, coeff_X_pow, coeff_X, coeff_C]
    norm_num
  have hge : 2 ≤ (semaev3Poly A B x₁ x₂).natDegree :=
    le_natDegree_of_ne_zero (by rw [hc2]; exact hlead)
  have hdeg : (semaev3Poly A B x₁ x₂).natDegree = 2 := le_antisymm hle hge
  refine ⟨hdeg, ?_⟩
  rw [leadingCoeff, hdeg, hc2]
  rfl

/-- Exact degree `1` of `semaev3Poly` on the diagonal `x₁ = x₂ = x` when `x^3 + A*x + B ≠ 0`
and `(2 : K) ≠ 0`. -/
theorem semaev3Poly_natDegree_diag {A B x : K} (h2 : (2 : K) ≠ 0)
    (hns : x ^ 3 + A * x + B ≠ 0) :
    (semaev3Poly A B x x).natDegree = 1 ∧
    (semaev3Poly A B x x).leadingCoeff = -4 * (x ^ 3 + A * x + B) := by
  have hsA : s3A x x = 0 := by unfold s3A; ring
  have hsB : s3B A B x x = -4 * (x ^ 3 + A * x + B) := by unfold s3B; ring
  have hm4 : (-4 : K) ≠ 0 := by
    have : (-4 : K) = -(2 * 2) := by norm_num
    rw [this]; exact neg_ne_zero.mpr (mul_ne_zero h2 h2)
  have hlead : s3B A B x x ≠ 0 := by
    rw [hsB]; exact mul_ne_zero hm4 hns
  have hsimp : semaev3Poly A B x x = C (s3B A B x x) * X + C (s3C A B x x) := by
    unfold semaev3Poly
    rw [hsA, map_zero, zero_mul, zero_add]
  have hle : (semaev3Poly A B x x).natDegree ≤ 1 := by
    rw [hsimp]
    refine le_trans (natDegree_add_le _ _) (max_le ?_ (by rw [natDegree_C]; exact Nat.zero_le _))
    exact le_trans natDegree_mul_le (by simp [natDegree_C, natDegree_X])
  have hc1 : (semaev3Poly A B x x).coeff 1 = s3B A B x x := by
    rw [hsimp]
    simp only [coeff_add, coeff_C_mul, coeff_X, coeff_C]
    norm_num
  have hge : 1 ≤ (semaev3Poly A B x x).natDegree :=
    le_natDegree_of_ne_zero (by rw [hc1]; exact hlead)
  have hdeg : (semaev3Poly A B x x).natDegree = 1 := le_antisymm hle hge
  refine ⟨hdeg, ?_⟩
  rw [leadingCoeff, hdeg, hc1, hsB]

end UnivariateDegree

end SemaevSummation
