import Mathlib

/-!
# Semaev Summation Polynomial Symmetry, Elliptic Soundness, Recursive Degree Blowup, and Prime-Field Index-Calculus Balance Barrier

Standalone Lean 4 formalization (`T-1175`, Direction `D-03`) proving the exact algebraic and
complexity-theoretic foundations of Semaev summation polynomials and prime-field index-calculus
barriers for short Weierstrass elliptic curves `E : y^2 = x^3 + a*x + b`:

1. **Explicit Semaev polynomials `f₂`, `f₃`, `f₄` and full `S₃` symmetry**:
   Over any commutative ring `R`, `f₃(X₁, X₂, X₃)` is invariant under all `6` permutations of `S₃`,
   satisfies the exact quadratic discriminant identity
   `B^2 - 4*A*C = 16 * (X₁^3 + a*X₁ + b) * (X₂^3 + a*X₂ + b)`,
   and yields the exact duplication polynomial on the diagonal `X₁ = X₂`.
2. **Exact elliptic-curve soundness and completeness over any field `K`**:
   - For distinct abscissae `x₁ ≠ x₂`, `f₃(x₁, x₂, x₃) = (x₁ - x₂)^2 * (x₃ - x₊) * (x₃ - x₋)`,
     hence `f₃(x₁, x₂, x₃) = 0 ↔ x₃ = x(P₁ + P₂) ∨ x₃ = x(P₁ - P₂)`.
   - For point doubling (`2*y₁ ≠ 0`), `f₃(x₁, x₁, x₃) = 0 ↔ x₃ = x([2]P₁)`.
   - For smooth 2-torsion (`y₁ = 0`), `f₃(x₁, x₁, x₃) = (3*x₁^2 + a)^2 ≠ 0` (reflecting `[2]P₁ = O`).
   - Exact Sylvester resultant `f₄ = Res_u(f₃(x₁, x₂, u), f₃(x₃, x₄, u))` soundness:
     any bridge abscissa `u` with `f₃(x₁, x₂, u) = 0` and `f₃(x₃, x₄, u) = 0` forces `f₄(x₁, x₂, x₃, x₄) = 0`.
3. **Recursive Semaev degree blowup & Bézout bound**:
   From `d(2) = 1`, `d(m+1) = 2*d(m)`, we prove `d(m) = 2^(m-2)`, total degree `m * 2^(m-2)`,
   and Bézout product `d(m)^m = 2^(m*(m-2))` with super-exponential step ratio `2^(2*m - 1)`.
4. **Prime-field factor-base hit counting & index-calculus work-balance barriers**:
   - Exact ordered `m`-sum image cardinality bound `≤ B^m` and unordered bound `C(B+m-1, m) * m! ≤ (B+m)^m`.
   - Exact work-balance lower bounds via weighted AM-GM:
     - Collecting `B` relations with `m = 2` (`W_collect * B ≥ N * C`, `W_LA = B^2`) forces
       `4 * W^3 ≥ 27 * (N * C)^2` (`Ω(N^(2/3))`, strictly worse than `√N`).
     - Collecting `B` relations with `m = 3` (`W_collect * B^2 ≥ N * C`, `W_LA = B^2`) forces
       `W^2 ≥ 4 * N * C`, i.e., `W ≥ 2 * √(N * C)` (still `Ω(√N)` for any `C ≥ 1`!).
     - For general `m ≥ 2`, `4 * (m - 1)^(m - 1) * W^(m + 1) ≥ (m + 1)^(m + 1) * (N * C)^2`
       (and for single-relation / `O(1)`-relation balance `W_collect * B^m ≥ N * C`,
       `4 * m^m * W^(m + 2) ≥ (m + 2)^(m + 2) * (N * C)^2`).
-/

namespace SemaevIndexCalculusBarrier

open scoped BigOperators

/-! ## Section 1: Explicit Semaev Polynomials `f₂`, `f₃` and Full `S₃` Symmetry -/

section RingAlgebra

variable {R : Type*} [CommRing R]

/-- The 2nd Semaev summation polynomial `f₂(x₁, x₂) = x₁ - x₂`. -/
def semaev2 (x₁ x₂ : R) : R := x₁ - x₂

/-- The 3rd Semaev summation polynomial for `y^2 = x^3 + a*x + b`. -/
def semaev3 (a b x₁ x₂ x₃ : R) : R :=
  (x₁ - x₂) ^ 2 * x₃ ^ 2
    - 2 * ((x₁ + x₂) * (x₁ * x₂ + a) + 2 * b) * x₃
    + ((x₁ * x₂ - a) ^ 2 - 4 * b * (x₁ + x₂))

/-- Quadratic coefficients of `semaev3 a b x₁ x₂ x₃` viewed as a quadratic in `x₃`. -/
def semaev3A (x₁ x₂ : R) : R := (x₁ - x₂) ^ 2
def semaev3B (a b x₁ x₂ : R) : R := -2 * ((x₁ + x₂) * (x₁ * x₂ + a) + 2 * b)
def semaev3C (a b x₁ x₂ : R) : R := (x₁ * x₂ - a) ^ 2 - 4 * b * (x₁ + x₂)

theorem semaev2_antisymm (x₁ x₂ : R) : semaev2 x₂ x₁ = -semaev2 x₁ x₂ := by
  unfold semaev2; ring

theorem semaev2_eq_zero_iff (x₁ x₂ : R) : semaev2 x₁ x₂ = 0 ↔ x₁ = x₂ := by
  unfold semaev2; exact sub_eq_zero

theorem semaev3_as_quadratic (a b x₁ x₂ x₃ : R) :
    semaev3 a b x₁ x₂ x₃ =
      semaev3A x₁ x₂ * x₃ ^ 2 + semaev3B a b x₁ x₂ * x₃ + semaev3C a b x₁ x₂ := by
  unfold semaev3 semaev3A semaev3B semaev3C; ring

theorem semaev3_swap12 (a b x₁ x₂ x₃ : R) :
    semaev3 a b x₂ x₁ x₃ = semaev3 a b x₁ x₂ x₃ := by
  unfold semaev3; ring

theorem semaev3_swap23 (a b x₁ x₂ x₃ : R) :
    semaev3 a b x₁ x₃ x₂ = semaev3 a b x₁ x₂ x₃ := by
  unfold semaev3; ring

theorem semaev3_swap13 (a b x₁ x₂ x₃ : R) :
    semaev3 a b x₃ x₂ x₁ = semaev3 a b x₁ x₂ x₃ := by
  unfold semaev3; ring

theorem semaev3_cycle (a b x₁ x₂ x₃ : R) :
    semaev3 a b x₂ x₃ x₁ = semaev3 a b x₁ x₂ x₃ := by
  unfold semaev3; ring

/-- Full `S₃` permutation invariance of `semaev3`. -/
theorem semaev3_perm (a b : R) (x : Fin 3 → R) (σ : Equiv.Perm (Fin 3)) :
    semaev3 a b (x (σ 0)) (x (σ 1)) (x (σ 2)) = semaev3 a b (x 0) (x 1) (x 2) := by
  have h01 : σ 0 ≠ σ 1 := fun h => by have := σ.injective h; omega
  have h02 : σ 0 ≠ σ 2 := fun h => by have := σ.injective h; omega
  have h12 : σ 1 ≠ σ 2 := fun h => by have := σ.injective h; omega
  generalize σ 0 = i0 at h01 h02 ⊢
  generalize σ 1 = i1 at h01 h12 ⊢
  generalize σ 2 = i2 at h02 h12 ⊢
  fin_cases i0 <;> fin_cases i1 <;> fin_cases i2
  all_goals try contradiction
  all_goals simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk]
  all_goals try rfl
  all_goals (unfold semaev3; ring)

/-- Exact discriminant identity of `semaev3` as a quadratic in `x₃`:
    `B^2 - 4*A*C = 16 * (x₁^3 + a*x₁ + b) * (x₂^3 + a*x₂ + b)`. -/
theorem semaev3_discriminant (a b x₁ x₂ : R) :
    semaev3B a b x₁ x₂ ^ 2 - 4 * semaev3A x₁ x₂ * semaev3C a b x₁ x₂ =
      16 * (x₁ ^ 3 + a * x₁ + b) * (x₂ ^ 3 + a * x₂ + b) := by
  unfold semaev3A semaev3B semaev3C; ring

/-- Exact specialization of `semaev3` on the diagonal `x₁ = x₂` (point doubling numerator). -/
theorem semaev3_diagonal (a b x x₃ : R) :
    semaev3 a b x x x₃ =
      -4 * (x ^ 3 + a * x + b) * x₃ + ((x ^ 2 - a) ^ 2 - 8 * b * x) := by
  unfold semaev3; ring

/-- At a 2-torsion abscissa `x^3 + a*x + b = 0`, `semaev3 a b x x x₃ = (3*x^2 + a)^2`. -/
theorem semaev3_diagonal_two_torsion (a b x x₃ : R) (h2 : x ^ 3 + a * x + b = 0) :
    semaev3 a b x x x₃ = (3 * x ^ 2 + a) ^ 2 := by
  rw [semaev3_diagonal, h2]
  have hb : b = -(x ^ 3 + a * x) := by linear_combination h2
  rw [hb]; ring

/-- Exact `4 × 4` Sylvester resultant of two quadratics `A₁*u^2 + B₁*u + C₁` and `A₂*u^2 + B₂*u + C₂`. -/
def sylvester22 (A₁ B₁ C₁ A₂ B₂ C₂ : R) : R :=
  (A₁ * C₂ - A₂ * C₁) ^ 2 - (A₁ * B₂ - A₂ * B₁) * (B₁ * C₂ - B₂ * C₁)

/-- Key algebraic identity: if `u` is a common root of two quadratics, their Sylvester resultant vanishes. -/
theorem sylvester22_eq_zero_of_common_root {A₁ B₁ C₁ A₂ B₂ C₂ u : R}
    (h₁ : A₁ * u ^ 2 + B₁ * u + C₁ = 0)
    (h₂ : A₂ * u ^ 2 + B₂ * u + C₂ = 0) :
    sylvester22 A₁ B₁ C₁ A₂ B₂ C₂ = 0 := by
  unfold sylvester22
  linear_combination
    (A₂ * (A₁ * B₂ - A₂ * B₁) * u + (A₁ * (B₂ * B₂ - A₂ * C₂) - A₂ * (B₁ * B₂ - A₂ * C₁))) * h₁
    + (-A₁ * (A₁ * B₂ - A₂ * B₁) * u + (-B₁ * (A₁ * B₂ - A₂ * B₁) + A₁ * (A₁ * C₂ - A₂ * C₁))) * h₂

/-- Explicit 4th Semaev summation polynomial `f₄(x₁, x₂, x₃, x₄)` via resultant elimination of the
    bridge variable `u` between `f₃(x₁, x₂, u)` and `f₃(x₃, x₄, u)`. -/
def semaev4 (a b x₁ x₂ x₃ x₄ : R) : R :=
  sylvester22
    (semaev3A x₁ x₂) (semaev3B a b x₁ x₂) (semaev3C a b x₁ x₂)
    (semaev3A x₃ x₄) (semaev3B a b x₃ x₄) (semaev3C a b x₃ x₄)

/-- Soundness of `f₄` via a bridge abscissa `u`: if `f₃(x₁, x₂, u) = 0` and `f₃(x₃, x₄, u) = 0`,
    then `f₄(x₁, x₂, x₃, x₄) = 0`. -/
theorem semaev4_eq_zero_of_bridge {a b x₁ x₂ x₃ x₄ u : R}
    (h₁ : semaev3 a b x₁ x₂ u = 0)
    (h₂ : semaev3 a b x₃ x₄ u = 0) :
    semaev4 a b x₁ x₂ x₃ x₄ = 0 := by
  unfold semaev4
  rw [semaev3_as_quadratic] at h₁ h₂
  exact sylvester22_eq_zero_of_common_root h₁ h₂

end RingAlgebra

/-! ## Section 2: Exact Elliptic-Curve Soundness and Completeness over Any Field `K` -/

section FieldSoundness

variable {K : Type*} [Field K]

/-- Exact factorization of `f₃(x₁, x₂, x₃)` over any field `K` for two curve points `(x₁, y₁)` and
    `(x₂, y₂)` with `x₁ ≠ x₂`: the roots in `x₃` are precisely `x(P₁ + P₂)` and `x(P₁ - P₂)`. -/
theorem semaev3_chord_factorization {a b x₁ y₁ x₂ y₂ x₃ : K}
    (hE₁ : y₁ ^ 2 = x₁ ^ 3 + a * x₁ + b)
    (hE₂ : y₂ ^ 2 = x₂ ^ 3 + a * x₂ + b)
    (hne : x₁ ≠ x₂) :
    let x_plus  := ((y₂ - y₁) / (x₂ - x₁)) ^ 2 - x₁ - x₂
    let x_minus := ((-y₂ - y₁) / (x₂ - x₁)) ^ 2 - x₁ - x₂
    semaev3 a b x₁ x₂ x₃ = (x₁ - x₂) ^ 2 * (x₃ - x_plus) * (x₃ - x_minus) := by
  intro x_plus x_minus
  have hsub : x₂ - x₁ ≠ 0 := sub_ne_zero.mpr (Ne.symm hne)
  have hsum : (x₁ - x₂) ^ 2 * (x_plus + x_minus) = -semaev3B a b x₁ x₂ := by
    have hsp : x_plus + x_minus =
        (2 * (y₁ ^ 2 + y₂ ^ 2) - 2 * (x₁ + x₂) * (x₂ - x₁) ^ 2) / (x₂ - x₁) ^ 2 := by
      dsimp only [x_plus, x_minus]
      field_simp [hsub]
      ring
    rw [hsp, hE₁, hE₂]
    unfold semaev3B
    field_simp [hsub]
    ring
  have hprod : (x₁ - x₂) ^ 2 * (x_plus * x_minus) = semaev3C a b x₁ x₂ := by
    dsimp only [x_plus, x_minus]
    unfold semaev3C
    have hmul_y : ((y₂ - y₁) ^ 2 - (x₁ + x₂) * (x₂ - x₁) ^ 2) *
        ((-y₂ - y₁) ^ 2 - (x₁ + x₂) * (x₂ - x₁) ^ 2) =
        (y₂ ^ 2 - y₁ ^ 2) ^ 2 - 2 * (y₁ ^ 2 + y₂ ^ 2) * (x₁ + x₂) * (x₂ - x₁) ^ 2
          + (x₁ + x₂) ^ 2 * (x₂ - x₁) ^ 4 := by ring
    have hnum : (y₂ ^ 2 - y₁ ^ 2) ^ 2 - 2 * (y₁ ^ 2 + y₂ ^ 2) * (x₁ + x₂) * (x₂ - x₁) ^ 2
        + (x₁ + x₂) ^ 2 * (x₂ - x₁) ^ 4 =
        ((x₁ * x₂ - a) ^ 2 - 4 * b * (x₁ + x₂)) * (x₂ - x₁) ^ 2 := by
      rw [hE₁, hE₂]; ring
    have h1 : x_plus = ((y₂ - y₁) ^ 2 - (x₁ + x₂) * (x₂ - x₁) ^ 2) / (x₂ - x₁) ^ 2 := by
      dsimp only [x_plus]; field_simp [hsub]; ring
    have h2 : x_minus = ((-y₂ - y₁) ^ 2 - (x₁ + x₂) * (x₂ - x₁) ^ 2) / (x₂ - x₁) ^ 2 := by
      dsimp only [x_minus]; field_simp [hsub]; ring
    calc (x₁ - x₂) ^ 2 * ((((y₂ - y₁) / (x₂ - x₁)) ^ 2 - x₁ - x₂) *
            (((-y₂ - y₁) / (x₂ - x₁)) ^ 2 - x₁ - x₂))
        = (x₁ - x₂) ^ 2 * ((((y₂ - y₁) ^ 2 - (x₁ + x₂) * (x₂ - x₁) ^ 2) / (x₂ - x₁) ^ 2) *
            (((-y₂ - y₁) ^ 2 - (x₁ + x₂) * (x₂ - x₁) ^ 2) / (x₂ - x₁) ^ 2)) := by
            rw [← h1, ← h2]
      _ = (((y₂ - y₁) ^ 2 - (x₁ + x₂) * (x₂ - x₁) ^ 2) *
            ((-y₂ - y₁) ^ 2 - (x₁ + x₂) * (x₂ - x₁) ^ 2)) / (x₂ - x₁) ^ 2 := by
            field_simp [hsub]; ring
      _ = ((x₁ * x₂ - a) ^ 2 - 4 * b * (x₁ + x₂)) * (x₂ - x₁) ^ 2 / (x₂ - x₁) ^ 2 := by
            rw [hmul_y, hnum]
      _ = (x₁ * x₂ - a) ^ 2 - 4 * b * (x₁ + x₂) := by
            field_simp [hsub]
  rw [semaev3_as_quadratic]
  unfold semaev3A
  linear_combination x₃ * hsum - hprod

/-- Soundness for elliptic chord addition `P₁ + P₂` (`x₁ ≠ x₂`). -/
theorem semaev3_eq_zero_of_chord_add {a b x₁ y₁ x₂ y₂ : K}
    (hE₁ : y₁ ^ 2 = x₁ ^ 3 + a * x₁ + b)
    (hE₂ : y₂ ^ 2 = x₂ ^ 3 + a * x₂ + b)
    (hne : x₁ ≠ x₂) :
    semaev3 a b x₁ x₂ (((y₂ - y₁) / (x₂ - x₁)) ^ 2 - x₁ - x₂) = 0 := by
  rw [semaev3_chord_factorization hE₁ hE₂ hne]
  ring

/-- Soundness for elliptic chord subtraction `P₁ - P₂` (`x₁ ≠ x₂`). -/
theorem semaev3_eq_zero_of_chord_sub {a b x₁ y₁ x₂ y₂ : K}
    (hE₁ : y₁ ^ 2 = x₁ ^ 3 + a * x₁ + b)
    (hE₂ : y₂ ^ 2 = x₂ ^ 3 + a * x₂ + b)
    (hne : x₁ ≠ x₂) :
    semaev3 a b x₁ x₂ (((-y₂ - y₁) / (x₂ - x₁)) ^ 2 - x₁ - x₂) = 0 := by
  rw [semaev3_chord_factorization hE₁ hE₂ hne]
  ring

/-- Exact soundness and completeness of `f₃(x₁, x₂, x₃) = 0` for `x₁ ≠ x₂`. -/
theorem semaev3_eq_zero_iff_chord {a b x₁ y₁ x₂ y₂ x₃ : K}
    (hE₁ : y₁ ^ 2 = x₁ ^ 3 + a * x₁ + b)
    (hE₂ : y₂ ^ 2 = x₂ ^ 3 + a * x₂ + b)
    (hne : x₁ ≠ x₂) :
    semaev3 a b x₁ x₂ x₃ = 0 ↔
      x₃ = ((y₂ - y₁) / (x₂ - x₁)) ^ 2 - x₁ - x₂ ∨
      x₃ = ((-y₂ - y₁) / (x₂ - x₁)) ^ 2 - x₁ - x₂ := by
  rw [semaev3_chord_factorization hE₁ hE₂ hne]
  have hsq : (x₁ - x₂) ^ 2 ≠ 0 := pow_ne_zero 2 (sub_ne_zero.mpr hne)
  simp [mul_eq_zero, hsq, sub_eq_zero]

/-- Exact factorization of `f₃(x₁, x₁, x₃)` for point doubling (`2*y₁ ≠ 0`). -/
theorem semaev3_double_factorization {a b x₁ y₁ x₃ : K}
    (hE₁ : y₁ ^ 2 = x₁ ^ 3 + a * x₁ + b)
    (h2y : 2 * y₁ ≠ 0) :
    let x_dbl := ((3 * x₁ ^ 2 + a) / (2 * y₁)) ^ 2 - 2 * x₁
    semaev3 a b x₁ x₁ x₃ = -4 * y₁ ^ 2 * (x₃ - x_dbl) := by
  intro x_dbl
  have h2 : (2 : K) ≠ 0 := left_ne_zero_of_mul h2y
  have hy : y₁ ≠ 0 := right_ne_zero_of_mul h2y
  rw [semaev3_diagonal, ← hE₁]
  dsimp only [x_dbl]
  have hdbl : -4 * y₁ ^ 2 * (x₃ - (((3 * x₁ ^ 2 + a) / (2 * y₁)) ^ 2 - 2 * x₁)) =
      -4 * y₁ ^ 2 * x₃ + (3 * x₁ ^ 2 + a) ^ 2 - 8 * x₁ * y₁ ^ 2 := by
    field_simp [h2, hy]
    ring
  rw [hdbl, hE₁]
  ring

/-- Soundness for elliptic point doubling `[2]P₁` (`2*y₁ ≠ 0`). -/
theorem semaev3_eq_zero_of_double {a b x₁ y₁ : K}
    (hE₁ : y₁ ^ 2 = x₁ ^ 3 + a * x₁ + b)
    (h2y : 2 * y₁ ≠ 0) :
    semaev3 a b x₁ x₁ (((3 * x₁ ^ 2 + a) / (2 * y₁)) ^ 2 - 2 * x₁) = 0 := by
  rw [semaev3_double_factorization hE₁ h2y]
  ring

/-- Exact soundness and completeness of `f₃(x₁, x₁, x₃) = 0` for `2*y₁ ≠ 0`. -/
theorem semaev3_eq_zero_iff_double {a b x₁ y₁ x₃ : K}
    (hE₁ : y₁ ^ 2 = x₁ ^ 3 + a * x₁ + b)
    (h2y : 2 * y₁ ≠ 0) :
    semaev3 a b x₁ x₁ x₃ = 0 ↔ x₃ = ((3 * x₁ ^ 2 + a) / (2 * y₁)) ^ 2 - 2 * x₁ := by
  rw [semaev3_double_factorization hE₁ h2y]
  have h4y : (-4 : K) * y₁ ^ 2 ≠ 0 := by
    have : (2 * y₁) ^ 2 ≠ 0 := pow_ne_zero 2 h2y
    intro h
    apply this
    linear_combination -h
  constructor
  · intro h
    rcases mul_eq_zero.mp h with h0 | h0
    · exact absurd h0 h4y
    · exact sub_eq_zero.mp h0
  · intro h
    rw [h, sub_self, mul_zero]

/-- Smooth 2-torsion non-vanishing: if `y₁ = 0` and `3*x₁^2 + a ≠ 0`, `f₃(x₁, x₁, x₃) ≠ 0`. -/
theorem semaev3_two_torsion_ne_zero {a b x₁ x₃ : K}
    (hE : x₁ ^ 3 + a * x₁ + b = 0) (hsmooth : 3 * x₁ ^ 2 + a ≠ 0) :
    semaev3 a b x₁ x₁ x₃ ≠ 0 := by
  rw [semaev3_diagonal_two_torsion a b x₁ x₃ hE]
  exact pow_ne_zero 2 hsmooth

end FieldSoundness

/-! ## Section 3: Recursive Semaev Degree Blowup and Bézout Complexity Growth -/

section DegreeGrowth

/-- Recursive per-variable degree `d(m)` of the `m`-th Semaev summation polynomial `f_m`:
    `d(2) = 1`, `d(m + 1) = 2 * d(m)` (arising from `Res_u(f_m(..., u), f_3(x_m, x_{m+1}, u))`). -/
def semaevVarDeg : ℕ → ℕ
  | 0 => 0
  | 1 => 0
  | 2 => 1
  | n + 1 => 2 * semaevVarDeg n

/-- Total degree of `f_m` (`m * d(m)`). -/
def semaevTotalDeg (m : ℕ) : ℕ := m * semaevVarDeg m

/-- Bézout bound `d(m)^m` for a system of `m` Semaev equations of per-variable degree `d(m)`. -/
def semaevBezout (m : ℕ) : ℕ := (semaevVarDeg m) ^ m

theorem semaevVarDeg_eq (m : ℕ) (hm : 2 ≤ m) : semaevVarDeg m = 2 ^ (m - 2) := by
  induction m, hm using Nat.le_induction with
  | base => rfl
  | succ k hk ih =>
    have hstep : semaevVarDeg (k + 1) = 2 * semaevVarDeg k := by
      cases k with
      | zero => omega
      | succ k' =>
        cases k' with
        | zero => omega
        | succ k'' => rfl
    rw [hstep, ih]
    have hsub : k + 1 - 2 = (k - 2) + 1 := by omega
    rw [hsub, pow_succ']

theorem semaevTotalDeg_eq (m : ℕ) (hm : 2 ≤ m) :
    semaevTotalDeg m = m * 2 ^ (m - 2) := by
  unfold semaevTotalDeg
  rw [semaevVarDeg_eq m hm]

theorem semaevBezout_eq (m : ℕ) (hm : 2 ≤ m) :
    semaevBezout m = 2 ^ (m * (m - 2)) := by
  unfold semaevBezout
  rw [semaevVarDeg_eq m hm, ← pow_mul, mul_comm]

theorem semaevBezout_step (m : ℕ) (hm : 2 ≤ m) :
    semaevBezout (m + 1) = 2 ^ (2 * m - 1) * semaevBezout m := by
  rw [semaevBezout_eq (m + 1) (by omega), semaevBezout_eq m hm, ← pow_add]
  congr 1
  have h1 : (m + 1) * (m + 1 - 2) = (m + 1) * (m - 1) := rfl
  have h2 : (2 * m - 1) + m * (m - 2) = (m + 1) * (m - 1) := by
    zify [show 1 ≤ m by omega, show 2 ≤ m by omega, show 1 ≤ 2 * m by omega]
    ring
  rw [h1, h2]

theorem semaevBezout_ge_exp_two_m (m : ℕ) (hm : 4 ≤ m) :
    2 ^ (2 * m) ≤ semaevBezout m := by
  rw [semaevBezout_eq m (by omega)]
  apply Nat.pow_le_pow_right (by norm_num)
  have hle : 2 ≤ m - 2 := by omega
  calc 2 * m = m * 2 := by ring
    _ ≤ m * (m - 2) := Nat.mul_le_mul_left m hle

theorem semaev_concrete_degrees :
    semaevVarDeg 2 = 1 ∧ semaevVarDeg 3 = 2 ∧ semaevVarDeg 4 = 4 ∧ semaevVarDeg 5 = 8 ∧
    semaevBezout 3 = 8 ∧ semaevBezout 4 = 256 ∧ semaevBezout 5 = 32768 := by
  decide

end DegreeGrowth

/-! ## Section 4: Factor-Base Hit Counting and Prime-Field Index-Calculus Work-Balance Barriers -/

section IndexCalculusBarriers

/-- Any function of `m`-tuples drawn from a finite factor base `F` of size `B` attains at most `B^m`
    distinct values. -/
theorem card_image_m_tuples_le {α β : Type*} [DecidableEq β]
    (F : Finset α) (m : ℕ) (g : (Fin m → α) → β) :
    ((Fintype.piFinset (fun _ : Fin m => F)).image g).card ≤ F.card ^ m := by
  calc ((Fintype.piFinset (fun _ : Fin m => F)).image g).card
      ≤ (Fintype.piFinset (fun _ : Fin m => F)).card := Finset.card_image_le
    _ = ∏ _ : Fin m, F.card := Fintype.card_piFinset _
    _ = F.card ^ m := by simp

/-- Factor-base hit-probability upper bound: with group size `N > 0` and `≤ B^m` representable sums,
    the random-target hit probability is at most `B^m / N`. -/
theorem hit_prob_le_div {hits B N : ℕ} {m : ℕ} (hh : hits ≤ B ^ m) :
    (hits : ℝ) / (N : ℝ) ≤ (B : ℝ) ^ m / (N : ℝ) := by
  apply div_le_div_of_nonneg_right _ (Nat.cast_nonneg N)
  exact_mod_cast hh

/-- Exact unordered `m`-multiset upper bound: `C(B + m - 1, m) * m! ≤ (B + m)^m`. -/
theorem choose_multiset_factorial_le (B m : ℕ) :
    Nat.choose (B + m - 1) m * m.factorial ≤ (B + m) ^ m := by
  rw [mul_comm, ← Nat.descFactorial_eq_factorial_mul_choose]
  calc (B + m - 1).descFactorial m
      ≤ (B + m - 1) ^ m := Nat.descFactorial_le_pow (B + m - 1) m
    _ ≤ (B + m) ^ m := Nat.pow_le_pow_left (by omega) m

/-- Elementary 3-term AM-GM inequality in integer-friendly polynomial form:
    for `a, b ≥ 0`, `27 * a^2 * b ≤ (2 * a + b)^3`. -/
theorem am_gm_2_1 {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) :
    27 * a ^ 2 * b ≤ (2 * a + b) ^ 3 := by
  have h : (2 * a + b) ^ 3 - 27 * a ^ 2 * b = (a - b) ^ 2 * (8 * a + b) := by ring
  nlinarith [sq_nonneg (a - b)]

/-- Exact `m = 2` prime-field index-calculus barrier (`Ω(N^(2/3))`, strictly worse than `√N`):
    if collecting `B` relations requires work `W_c` with `W_c * B ≥ N * C` (hit rate `≤ B^2 / N`
    with `B` relations needed and per-relation cost `≥ C`) and sparse linear algebra costs `B^2`,
    then total work `W = W_c + B^2` obeys `4 * W^3 ≥ 27 * (N * C)^2`. -/
theorem index_calculus_m2_barrier {N C B W_c : ℝ}
    (hN : 0 ≤ N) (hC : 0 ≤ C) (hB : 0 ≤ B) (hWc : 0 ≤ W_c)
    (hrel : N * C ≤ W_c * B) :
    27 * (N * C) ^ 2 ≤ 4 * (W_c + B ^ 2) ^ 3 := by
  have h1 : 27 * (W_c / 2) ^ 2 * (B ^ 2) ≤ (2 * (W_c / 2) + B ^ 2) ^ 3 :=
    am_gm_2_1 (by linarith) (sq_nonneg B)
  have h2 : 2 * (W_c / 2) + B ^ 2 = W_c + B ^ 2 := by ring
  rw [h2] at h1
  have h3 : (N * C) ^ 2 ≤ (W_c * B) ^ 2 := by
    nlinarith [mul_nonneg hN hC, mul_nonneg hWc hB]
  nlinarith

/-- Exact `m = 3` prime-field index-calculus `Ω(√N)` barrier:
    with hit rate `≤ B^3 / N`, collecting `B` relations requires `W_c * B^2 ≥ N * C`;
    balancing against quadratic sparse linear algebra `B^2` forces `W = W_c + B^2 ≥ 2 * √(N * C)`,
    i.e., `4 * N * C ≤ (W_c + B^2)^2`, so `m = 3` cannot beat `O(√N)` for any `C ≥ 1`! -/
theorem index_calculus_m3_sqrt_barrier {N C B W_c : ℝ}
    (hrel : N * C ≤ W_c * B ^ 2) :
    4 * (N * C) ≤ (W_c + B ^ 2) ^ 2 := by
  nlinarith [sq_nonneg (W_c - B ^ 2)]

/-- Weighted AM-GM in pure polynomial form for integers `k ≥ 1`, `j ≥ 1`:
    for `x ≥ 0, y ≥ 0`, `(k + j)^(k + j) * x^k * y^j ≤ (k * x + j * y)^(k + j)`. -/
theorem weighted_am_gm_two_terms (k j : ℕ) (hk : 0 < k) (hj : 0 < j)
    {x y : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y) :
    ((k + j : ℕ) : ℝ) ^ (k + j) * x ^ k * y ^ j ≤ ((k : ℝ) * x + (j : ℝ) * y) ^ (k + j) := by
  set n : ℕ := k + j
  have hn_pos : (0 : ℝ) < (n : ℝ) := by exact_mod_cast (show 0 < n by omega)
  have hn_ne : (n : ℝ) ≠ 0 := ne_of_gt hn_pos
  have hk_r : (0 : ℝ) ≤ (k : ℝ) / (n : ℝ) := div_nonneg (Nat.cast_nonneg k) (le_of_lt hn_pos)
  have hj_r : (0 : ℝ) ≤ (j : ℝ) / (n : ℝ) := div_nonneg (Nat.cast_nonneg j) (le_of_lt hn_pos)
  have hsum : (k : ℝ) / (n : ℝ) + (j : ℝ) / (n : ℝ) = 1 := by
    rw [← add_div]
    have : (k : ℝ) + (j : ℝ) = (n : ℝ) := by exact_mod_cast rfl
    rw [this, div_self hn_ne]
  have ham := Real.geom_mean_le_arith_mean2_weighted hk_r hj_r hx hy hsum
  have hrhs_eq :
      (k : ℝ) / (n : ℝ) * x + (j : ℝ) / (n : ℝ) * y = ((k : ℝ) * x + (j : ℝ) * y) / (n : ℝ) := by
    ring
  rw [hrhs_eq] at ham
  have hpow := pow_le_pow_left₀ (mul_nonneg (Real.rpow_nonneg hx _) (Real.rpow_nonneg hy _)) ham n
  rw [mul_pow, ← Real.rpow_natCast (x ^ ((k : ℝ) / (n : ℝ))) n,
      ← Real.rpow_natCast (y ^ ((j : ℝ) / (n : ℝ))) n,
      ← Real.rpow_mul hx, ← Real.rpow_mul hy,
      div_mul_cancel₀ _ hn_ne, div_mul_cancel₀ _ hn_ne,
      Real.rpow_natCast, Real.rpow_natCast, div_pow] at hpow
  have hnpow : (0 : ℝ) < (n : ℝ) ^ n := pow_pos hn_pos n
  have hfinal := (le_div_iff₀ hnpow).mp hpow
  simpa [n, mul_assoc, mul_comm, mul_left_comm] using hfinal

/-- General `m ≥ 2` prime-field index-calculus work-balance barrier (collecting `B` relations):
    if `W_c * B^(m - 1) ≥ N * C` and `W = W_c + B^2`, then
    `(m + 1)^(m + 1) * (N * C)^2 ≤ 4 * (m - 1)^(m - 1) * W^(m + 1)`. -/
theorem index_calculus_general_m_relations_barrier (m : ℕ) (hm : 2 ≤ m)
    {N C B W_c : ℝ} (hN : 0 ≤ N) (hC : 0 ≤ C) (hB : 0 ≤ B) (hWc : 0 ≤ W_c)
    (hrel : N * C ≤ W_c * B ^ (m - 1)) :
    ((m + 1 : ℕ) : ℝ) ^ (m + 1) * (N * C) ^ 2 ≤
      4 * ((m - 1 : ℕ) : ℝ) ^ (m - 1) * (W_c + B ^ 2) ^ (m + 1) := by
  have hk : 0 < m - 1 := by omega
  have hkm : (m - 1) + 2 = m + 1 := by omega
  have hkm_pos : (0 : ℝ) < ((m - 1 : ℕ) : ℝ) := by exact_mod_cast hk
  have hx : 0 ≤ B ^ 2 / ((m - 1 : ℕ) : ℝ) := div_nonneg (sq_nonneg B) (le_of_lt hkm_pos)
  have hy : 0 ≤ W_c / 2 := by linarith
  have ham := weighted_am_gm_two_terms (m - 1) 2 hk (by norm_num) hx hy
  rw [hkm] at ham
  have hlin : ((m - 1 : ℕ) : ℝ) * (B ^ 2 / ((m - 1 : ℕ) : ℝ)) + (2 : ℕ) * (W_c / 2) = W_c + B ^ 2 := by
    have hne : ((m - 1 : ℕ) : ℝ) ≠ 0 := ne_of_gt hkm_pos
    push_cast
    field_simp [hne]
    ring
  rw [hlin] at ham
  have hpow_lhs :
      (B ^ 2 / ((m - 1 : ℕ) : ℝ)) ^ (m - 1) * (W_c / 2) ^ 2 =
        (W_c * B ^ (m - 1)) ^ 2 / (4 * ((m - 1 : ℕ) : ℝ) ^ (m - 1)) := by
    rw [div_pow, div_pow, ← pow_mul, mul_comm 2 (m - 1), pow_mul]
    ring
  rw [mul_assoc, hpow_lhs] at ham
  have hdenom_pos : (0 : ℝ) < 4 * ((m - 1 : ℕ) : ℝ) ^ (m - 1) :=
    mul_pos (by norm_num) (pow_pos hkm_pos (m - 1))
  have hmul :
      ((m + 1 : ℕ) : ℝ) ^ (m + 1) * (W_c * B ^ (m - 1)) ^ 2 ≤
        4 * ((m - 1 : ℕ) : ℝ) ^ (m - 1) * (W_c + B ^ 2) ^ (m + 1) := by
    have h1 := mul_le_mul_of_nonneg_right ham (le_of_lt hdenom_pos)
    have hne : (4 * ((m - 1 : ℕ) : ℝ) ^ (m - 1)) ≠ 0 := ne_of_gt hdenom_pos
    have hsimp :
        ((m + 1 : ℕ) : ℝ) ^ (m + 1) *
          ((W_c * B ^ (m - 1)) ^ 2 / (4 * ((m - 1 : ℕ) : ℝ) ^ (m - 1))) *
          (4 * ((m - 1 : ℕ) : ℝ) ^ (m - 1)) =
        ((m + 1 : ℕ) : ℝ) ^ (m + 1) * (W_c * B ^ (m - 1)) ^ 2 := by
      field_simp [hne]
    rw [hsimp] at h1
    linarith
  have hsq_rel : (N * C) ^ 2 ≤ (W_c * B ^ (m - 1)) ^ 2 := by
    have h0 : 0 ≤ N * C := mul_nonneg hN hC
    exact pow_le_pow_left₀ h0 hrel 2
  have hpos_m1 : (0 : ℝ) ≤ ((m + 1 : ℕ) : ℝ) ^ (m + 1) := by positivity
  calc ((m + 1 : ℕ) : ℝ) ^ (m + 1) * (N * C) ^ 2
      ≤ ((m + 1 : ℕ) : ℝ) ^ (m + 1) * (W_c * B ^ (m - 1)) ^ 2 :=
        mul_le_mul_of_nonneg_left hsq_rel hpos_m1
    _ ≤ 4 * ((m - 1 : ℕ) : ℝ) ^ (m - 1) * (W_c + B ^ 2) ^ (m + 1) := hmul

/-- General `m ≥ 1` single-relation / `O(1)`-relation balance barrier:
    if `W_c * B^m ≥ N * C` and `W = W_c + B^2`, then
    `(m + 2)^(m + 2) * (N * C)^2 ≤ 4 * m^m * W^(m + 2)`. -/
theorem index_calculus_general_m_single_barrier (m : ℕ) (hm : 1 ≤ m)
    {N C B W_c : ℝ} (hN : 0 ≤ N) (hC : 0 ≤ C) (hB : 0 ≤ B) (hWc : 0 ≤ W_c)
    (hrel : N * C ≤ W_c * B ^ m) :
    ((m + 2 : ℕ) : ℝ) ^ (m + 2) * (N * C) ^ 2 ≤
      4 * (m : ℝ) ^ m * (W_c + B ^ 2) ^ (m + 2) := by
  have hm_pos : (0 : ℝ) < (m : ℝ) := by exact_mod_cast hm
  have hx : 0 ≤ B ^ 2 / (m : ℝ) := div_nonneg (sq_nonneg B) (le_of_lt hm_pos)
  have hy : 0 ≤ W_c / 2 := by linarith
  have ham := weighted_am_gm_two_terms m 2 hm (by norm_num) hx hy
  have hlin : (m : ℝ) * (B ^ 2 / (m : ℝ)) + (2 : ℕ) * (W_c / 2) = W_c + B ^ 2 := by
    have hne : (m : ℝ) ≠ 0 := ne_of_gt hm_pos
    push_cast
    field_simp [hne]
    ring
  rw [hlin] at ham
  have hpow_lhs :
      (B ^ 2 / (m : ℝ)) ^ m * (W_c / 2) ^ 2 =
        (W_c * B ^ m) ^ 2 / (4 * (m : ℝ) ^ m) := by
    rw [div_pow, div_pow, ← pow_mul, mul_comm 2 m, pow_mul]
    ring
  rw [mul_assoc, hpow_lhs] at ham
  have hdenom_pos : (0 : ℝ) < 4 * (m : ℝ) ^ m := mul_pos (by norm_num) (pow_pos hm_pos m)
  have hmul :
      ((m + 2 : ℕ) : ℝ) ^ (m + 2) * (W_c * B ^ m) ^ 2 ≤
        4 * (m : ℝ) ^ m * (W_c + B ^ 2) ^ (m + 2) := by
    have h1 := mul_le_mul_of_nonneg_right ham (le_of_lt hdenom_pos)
    have hne : (4 * (m : ℝ) ^ m) ≠ 0 := ne_of_gt hdenom_pos
    have hsimp :
        ((m + 2 : ℕ) : ℝ) ^ (m + 2) * ((W_c * B ^ m) ^ 2 / (4 * (m : ℝ) ^ m)) *
          (4 * (m : ℝ) ^ m) =
        ((m + 2 : ℕ) : ℝ) ^ (m + 2) * (W_c * B ^ m) ^ 2 := by
      field_simp [hne]
    rw [hsimp] at h1
    linarith
  have hsq_rel : (N * C) ^ 2 ≤ (W_c * B ^ m) ^ 2 :=
    pow_le_pow_left₀ (mul_nonneg hN hC) hrel 2
  calc ((m + 2 : ℕ) : ℝ) ^ (m + 2) * (N * C) ^ 2
      ≤ ((m + 2 : ℕ) : ℝ) ^ (m + 2) * (W_c * B ^ m) ^ 2 :=
        mul_le_mul_of_nonneg_left hsq_rel (by positivity)
    _ ≤ 4 * (m : ℝ) ^ m * (W_c + B ^ 2) ^ (m + 2) := hmul

end IndexCalculusBarriers

end SemaevIndexCalculusBarrier
