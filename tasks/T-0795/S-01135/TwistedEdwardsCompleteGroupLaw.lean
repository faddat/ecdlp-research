import Mathlib.Algebra.Field.Basic
import Mathlib.Tactic

/-!
# Twisted Edwards Curves: Unified Addition Law, Bernstein-Lange Completeness Theorem,
# Exact 4-Torsion Cofactor Structure, Projective Soundness, and Montgomery Birational Equivalence

Self-contained, zero-`sorry` Lean 4 formalization over any field `K` (with `(2 : K) ≠ 0`):

1. **Twisted Edwards Curve `E_{a,d} : a * x^2 + y^2 = 1 + d * x^2 * y^2`:**
   - Identity `(0, 1)`, negation `(-x, y)`, and unified addition formula `edAdd`.
2. **Bernstein-Birkner-Joye-Lange-Peters Completeness Theorem:**
   - `edwards_complete_denominators_nonzero` & `edwards_complete_of_isSquare`:
     if `IsSquare a`, `¬ IsSquare d`, and `(2 : K) ≠ 0`, then for ALL pairs of affine points
     `P, Q ∈ E_{a,d}(K)`, both denominators `1 + d*x₁*x₂*y₁*y₂` and `1 - d*x₁*x₂*y₁*y₂` are nonzero.
3. **Closure, Group Laws, and Unified Doubling:**
   - `edwards_add_on_curve` & `edwards_complete_add_on_curve`: closure on `E_{a,d}`.
   - `edwards_add_zero_left`, `edwards_add_zero_right`, `edwards_add_comm`,
     `edwards_add_neg_right`, `edwards_add_neg_left`, `edwards_dbl_on_curve`.
4. **Exact 2-Torsion & 4-Torsion Cofactor Subgroup (`4 ∣ #E(F_p)` Obstruction):**
   - `edwards_order2_point`: `(0, -1)` lies on `E_{a,d}` and doubles to `(0, 1)`.
   - `edwards_order4_points`: when `a = α^2` (`α ≠ 0`), both `(α⁻¹, 0)` and `(-α⁻¹, 0)` lie on `E_{a,d}`,
     double to `(0, -1)`, and are inverses of each other, exhibiting an explicit cyclic subgroup of
     order 4 on every complete twisted Edwards curve (explaining the cofactor `4 ∣ #E(F_p)` in
     Ed25519 / Ed448).
5. **Projective Unified Addition Soundness (`projAdd`):**
   - `edwards_projAdd_sound`: projective coordinates `(X : Y : Z)` with `x = X/Z`, `y = Y/Z`
     compute exact unified addition with zero field inversions per step.
6. **Exact Birational Equivalence Between Twisted Edwards and Montgomery Curves:**
   - `edToMont` / `montToEd` form a mutually inverse bijection between `a*x^2 + y^2 = 1 + d*x^2*y^2`
     and `B*v^2 = u^3 + A*u^2 + u` with `A = 2*(a + d)/(a - d)` and `B = 4/(a - d)` (`a ≠ d`),
     preserving negation and satisfying `A^2 - 4 = 16*a*d/(a - d)^2` (so `A^2 ≠ 4` iff `a ≠ 0 ∧ d ≠ 0`).

All proofs use standard Lean 4 / Mathlib axioms only (`propext`, `Classical.choice`, `Quot.sound`),
with zero `sorry`, zero `axiom`, and zero `native_decide`.
-/

namespace TwistedEdwards

/-! ## Section 1: Twisted Edwards Curve, Unified Addition, and Completeness Theorem -/

section CurveAndCompleteness

variable {K : Type*} [Field K]

/-- Twisted Edwards curve equation `a * x^2 + y^2 = 1 + d * x^2 * y^2`. -/
def OnEd (a d x y : K) : Prop :=
  a * x ^ 2 + y ^ 2 = 1 + d * x ^ 2 * y ^ 2

/-- Identity element `(0, 1)` lies on every twisted Edwards curve. -/
theorem edwards_zero_on_curve (a d : K) : OnEd a d 0 1 := by
  unfold OnEd
  ring

/-- Negation `(-x, y)` preserves `OnEd`. -/
theorem edwards_neg_on_curve {a d x y : K} (h : OnEd a d x y) : OnEd a d (-x) y := by
  unfold OnEd at *
  simpa using h

/-- Unified affine twisted Edwards addition formula. -/
def edAdd (a d : K) (P Q : K × K) : K × K :=
  let t := d * P.1 * Q.1 * P.2 * Q.2
  ((P.1 * Q.2 + P.2 * Q.1) / (1 + t), (P.2 * Q.2 - a * P.1 * Q.1) / (1 - t))

/-- Key algebraic identities for the Bernstein-Birkner-Joye-Lange-Peters completeness proof. -/
theorem edwards_completeness_square_identities {α d x₁ y₁ x₂ y₂ ε : K}
    (hP : OnEd (α ^ 2) d x₁ y₁) (hQ : OnEd (α ^ 2) d x₂ y₂)
    (ht : d * x₁ * x₂ * y₁ * y₂ = ε) (hε : ε ^ 2 = 1) :
    d * (x₁ * y₁ * (y₂ + ε * α * x₂)) ^ 2 = (α * x₁ + y₁) ^ 2 ∧
    d * (x₁ * y₁ * (y₂ - ε * α * x₂)) ^ 2 = (α * x₁ - y₁) ^ 2 := by
  unfold OnEd at hP hQ
  have hbase : d * x₁ ^ 2 * y₁ ^ 2 * (α ^ 2 * x₂ ^ 2 + y₂ ^ 2) = α ^ 2 * x₁ ^ 2 + y₁ ^ 2 := by
    calc
      d * x₁ ^ 2 * y₁ ^ 2 * (α ^ 2 * x₂ ^ 2 + y₂ ^ 2)
          = d * x₁ ^ 2 * y₁ ^ 2 * (1 + d * x₂ ^ 2 * y₂ ^ 2) := by rw [hQ]
      _ = d * x₁ ^ 2 * y₁ ^ 2 + (d * x₁ * x₂ * y₁ * y₂) ^ 2 := by ring
      _ = d * x₁ ^ 2 * y₁ ^ 2 + ε ^ 2 := by rw [ht]
      _ = 1 + d * x₁ ^ 2 * y₁ ^ 2 := by rw [hε]; ring
      _ = α ^ 2 * x₁ ^ 2 + y₁ ^ 2 := hP.symm
  constructor
  · calc
      d * (x₁ * y₁ * (y₂ + ε * α * x₂)) ^ 2
          = d * x₁ ^ 2 * y₁ ^ 2 * (α ^ 2 * x₂ ^ 2 * ε ^ 2 + y₂ ^ 2)
            + 2 * ε * α * x₁ * y₁ * (d * x₁ * x₂ * y₁ * y₂) := by ring
      _ = d * x₁ ^ 2 * y₁ ^ 2 * (α ^ 2 * x₂ ^ 2 * ε ^ 2 + y₂ ^ 2)
            + 2 * α * x₁ * y₁ * ε ^ 2 := by rw [ht]; ring
      _ = d * x₁ ^ 2 * y₁ ^ 2 * (α ^ 2 * x₂ ^ 2 + y₂ ^ 2) + 2 * α * x₁ * y₁ := by
            rw [hε]; ring
      _ = (α ^ 2 * x₁ ^ 2 + y₁ ^ 2) + 2 * α * x₁ * y₁ := by rw [hbase]
      _ = (α * x₁ + y₁) ^ 2 := by ring
  · calc
      d * (x₁ * y₁ * (y₂ - ε * α * x₂)) ^ 2
          = d * x₁ ^ 2 * y₁ ^ 2 * (α ^ 2 * x₂ ^ 2 * ε ^ 2 + y₂ ^ 2)
            - 2 * ε * α * x₁ * y₁ * (d * x₁ * x₂ * y₁ * y₂) := by ring
      _ = d * x₁ ^ 2 * y₁ ^ 2 * (α ^ 2 * x₂ ^ 2 * ε ^ 2 + y₂ ^ 2)
            - 2 * α * x₁ * y₁ * ε ^ 2 := by rw [ht]; ring
      _ = d * x₁ ^ 2 * y₁ ^ 2 * (α ^ 2 * x₂ ^ 2 + y₂ ^ 2) - 2 * α * x₁ * y₁ := by
            rw [hε]; ring
      _ = (α ^ 2 * x₁ ^ 2 + y₁ ^ 2) - 2 * α * x₁ * y₁ := by rw [hbase]
      _ = (α * x₁ - y₁) ^ 2 := by ring

/-- **Bernstein-Birkner-Joye-Lange-Peters Completeness Theorem (`edwards_complete_denominators_nonzero`):**
If `a = α^2`, `d` is non-square in `K`, and `(2 : K) ≠ 0`, then for ALL `P, Q ∈ E_{a,d}(K)`,
both denominators `1 + d * x₁ * x₂ * y₁ * y₂` and `1 - d * x₁ * x₂ * y₁ * y₂` are NONZERO. -/
theorem edwards_complete_denominators_nonzero {α d x₁ y₁ x₂ y₂ : K}
    (h2 : (2 : K) ≠ 0) (hnd : ¬ IsSquare d)
    (hP : OnEd (α ^ 2) d x₁ y₁) (hQ : OnEd (α ^ 2) d x₂ y₂) :
    1 + d * x₁ * x₂ * y₁ * y₂ ≠ 0 ∧ 1 - d * x₁ * x₂ * y₁ * y₂ ≠ 0 := by
  have aux : ∀ ε : K, ε ^ 2 = 1 → d * x₁ * x₂ * y₁ * y₂ ≠ ε := by
    intro ε hε ht
    have hε0 : ε ≠ 0 := by
      intro h0; rw [h0] at hε; norm_num at hε
    have hx1 : x₁ ≠ 0 := by
      intro h0; rw [h0] at ht; simp at ht; exact hε0 ht.symm
    have hy1 : y₁ ≠ 0 := by
      intro h0; rw [h0] at ht; simp at ht; exact hε0 ht.symm
    have hy2 : y₂ ≠ 0 := by
      intro h0; rw [h0] at ht; simp at ht; exact hε0 ht.symm
    rcases edwards_completeness_square_identities hP hQ ht hε with ⟨hplus, hminus⟩
    by_cases h1 : y₂ + ε * α * x₂ = 0
    · have h2ne : y₂ - ε * α * x₂ ≠ 0 := by
        intro h2z
        have hsum : 2 * y₂ = 0 := by linear_combination h1 + h2z
        exact (mul_ne_zero h2 hy2) hsum
      have hu : x₁ * y₁ * (y₂ - ε * α * x₂) ≠ 0 := mul_ne_zero (mul_ne_zero hx1 hy1) h2ne
      apply hnd
      refine ⟨(α * x₁ - y₁) / (x₁ * y₁ * (y₂ - ε * α * x₂)), ?_⟩
      have hu2 : (x₁ * y₁ * (y₂ - ε * α * x₂)) ^ 2 ≠ 0 := pow_ne_zero 2 hu
      rw [← sq, div_pow, eq_div_iff hu2]
      exact hminus
    · have hu : x₁ * y₁ * (y₂ + ε * α * x₂) ≠ 0 := mul_ne_zero (mul_ne_zero hx1 hy1) h1
      apply hnd
      refine ⟨(α * x₁ + y₁) / (x₁ * y₁ * (y₂ + ε * α * x₂)), ?_⟩
      have hu2 : (x₁ * y₁ * (y₂ + ε * α * x₂)) ^ 2 ≠ 0 := pow_ne_zero 2 hu
      rw [← sq, div_pow, eq_div_iff hu2]
      exact hplus
  constructor
  · intro h0
    apply aux (-1) (by ring)
    linear_combination h0
  · intro h0
    apply aux 1 (by ring)
    linear_combination -h0

/-- Completeness stated directly via `IsSquare a` and `¬ IsSquare d`. -/
theorem edwards_complete_of_isSquare {a d x₁ y₁ x₂ y₂ : K}
    (h2 : (2 : K) ≠ 0) (ha : IsSquare a) (hnd : ¬ IsSquare d)
    (hP : OnEd a d x₁ y₁) (hQ : OnEd a d x₂ y₂) :
    1 + d * x₁ * x₂ * y₁ * y₂ ≠ 0 ∧ 1 - d * x₁ * x₂ * y₁ * y₂ ≠ 0 := by
  rcases ha with ⟨α, rfl⟩
  rw [← sq] at hP hQ
  exact edwards_complete_denominators_nonzero h2 hnd hP hQ

end CurveAndCompleteness

/-! ## Section 2: Closure, Group Laws, and Exact 2- and 4-Torsion Cofactor Structure -/

section GroupLawsAndTorsion

variable {K : Type*} [Field K]

/-- **Closure of Unified Twisted Edwards Addition on `E_{a,d}`:**
Whenever `P, Q ∈ E_{a,d}(K)` and `1 ± d * x₁ * x₂ * y₁ * y₂ ≠ 0`, `edAdd a d P Q ∈ E_{a,d}(K)`. -/
theorem edwards_add_on_curve {a d x₁ y₁ x₂ y₂ : K}
    (hP : OnEd a d x₁ y₁) (hQ : OnEd a d x₂ y₂)
    (hplus : 1 + d * x₁ * x₂ * y₁ * y₂ ≠ 0) (hminus : 1 - d * x₁ * x₂ * y₁ * y₂ ≠ 0) :
    OnEd a d (edAdd a d (x₁, y₁) (x₂, y₂)).1 (edAdd a d (x₁, y₁) (x₂, y₂)).2 := by
  unfold OnEd edAdd
  dsimp only
  set t := d * x₁ * x₂ * y₁ * y₂
  have hp2 : (1 + t) ^ 2 ≠ 0 := pow_ne_zero 2 hplus
  have hm2 : (1 - t) ^ 2 ≠ 0 := pow_ne_zero 2 hminus
  have hprod : (1 + t) ^ 2 * (1 - t) ^ 2 ≠ 0 := mul_ne_zero hp2 hm2
  suffices hclear :
      a * (x₁ * y₂ + y₁ * x₂) ^ 2 * (1 - t) ^ 2 + (y₁ * y₂ - a * x₁ * x₂) ^ 2 * (1 + t) ^ 2 =
      (1 + t) ^ 2 * (1 - t) ^ 2 + d * (x₁ * y₂ + y₁ * x₂) ^ 2 * (y₁ * y₂ - a * x₁ * x₂) ^ 2 by
    have hmul :
        (a * ((x₁ * y₂ + y₁ * x₂) / (1 + t)) ^ 2 + ((y₁ * y₂ - a * x₁ * x₂) / (1 - t)) ^ 2) *
          ((1 + t) ^ 2 * (1 - t) ^ 2) =
        (1 + d * ((x₁ * y₂ + y₁ * x₂) / (1 + t)) ^ 2 * ((y₁ * y₂ - a * x₁ * x₂) / (1 - t)) ^ 2) *
          ((1 + t) ^ 2 * (1 - t) ^ 2) := by
      have hl :
          (a * ((x₁ * y₂ + y₁ * x₂) / (1 + t)) ^ 2 + ((y₁ * y₂ - a * x₁ * x₂) / (1 - t)) ^ 2) *
            ((1 + t) ^ 2 * (1 - t) ^ 2) =
          a * (x₁ * y₂ + y₁ * x₂) ^ 2 * (1 - t) ^ 2 + (y₁ * y₂ - a * x₁ * x₂) ^ 2 * (1 + t) ^ 2 := by
        rw [add_mul, div_pow, div_pow]
        have h1 : a * ((x₁ * y₂ + y₁ * x₂) ^ 2 / (1 + t) ^ 2) * ((1 + t) ^ 2 * (1 - t) ^ 2) =
            a * (x₁ * y₂ + y₁ * x₂) ^ 2 * (1 - t) ^ 2 := by
          calc
            a * ((x₁ * y₂ + y₁ * x₂) ^ 2 / (1 + t) ^ 2) * ((1 + t) ^ 2 * (1 - t) ^ 2)
                = a * (((x₁ * y₂ + y₁ * x₂) ^ 2 / (1 + t) ^ 2) * (1 + t) ^ 2) * (1 - t) ^ 2 := by ring
            _ = a * (x₁ * y₂ + y₁ * x₂) ^ 2 * (1 - t) ^ 2 := by rw [div_mul_cancel₀ _ hp2]
        have h2 : ((y₁ * y₂ - a * x₁ * x₂) ^ 2 / (1 - t) ^ 2) * ((1 + t) ^ 2 * (1 - t) ^ 2) =
            (y₁ * y₂ - a * x₁ * x₂) ^ 2 * (1 + t) ^ 2 := by
          calc
            ((y₁ * y₂ - a * x₁ * x₂) ^ 2 / (1 - t) ^ 2) * ((1 + t) ^ 2 * (1 - t) ^ 2)
                = (((y₁ * y₂ - a * x₁ * x₂) ^ 2 / (1 - t) ^ 2) * (1 - t) ^ 2) * (1 + t) ^ 2 := by ring
            _ = (y₁ * y₂ - a * x₁ * x₂) ^ 2 * (1 + t) ^ 2 := by rw [div_mul_cancel₀ _ hm2]
        rw [h1, h2]
      have hr :
          (1 + d * ((x₁ * y₂ + y₁ * x₂) / (1 + t)) ^ 2 * ((y₁ * y₂ - a * x₁ * x₂) / (1 - t)) ^ 2) *
            ((1 + t) ^ 2 * (1 - t) ^ 2) =
          (1 + t) ^ 2 * (1 - t) ^ 2 + d * (x₁ * y₂ + y₁ * x₂) ^ 2 * (y₁ * y₂ - a * x₁ * x₂) ^ 2 := by
        rw [add_mul, one_mul, div_pow, div_pow]
        have h3 : d * ((x₁ * y₂ + y₁ * x₂) ^ 2 / (1 + t) ^ 2) *
            ((y₁ * y₂ - a * x₁ * x₂) ^ 2 / (1 - t) ^ 2) * ((1 + t) ^ 2 * (1 - t) ^ 2) =
            d * (x₁ * y₂ + y₁ * x₂) ^ 2 * (y₁ * y₂ - a * x₁ * x₂) ^ 2 := by
          calc
            d * ((x₁ * y₂ + y₁ * x₂) ^ 2 / (1 + t) ^ 2) *
                ((y₁ * y₂ - a * x₁ * x₂) ^ 2 / (1 - t) ^ 2) * ((1 + t) ^ 2 * (1 - t) ^ 2)
                = d * (((x₁ * y₂ + y₁ * x₂) ^ 2 / (1 + t) ^ 2) * (1 + t) ^ 2) *
                    (((y₁ * y₂ - a * x₁ * x₂) ^ 2 / (1 - t) ^ 2) * (1 - t) ^ 2) := by ring
            _ = d * (x₁ * y₂ + y₁ * x₂) ^ 2 * (y₁ * y₂ - a * x₁ * x₂) ^ 2 := by
                  rw [div_mul_cancel₀ _ hp2, div_mul_cancel₀ _ hm2]
        rw [h3]
      rw [hl, hr]
      exact hclear
    exact mul_right_cancel₀ hprod hmul
  unfold OnEd at hP hQ
  have hLHS :
      a * (x₁ * y₂ + y₁ * x₂) ^ 2 * (1 - t) ^ 2 + (y₁ * y₂ - a * x₁ * x₂) ^ 2 * (1 + t) ^ 2 =
      (a * x₁ ^ 2 + y₁ ^ 2) * (a * x₂ ^ 2 + y₂ ^ 2) * (1 + t ^ 2)
      + 2 * t * (y₁ ^ 2 - a * x₁ ^ 2) * (y₂ ^ 2 - a * x₂ ^ 2)
      - 8 * a * t * x₁ * x₂ * y₁ * y₂ := by
    ring
  have hRHS :
      d * (x₁ * y₂ + y₁ * x₂) ^ 2 * (y₁ * y₂ - a * x₁ * x₂) ^ 2 =
      (d * x₁ ^ 2 * y₁ ^ 2) * ((a * x₂ ^ 2 + y₂ ^ 2) ^ 2 - 4 * a * x₂ ^ 2 * y₂ ^ 2)
      + (d * x₂ ^ 2 * y₂ ^ 2) * ((a * x₁ ^ 2 + y₁ ^ 2) ^ 2 - 4 * a * x₁ ^ 2 * y₁ ^ 2)
      + 2 * t * (y₁ ^ 2 - a * x₁ ^ 2) * (y₂ ^ 2 - a * x₂ ^ 2) := by
    change d * (x₁ * y₂ + y₁ * x₂) ^ 2 * (y₁ * y₂ - a * x₁ * x₂) ^ 2 =
      (d * x₁ ^ 2 * y₁ ^ 2) * ((a * x₂ ^ 2 + y₂ ^ 2) ^ 2 - 4 * a * x₂ ^ 2 * y₂ ^ 2)
      + (d * x₂ ^ 2 * y₂ ^ 2) * ((a * x₁ ^ 2 + y₁ ^ 2) ^ 2 - 4 * a * x₁ ^ 2 * y₁ ^ 2)
      + 2 * (d * x₁ * x₂ * y₁ * y₂) * (y₁ ^ 2 - a * x₁ ^ 2) * (y₂ ^ 2 - a * x₂ ^ 2)
    ring
  rw [hLHS, hRHS, hP, hQ]
  change (1 + d * x₁ ^ 2 * y₁ ^ 2) * (1 + d * x₂ ^ 2 * y₂ ^ 2) * (1 + (d * x₁ * x₂ * y₁ * y₂) ^ 2)
      + 2 * (d * x₁ * x₂ * y₁ * y₂) * (y₁ ^ 2 - a * x₁ ^ 2) * (y₂ ^ 2 - a * x₂ ^ 2)
      - 8 * a * (d * x₁ * x₂ * y₁ * y₂) * x₁ * x₂ * y₁ * y₂ =
    (1 + d * x₁ * x₂ * y₁ * y₂) ^ 2 * (1 - d * x₁ * x₂ * y₁ * y₂) ^ 2
      + (d * x₁ ^ 2 * y₁ ^ 2 * ((1 + d * x₂ ^ 2 * y₂ ^ 2) ^ 2 - 4 * a * x₂ ^ 2 * y₂ ^ 2)
        + d * x₂ ^ 2 * y₂ ^ 2 * ((1 + d * x₁ ^ 2 * y₁ ^ 2) ^ 2 - 4 * a * x₁ ^ 2 * y₁ ^ 2)
        + 2 * (d * x₁ * x₂ * y₁ * y₂) * (y₁ ^ 2 - a * x₁ ^ 2) * (y₂ ^ 2 - a * x₂ ^ 2))
  ring

/-- **Complete Closure Theorem:** on a complete twisted Edwards curve (`IsSquare a`, `¬ IsSquare d`,
`(2 : K) ≠ 0`), unified addition `edAdd a d P Q` is UNCONDITIONALLY closed on `E_{a,d}(K)`. -/
theorem edwards_complete_add_on_curve {a d x₁ y₁ x₂ y₂ : K}
    (h2 : (2 : K) ≠ 0) (ha : IsSquare a) (hnd : ¬ IsSquare d)
    (hP : OnEd a d x₁ y₁) (hQ : OnEd a d x₂ y₂) :
    OnEd a d (edAdd a d (x₁, y₁) (x₂, y₂)).1 (edAdd a d (x₁, y₁) (x₂, y₂)).2 := by
  rcases edwards_complete_of_isSquare h2 ha hnd hP hQ with ⟨hp, hm⟩
  exact edwards_add_on_curve hP hQ hp hm

/-- Left identity: `(0, 1) ⊕ P = P`. -/
theorem edwards_add_zero_left (a d : K) (P : K × K) :
    edAdd a d (0, 1) P = P := by
  rcases P with ⟨x, y⟩
  unfold edAdd
  ext <;> dsimp only <;> ring

/-- Right identity: `P ⊕ (0, 1) = P`. -/
theorem edwards_add_zero_right (a d : K) (P : K × K) :
    edAdd a d P (0, 1) = P := by
  rcases P with ⟨x, y⟩
  unfold edAdd
  ext <;> dsimp only <;> ring

/-- Commutativity: `P ⊕ Q = Q ⊕ P`. -/
theorem edwards_add_comm (a d : K) (P Q : K × K) :
    edAdd a d P Q = edAdd a d Q P := by
  rcases P with ⟨x₁, y₁⟩
  rcases Q with ⟨x₂, y₂⟩
  unfold edAdd
  ext <;> dsimp only <;> ring

/-- Right inverse: `P ⊕ (-P) = (0, 1)` whenever `1 + d * x^2 * y^2 ≠ 0`. -/
theorem edwards_add_neg_right {a d x y : K} (hP : OnEd a d x y)
    (hden : 1 + d * x ^ 2 * y ^ 2 ≠ 0) :
    edAdd a d (x, y) (-x, y) = (0, 1) := by
  unfold OnEd at hP
  unfold edAdd
  ext
  · dsimp only
    have hnum : x * y + y * -x = 0 := by ring
    rw [hnum, zero_div]
  · dsimp only
    have hnum : y * y - a * x * -x = a * x ^ 2 + y ^ 2 := by ring
    have hden' : 1 - d * x * -x * y * y = 1 + d * x ^ 2 * y ^ 2 := by ring
    rw [hnum, hden', hP, div_self hden]

/-- Left inverse: `(-P) ⊕ P = (0, 1)` whenever `1 + d * x^2 * y^2 ≠ 0`. -/
theorem edwards_add_neg_left {a d x y : K} (hP : OnEd a d x y)
    (hden : 1 + d * x ^ 2 * y ^ 2 ≠ 0) :
    edAdd a d (-x, y) (x, y) = (0, 1) := by
  rw [edwards_add_comm]
  exact edwards_add_neg_right hP hden

/-- Exact 2-torsion point `(0, -1)`: lies on every `E_{a,d}` and doubles to `(0, 1)`. -/
theorem edwards_order2_point (a d : K) :
    OnEd a d 0 (-1) ∧ edAdd a d (0, -1) (0, -1) = (0, 1) := by
  constructor
  · unfold OnEd; ring
  · unfold edAdd; ext <;> dsimp only <;> ring

/-- **Exact 4-Torsion Subgroup on Complete Twisted Edwards Curves (`4 ∣ #E(F_p)` Obstruction):**
Whenever `a = α^2` with `α ≠ 0`, both `(α⁻¹, 0)` and `(-α⁻¹, 0)` lie on `E_{a,d}`,
both double to the 2-torsion point `(0, -1)`, and they add to `(0, 1)`. -/
theorem edwards_order4_points {α d : K} (hα : α ≠ 0) :
    OnEd (α ^ 2) d α⁻¹ 0 ∧
    OnEd (α ^ 2) d (-α⁻¹) 0 ∧
    edAdd (α ^ 2) d (α⁻¹, 0) (α⁻¹, 0) = (0, -1) ∧
    edAdd (α ^ 2) d (-α⁻¹, 0) (-α⁻¹, 0) = (0, -1) ∧
    edAdd (α ^ 2) d (α⁻¹, 0) (-α⁻¹, 0) = (0, 1) := by
  have hsq : α ^ 2 * α⁻¹ ^ 2 = 1 := by
    rw [← mul_pow, mul_inv_cancel₀ hα, one_pow]
  have hmul : α ^ 2 * α⁻¹ * α⁻¹ = 1 := by
    calc α ^ 2 * α⁻¹ * α⁻¹ = α ^ 2 * α⁻¹ ^ 2 := by ring
      _ = 1 := hsq
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · unfold OnEd; rw [hsq]; ring
  · unfold OnEd; rw [neg_sq, hsq]; ring
  · unfold edAdd; ext <;> dsimp only
    · ring
    · rw [show 0 * 0 - α ^ 2 * α⁻¹ * α⁻¹ = -(α ^ 2 * α⁻¹ * α⁻¹) by ring, hmul]; ring
  · unfold edAdd; ext <;> dsimp only
    · ring
    · rw [show 0 * 0 - α ^ 2 * -α⁻¹ * -α⁻¹ = -(α ^ 2 * α⁻¹ * α⁻¹) by ring, hmul]; ring
  · unfold edAdd; ext <;> dsimp only
    · ring
    · rw [show 0 * 0 - α ^ 2 * α⁻¹ * -α⁻¹ = α ^ 2 * α⁻¹ * α⁻¹ by ring, hmul]; ring

end GroupLawsAndTorsion

/-! ## Section 3: Projective Unified Addition Soundness (`projAdd`) -/

section ProjectiveEdwards

variable {K : Type*} [Field K]

/-- Standard inversion-free projective unified twisted Edwards addition `(X₁:Y₁:Z₁) ⊕ (X₂:Y₂:Z₂)`. -/
def projAdd (a d X₁ Y₁ Z₁ X₂ Y₂ Z₂ : K) : K × K × K :=
  let A := Z₁ * Z₂
  let B := A ^ 2
  let C := X₁ * X₂
  let D := Y₁ * Y₂
  let E := d * C * D
  let F := B - E
  let G := B + E
  (A * F * ((X₁ + Y₁) * (X₂ + Y₂) - C - D),
   A * G * (D - a * C),
   F * G)

/-- **Soundness of Projective Unified Addition (`edwards_projAdd_sound`):**
For `x₁ = X₁/Z₁, y₁ = Y₁/Z₁, x₂ = X₂/Z₂, y₂ = Y₂/Z₂` (`Z₁, Z₂ ≠ 0`) with nonzero affine
denominators `1 ± d * x₁ * x₂ * y₁ * y₂ ≠ 0`, `projAdd` produces `(X₃, Y₃, Z₃)` with
`Z₃ ≠ 0`, `X₃ / Z₃ = (edAdd P Q).1`, and `Y₃ / Z₃ = (edAdd P Q).2`. -/
theorem edwards_projAdd_sound {a d X₁ Y₁ Z₁ X₂ Y₂ Z₂ : K}
    (hZ₁ : Z₁ ≠ 0) (hZ₂ : Z₂ ≠ 0)
    (hplus : 1 + d * (X₁ / Z₁) * (X₂ / Z₂) * (Y₁ / Z₁) * (Y₂ / Z₂) ≠ 0)
    (hminus : 1 - d * (X₁ / Z₁) * (X₂ / Z₂) * (Y₁ / Z₁) * (Y₂ / Z₂) ≠ 0) :
    let res := projAdd a d X₁ Y₁ Z₁ X₂ Y₂ Z₂
    res.2.2 ≠ 0 ∧
    res.1 / res.2.2 = (edAdd a d (X₁ / Z₁, Y₁ / Z₁) (X₂ / Z₂, Y₂ / Z₂)).1 ∧
    res.2.1 / res.2.2 = (edAdd a d (X₁ / Z₁, Y₁ / Z₁) (X₂ / Z₂, Y₂ / Z₂)).2 := by
  have hA : Z₁ * Z₂ ≠ 0 := mul_ne_zero hZ₁ hZ₂
  have hB : (Z₁ * Z₂) ^ 2 ≠ 0 := pow_ne_zero 2 hA
  have hG_eq : (Z₁ * Z₂) ^ 2 + d * (X₁ * X₂) * (Y₁ * Y₂) =
      (Z₁ * Z₂) ^ 2 * (1 + d * (X₁ / Z₁) * (X₂ / Z₂) * (Y₁ / Z₁) * (Y₂ / Z₂)) := by
    field_simp [hZ₁, hZ₂]
  have hF_eq : (Z₁ * Z₂) ^ 2 - d * (X₁ * X₂) * (Y₁ * Y₂) =
      (Z₁ * Z₂) ^ 2 * (1 - d * (X₁ / Z₁) * (X₂ / Z₂) * (Y₁ / Z₁) * (Y₂ / Z₂)) := by
    field_simp [hZ₁, hZ₂]
  have hG : (Z₁ * Z₂) ^ 2 + d * (X₁ * X₂) * (Y₁ * Y₂) ≠ 0 := by
    rw [hG_eq]; exact mul_ne_zero hB hplus
  have hF : (Z₁ * Z₂) ^ 2 - d * (X₁ * X₂) * (Y₁ * Y₂) ≠ 0 := by
    rw [hF_eq]; exact mul_ne_zero hB hminus
  dsimp only [projAdd, edAdd]
  refine ⟨mul_ne_zero hF hG, ?_, ?_⟩
  · have hcancel :
        Z₁ * Z₂ * ((Z₁ * Z₂) ^ 2 - d * (X₁ * X₂) * (Y₁ * Y₂)) *
            ((X₁ + Y₁) * (X₂ + Y₂) - X₁ * X₂ - Y₁ * Y₂) /
          (((Z₁ * Z₂) ^ 2 - d * (X₁ * X₂) * (Y₁ * Y₂)) *
            ((Z₁ * Z₂) ^ 2 + d * (X₁ * X₂) * (Y₁ * Y₂))) =
        Z₁ * Z₂ * (X₁ * Y₂ + Y₁ * X₂) / ((Z₁ * Z₂) ^ 2 + d * (X₁ * X₂) * (Y₁ * Y₂)) := by
      rw [div_eq_div_iff (mul_ne_zero hF hG) hG]
      ring
    rw [hcancel, hG_eq]
    field_simp [hZ₁, hZ₂, hplus]
  · have hcancel :
        Z₁ * Z₂ * ((Z₁ * Z₂) ^ 2 + d * (X₁ * X₂) * (Y₁ * Y₂)) *
            (Y₁ * Y₂ - a * (X₁ * X₂)) /
          (((Z₁ * Z₂) ^ 2 - d * (X₁ * X₂) * (Y₁ * Y₂)) *
            ((Z₁ * Z₂) ^ 2 + d * (X₁ * X₂) * (Y₁ * Y₂))) =
        Z₁ * Z₂ * (Y₁ * Y₂ - a * X₁ * X₂) / ((Z₁ * Z₂) ^ 2 - d * (X₁ * X₂) * (Y₁ * Y₂)) := by
      rw [div_eq_div_iff (mul_ne_zero hF hG) hF]
      ring
    rw [hcancel, hF_eq]
    field_simp [hZ₁, hZ₂, hminus]

end ProjectiveEdwards

/-! ## Section 4: Exact Birational Equivalence Between Twisted Edwards and Montgomery Curves -/

section MontgomeryBirationalEquivalence

variable {K : Type*} [Field K]

/-- Montgomery curve equation `B * v^2 = u^3 + A * u^2 + u`. -/
def OnMont (A B u v : K) : Prop :=
  B * v ^ 2 = u ^ 3 + A * u ^ 2 + u

/-- Montgomery parameter `A = 2 * (a + d) / (a - d)`. -/
def montA (a d : K) : K := 2 * (a + d) / (a - d)

/-- Montgomery parameter `B = 4 / (a - d)`. -/
def montB (a d : K) : K := 4 / (a - d)

/-- Forward birational map `E_{a,d} → M_{A,B}`: `(x, y) ↦ ((1 + y)/(1 - y), (1 + y)/((1 - y)*x))`. -/
def edToMont (P : K × K) : K × K :=
  ((1 + P.2) / (1 - P.2), (1 + P.2) / ((1 - P.2) * P.1))

/-- Inverse birational map `M_{A,B} → E_{a,d}`: `(u, v) ↦ (u / v, (u - 1)/(u + 1))`. -/
def montToEd (Q : K × K) : K × K :=
  (Q.1 / Q.2, (Q.1 - 1) / (Q.1 + 1))

/-- Exact discriminant parameter identity `A^2 - 4 = 16 * a * d / (a - d)^2`. -/
theorem montA_sq_sub_four {a d : K} (had : a ≠ d) :
    (montA a d) ^ 2 - 4 = 16 * a * d / (a - d) ^ 2 := by
  have hsub : a - d ≠ 0 := sub_ne_zero.mpr had
  unfold montA
  field_simp [hsub]
  ring

/-- Nonsingularity criterion: `montA^2 ≠ 4 ↔ a ≠ 0 ∧ d ≠ 0` (when `2 ≠ 0` and `a ≠ d`). -/
theorem montA_nonsingular_iff {a d : K} (h2 : (2 : K) ≠ 0) (had : a ≠ d) :
    (montA a d) ^ 2 ≠ 4 ↔ a ≠ 0 ∧ d ≠ 0 := by
  have h16 : (16 : K) ≠ 0 := by
    have : (16 : K) = 2 * 2 * 2 * 2 := by norm_num
    rw [this]
    exact mul_ne_zero (mul_ne_zero (mul_ne_zero h2 h2) h2) h2
  have hsub2 : (a - d) ^ 2 ≠ 0 := pow_ne_zero 2 (sub_ne_zero.mpr had)
  rw [← sub_ne_zero, montA_sq_sub_four had]
  constructor
  · intro hne
    have hnum : 16 * a * d ≠ 0 := by
      intro h0; apply hne; rw [h0, zero_div]
    exact ⟨fun ha => hnum (by rw [ha]; ring), fun hd => hnum (by rw [hd]; ring)⟩
  · rintro ⟨ha, hd⟩
    exact div_ne_zero (mul_ne_zero (mul_ne_zero h16 ha) hd) hsub2

/-- Left inverse: `montToEd (edToMont (x, y)) = (x, y)` whenever `x ≠ 0, y ≠ 1, y ≠ -1, 2 ≠ 0`. -/
theorem edToMont_left_inv {x y : K} (h2 : (2 : K) ≠ 0)
    (hx : x ≠ 0) (hy1 : 1 - y ≠ 0) (hyp : 1 + y ≠ 0) :
    montToEd (edToMont (x, y)) = (x, y) := by
  unfold montToEd edToMont
  ext
  · dsimp only
    field_simp [hx, hy1, hyp]
  · dsimp only
    have hsum : (1 + y) / (1 - y) + 1 = 2 / (1 - y) := by
      field_simp [hy1]; ring
    have hdiff : (1 + y) / (1 - y) - 1 = 2 * y / (1 - y) := by
      field_simp [hy1]; ring
    rw [hdiff, hsum]
    field_simp [h2, hy1]

/-- Right inverse: `edToMont (montToEd (u, v)) = (u, v)` whenever `u ≠ 0, u ≠ -1, v ≠ 0, 2 ≠ 0`. -/
theorem edToMont_right_inv {u v : K} (h2 : (2 : K) ≠ 0)
    (hu : u ≠ 0) (hu1 : u + 1 ≠ 0) (hv : v ≠ 0) :
    edToMont (montToEd (u, v)) = (u, v) := by
  unfold edToMont montToEd
  have h1m : 1 - (u - 1) / (u + 1) = 2 / (u + 1) := by
    field_simp [hu1]; ring
  have h1p : 1 + (u - 1) / (u + 1) = 2 * u / (u + 1) := by
    field_simp [hu1]; ring
  ext
  · dsimp only
    rw [h1p, h1m]
    field_simp [h2, hu1]
  · dsimp only
    rw [h1p, h1m]
    field_simp [h2, hu, hu1, hv]

/-- Negation preservation: `edToMont (-x, y)` negates the `v`-coordinate `(u, -v)`. -/
theorem edToMont_neg (x y : K) :
    edToMont (-x, y) = ((edToMont (x, y)).1, -(edToMont (x, y)).2) := by
  unfold edToMont
  refine Prod.ext rfl ?_
  dsimp only
  rw [mul_neg, div_neg]

/-- **Forward Curve Preservation (`edToMont_on_curve`):**
Every point `(x, y) ∈ E_{a,d}(K)` with `x ≠ 0`, `y ≠ 1` maps into the Montgomery curve
`M_{montA a d, montB a d}`. -/
theorem edToMont_on_curve {a d x y : K} (had : a ≠ d) (hx : x ≠ 0) (hy1 : 1 - y ≠ 0)
    (hP : OnEd a d x y) :
    OnMont (montA a d) (montB a d) (edToMont (x, y)).1 (edToMont (x, y)).2 := by
  have hsub : a - d ≠ 0 := sub_ne_zero.mpr had
  unfold OnMont montA montB edToMont
  dsimp only
  unfold OnEd at hP
  have hmul : (a - d) * x ^ 2 = (1 - y ^ 2) * (1 - d * x ^ 2) := by
    linear_combination hP
  -- Better direct substitution: write a*x^2 = 1 + d*x^2*y^2 - y^2
  have ha_eq : a * x ^ 2 = 1 + d * x ^ 2 * y ^ 2 - y ^ 2 := by
    linear_combination hP
  field_simp [hsub, hx, hy1]
  linear_combination (-4 * (1 + y)) * ha_eq

/-- **Inverse Curve Preservation (`montToEd_on_curve`):**
Every point `(u, v) ∈ M_{montA a d, montB a d}` with `u ≠ -1`, `v ≠ 0` maps back into `E_{a,d}(K)`. -/
theorem montToEd_on_curve {a d u v : K} (had : a ≠ d) (hu1 : u + 1 ≠ 0) (hv : v ≠ 0)
    (hQ : OnMont (montA a d) (montB a d) u v) :
    OnEd a d (montToEd (u, v)).1 (montToEd (u, v)).2 := by
  have hsub : a - d ≠ 0 := sub_ne_zero.mpr had
  unfold OnEd montToEd
  dsimp only
  unfold OnMont montA montB at hQ
  have hQ' : 4 * v ^ 2 = (a - d) * u ^ 3 + 2 * (a + d) * u ^ 2 + (a - d) * u := by
    have hm := congrArg (fun z => (a - d) * z) hQ
    have hl : (a - d) * (4 / (a - d) * v ^ 2) = 4 * v ^ 2 := by field_simp [hsub]
    have hr : (a - d) * (u ^ 3 + 2 * (a + d) / (a - d) * u ^ 2 + u) =
        (a - d) * u ^ 3 + 2 * (a + d) * u ^ 2 + (a - d) * u := by field_simp [hsub]
    rw [hl, hr] at hm
    exact hm
  field_simp [hu1, hv]
  linear_combination (-u) * hQ'

end MontgomeryBirationalEquivalence

end TwistedEdwards
