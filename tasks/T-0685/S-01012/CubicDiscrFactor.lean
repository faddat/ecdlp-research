import Mathlib.Algebra.CubicDiscriminant
import Mathlib.Tactic

/-!
# Non-Square Discriminant Splitting of Monic Cubics over Fields of Odd Characteristic

This file proves the polynomial assembly step (Task T-0685, R1 of T-0675):
given a field `F` with `(2 : F) ≠ 0`, a monic cubic `f : Cubic F` (`f.a = 1`) with
`f.discr ≠ 0`, `¬ IsSquare f.discr`, and the Frobenius-core hypothesis
`hirr_sq : Irreducible f.toPoly → IsSquare f.discr`, there exist a root `x : F` and
a monic irreducible quadratic cofactor `q : F[X]` such that:
- `f.toPoly.IsRoot x`
- `q.Monic`
- `q.natDegree = 2`
- `Irreducible q`
- `f.toPoly = (X - C x) * q`

We also provide explicit standalone theorems for:
- the quotient formula `quotientQuad f x = X ^ 2 + C (f.b + x) * X + C (f.c + f.b * x + x ^ 2)`,
- the discriminant factorization identity `f.discr = (quotientQuad f x).eval x ^ 2 * quadDiscr (f.b + x) (f.c + f.b * x + x ^ 2)`.
-/

open Polynomial

namespace CubicDiscrFactor

variable {F : Type*} [Field F]

/-- The explicit monic quadratic cofactor obtained by dividing a monic cubic `f` by `X - C x`. -/
noncomputable def quotientQuad (f : Cubic F) (x : F) : F[X] :=
  X ^ 2 + C (f.b + x) * X + C (f.c + f.b * x + x ^ 2)

/-- The discriminant `B^2 - 4*C` of a monic quadratic `X^2 + B*X + C`. -/
def quadDiscr (B C : F) : F :=
  B ^ 2 - 4 * C

/-- Any polynomial of `natDegree = 1` over a field has a root. -/
theorem exists_root_of_natDegree_eq_one {p : F[X]} (hdeg : p.natDegree = 1) :
    ∃ x : F, p.IsRoot x := by
  have hp_eq : p = C (p.coeff 1) * X + C (p.coeff 0) :=
    eq_X_add_C_of_natDegree_le_one (le_of_eq hdeg)
  have hc1 : p.coeff 1 ≠ 0 := by
    intro h0
    have hlc : p.leadingCoeff = p.coeff 1 := by
      rw [Polynomial.leadingCoeff, hdeg]
    rw [h0] at hlc
    have hp0 : p = 0 := Polynomial.leadingCoeff_eq_zero.mp hlc
    rw [hp0, Polynomial.natDegree_zero] at hdeg
    omega
  set r : F := -(p.coeff 0) / p.coeff 1
  refine ⟨r, ?_⟩
  rw [Polynomial.IsRoot.def, hp_eq]
  simp only [Polynomial.eval_add, Polynomial.eval_mul, Polynomial.eval_C, Polynomial.eval_X]
  have hcancel : r * p.coeff 1 = -(p.coeff 0) := div_mul_cancel₀ (-(p.coeff 0)) hc1
  linear_combination hcancel

/-- A nonzero polynomial over a field is a unit if and only if its `natDegree` is `0`. -/
private lemma isUnit_of_natDegree_eq_zero {p : F[X]} (hp0 : p ≠ 0) (hdeg : p.natDegree = 0) :
    IsUnit p := by
  have hp_eq : p = C (p.coeff 0) := Polynomial.eq_C_of_natDegree_eq_zero hdeg
  have hc0 : p.coeff 0 ≠ 0 := by
    intro h0
    rw [h0, map_zero] at hp_eq
    exact hp0 hp_eq
  rw [hp_eq]
  exact Polynomial.isUnit_C.mpr (isUnit_iff_ne_zero.mpr hc0)

/-- A reducible polynomial of degree 2 or 3 over a field has a root. -/
theorem exists_root_of_not_irreducible_deg_two_or_three {p : F[X]}
    (hdeg : p.natDegree = 2 ∨ p.natDegree = 3) (hnirr : ¬ Irreducible p) :
    ∃ x : F, p.IsRoot x := by
  have hp0 : p ≠ 0 := by
    intro h0
    rw [h0, Polynomial.natDegree_zero] at hdeg
    omega
  have hnu : ¬ IsUnit p := by
    intro hu
    have h0 := Polynomial.natDegree_eq_zero_of_isUnit hu
    omega
  have hfac : ∃ g h : F[X], p = g * h ∧ ¬ IsUnit g ∧ ¬ IsUnit h := by
    by_contra h
    push_neg at h
    refine hnirr ⟨hnu, ?_⟩
    intro g h' hgh
    by_cases hug : IsUnit g
    · exact Or.inl hug
    · exact Or.inr (h g h' hgh hug)
  rcases hfac with ⟨g, h, hgh, hng, hnh⟩
  have hg0 : g ≠ 0 := by
    intro h0; rw [h0, zero_mul] at hgh; exact hp0 hgh
  have hh0 : h ≠ 0 := by
    intro h0; rw [h0, mul_zero] at hgh; exact hp0 hgh
  have hg_pos : g.natDegree ≥ 1 := by
    by_contra hle
    have hg_zero : g.natDegree = 0 := by omega
    exact hng (isUnit_of_natDegree_eq_zero hg0 hg_zero)
  have hh_pos : h.natDegree ≥ 1 := by
    by_contra hle
    have hh_zero : h.natDegree = 0 := by omega
    exact hnh (isUnit_of_natDegree_eq_zero hh0 hh_zero)
  have hsum : g.natDegree + h.natDegree = p.natDegree := by
    rw [hgh, Polynomial.natDegree_mul hg0 hh0]
  have hone : g.natDegree = 1 ∨ h.natDegree = 1 := by omega
  rcases hone with hg1 | hh1
  · rcases exists_root_of_natDegree_eq_one hg1 with ⟨x, hx⟩
    refine ⟨x, ?_⟩
    rw [Polynomial.IsRoot.def, hgh, Polynomial.eval_mul, Polynomial.IsRoot.def.mp hx, zero_mul]
  · rcases exists_root_of_natDegree_eq_one hh1 with ⟨x, hx⟩
    refine ⟨x, ?_⟩
    rw [Polynomial.IsRoot.def, hgh, Polynomial.eval_mul, Polynomial.IsRoot.def.mp hx, mul_zero]

/-- Monicity of the explicit quadratic cofactor `quotientQuad f x`. -/
theorem quotientQuad_monic (f : Cubic F) (x : F) : (quotientQuad f x).Monic := by
  unfold quotientQuad
  have h1 : (C (f.b + x) * X + C (f.c + f.b * x + x ^ 2)).degree < (X ^ 2 : F[X]).degree := by
    calc (C (f.b + x) * X + C (f.c + f.b * x + x ^ 2)).degree
        ≤ max (C (f.b + x) * X).degree (C (f.c + f.b * x + x ^ 2)).degree :=
          Polynomial.degree_add_le _ _
      _ < (X ^ 2 : F[X]).degree := by
          rw [Polynomial.degree_X_pow]
          refine max_lt ?_ ?_
          · calc (C (f.b + x) * X).degree
                ≤ (C (f.b + x)).degree + X.degree := Polynomial.degree_mul_le _ _
              _ ≤ 0 + 1 := add_le_add Polynomial.degree_C_le (le_of_eq Polynomial.degree_X)
              _ < (2 : WithBot ℕ) := by decide
          · exact lt_of_le_of_lt Polynomial.degree_C_le (by decide)
  rw [add_assoc]
  exact (Polynomial.monic_X_pow 2).add_of_left h1

/-- Exact degree of `quotientQuad f x` is 2. -/
theorem quotientQuad_natDegree (f : Cubic F) (x : F) : (quotientQuad f x).natDegree = 2 := by
  unfold quotientQuad
  have h1 : (C (f.b + x) * X + C (f.c + f.b * x + x ^ 2)).natDegree < (X ^ 2 : F[X]).natDegree := by
    rw [Polynomial.natDegree_X_pow]
    have hdeg1 : (C (f.b + x) * X).natDegree ≤ 1 := by
      calc (C (f.b + x) * X).natDegree
          ≤ (C (f.b + x)).natDegree + X.natDegree := Polynomial.natDegree_mul_le
        _ = 0 + 1 := by rw [Polynomial.natDegree_C, Polynomial.natDegree_X]
        _ = 1 := by omega
    have hdeg0 : (C (f.c + f.b * x + x ^ 2)).natDegree ≤ 1 := by
      rw [Polynomial.natDegree_C]; omega
    have hsum := le_trans (Polynomial.natDegree_add_le _ _) (max_le hdeg1 hdeg0)
    omega
  rw [add_assoc, Polynomial.natDegree_add_eq_left_of_natDegree_lt h1, Polynomial.natDegree_X_pow]

/-- Exact degree of a monic cubic `f.toPoly` (`f.a = 1`) is 3. -/
theorem cubic_toPoly_natDegree {f : Cubic F} (ha : f.a = 1) : f.toPoly.natDegree = 3 := by
  have hpoly : f.toPoly = X ^ 3 + (C f.b * X ^ 2 + C f.c * X + C f.d) := by
    rw [Cubic.toPoly, ha, map_one, one_mul]
    ring
  have hlt : (C f.b * X ^ 2 + C f.c * X + C f.d).natDegree < (X ^ 3 : F[X]).natDegree := by
    rw [Polynomial.natDegree_X_pow]
    have hd2 : (C f.b * X ^ 2).natDegree ≤ 2 := by
      calc (C f.b * X ^ 2).natDegree
          ≤ (C f.b).natDegree + (X ^ 2 : F[X]).natDegree := Polynomial.natDegree_mul_le
        _ = 0 + 2 := by rw [Polynomial.natDegree_C, Polynomial.natDegree_X_pow]
        _ = 2 := by omega
    have hd1 : (C f.c * X).natDegree ≤ 2 := by
      calc (C f.c * X).natDegree
          ≤ (C f.c).natDegree + X.natDegree := Polynomial.natDegree_mul_le
        _ = 0 + 1 := by rw [Polynomial.natDegree_C, Polynomial.natDegree_X]
        _ ≤ 2 := by omega
    have hd0 : (C f.d).natDegree ≤ 2 := by rw [Polynomial.natDegree_C]; omega
    have h12 : (C f.b * X ^ 2 + C f.c * X).natDegree ≤ 2 :=
      le_trans (Polynomial.natDegree_add_le _ _) (max_le hd2 hd1)
    have h123 : (C f.b * X ^ 2 + C f.c * X + C f.d).natDegree ≤ 2 :=
      le_trans (Polynomial.natDegree_add_le _ _) (max_le h12 hd0)
    omega
  rw [hpoly, Polynomial.natDegree_add_eq_left_of_natDegree_lt hlt, Polynomial.natDegree_X_pow]

/-- Explicit quotient factorization formula: if `f` is a monic cubic (`f.a = 1`) with root `x`,
    then `f.toPoly = (X - C x) * (X^2 + C (f.b + x) * X + C (f.c + f.b * x + x^2))`. -/
theorem cubic_factor_of_root {f : Cubic F} (ha : f.a = 1) {x : F} (hx : f.toPoly.IsRoot x) :
    f.toPoly = (X - C x) * quotientQuad f x := by
  have hx_eq : x ^ 3 + f.b * x ^ 2 + f.c * x + f.d = 0 := by
    rw [Polynomial.IsRoot.def, Cubic.toPoly, ha] at hx
    simp only [map_one, one_mul, Polynomial.eval_add, Polynomial.eval_mul, Polynomial.eval_pow,
      Polynomial.eval_C, Polynomial.eval_X] at hx
    exact hx
  have hd : f.d = -(x ^ 3 + f.b * x ^ 2 + f.c * x) := by linear_combination hx_eq
  rw [Cubic.toPoly, quotientQuad, ha, hd]
  simp only [map_one, one_mul, map_neg, map_add, map_mul, map_pow]
  ring

/-- Explicit discriminant factorization identity: for a monic cubic `f` (`f.a = 1`) with root `x`,
    `f.discr = (quotientQuad f x).eval x ^ 2 * quadDiscr (f.b + x) (f.c + f.b * x + x ^ 2)`. -/
theorem cubic_discr_eq_eval_sq_mul_quad_discr {f : Cubic F} (ha : f.a = 1) {x : F}
    (hx : f.toPoly.IsRoot x) :
    f.discr = (quotientQuad f x).eval x ^ 2 * quadDiscr (f.b + x) (f.c + f.b * x + x ^ 2) := by
  have hx_eq : x ^ 3 + f.b * x ^ 2 + f.c * x + f.d = 0 := by
    rw [Polynomial.IsRoot.def, Cubic.toPoly, ha] at hx
    simp only [map_one, one_mul, Polynomial.eval_add, Polynomial.eval_mul, Polynomial.eval_pow,
      Polynomial.eval_C, Polynomial.eval_X] at hx
    exact hx
  have hd : f.d = -(x ^ 3 + f.b * x ^ 2 + f.c * x) := by linear_combination hx_eq
  rw [Cubic.discr, quotientQuad, quadDiscr, ha, hd]
  simp only [Polynomial.eval_add, Polynomial.eval_mul, Polynomial.eval_pow,
    Polynomial.eval_C, Polynomial.eval_X]
  ring

/-- If `b0^2 - 4*c0` is not a square in `F`, then `X^2 + C b0 * X + C c0` is irreducible over `F`. -/
theorem irreducible_quad_of_not_isSquare_discr {b0 c0 : F}
    (hnsq : ¬ IsSquare (quadDiscr b0 c0)) :
    Irreducible (X ^ 2 + C b0 * X + C c0 : F[X]) := by
  by_contra hnirr
  set q : F[X] := X ^ 2 + C b0 * X + C c0
  have hdeg : q.natDegree = 2 := by
    have hlt : (C b0 * X + C c0 : F[X]).natDegree < (X ^ 2 : F[X]).natDegree := by
      rw [Polynomial.natDegree_X_pow]
      have hd1 : (C b0 * X : F[X]).natDegree ≤ 1 := by
        calc (C b0 * X : F[X]).natDegree
            ≤ (C b0 : F[X]).natDegree + X.natDegree := Polynomial.natDegree_mul_le
          _ = 0 + 1 := by rw [Polynomial.natDegree_C, Polynomial.natDegree_X]
          _ = 1 := by omega
      have hd0 : (C c0 : F[X]).natDegree ≤ 1 := by rw [Polynomial.natDegree_C]; omega
      have hsum := le_trans (Polynomial.natDegree_add_le _ _) (max_le hd1 hd0)
      omega
    dsimp [q]
    rw [add_assoc, Polynomial.natDegree_add_eq_left_of_natDegree_lt hlt, Polynomial.natDegree_X_pow]
  rcases exists_root_of_not_irreducible_deg_two_or_three (Or.inl hdeg) hnirr with ⟨r, hr⟩
  rw [Polynomial.IsRoot.def] at hr
  dsimp [q] at hr
  simp only [Polynomial.eval_add, Polynomial.eval_mul, Polynomial.eval_pow,
    Polynomial.eval_C, Polynomial.eval_X] at hr
  apply hnsq
  refine ⟨2 * r + b0, ?_⟩
  rw [quadDiscr]
  linear_combination -4 * hr

/-- Main theorem (T-0685): Let `F` be a field with `(2 : F) ≠ 0`, `f : Cubic F` monic (`f.a = 1`)
    with `f.discr ≠ 0`, `¬ IsSquare f.discr`, and the Frobenius-core implication
    `hirr_sq : Irreducible f.toPoly → IsSquare f.discr`. Then there exist a root `x : F` and
    a monic irreducible quadratic `q : F[X]` of degree 2 such that `f.toPoly = (X - C x) * q`. -/
theorem exists_root_and_irreducible_quad_cofactor {f : Cubic F}
    (_h2 : (2 : F) ≠ 0)
    (ha : f.a = 1)
    (_hsep : f.discr ≠ 0)
    (hnsq : ¬ IsSquare f.discr)
    (hirr_sq : Irreducible f.toPoly → IsSquare f.discr) :
    ∃ (x : F) (q : F[X]),
      f.toPoly.IsRoot x ∧
      q.Monic ∧
      q.natDegree = 2 ∧
      Irreducible q ∧
      f.toPoly = (X - C x) * q := by
  have hnirr : ¬ Irreducible f.toPoly := fun h => hnsq (hirr_sq h)
  have hdeg3 : f.toPoly.natDegree = 3 := cubic_toPoly_natDegree ha
  rcases exists_root_of_not_irreducible_deg_two_or_three (Or.inr hdeg3) hnirr with ⟨x, hx⟩
  refine ⟨x, quotientQuad f x, hx, quotientQuad_monic f x, quotientQuad_natDegree f x, ?_,
    cubic_factor_of_root ha hx⟩
  have hdiscr_fac := cubic_discr_eq_eval_sq_mul_quad_discr ha hx
  have hq_nsq : ¬ IsSquare (quadDiscr (f.b + x) (f.c + f.b * x + x ^ 2)) := by
    rintro ⟨w, hw⟩
    apply hnsq
    refine ⟨(quotientQuad f x).eval x * w, ?_⟩
    rw [hdiscr_fac, hw]
    ring
  exact irreducible_quad_of_not_isSquare_discr hq_nsq

end CubicDiscrFactor
