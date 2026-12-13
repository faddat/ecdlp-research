import Mathlib.Algebra.CubicDiscriminant
import Mathlib.FieldTheory.Finite.Basic
import Mathlib.RingTheory.AdjoinRoot
import Mathlib.Algebra.CharP.Frobenius
import Mathlib.Tactic

/-!
# Finite-Field Cubic Splitting Lemma (Task T-0675)

Let `F` be a finite field with `(2 : F) ≠ 0`, and let `f : Cubic F` satisfy
`f.a = 1`, `f.discr ≠ 0`, and `¬ IsSquare f.discr`.

This file provides a complete, zero-sorry, axiom-free Lean 4 proof that:
1. **(Part A — Frobenius / Vandermonde core):** If `f : Cubic F` is a monic cubic (`f.a = 1`)
   over any finite field `F` and `f.toPoly` is irreducible over `F`, then `IsSquare f.discr`.
2. **(Part B — Polynomial & discriminant factorization):** Combining Part A with explicit
   quotient division and the discriminant factorization identity
   `f.discr = (q.eval x)^2 * quadDiscr (f.b + x) (f.c + f.b * x + x^2)`,
   `f.toPoly` has a unique rational root `x : F` and factors as `f.toPoly = (X - C x) * q`
   where `q : F[X]` is monic, of degree 2, and irreducible over `F`.
-/

open Polynomial

namespace CubicSplittingType

/-! ## Part B Helpers: Degree, Monicity, Factorizations, and Discriminant Identity -/

section PolyAssembly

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

/-- Monicity of a monic cubic `f.toPoly` (`f.a = 1`). -/
theorem cubic_toPoly_monic {f : Cubic F} (ha : f.a = 1) : f.toPoly.Monic := by
  have hpoly : f.toPoly = X ^ 3 + (C f.b * X ^ 2 + C f.c * X + C f.d) := by
    rw [Cubic.toPoly, ha, map_one, one_mul]
    ring
  have hlt : (C f.b * X ^ 2 + C f.c * X + C f.d).degree < (X ^ 3 : F[X]).degree := by
    rw [Polynomial.degree_X_pow]
    have hd2 : (C f.b * X ^ 2 : F[X]).degree < (3 : WithBot ℕ) := by
      calc (C f.b * X ^ 2 : F[X]).degree
          ≤ (C f.b : F[X]).degree + (X ^ 2 : F[X]).degree := Polynomial.degree_mul_le _ _
        _ ≤ 0 + 2 := add_le_add Polynomial.degree_C_le (le_of_eq (Polynomial.degree_X_pow 2))
        _ < (3 : WithBot ℕ) := by decide
    have hd1 : (C f.c * X : F[X]).degree < (3 : WithBot ℕ) := by
      calc (C f.c * X : F[X]).degree
          ≤ (C f.c : F[X]).degree + X.degree := Polynomial.degree_mul_le _ _
        _ ≤ 0 + 1 := add_le_add Polynomial.degree_C_le (le_of_eq Polynomial.degree_X)
        _ < (3 : WithBot ℕ) := by decide
    have hd0 : (C f.d : F[X]).degree < (3 : WithBot ℕ) :=
      lt_of_le_of_lt Polynomial.degree_C_le (by decide)
    have h12 : (C f.b * X ^ 2 + C f.c * X : F[X]).degree < (3 : WithBot ℕ) :=
      lt_of_le_of_lt (Polynomial.degree_add_le _ _) (max_lt hd2 hd1)
    exact lt_of_le_of_lt (Polynomial.degree_add_le _ _) (max_lt h12 hd0)
  rw [hpoly]
  exact (Polynomial.monic_X_pow 3).add_of_left hlt

/-- Explicit quotient factorization formula for a monic cubic with root `x`. -/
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

/-- Explicit discriminant factorization identity for a monic cubic with root `x`. -/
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

end PolyAssembly

/-! ## Part A: Frobenius / Vandermonde Core over Finite Fields -/

section FiniteFieldFrobenius

/-- Fixed-field lemma: in any field extension `K / F` of a finite field `F` of cardinality `q`,
    every element `x : K` satisfying `x ^ q = x` lies in the image of `algebraMap F K`. -/
theorem mem_range_algebraMap_of_pow_card_eq {F K : Type*} [Field F] [Fintype F]
    [Field K] [Algebra F K] {x : K} (hx : x ^ Fintype.card F = x) :
    ∃ c : F, algebraMap F K c = x := by
  classical
  set q : ℕ := Fintype.card F
  have hq_ge : 2 ≤ q := Fintype.one_lt_card
  set P : K[X] := X ^ q - X
  have hP_deg : P.natDegree = q := by
    have hlt : (X : K[X]).natDegree < (X ^ q : K[X]).natDegree := by
      rw [Polynomial.natDegree_X, Polynomial.natDegree_X_pow]
      omega
    dsimp [P]
    rw [Polynomial.natDegree_sub_eq_left_of_natDegree_lt hlt, Polynomial.natDegree_X_pow]
  have hP_ne : P ≠ 0 := by
    intro h0
    rw [h0, Polynomial.natDegree_zero] at hP_deg
    omega
  set S : Finset K := Finset.univ.image (algebraMap F K)
  have hS_card : S.card = q := by
    rw [Finset.card_image_of_injective _ (algebraMap F K).injective, Finset.card_univ]
  have hS_sub : S ⊆ P.roots.toFinset := by
    intro y hy
    rcases Finset.mem_image.mp hy with ⟨c, _, rfl⟩
    rw [Multiset.mem_toFinset, Polynomial.mem_roots hP_ne, Polynomial.IsRoot.def]
    dsimp [P]
    simp only [Polynomial.eval_sub, Polynomial.eval_pow, Polynomial.eval_X]
    rw [← map_pow, FiniteField.pow_card, sub_self]
  have hroots_le : P.roots.toFinset.card ≤ S.card := by
    calc P.roots.toFinset.card
        ≤ P.roots.card := Multiset.toFinset_card_le P.roots
      _ ≤ P.natDegree := Polynomial.card_roots' P
      _ = q := hP_deg
      _ = S.card := hS_card.symm
  have hEq : S = P.roots.toFinset := Finset.eq_of_subset_of_card_le hS_sub hroots_le
  have hx_mem : x ∈ P.roots.toFinset := by
    rw [Multiset.mem_toFinset, Polynomial.mem_roots hP_ne, Polynomial.IsRoot.def]
    dsimp [P]
    simp only [Polynomial.eval_sub, Polynomial.eval_pow, Polynomial.eval_X]
    exact sub_eq_zero.mpr hx
  rw [← hEq] at hx_mem
  rcases Finset.mem_image.mp hx_mem with ⟨c, _, hc⟩
  exact ⟨c, hc⟩

/-- Every irreducible monic cubic over a finite field has square discriminant. -/
theorem isSquare_discr_of_irreducible_cubic {F : Type*} [Field F] [Fintype F]
    {f : Cubic F} (ha : f.a = 1) (hirr : Irreducible f.toPoly) :
    IsSquare f.discr := by
  classical
  have hdeg3 : f.toPoly.natDegree = 3 := cubic_toPoly_natDegree ha
  have hmonic : f.toPoly.Monic := cubic_toPoly_monic ha
  have hf_ne : f.toPoly ≠ 0 := hmonic.ne_zero
  -- Characteristic `p` of `F` is prime, and `card F = p ^ n` via `ZMod p`-vector space structure.
  set p : ℕ := ringChar F
  have hp_pos : p ≠ 0 := by
    intro h0
    haveI : CharP F 0 := by simpa [p, h0] using ringChar.charP F
    haveI : CharZero F := CharP.charP_to_charZero F
    exact not_injective_infinite_finite (Nat.cast : ℕ → F) Nat.cast_injective
  have hp_prime : Nat.Prime p :=
    (CharP.char_is_prime_or_zero F p).resolve_right hp_pos
  haveI : Fact p.Prime := ⟨hp_prime⟩
  haveI : CharP F p := ringChar.charP F
  haveI : Algebra (ZMod p) F := ZMod.algebra F p
  set n : ℕ := Module.finrank (ZMod p) F
  have hcardF : Fintype.card F = p ^ n := by
    have h1 := Module.card_eq_pow_finrank (K := ZMod p) (V := F)
    rw [ZMod.card p] at h1
    exact h1
  set q : ℕ := Fintype.card F
  -- Adjoin a root `α` of `f.toPoly` to obtain a degree-3 finite extension `K / F`.
  haveI : Fact (Irreducible f.toPoly) := ⟨hirr⟩
  let K := AdjoinRoot f.toPoly
  haveI : CharP K p := charP_of_injective_algebraMap (algebraMap F K).injective p
  let pb : PowerBasis F K := AdjoinRoot.powerBasis hf_ne
  have hpb_dim : pb.dim = 3 := by
    rw [AdjoinRoot.powerBasis_dim, hdeg3]
  letI : Fintype K := Fintype.ofEquiv (Fin pb.dim → F) pb.basis.equivFun.toEquiv.symm
  have hcardK : Fintype.card K = q ^ 3 := by
    have h1 : Fintype.card K = Fintype.card (Fin pb.dim → F) :=
      Fintype.card_congr pb.basis.equivFun.toEquiv
    rw [h1, Fintype.card_fun, Fintype.card_fin, hpb_dim]
  -- Define the `q`-Frobenius `F`-algebra endomorphism `σ : K →ₐ[F] K`, `x ↦ x ^ q`.
  let σ : K →ₐ[F] K :=
    { toRingHom := iterateFrobenius K p n
      commutes' := fun c => by
        change (algebraMap F K c) ^ (p ^ n) = algebraMap F K c
        rw [← hcardF, ← map_pow, FiniteField.pow_card] }
  have hσ_apply : ∀ x : K, σ x = x ^ q := fun x => by
    change x ^ (p ^ n) = x ^ q
    rw [← hcardF]
  have hσ3 : ∀ x : K, σ (σ (σ x)) = x := fun x => by
    rw [hσ_apply, hσ_apply, hσ_apply, ← pow_mul, ← pow_mul]
    have hexp : q * (q * q) = Fintype.card K := by
      rw [hcardK]; ring
    rw [hexp, FiniteField.pow_card]
  have hσ_aeval : ∀ (x : K) (g : F[X]), Polynomial.aeval (σ x) g = σ (Polynomial.aeval x g) := by
    intro x g
    rw [Polynomial.aeval_def, Polynomial.aeval_def]
    change Polynomial.eval₂ (algebraMap F K) (σ.toRingHom x) g =
      σ.toRingHom (Polynomial.eval₂ (algebraMap F K) x g)
    rw [Polynomial.hom_eval₂]
    congr 1
    ext c
    exact (σ.commutes c).symm
  -- Define the three Frobenius conjugates of `α = AdjoinRoot.root f.toPoly`.
  set α : K := AdjoinRoot.root f.toPoly
  set β : K := σ α
  set γ : K := σ β
  have hγ_σ : σ γ = α := hσ3 α
  -- Show `α`, `β`, `γ` are roots of `f.toPoly.map (algebraMap F K)`.
  have hα_aeval : Polynomial.aeval α f.toPoly = 0 := by
    change Polynomial.eval₂ (AdjoinRoot.of f.toPoly) (AdjoinRoot.root f.toPoly) f.toPoly = 0
    exact AdjoinRoot.eval₂_root f.toPoly
  have hβ_aeval : Polynomial.aeval β f.toPoly = 0 := by
    dsimp [β]
    rw [hσ_aeval, hα_aeval, map_zero]
  have hγ_aeval : Polynomial.aeval γ f.toPoly = 0 := by
    dsimp [γ]
    rw [hσ_aeval, hβ_aeval, map_zero]
  -- Show `σ α ≠ α` (otherwise `α ∈ F`, giving a root of `f.toPoly` in `F`, contradicting `hirr`).
  have hα_ne_β : α ≠ β := by
    intro hEq
    have hpow : α ^ q = α := by
      calc α ^ q = σ α := (hσ_apply α).symm
        _ = β := rfl
        _ = α := hEq.symm
    rcases mem_range_algebraMap_of_pow_card_eq hpow with ⟨c, hc⟩
    have hc_root : f.toPoly.IsRoot c := by
      rw [Polynomial.IsRoot.def]
      apply (algebraMap F K).injective
      have hmap_eval : algebraMap F K (f.toPoly.eval c) =
          Polynomial.aeval (algebraMap F K c) f.toPoly := by
        rw [Polynomial.aeval_def, ← Polynomial.eval₂_id, Polynomial.hom_eval₂, RingHom.comp_id]
      rw [hmap_eval, hc, hα_aeval, map_zero]
    have hdvd : (X - C c) ∣ f.toPoly := Polynomial.dvd_iff_isRoot.mpr hc_root
    rcases hdvd with ⟨u, hu⟩
    have hnotu1 : ¬ IsUnit (X - C c : F[X]) := by
      intro hunit
      have h0 := Polynomial.natDegree_eq_zero_of_isUnit hunit
      rw [Polynomial.natDegree_X_sub_C] at h0
      omega
    have hu_ne : u ≠ 0 := by
      intro h0; rw [h0, mul_zero] at hu; exact hf_ne hu
    have hu_deg : u.natDegree = 2 := by
      have h1 := congrArg Polynomial.natDegree hu
      rw [hdeg3, Polynomial.natDegree_mul (Polynomial.X_sub_C_ne_zero c) hu_ne,
        Polynomial.natDegree_X_sub_C] at h1
      omega
    have hnotu2 : ¬ IsUnit u := by
      intro hunit
      have h0 := Polynomial.natDegree_eq_zero_of_isUnit hunit
      omega
    rcases hirr.isUnit_or_isUnit hu with h1 | h2
    · exact hnotu1 h1
    · exact hnotu2 h2
  have hβ_ne_γ : β ≠ γ := by
    intro hEq
    exact hα_ne_β (σ.toRingHom.injective hEq)
  have hα_ne_γ : α ≠ γ := by
    intro hEq
    have h1 : σ α = σ γ := congrArg σ hEq
    rw [hγ_σ] at h1
    exact hα_ne_β h1.symm
  -- Identify the root multiset `(f.map (algebraMap F K)).roots = {α, β, γ}`.
  set fK : Cubic K := f.map (algebraMap F K)
  have hfK_poly : fK.toPoly = f.toPoly.map (algebraMap F K) := by
    simp [fK, Cubic.map, Cubic.toPoly, Polynomial.map_add, Polynomial.map_mul, Polynomial.map_pow]
  have hfK_ne : fK.toPoly ≠ 0 := by
    rw [hfK_poly]
    exact (hmonic.map (algebraMap F K)).ne_zero
  have hfK_deg : fK.toPoly.natDegree = 3 := by
    rw [hfK_poly, Polynomial.natDegree_map_eq_of_injective (algebraMap F K).injective, hdeg3]
  have hmem : ∀ z ∈ ({α, β, γ} : Multiset K), z ∈ fK.roots := by
    intro z hz
    change z ∈ fK.toPoly.roots
    rw [Polynomial.mem_roots hfK_ne, Polynomial.IsRoot.def, hfK_poly, Polynomial.eval_map,
      ← Polynomial.aeval_def]
    simp at hz
    rcases hz with rfl | rfl | rfl
    · exact hα_aeval
    · exact hβ_aeval
    · exact hγ_aeval
  have hnodup : ({α, β, γ} : Multiset K).Nodup := by
    simp [Multiset.nodup_cons, hα_ne_β, hα_ne_γ, hβ_ne_γ]
  have hle : ({α, β, γ} : Multiset K) ≤ fK.roots :=
    (Multiset.le_iff_subset hnodup).mpr hmem
  have hcard_le : fK.roots.card ≤ ({α, β, γ} : Multiset K).card := by
    calc fK.roots.card
        ≤ fK.toPoly.natDegree := Polynomial.card_roots' fK.toPoly
      _ = 3 := hfK_deg
      _ = ({α, β, γ} : Multiset K).card := by simp
  have hroots : fK.roots = {α, β, γ} :=
    (Multiset.eq_of_le_of_card_le hle hcard_le).symm
  -- The Vandermonde product `V` is fixed by `σ`, hence descends to `F`.
  set V : K := (α - β) * (α - γ) * (β - γ)
  have hσV : σ V = V := by
    dsimp [V]
    simp only [map_mul, map_sub]
    change (β - γ) * (β - σ γ) * (γ - σ γ) = (α - β) * (α - γ) * (β - γ)
    rw [hγ_σ]
    ring
  have hV_pow : V ^ q = V := by
    rw [← hσ_apply, hσV]
  rcases mem_range_algebraMap_of_pow_card_eq hV_pow with ⟨v, hv⟩
  -- Apply `Cubic.discr_eq_prod_three_roots` to conclude `f.discr = v ^ 2`.
  have hfa_ne : f.a ≠ 0 := by rw [ha]; exact one_ne_zero
  have hprod := Cubic.discr_eq_prod_three_roots (P := f) (φ := algebraMap F K) hfa_ne hroots
  have hdiscr_map : algebraMap F K f.discr = algebraMap F K (v ^ 2) := by
    rw [hprod]
    simp only [ha, map_one, one_pow, one_mul, map_pow, hv, V]
  have hdiscr_eq : f.discr = v ^ 2 := (algebraMap F K).injective hdiscr_map
  exact ⟨v, by rw [hdiscr_eq, sq]⟩

end FiniteFieldFrobenius

/-! ## Main Theorem (T-0675): Splitting Type (1, 2) from Non-Square Discriminant -/

/-- Main Theorem (T-0675): Let `F` be a finite field with `(2 : F) ≠ 0`, and let `f : Cubic F`
    satisfy `f.a = 1`, `f.discr ≠ 0`, and `¬ IsSquare f.discr`. Then `f.toPoly` has a root
    `x : F` and factors as `f.toPoly = (X - C x) * q` with `q` monic, `q.natDegree = 2`,
    and `q` irreducible over `F`. Moreover, `x` is the unique root of `f.toPoly` in `F`. -/
theorem separable_cubic_non_square_discr_splitting_type_1_2 {F : Type*} [Field F] [Fintype F]
    {f : Cubic F}
    (_h2 : (2 : F) ≠ 0)
    (ha : f.a = 1)
    (_hsep : f.discr ≠ 0)
    (hnsq : ¬ IsSquare f.discr) :
    ∃ (x : F) (q : F[X]),
      f.toPoly.IsRoot x ∧
      (∀ y : F, f.toPoly.IsRoot y → y = x) ∧
      q.Monic ∧
      q.natDegree = 2 ∧
      Irreducible q ∧
      f.toPoly = (X - C x) * q := by
  have hnirr : ¬ Irreducible f.toPoly :=
    fun hirr => hnsq (isSquare_discr_of_irreducible_cubic ha hirr)
  have hdeg3 : f.toPoly.natDegree = 3 := cubic_toPoly_natDegree ha
  rcases exists_root_of_not_irreducible_deg_two_or_three (Or.inr hdeg3) hnirr with ⟨x, hx⟩
  have hfac : f.toPoly = (X - C x) * quotientQuad f x := cubic_factor_of_root ha hx
  have hq_monic : (quotientQuad f x).Monic := quotientQuad_monic f x
  have hq_deg : (quotientQuad f x).natDegree = 2 := quotientQuad_natDegree f x
  have hdiscr_fac := cubic_discr_eq_eval_sq_mul_quad_discr ha hx
  have hq_nsq : ¬ IsSquare (quadDiscr (f.b + x) (f.c + f.b * x + x ^ 2)) := by
    rintro ⟨w, hw⟩
    apply hnsq
    refine ⟨(quotientQuad f x).eval x * w, ?_⟩
    rw [hdiscr_fac, hw]
    ring
  have hq_irr : Irreducible (quotientQuad f x) :=
    irreducible_quad_of_not_isSquare_discr hq_nsq
  have huniq : ∀ y : F, f.toPoly.IsRoot y → y = x := by
    intro y hy
    rw [Polynomial.IsRoot.def, hfac, Polynomial.eval_mul, Polynomial.eval_sub,
      Polynomial.eval_X, Polynomial.eval_C, mul_eq_zero] at hy
    rcases hy with hyx | hyq
    · exact sub_eq_zero.mp hyx
    · exfalso
      have hdvd : (X - C y) ∣ quotientQuad f x :=
        Polynomial.dvd_iff_isRoot.mpr hyq
      rcases hdvd with ⟨u, hu⟩
      have hq_ne : quotientQuad f x ≠ 0 := hq_monic.ne_zero
      have hu_ne : u ≠ 0 := by
        intro h0; rw [h0, mul_zero] at hu; exact hq_ne hu
      have hu_deg : u.natDegree = 1 := by
        have h1 := congrArg Polynomial.natDegree hu
        rw [hq_deg, Polynomial.natDegree_mul (Polynomial.X_sub_C_ne_zero y) hu_ne,
          Polynomial.natDegree_X_sub_C] at h1
        omega
      have hnu1 : ¬ IsUnit (X - C y : F[X]) := by
        intro hunit
        have h0 := Polynomial.natDegree_eq_zero_of_isUnit hunit
        rw [Polynomial.natDegree_X_sub_C] at h0
        omega
      have hnu2 : ¬ IsUnit u := by
        intro hunit
        have h0 := Polynomial.natDegree_eq_zero_of_isUnit hunit
        omega
      rcases hq_irr.isUnit_or_isUnit hu with h1 | h2
      · exact hnu1 h1
      · exact hnu2 h2
  exact ⟨x, quotientQuad f x, hx, huniq, hq_monic, hq_deg, hq_irr, hfac⟩

end CubicSplittingType
