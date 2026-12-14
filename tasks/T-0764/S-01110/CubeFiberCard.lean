import Mathlib.Data.Finset.Card
import Mathlib.Data.Fintype.Basic
import Mathlib.Tactic

/-!
# Exact Cube-Map Fiber Characterisation and Cardinality 3 (and `G₆` Orbit Cardinality 6)
# (Task T-0764)

Self-contained, zero-sorry Lean 4 formalization over an arbitrary field `F`:
1. `beta_cube_eq_one` & `beta_ne_zero`: `β^2 + β + 1 = 0` implies `β^3 = 1` and `β ≠ 0`.
2. `cube_diff_factorization`: `y^3 - x^3 = (y - x) * (y - β * x) * (y - β^2 * x)`.
3. `cube_fiber_iff` & `cube_fiber_mem_finset_iff`:
   `y^3 = x^3 ↔ y = x ∨ y = β * x ∨ y = β^2 * x ↔ y ∈ ({x, β * x, β^2 * x} : Finset F)`.
4. Pairwise distinctness (`x_ne_beta_mul_x`, `x_ne_beta_sq_mul_x`, `beta_mul_x_ne_beta_sq_mul_x`)
   under `β ≠ 1`, `β^2 ≠ 1`, `x ≠ 0`.
5. `cube_fiber_card_eq_three`: `({x, β * x, β^2 * x} : Finset F).card = 3`.
6. Finite-field filter equality (`fintype_cube_fiber_eq` & `fintype_cube_fiber_card_eq_three`):
   for `[Fintype F]`, `Finset.univ.filter (fun y => y^3 = x^3) = {x, β * x, β^2 * x}` with
   exact cardinality `3`.
7. Complete `G₆` affine-point fiber on `y^2 = x^3 + b` (`g6_point_fiber_iff` and
   `g6_point_fiber_card_eq_six`): when `x ≠ 0`, `y ≠ 0`, and `(2 : F) ≠ 0`, the invariant
   `t = x^3` identifies the exact 6-element `G₆` orbit `{(β^i x, ±y)}`.
-/

namespace CubeFiberCard

section FieldFiber

variable {F : Type*} [Field F] [DecidableEq F]

lemma beta_cube_eq_one {β : F} (hβ : β ^ 2 + β + 1 = 0) : β ^ 3 = 1 := by
  linear_combination (β - 1) * hβ

lemma beta_ne_zero {β : F} (hβ : β ^ 2 + β + 1 = 0) : β ≠ 0 := by
  intro h0
  rw [h0] at hβ
  norm_num at hβ

/-- Exact cubic difference factorization using `β^2 + β + 1 = 0`:
    `y^3 - x^3 = (y - x) * (y - β * x) * (y - β^2 * x)`. -/
theorem cube_diff_factorization {β : F} (hβ : β ^ 2 + β + 1 = 0) (x y : F) :
    y ^ 3 - x ^ 3 = (y - x) * (y - β * x) * (y - β ^ 2 * x) := by
  linear_combination (y ^ 2 * x - β * y * x ^ 2 + (β - 1) * x ^ 3) * hβ

/-- **Cube-Fiber Equality (Disjunction Form):** `y^3 = x^3 ↔ y = x ∨ y = β * x ∨ y = β^2 * x`. -/
theorem cube_fiber_iff {β : F} (hβ : β ^ 2 + β + 1 = 0) (x y : F) :
    y ^ 3 = x ^ 3 ↔ y = x ∨ y = β * x ∨ y = β ^ 2 * x := by
  rw [← sub_eq_zero, cube_diff_factorization hβ x y, mul_eq_zero, mul_eq_zero]
  simp only [sub_eq_zero, or_assoc]

/-- **Cube-Fiber Equality (Finset Membership Form):**
    `y^3 = x^3 ↔ y ∈ ({x, β * x, β^2 * x} : Finset F)`. -/
theorem cube_fiber_mem_finset_iff {β : F} (hβ : β ^ 2 + β + 1 = 0) (x y : F) :
    y ^ 3 = x ^ 3 ↔ y ∈ ({x, β * x, β ^ 2 * x} : Finset F) := by
  rw [cube_fiber_iff hβ x y]
  simp only [Finset.mem_insert, Finset.mem_singleton]

/-- Distinctness 1: `x ≠ β * x` for `β ≠ 1` and `x ≠ 0`. -/
theorem x_ne_beta_mul_x {β x : F} (hβ1 : β ≠ 1) (hx : x ≠ 0) : x ≠ β * x := by
  intro h
  have h0 : (1 - β) * x = 0 := by
    calc (1 - β) * x = x - β * x := by ring
      _ = 0 := sub_eq_zero.mpr h
  rcases mul_eq_zero.mp h0 with h1 | h2
  · exact hβ1 (sub_eq_zero.mp h1).symm
  · exact hx h2

/-- Distinctness 2: `x ≠ β^2 * x` for `β^2 ≠ 1` and `x ≠ 0`. -/
theorem x_ne_beta_sq_mul_x {β x : F} (hβ2 : β ^ 2 ≠ 1) (hx : x ≠ 0) : x ≠ β ^ 2 * x := by
  intro h
  have h0 : (1 - β ^ 2) * x = 0 := by
    calc (1 - β ^ 2) * x = x - β ^ 2 * x := by ring
      _ = 0 := sub_eq_zero.mpr h
  rcases mul_eq_zero.mp h0 with h1 | h2
  · exact hβ2 (sub_eq_zero.mp h1).symm
  · exact hx h2

/-- Distinctness 3: `β * x ≠ β^2 * x` for `β^2 + β + 1 = 0`, `β ≠ 1`, and `x ≠ 0`. -/
theorem beta_mul_x_ne_beta_sq_mul_x {β x : F}
    (hβ : β ^ 2 + β + 1 = 0) (hβ1 : β ≠ 1) (hx : x ≠ 0) : β * x ≠ β ^ 2 * x := by
  intro h
  have hβ0 : β ≠ 0 := beta_ne_zero hβ
  have h0 : β * ((1 - β) * x) = 0 := by
    calc β * ((1 - β) * x) = β * x - β ^ 2 * x := by ring
      _ = 0 := sub_eq_zero.mpr h
  rcases mul_eq_zero.mp h0 with h1 | h2
  · exact hβ0 h1
  · rcases mul_eq_zero.mp h2 with h3 | h4
    · exact hβ1 (sub_eq_zero.mp h3).symm
    · exact hx h4

/-- **Main Cardinality Theorem:** for `β^2 + β + 1 = 0`, `β ≠ 1`, `β^2 ≠ 1`, `x ≠ 0`,
    the rotation class `{x, β * x, β^2 * x}` has exact cardinality `3`. -/
theorem cube_fiber_card_eq_three {β x : F}
    (hβ : β ^ 2 + β + 1 = 0) (hβ1 : β ≠ 1) (hβ2 : β ^ 2 ≠ 1) (hx : x ≠ 0) :
    ({x, β * x, β ^ 2 * x} : Finset F).card = 3 := by
  have h12 : x ≠ β * x := x_ne_beta_mul_x hβ1 hx
  have h13 : x ≠ β ^ 2 * x := x_ne_beta_sq_mul_x hβ2 hx
  have h23 : β * x ≠ β ^ 2 * x := beta_mul_x_ne_beta_sq_mul_x hβ hβ1 hx
  have hnot1 : x ∉ ({β * x, β ^ 2 * x} : Finset F) := by
    simp only [Finset.mem_insert, Finset.mem_singleton, not_or]
    exact ⟨h12, h13⟩
  have hnot2 : β * x ∉ ({β ^ 2 * x} : Finset F) := by
    simp only [Finset.mem_singleton]
    exact h23
  rw [Finset.card_insert_of_notMem hnot1, Finset.card_insert_of_notMem hnot2, Finset.card_singleton]

/-- Zero-fiber degeneracy: `y^3 = 0 ↔ y = 0`. -/
theorem cube_fiber_zero_iff (y : F) : y ^ 3 = 0 ↔ y = 0 :=
  pow_eq_zero_iff (by norm_num : 3 ≠ 0)

/-- Finite-field filter equality: for `[Fintype F]`, the cube fiber of `x^3` equals
    `{x, β * x, β^2 * x}` and has exact cardinality `3`. -/
theorem fintype_cube_fiber_eq [Fintype F] {β : F} (hβ : β ^ 2 + β + 1 = 0) (x : F) :
    Finset.univ.filter (fun y : F => y ^ 3 = x ^ 3) = {x, β * x, β ^ 2 * x} := by
  ext y
  simp only [Finset.mem_filter, Finset.mem_univ, true_and]
  exact cube_fiber_mem_finset_iff hβ x y

theorem fintype_cube_fiber_card_eq_three [Fintype F] {β x : F}
    (hβ : β ^ 2 + β + 1 = 0) (hβ1 : β ≠ 1) (hβ2 : β ^ 2 ≠ 1) (hx : x ≠ 0) :
    (Finset.univ.filter (fun y : F => y ^ 3 = x ^ 3)).card = 3 := by
  rw [fintype_cube_fiber_eq hβ x]
  exact cube_fiber_card_eq_three hβ hβ1 hβ2 hx

/-- **Complete `G₆` Curve-Point Fiber Characterisation on `y^2 = x^3 + b`:**
    a point `(x', y')` on `y^2 = x^3 + b` shares the `t = x^3` invariant with `(x, y)` if and only
    if `(x', y')` lies in the 6-element `G₆` orbit `{(β^i x, ±y)}`. -/
theorem g6_point_fiber_iff {β b x y x' y' : F}
    (hβ : β ^ 2 + β + 1 = 0) (hP : y ^ 2 = x ^ 3 + b) (hQ : y' ^ 2 = x' ^ 3 + b) :
    x' ^ 3 = x ^ 3 ↔
      (x', y') ∈ ({(x, y), (x, -y), (β * x, y), (β * x, -y),
                   (β ^ 2 * x, y), (β ^ 2 * x, -y)} : Finset (F × F)) := by
  simp only [Finset.mem_insert, Finset.mem_singleton, Prod.mk.injEq]
  constructor
  · intro hcube
    have hx_or := (cube_fiber_iff hβ x x').mp hcube
    have hy_sq : y' ^ 2 = y ^ 2 := by rw [hQ, hcube, ← hP]
    have hy_or : y' = y ∨ y' = -y := sq_eq_sq_iff_eq_or_eq_neg.mp hy_sq
    rcases hx_or with rfl | rfl | rfl <;> rcases hy_or with rfl | rfl <;> tauto
  · intro hmem
    have hcube_b : β ^ 3 = 1 := beta_cube_eq_one hβ
    rcases hmem with ⟨rfl, _⟩ | ⟨rfl, _⟩ | ⟨rfl, _⟩ | ⟨rfl, _⟩ | ⟨rfl, _⟩ | ⟨rfl, _⟩
    · rfl
    · rfl
    · rw [mul_pow, hcube_b, one_mul]
    · rw [mul_pow, hcube_b, one_mul]
    · calc (β ^ 2 * x) ^ 3 = (β ^ 3) ^ 2 * x ^ 3 := by ring
        _ = x ^ 3 := by rw [hcube_b]; ring
    · calc (β ^ 2 * x) ^ 3 = (β ^ 3) ^ 2 * x ^ 3 := by ring
        _ = x ^ 3 := by rw [hcube_b]; ring

/-- Exact cardinality 6 of the `G₆` affine-point orbit when `x ≠ 0`, `y ≠ 0`, and `(2 : F) ≠ 0`. -/
theorem g6_point_fiber_card_eq_six {β x y : F}
    (hβ : β ^ 2 + β + 1 = 0) (hβ1 : β ≠ 1) (hβ2 : β ^ 2 ≠ 1)
    (hx : x ≠ 0) (hy : y ≠ 0) (h2 : (2 : F) ≠ 0) :
    ({(x, y), (x, -y), (β * x, y), (β * x, -y),
      (β ^ 2 * x, y), (β ^ 2 * x, -y)} : Finset (F × F)).card = 6 := by
  have h12 : x ≠ β * x := x_ne_beta_mul_x hβ1 hx
  have h13 : x ≠ β ^ 2 * x := x_ne_beta_sq_mul_x hβ2 hx
  have h23 : β * x ≠ β ^ 2 * x := beta_mul_x_ne_beta_sq_mul_x hβ hβ1 hx
  have hy_neg : y ≠ -y := by
    intro h
    have h2y : (2 : F) * y = 0 := by linear_combination h
    exact (mul_eq_zero.mp h2y).elim h2 hy
  have s1 : (x, y) ∉ ({(x, -y), (β * x, y), (β * x, -y), (β ^ 2 * x, y), (β ^ 2 * x, -y)} : Finset (F × F)) := by
    simp only [Finset.mem_insert, Finset.mem_singleton, Prod.mk.injEq, not_or]; tauto
  have s2 : (x, -y) ∉ ({(β * x, y), (β * x, -y), (β ^ 2 * x, y), (β ^ 2 * x, -y)} : Finset (F × F)) := by
    simp only [Finset.mem_insert, Finset.mem_singleton, Prod.mk.injEq, not_or]; tauto
  have s3 : (β * x, y) ∉ ({(β * x, -y), (β ^ 2 * x, y), (β ^ 2 * x, -y)} : Finset (F × F)) := by
    simp only [Finset.mem_insert, Finset.mem_singleton, Prod.mk.injEq, not_or]; tauto
  have s4 : (β * x, -y) ∉ ({(β ^ 2 * x, y), (β ^ 2 * x, -y)} : Finset (F × F)) := by
    simp only [Finset.mem_insert, Finset.mem_singleton, Prod.mk.injEq, not_or]; tauto
  have s5 : (β ^ 2 * x, y) ∉ ({(β ^ 2 * x, -y)} : Finset (F × F)) := by
    simp only [Finset.mem_singleton, Prod.mk.injEq]; tauto
  rw [Finset.card_insert_of_notMem s1, Finset.card_insert_of_notMem s2,
      Finset.card_insert_of_notMem s3, Finset.card_insert_of_notMem s4,
      Finset.card_insert_of_notMem s5, Finset.card_singleton]

end FieldFiber

end CubeFiberCard
