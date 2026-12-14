import Mathlib

/-!
# T-0762: the cube-map fiber cardinality

For a field `F` with `beta^2 + beta + 1 = 0`, `beta^3 = 1`, and `x ≠ 0`, the set
`{y | y^3 = x^3}` is exactly `{x, beta*x, beta^2*x}` and has cardinality three:
the map `y ↦ y^3` is 3-to-1 on nonzero elements.
-/

namespace Cube

variable {F : Type*} [Field F]

/-- The rotation classes of `x`: `x`, `beta x`, `beta^2 x`. -/
theorem cube_fiber_eq (β x : F) (hβ : β ^ 2 + β + 1 = 0) (hβ3 : β ^ 3 = 1)
    (hx : x ≠ 0) {y : F} :
    y ^ 3 = x ^ 3 ↔ y = x ∨ y = β * x ∨ y = β ^ 2 * x := by
  constructor
  · intro h
    have hfac : (y - x) * (y ^ 2 + y * x + x ^ 2) = 0 := by
      linear_combination h
    rcases mul_eq_zero.mp hfac with h' | h'
    · exact Or.inl (by linear_combination h')
    · right
      set z := y * x⁻¹ with hz
      have hz2 : z ^ 2 + z + 1 = 0 := by
        rw [hz]
        field_simp
        linear_combination h'
      have hsum : β + β ^ 2 = -1 := by linear_combination hβ
      have hfac2 : (z - β) * (z - β ^ 2) = 0 := by
        have expand : (z - β) * (z - β ^ 2) = z ^ 2 + z + 1 := by
          linear_combination (-z) * hβ + 1 * hβ3
        rw [expand]
        exact hz2
      rcases mul_eq_zero.mp hfac2 with hb | hb
      · left
        have : z = β := by linear_combination hb
        rw [hz] at this
        field_simp at this
        linear_combination this
      · right
        have : z = β ^ 2 := by linear_combination hb
        rw [hz] at this
        field_simp at this
        linear_combination this
  · intro h
    rcases h with h | h | h
    · rw [h]
    · rw [h]
      linear_combination (x ^ 3) * hβ3
    · rw [h]
      linear_combination (x ^ 3 * (β ^ 3 + 1)) * hβ3


/-- **Fiber cardinality.** With `beta ≠ 1`, `beta^2 ≠ 1` and `x ≠ 0`, the three
rotation classes are distinct, so the fiber has exactly three elements. -/
theorem cube_fiber_card [DecidableEq F] (β x : F) (hβ : β ^ 2 + β + 1 = 0) (hβ1 : β ≠ 1)
    (hβ2 : β ^ 2 ≠ 1) (hx : x ≠ 0) :
    ({x, β * x, β ^ 2 * x} : Finset F).card = 3 := by
  have hβ0 : β ≠ 0 := by
    intro h
    rw [h] at hβ
    have h1 : (1 : F) = 0 := by simpa using hβ
    exact one_ne_zero h1
  have h1 : x ≠ β * x := by
    intro h
    have hfac : (1 - β) * x = 0 := by
      rw [sub_mul, one_mul]
      exact sub_eq_zero.mpr h
    rcases mul_eq_zero.mp hfac with h' | h'
    · exact hβ1 (by linear_combination -h')
    · exact hx h'
  have h2 : x ≠ β ^ 2 * x := by
    intro h
    have hfac : (1 - β ^ 2) * x = 0 := by
      rw [sub_mul, one_mul]
      exact sub_eq_zero.mpr h
    rcases mul_eq_zero.mp hfac with h' | h'
    · exact hβ2 (by linear_combination -h')
    · exact hx h'
  have h3 : β * x ≠ β ^ 2 * x := by
    intro h
    have hfac : β * (1 - β) * x = 0 := by
      have heq : β * (1 - β) * x = β * x - β ^ 2 * x := by ring
      rw [heq]
      exact sub_eq_zero.mpr h
    rcases mul_eq_zero.mp hfac with h' | h'
    · rcases mul_eq_zero.mp h' with h'' | h''
      · exact hβ0 h''
      · exact hβ1 (by linear_combination -h'')
    · exact hx h'
  rw [Finset.card_insert_of_notMem]
  · rw [Finset.card_insert_of_notMem]
    · simp
    · simp only [Finset.mem_singleton]
      exact h3
  · simp only [Finset.mem_insert, Finset.mem_singleton]
    push_neg
    exact ⟨h1, h2⟩

end Cube
