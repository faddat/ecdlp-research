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

end Cube
