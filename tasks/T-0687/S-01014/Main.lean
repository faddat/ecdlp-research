import Mathlib

namespace OneProbe

/-- (ii) Orthogonality: for xi != 0 the additive character sum over Z/r vanishes. -/
theorem orth_sum (r : ℕ) [NeZero r] (ξ : ZMod r) (hξ : ξ ≠ 0) :
    ∑ n : ZMod r, ZMod.stdAddChar (n * ξ) = 0 := by
  rw [AddChar.sum_mulShift ξ (ZMod.isPrimitive_stdAddChar r)]
  simp [hξ]

/-- (iii) Truncation: two sequences agreeing off a set S, differing by at most C on S,
change any bounded-weight sum by at most C * |S|. -/
theorem truncation {ι : Type*} [Fintype ι] [DecidableEq ι] (a a' c : ι → ℂ) (S : Finset ι) (C : ℝ)
    (hagree : ∀ i, i ∉ S → a i = a' i) (hdiff : ∀ i, ‖a i - a' i‖ ≤ C)
    (hc : ∀ i, ‖c i‖ ≤ 1) :
    ‖∑ i, (a i - a' i) * c i‖ ≤ C * S.card := by
  have h0 : ∑ i, (a i - a' i) * c i = ∑ i ∈ S, (a i - a' i) * c i := by
    symm
    apply Finset.sum_subset (Finset.subset_univ S)
    intro i _ hi
    rw [hagree i hi]; simp
  rw [h0]
  calc ‖∑ i ∈ S, (a i - a' i) * c i‖ ≤ ∑ i ∈ S, ‖(a i - a' i) * c i‖ := norm_sum_le _ _
    _ ≤ ∑ i ∈ S, C := by
        apply Finset.sum_le_sum
        intro i _
        rw [norm_mul]
        calc ‖a i - a' i‖ * ‖c i‖ ≤ C * 1 := by
              apply mul_le_mul (hdiff i) (hc i) (norm_nonneg _)
              exact le_trans (norm_nonneg _) (hdiff i)
          _ = C := by ring
    _ = C * S.card := by simp [mul_comm]

end OneProbe
