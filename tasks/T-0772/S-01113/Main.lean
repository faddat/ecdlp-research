import Mathlib

/-!
# T-0772: the Balasubramanian–Koblitz arithmetic core (range-indexed)

For `p ≥ 1` and `B ≥ 0`:
`∏_{k<B} (p^(k+1) - 1) ≤ p^(∑_{k<B} (k+1))`.
-/

namespace BK

open Finset

/-- **Product of powers (range form).** `∏_{k<B} p^(k+1) = p^(∑_{k<B} (k+1))`. -/
theorem prod_pow_identity (p B : ℕ) :
    ((Finset.range B).prod (fun k => p ^ (k + 1)))
      = p ^ ((Finset.range B).sum (fun k => k + 1)) := by
  induction B with
  | zero => simp
  | succ n ih =>
      rw [Finset.prod_range_succ, Finset.sum_range_succ, ih, ← pow_add]

/-- **Balasubramanian–Koblitz product bound.** Every factor `p^(k+1) - 1` is at
most `p^(k+1)`, so the product is at most `p^(∑ (k+1))`. -/
theorem bk_prod_bound (p B : ℕ) (hp : 1 ≤ p) :
    ((Finset.range B).prod (fun k => p ^ (k + 1) - 1))
      ≤ p ^ ((Finset.range B).sum (fun k => k + 1)) := by
  have hle : ∀ k ∈ Finset.range B, p ^ (k + 1) - 1 ≤ p ^ (k + 1) := by
    intro k _
    exact Nat.sub_le _ _
  have hmono : ((Finset.range B).prod (fun k => p ^ (k + 1) - 1))
      ≤ (Finset.range B).prod (fun k => p ^ (k + 1)) :=
    Finset.prod_le_prod' hle
  rw [prod_pow_identity p B] at hmono
  exact hmono

end BK
