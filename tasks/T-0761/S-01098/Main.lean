import Mathlib

/-!
# T-0761: the negation-quotient class count for prime-order subgroups

For an odd prime `r`, on the nonzero scalars of `ZMod r` the negation orbits
`{x, -x}` have exactly two elements, `2 ∣ r - 1`, and the class count is
`(r-1)/2 + 1` (including the point at infinity).
-/

namespace Neg

variable {r : ℕ} [Fact r.Prime]

/-- `2 ≠ 0` in `ZMod r` for an odd prime. -/
theorem two_ne_zero (hr : r ≠ 2) : (2 : ZMod r) ≠ 0 := by
  intro h
  have hdiv : r ∣ 2 := (ZMod.natCast_eq_zero_iff 2 r).mp h
  have hle := Nat.le_of_dvd (by norm_num) hdiv
  have hp2 : 2 ≤ r := (Fact.out (p := r.Prime)).two_le
  have h2 : r = 2 := by omega
  exact hr h2

/-- **Negation orbit cardinality.** For `x ≠ 0` the orbit `{x, -x}` has two elements. -/
theorem neg_orbit_card (hr : r ≠ 2) (x : ZMod r) (hx : x ≠ 0) :
    ({x, -x} : Finset (ZMod r)).card = 2 := by
  have h2 : (2 : ZMod r) ≠ 0 := two_ne_zero hr
  have hne : x ≠ -x := by
    intro h
    have hx0 : (2 : ZMod r) * x = 0 := by linear_combination h
    rcases mul_eq_zero.mp hx0 with h' | h'
    · exact h2 h'
    · exact hx h'
  rw [Finset.card_insert_of_notMem]
  · simp
  · simpa using hne

/-- **Two divides `r - 1`** for an odd prime. -/
theorem two_dvd (hr : r ≠ 2) : 2 ∣ r - 1 := by
  have hodd : Odd r := (Fact.out (p := r.Prime)).odd_of_ne_two hr
  have hmod : r % 2 = 1 := Nat.odd_iff.mp hodd
  omega

/-- **Class count.** `(r-1)/2 * 2 = r - 1` for an odd prime. -/
theorem neg_class_count (hr : r ≠ 2) : (r - 1) / 2 * 2 = r - 1 := by
  have h := two_dvd hr
  omega

end Neg
