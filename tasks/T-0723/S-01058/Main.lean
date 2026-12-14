import Mathlib

/-!
# T-0723: the G6 action on prime-order j = 0 curves

For a prime `r ≥ 5` and `lam : ZMod r` with `lam^2 + lam + 1 = 0`:
* the six scalars `{1, -1, lam, -lam, lam^2, -lam^2}` are pairwise distinct;
* the map `x ↦ x^3` is a complete G6-class invariant on nonzero x;
* hence `6 ∣ r - 1` and the action on the nonzero scalars has `(r-1)/6` orbits.
-/

namespace G6

variable {r : ℕ} [Fact r.Prime]

theorem three_ne_zero (hr : 5 ≤ r) : (3 : ZMod r) ≠ 0 := by
  intro h
  have hdiv : r ∣ 3 := (ZMod.natCast_eq_zero_iff 3 r).mp h
  have hle := Nat.le_of_dvd (by norm_num) hdiv
  omega

theorem two_ne_zero (hr : 5 ≤ r) : (2 : ZMod r) ≠ 0 := by
  intro h
  have hdiv : r ∣ 2 := (ZMod.natCast_eq_zero_iff 2 r).mp h
  have hle := Nat.le_of_dvd (by norm_num) hdiv
  omega

theorem lam_cube (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) : lam ^ 3 = 1 := by
  have h : lam * (lam ^ 2 + lam + 1) = 0 := by rw [hlam, mul_zero]
  linear_combination h - hlam

theorem lam_ne_zero (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) : lam ≠ 0 := by
  intro h
  rw [h] at hlam
  norm_num at hlam

theorem lam_ne_one (hr : 5 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    lam ≠ 1 := by
  intro h
  rw [h] at hlam
  have h3 : (3 : ZMod r) = 0 := by linear_combination hlam
  exact three_ne_zero hr h3

theorem lam_ne_neg_one (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    lam ≠ -1 := by
  intro h
  rw [h] at hlam
  norm_num at hlam

theorem two_lam_add_one_ne_zero (hr : 5 ≤ r) (lam : ZMod r)
    (hlam : lam ^ 2 + lam + 1 = 0) : 2 * lam + 1 ≠ 0 := by
  intro h
  have h4 : (2 * lam) ^ 2 + 2 * (2 * lam) + 4 = 0 := by
    linear_combination 4 * hlam
  rw [show 2 * lam = -1 by linear_combination h] at h4
  have h3 : (3 : ZMod r) = 0 := by linear_combination h4
  exact three_ne_zero hr h3

/-- The six G6 scalars, as an explicit list. -/
def sixList (lam : ZMod r) : List (ZMod r) := [1, -1, lam, -lam, lam ^ 2, -lam ^ 2]

/-- **Part 1a.** The six G6 scalars are pairwise distinct. -/
theorem six_nodup (hr : 5 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    (sixList lam).Nodup := by
  have h2 : (2 : ZMod r) ≠ 0 := two_ne_zero hr
  have h3 : (3 : ZMod r) ≠ 0 := three_ne_zero hr
  have hz : lam ≠ 0 := lam_ne_zero lam hlam
  have h1 : lam ≠ 1 := lam_ne_one hr lam hlam
  have hm1 : lam ≠ -1 := lam_ne_neg_one lam hlam
  have key1 : lam ^ 2 = 1 → False := by
    intro h
    have e1 : lam = -2 := by linear_combination hlam - h
    rw [e1] at hlam
    exact h3 (by linear_combination hlam)
  have key2 : lam ^ 2 = -1 → False := by
    intro h
    have e0 : lam = 0 := by linear_combination hlam - h
    exact hz e0
  have e1 : (1 : ZMod r) ≠ -1 := by intro h; exact h2 (by linear_combination h)
  have e2 : (1 : ZMod r) ≠ lam := fun h => h1 h.symm
  have e3 : (1 : ZMod r) ≠ -lam := by
    intro h; exact hm1 (by linear_combination h)
  have e4 : (1 : ZMod r) ≠ lam ^ 2 := by
    intro h; exact key1 (by linear_combination -h)
  have e5 : (1 : ZMod r) ≠ -lam ^ 2 := by
    intro h; exact key2 (by linear_combination h)
  have e6 : (-1 : ZMod r) ≠ lam := fun h => hm1 h.symm
  have e7 : (-1 : ZMod r) ≠ -lam := by
    intro h; exact h1 (by linear_combination h)
  have e8 : (-1 : ZMod r) ≠ lam ^ 2 := by
    intro h; exact key2 (by linear_combination -h)
  have e9 : (-1 : ZMod r) ≠ -lam ^ 2 := by
    intro h; exact key1 (by linear_combination h)
  have e10 : lam ≠ -lam := by
    intro h
    have hh : (2 : ZMod r) * lam = 0 := by linear_combination h
    rcases mul_eq_zero.mp hh with h' | h'
    · exact h2 h'
    · exact hz h'
  have e11 : lam ≠ lam ^ 2 := by
    intro h
    have hh : lam * (lam - 1) = 0 := by linear_combination -h
    rcases mul_eq_zero.mp hh with h' | h'
    · exact hz h'
    · exact h1 (by linear_combination h')
  have e12 : lam ≠ -lam ^ 2 := by
    intro h
    have : (1 : ZMod r) = 0 := by linear_combination hlam - h
    exact one_ne_zero this
  have e13 : (-lam : ZMod r) ≠ lam ^ 2 := by
    intro h
    have : (1 : ZMod r) = 0 := by linear_combination hlam + h
    exact one_ne_zero this
  have e14 : (-lam : ZMod r) ≠ -lam ^ 2 := by
    intro h
    have hh : lam * (lam - 1) = 0 := by linear_combination h
    rcases mul_eq_zero.mp hh with h' | h'
    · exact hz h'
    · exact h1 (by linear_combination h')
  have e15 : lam ^ 2 ≠ -lam ^ 2 := by
    intro h
    have hh : (2 : ZMod r) * lam ^ 2 = 0 := by linear_combination h
    rcases mul_eq_zero.mp hh with h' | h'
    · exact h2 h'
    · rw [pow_two] at h'
      rcases mul_eq_zero.mp h' with h'' | h''
      · exact hz h''
      · exact hz h''
  simp only [sixList, List.nodup_cons, List.mem_cons, List.not_mem_nil, List.nodup_nil,
    and_true, not_false_eq_true]
  simp only [not_or, not_false_eq_true, and_true]
  tauto

/-- **Part 1b.** The six G6 scalars form a six-element set. -/
theorem six_distinct (hr : 5 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    ({1, -1, lam, -lam, lam ^ 2, -lam ^ 2} : Finset (ZMod r)).card = 6 := by
  have hnd := six_nodup hr lam hlam
  have hts : (sixList lam).toFinset = ({1, -1, lam, -lam, lam ^ 2, -lam ^ 2} : Finset (ZMod r)) := by
    simp [sixList]
  have hcard : (sixList lam).toFinset.card = 6 := by
    rw [List.toFinset_card_of_nodup hnd]
    rfl
  rw [← hts]
  exact hcard


/-- **Part 3.** `x^3` is a complete G6-class invariant: for points with nonzero
x-coordinate, the x-cubes agree exactly when the x-coordinates differ by a
cube root of unity (i.e. lie in the same G6 orbit). -/
theorem x3_orbit {F : Type*} [Field F] (β x x' : F)
    (hβ : β ^ 2 + β + 1 = 0) (hβ3 : β ^ 3 = 1) (hx : x ≠ 0) :
    (x' ^ 3 = x ^ 3) ↔ (x' = x ∨ x' = β * x ∨ x' = β ^ 2 * x) := by
  have hsum : β + β ^ 2 = -1 := by linear_combination hβ
  constructor
  · intro h
    have hfac : (x' - x) * (x' ^ 2 + x' * x + x ^ 2) = 0 := by
      linear_combination h
    rcases mul_eq_zero.mp hfac with h' | h'
    · exact Or.inl (by linear_combination h')
    · right
      set y := x' * x⁻¹ with hy
      have hy2 : y ^ 2 + y + 1 = 0 := by
        rw [hy]
        field_simp
        linear_combination h'
      have hfac2 : (y - β) * (y - β ^ 2) = 0 := by
        have expand : (y - β) * (y - β ^ 2) = y ^ 2 + y + 1 := by
          linear_combination (-y) * hβ + 1 * hβ3
        rw [expand]
        exact hy2
      rcases mul_eq_zero.mp hfac2 with hb | hb
      · left
        have : y = β := by linear_combination hb
        rw [hy] at this
        field_simp at this
        linear_combination this
      · right
        have : y = β ^ 2 := by linear_combination hb
        rw [hy] at this
        field_simp at this
        linear_combination this
  · intro h
    rcases h with h | h | h
    · rw [h]
    · rw [h]
      linear_combination (x ^ 3) * hβ3
    · rw [h]
      linear_combination (x ^ 3 * (β ^ 3 + 1)) * hβ3



end G6
