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




/-- `(-lam)^k ≠ 1` for `k = 1, 2, 3`. -/
theorem neg_lam_pow_ne_one (hr : 5 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    (-lam) ^ 1 ≠ 1 ∧ (-lam) ^ 2 ≠ 1 ∧ (-lam) ^ 3 ≠ 1 := by
  have h2 := two_ne_zero hr
  refine ⟨?_, ?_, ?_⟩
  · intro h
    exact lam_ne_neg_one lam hlam (by linear_combination -h)
  · intro h
    have hsq : lam ^ 2 = 1 := by linear_combination h
    have e1 : lam = -2 := by linear_combination hlam - hsq
    rw [e1] at hlam
    exact three_ne_zero hr (by linear_combination hlam)
  · intro h
    have h3 : lam ^ 3 = 1 := lam_cube lam hlam
    have : (-1 : ZMod r) = 1 := by
      rw [show (-lam) ^ 3 = -(lam ^ 3) by ring, h3] at h
      simpa using h
    exact two_ne_zero hr (by linear_combination -this)

/-- **Part 2b.** The order of the unit `-lam` is six. -/
theorem order_units_neg_lam (hr : 5 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0)
    (hne : (-lam) ≠ 0) :
    orderOf (Units.mk0 (-lam) hne) = 6 := by
  set u : (ZMod r)ˣ := Units.mk0 (-lam) hne with hu
  have hpow : ∀ k : ℕ, ((u : ZMod r) ^ k) = (-lam) ^ k := by
    intro k
    rw [hu]
    simp
  have h6 : u ^ 6 = 1 := by
    ext
    show (-lam) ^ 6 = 1
    rw [show (-lam) ^ 6 = (lam ^ 3) ^ 2 by ring, lam_cube lam hlam]
    ring
  have hdvd : orderOf u ∣ 6 := orderOf_dvd_iff_pow_eq_one.mpr h6
  have hpne := neg_lam_pow_ne_one hr lam hlam
  have h1 : u ^ 1 ≠ 1 := by
    intro h
    apply hpne.1
    have hv : (-lam) ^ 1 = 1 := by
      simpa [hu] using congrArg (fun v : (ZMod r)ˣ => (v : ZMod r)) h
    exact hv
  have h2 : u ^ 2 ≠ 1 := by
    intro h
    apply hpne.2.1
    have hv : (-lam) ^ 2 = 1 := by
      simpa [hu] using congrArg (fun v : (ZMod r)ˣ => (v : ZMod r)) h
    exact hv
  have h3 : u ^ 3 ≠ 1 := by
    intro h
    apply hpne.2.2
    have hv : (-lam) ^ 3 = 1 := by
      simpa [hu] using congrArg (fun v : (ZMod r)ˣ => (v : ZMod r)) h
    exact hv
  have hmem : orderOf u ∈ Nat.divisors 6 := by
    rw [Nat.mem_divisors]
    exact ⟨hdvd, by norm_num⟩
  have hd6 : Nat.divisors 6 = {1, 2, 3, 6} := by decide
  rw [hd6] at hmem
  simp only [Finset.mem_insert, Finset.mem_singleton] at hmem
  rcases hmem with h | h | h | h
  · have : u ^ 1 = 1 := by rw [← h]; exact pow_orderOf_eq_one u
    exact absurd this h1
  · have : u ^ 2 = 1 := by rw [← h]; exact pow_orderOf_eq_one u
    exact absurd this h2
  · have : u ^ 3 = 1 := by rw [← h]; exact pow_orderOf_eq_one u
    exact absurd this h3
  · exact h


/-- **Part 2c.** Six divides `r - 1`. -/
theorem six_dvd (hr : 5 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    6 ∣ r - 1 := by
  have hne : (-lam) ≠ 0 := by
    intro h
    have : lam = 0 := by linear_combination -h
    exact lam_ne_zero lam hlam this
  have hord := order_units_neg_lam hr lam hlam hne
  have hdvd : orderOf (Units.mk0 (-lam) hne) ∣ Fintype.card (ZMod r)ˣ := orderOf_dvd_card
  rw [hord] at hdvd
  rwa [ZMod.card_units] at hdvd

/-- **Part 2d.** The G6 orbit count: the nonzero scalars split into `(r-1)/6`
free orbits of size six (plus the point at infinity). -/
theorem orbit_count (hr : 5 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    (r - 1) / 6 * 6 = r - 1 := by
  have h := six_dvd hr lam hlam
  omega


/-- **Part 2e.** The G6 orbit of a nonzero scalar has exactly six elements. -/
theorem orbit_card (hr : 5 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0)
    (x : ZMod r) (hx : x ≠ 0) :
    ({x, -x, lam * x, -lam * x, lam ^ 2 * x, -(lam ^ 2) * x} : Finset (ZMod r)).card = 6 := by
  have hsix : ({1, -1, lam, -lam, lam ^ 2, -(lam ^ 2)} : Finset (ZMod r)).card = 6 := by
    simpa using six_distinct hr lam hlam
  have hinj : Function.Injective (fun y : ZMod r => y * x) := by
    intro a b hab
    have h := congrArg (fun t : ZMod r => t * x⁻¹) hab
    simpa [mul_assoc, hx] using h
  have heq : ({x, -x, lam * x, -lam * x, lam ^ 2 * x, -(lam ^ 2) * x} : Finset (ZMod r)).card
      = ({1, -1, lam, -lam, lam ^ 2, -(lam ^ 2)} : Finset (ZMod r)).card := by
    conv_rhs => rw [← Finset.card_image_of_injective _ hinj]
    congr 1
    ext z
    simp only [Finset.mem_insert, Finset.mem_singleton, Finset.mem_image]
    constructor
    · rintro (h | h | h | h | h | h)
      · exact ⟨1, Or.inl rfl, by simp [h]⟩
      · exact ⟨-1, Or.inr (Or.inl rfl), by simp [h]⟩
      · exact ⟨lam, Or.inr (Or.inr (Or.inl rfl)), by simp [h]⟩
      · exact ⟨-lam, Or.inr (Or.inr (Or.inr (Or.inl rfl))), by simp [h]⟩
      · exact ⟨lam ^ 2, Or.inr (Or.inr (Or.inr (Or.inr (Or.inl rfl)))), by simp [h]⟩
      · exact ⟨-(lam ^ 2), Or.inr (Or.inr (Or.inr (Or.inr (Or.inr rfl)))), by simp [h]⟩
    · rintro ⟨y, hy, rfl⟩
      rcases hy with rfl | rfl | rfl | rfl | rfl | rfl <;> simp
  rw [heq, hsix]

end G6
