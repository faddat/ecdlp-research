import Mathlib

namespace G6Free

variable {F : Type*} [Field F]

theorem cube_eq_one {l : F} (h : l^2 + l + 1 = 0) : l^3 = 1 := by
  linear_combination (l - 1) * h

theorem ne_one_neg_one (l : F) (h : l^2 + l + 1 = 0) (h2 : (2:F) ≠ 0) (h3 : (3:F) ≠ 0) :
    (1:F) ≠ (-1:F) := by
  intro hyp
  apply h2
  linear_combination ((-1:F) * l + (-1:F) * l^2) * hyp + ((2:F)) * h

theorem ne_one_l (l : F) (h : l^2 + l + 1 = 0) (h2 : (2:F) ≠ 0) (h3 : (3:F) ≠ 0) :
    (1:F) ≠ l := by
  intro hyp
  apply h3
  linear_combination ((-1:F) * l + (-2:F) * l^2) * hyp + ((3:F) + (-2:F) * l) * h

theorem ne_one_neg_l (l : F) (h : l^2 + l + 1 = 0) (h2 : (2:F) ≠ 0) (h3 : (3:F) ≠ 0) :
    (1:F) ≠ (-l) := by
  intro hyp
  have h1 : (1:F) = 0 := by linear_combination ((-2:F) + (-3:F) * l + (-2:F) * l^2) * hyp + ((3:F) + (2:F) * l) * h
  exact one_ne_zero h1

theorem ne_one_sq (l : F) (h : l^2 + l + 1 = 0) (h2 : (2:F) ≠ 0) (h3 : (3:F) ≠ 0) :
    (1:F) ≠ (l^2) := by
  intro hyp
  apply h3
  linear_combination ((1:F) + (-1:F) * l) * hyp + ((2:F) + (-1:F) * l) * h

theorem ne_one_neg_sq (l : F) (h : l^2 + l + 1 = 0) (h2 : (2:F) ≠ 0) (h3 : (3:F) ≠ 0) :
    (1:F) ≠ (-l^2) := by
  intro hyp
  have h1 : (1:F) = 0 := by linear_combination ((1:F) + (1:F) * l) * hyp + ((-1:F) * l) * h
  exact one_ne_zero h1

theorem ne_neg_one_l (l : F) (h : l^2 + l + 1 = 0) (h2 : (2:F) ≠ 0) (h3 : (3:F) ≠ 0) :
    (-1:F) ≠ l := by
  intro hyp
  have h1 : (1:F) = 0 := by linear_combination ((-3:F) + (-2:F) * l + (-3:F) * l^2) * hyp + ((-2:F) + (-3:F) * l) * h
  exact one_ne_zero h1

theorem ne_neg_one_neg_l (l : F) (h : l^2 + l + 1 = 0) (h2 : (2:F) ≠ 0) (h3 : (3:F) ≠ 0) :
    (-1:F) ≠ (-l) := by
  intro hyp
  apply h3
  linear_combination ((-3:F) + (-2:F) * l + (-1:F) * l^2) * hyp + ((1:F) * l) * h

theorem ne_neg_one_sq (l : F) (h : l^2 + l + 1 = 0) (h2 : (2:F) ≠ 0) (h3 : (3:F) ≠ 0) :
    (-1:F) ≠ (l^2) := by
  intro hyp
  have h1 : (1:F) = 0 := by linear_combination ((-1:F) + (-1:F) * l) * hyp + ((-1:F) * l) * h
  exact one_ne_zero h1

theorem ne_neg_one_neg_sq (l : F) (h : l^2 + l + 1 = 0) (h2 : (2:F) ≠ 0) (h3 : (3:F) ≠ 0) :
    (-1:F) ≠ (-l^2) := by
  intro hyp
  apply h3
  linear_combination ((-1:F) + (1:F) * l) * hyp + ((2:F) + (-1:F) * l) * h

theorem ne_l_neg_l (l : F) (h : l^2 + l + 1 = 0) (h2 : (2:F) ≠ 0) (h3 : (3:F) ≠ 0) :
    l ≠ (-l) := by
  intro hyp
  apply h2
  linear_combination ((-2:F) + (-2:F) * l + (-1:F) * l^2) * hyp + ((2:F) + (2:F) * l) * h

theorem ne_l_sq (l : F) (h : l^2 + l + 1 = 0) (h2 : (2:F) ≠ 0) (h3 : (3:F) ≠ 0) :
    l ≠ (l^2) := by
  intro hyp
  apply h3
  linear_combination ((-1:F) + (-2:F) * l) * hyp + ((3:F) + (-2:F) * l) * h

theorem ne_l_neg_sq (l : F) (h : l^2 + l + 1 = 0) (h2 : (2:F) ≠ 0) (h3 : (3:F) ≠ 0) :
    l ≠ (-l^2) := by
  intro hyp
  have h1 : (1:F) = 0 := by linear_combination ((-1:F)) * hyp + ((1:F)) * h
  exact one_ne_zero h1

theorem ne_neg_l_sq (l : F) (h : l^2 + l + 1 = 0) (h2 : (2:F) ≠ 0) (h3 : (3:F) ≠ 0) :
    (-l) ≠ (l^2) := by
  intro hyp
  have h1 : (1:F) = 0 := by linear_combination ((1:F)) * hyp + ((1:F)) * h
  exact one_ne_zero h1

theorem ne_neg_l_neg_sq (l : F) (h : l^2 + l + 1 = 0) (h2 : (2:F) ≠ 0) (h3 : (3:F) ≠ 0) :
    (-l) ≠ (-l^2) := by
  intro hyp
  apply h3
  linear_combination ((1:F) + (2:F) * l) * hyp + ((3:F) + (-2:F) * l) * h

theorem ne_sq_neg_sq (l : F) (h : l^2 + l + 1 = 0) (h2 : (2:F) ≠ 0) (h3 : (3:F) ≠ 0) :
    (l^2) ≠ (-l^2) := by
  intro hyp
  apply h2
  linear_combination ((1:F) * l) * hyp + ((2:F) + (-2:F) * l) * h

theorem six_distinct (l : F) (h : l^2 + l + 1 = 0) (h2 : (2:F) ≠ 0) (h3 : (3:F) ≠ 0) :
    (1:F) ≠ (-1:F) ∧
    (1:F) ≠ l ∧
    (1:F) ≠ (-l) ∧
    (1:F) ≠ (l^2) ∧
    (1:F) ≠ (-l^2) ∧
    (-1:F) ≠ l ∧
    (-1:F) ≠ (-l) ∧
    (-1:F) ≠ (l^2) ∧
    (-1:F) ≠ (-l^2) ∧
    l ≠ (-l) ∧
    l ≠ (l^2) ∧
    l ≠ (-l^2) ∧
    (-l) ≠ (l^2) ∧
    (-l) ≠ (-l^2) ∧
    (l^2) ≠ (-l^2) := by
  exact ⟨ne_one_neg_one l h h2 h3, ne_one_l l h h2 h3, ne_one_neg_l l h h2 h3, ne_one_sq l h h2 h3, ne_one_neg_sq l h h2 h3, ne_neg_one_l l h h2 h3, ne_neg_one_neg_l l h h2 h3, ne_neg_one_sq l h h2 h3, ne_neg_one_neg_sq l h h2 h3, ne_l_neg_l l h h2 h3, ne_l_sq l h h2 h3, ne_l_neg_sq l h h2 h3, ne_neg_l_sq l h h2 h3, ne_neg_l_neg_sq l h h2 h3, ne_sq_neg_sq l h h2 h3⟩


/-! ### The class invariant t = x^3 -/

/-- Two points lie in the same G6 class if one is the image of the other under
`(x,y) ↦ (β^i x, ε y)` with `i ∈ {0,1,2}` and `ε = ±1`. -/
def SameClass (β : F) (P Q : F × F) : Prop :=
  ∃ i : Fin 3, ∃ ε : F, (ε = 1 ∨ ε = -1) ∧ Q.1 = β ^ (i : ℕ) * P.1 ∧ Q.2 = ε * P.2

theorem same_class_iff_cube (β b : F) (hβ : β^2 + β + 1 = 0) (P Q : F × F)
    (hP : P.2^2 = P.1^3 + b) (hQ : Q.2^2 = Q.1^3 + b) (hx : P.1 ≠ 0) :
    SameClass β P Q ↔ P.1^3 = Q.1^3 := by
  have hb3 : β^3 = 1 := cube_eq_one hβ
  constructor
  · rintro ⟨i, ε, hε, h1, -⟩
    rw [h1, mul_pow, ← pow_mul, mul_comm (i : ℕ) 3, pow_mul, hb3, one_pow, one_mul]
  · intro hcube
    have hw : (Q.1 / P.1)^3 = 1 := by
      rw [div_pow, ← hcube]; exact div_self (pow_ne_zero 3 hx)
    set w := Q.1 / P.1 with hwdef
    have hQ1 : Q.1 = w * P.1 := by rw [hwdef]; field_simp
    have hfac : (w - 1) * (w - β) * (w - β^2) = 0 := by
      linear_combination hw + (-w^2 + w * β) * hβ - hb3
    have hy : (Q.2 - P.2) * (Q.2 + P.2) = 0 := by
      linear_combination hQ - hP - hcube
    have hsign : ∃ ε : F, (ε = 1 ∨ ε = -1) ∧ Q.2 = ε * P.2 := by
      rcases mul_eq_zero.mp hy with h | h
      · exact ⟨1, Or.inl rfl, by rw [one_mul]; linear_combination h⟩
      · exact ⟨-1, Or.inr rfl, by linear_combination h⟩
    obtain ⟨ε, hε, hy2⟩ := hsign
    rcases mul_eq_zero.mp hfac with h | h
    · rcases mul_eq_zero.mp h with h | h
      · refine ⟨0, ε, hε, ?_, hy2⟩
        show Q.1 = β ^ 0 * P.1
        linear_combination hQ1 + P.1 * h
      · refine ⟨1, ε, hε, ?_, hy2⟩
        show Q.1 = β ^ 1 * P.1
        linear_combination hQ1 + P.1 * h
    · refine ⟨2, ε, hε, ?_, hy2⟩
      show Q.1 = β ^ 2 * P.1
      linear_combination hQ1 + P.1 * h

/-- Unconditional corollary: with a primitive cube root of unity, the only x-coordinates sharing a
cube with `x1 ≠ 0` are `x1, β x1, β² x1`. -/
theorem cube_roots (β x1 x2 : F) (hβ : β^2 + β + 1 = 0) (hx : x1 ≠ 0) (h : x1^3 = x2^3) :
    x2 = x1 ∨ x2 = β * x1 ∨ x2 = β^2 * x1 := by
  have hb3 : β^3 = 1 := cube_eq_one hβ
  have hw : (x2 / x1)^3 = 1 := by
    rw [div_pow, ← h]; exact div_self (pow_ne_zero 3 hx)
  set w := x2 / x1 with hwdef
  have hx2 : x2 = w * x1 := by rw [hwdef]; field_simp
  have hfac : (w - 1) * (w - β) * (w - β^2) = 0 := by
    linear_combination hw + (-w^2 + w * β) * hβ - hb3
  rcases mul_eq_zero.mp hfac with h | h
  · rcases mul_eq_zero.mp h with h | h
    · left; rw [hx2]; linear_combination x1 * h
    · right; left; rw [hx2]; linear_combination x1 * h
  · right; right; rw [hx2]; linear_combination x1 * h


/-- Version with the primitive-root hypotheses of the task: `l^3 = 1`, `l ≠ 1`, `2 ≠ 0`. -/
theorem six_distinct_of_primitive (l : F) (h3l : l^3 = 1) (hne : l ≠ 1) (h2 : (2:F) ≠ 0) :
    (1:F) ≠ -1 ∧ (1:F) ≠ l ∧ (1:F) ≠ -l ∧ (1:F) ≠ l^2 ∧ (1:F) ≠ -l^2 ∧
    (-1:F) ≠ l ∧ (-1:F) ≠ -l ∧ (-1:F) ≠ l^2 ∧ (-1:F) ≠ -l^2 ∧
    l ≠ -l ∧ l ≠ l^2 ∧ l ≠ -l^2 ∧ -l ≠ l^2 ∧ -l ≠ -l^2 ∧ l^2 ≠ -l^2 := by
  have hsub : l - 1 ≠ 0 := sub_ne_zero.mpr hne
  have h : l^2 + l + 1 = 0 := by
    have : (l - 1) * (l^2 + l + 1) = 0 := by linear_combination h3l
    exact (mul_eq_zero.mp this).resolve_left hsub
  have h3 : (3:F) ≠ 0 := by
    intro h30
    apply hsub
    have : (l - 1)^3 = 0 := by linear_combination h3l + (-1 : F) * h30 * 0 + (-(l^2) + l) * h30 + 0
    exact pow_eq_zero_iff (by norm_num) |>.mp this
  exact six_distinct l h h2 h3

/-! ### The order-6 scalar group and the orbit count on ZMod r -/

section Orbit

variable (r : ℕ) [hr : Fact r.Prime]

theorem two_ne_zero_of_ge (h5 : 5 ≤ r) : (2 : ZMod r) ≠ 0 := by
  intro h
  have h' : ((2 : ℕ) : ZMod r) = 0 := by exact_mod_cast h
  have hd := (CharP.cast_eq_zero_iff (ZMod r) r 2).mp h'
  have := Nat.le_of_dvd (by norm_num) hd
  omega

theorem three_ne_zero_of_ge (h5 : 5 ≤ r) : (3 : ZMod r) ≠ 0 := by
  intro h
  have h' : ((3 : ℕ) : ZMod r) = 0 := by exact_mod_cast h
  have hd := (CharP.cast_eq_zero_iff (ZMod r) r 3).mp h'
  have := Nat.le_of_dvd (by norm_num) hd
  omega

variable {r} (l : ZMod r) (h : l^2 + l + 1 = 0) (h5 : 5 ≤ r)

include h in
theorem lam_ne_zero : l ≠ 0 := by
  intro h0
  rw [h0] at h
  simp at h

/-- The generator `-l` of the order-6 scalar group, as a unit. -/
noncomputable def gen (hl : l ≠ 0) : (ZMod r)ˣ := Units.mk0 (-l) (neg_ne_zero.mpr hl)

include h h5 in
theorem orderOf_gen : orderOf (gen l (lam_ne_zero l h)) = 6 := by
  have h2 := two_ne_zero_of_ge r h5
  have h3 := three_ne_zero_of_ge r h5
  have hc := cube_eq_one h
  have hval : ∀ m : ℕ, ((gen l (lam_ne_zero l h)) ^ m : (ZMod r)ˣ).val = (-l) ^ m := by
    intro m; simp [gen]
  rw [orderOf_eq_iff (by norm_num)]
  constructor
  · apply Units.ext
    rw [hval]
    simp only [Units.val_one]
    have : (-l) ^ 6 = (l^3)^2 := by ring
    rw [this, hc]; norm_num
  · intro m hm hm0 heq
    have he : (-l) ^ m = 1 := by rw [← hval, heq]; rfl
    interval_cases m
    · have e : -l = 1 := by simpa using he
      exact ne_one_neg_l l h h2 h3 e.symm
    · have e2 : (-l) ^ 2 = l ^ 2 := by ring
      rw [e2] at he
      exact ne_one_sq l h h2 h3 he.symm
    · have e3 : (-l) ^ 3 = -1 := by linear_combination (-1 : ZMod r) * hc
      rw [e3] at he
      exact ne_one_neg_one l h h2 h3 he.symm
    · have e4 : (-l) ^ 4 = l := by linear_combination l * hc
      rw [e4] at he
      exact ne_one_l l h h2 h3 he.symm
    · have e5 : (-l) ^ 5 = -l ^ 2 := by linear_combination (-l ^ 2) * hc
      rw [e5] at he
      exact ne_one_neg_sq l h h2 h3 he.symm


include h h5 in
theorem fixedBy_card (g : Subgroup.zpowers (gen l (lam_ne_zero l h))) :
    Nat.card (MulAction.fixedBy (ZMod r) g) = 1 + (if g = 1 then r - 1 else 0) := by
  classical
  by_cases hg : g = 1
  · subst hg
    rw [MulAction.fixedBy_one_eq_univ]
    simp [Nat.card_univ, ZMod.card r]
    have := hr.out.pos
    omega
  · have hne : ((g : (ZMod r)ˣ) : ZMod r) ≠ 1 := by
      intro h1
      apply hg
      apply Subtype.ext
      apply Units.ext
      simpa using h1
    have hset : MulAction.fixedBy (ZMod r) g = {0} := by
      ext a
      simp only [MulAction.mem_fixedBy, Set.mem_singleton_iff]
      constructor
      · intro ha
        have ha' : ((g : (ZMod r)ˣ) : ZMod r) * a = a := by
          have h0 := ha
          rw [Subgroup.smul_def, Units.smul_def, smul_eq_mul] at h0
          exact h0
        have : (((g : (ZMod r)ˣ) : ZMod r) - 1) * a = 0 := by linear_combination ha'
        rcases mul_eq_zero.mp this with h0 | h0
        · exact absurd (sub_eq_zero.mp h0) hne
        · exact h0
      · rintro rfl
        simp
    rw [hset]
    simp [hg]


include h h5 in
/-- Orbit count: the order-6 scalar group acts on `ZMod r` with exactly `(r-1)/6 + 1` orbits
(one orbit `{0}` plus `(r-1)/6` free orbits of size six). -/
theorem orbit_count :
    Nat.card (MulAction.orbitRel.Quotient (Subgroup.zpowers (gen l (lam_ne_zero l h))) (ZMod r))
      = (r - 1) / 6 + 1 := by
  classical
  set H := Subgroup.zpowers (gen l (lam_ne_zero l h)) with hH
  have hcardH : Nat.card H = 6 := by
    rw [hH, Nat.card_zpowers]; exact orderOf_gen l h h5
  have hb := MulAction.sum_card_fixedBy_eq_card_orbits_mul_card_group H (ZMod r)
  have hsum : ∑ g : H, Fintype.card (MulAction.fixedBy (ZMod r) g) = r + 5 := by
    have hterm : ∀ g : H, Fintype.card (MulAction.fixedBy (ZMod r) g)
        = 1 + (if g = 1 then r - 1 else 0) := by
      intro g
      rw [← Nat.card_eq_fintype_card]
      exact fixedBy_card l h h5 g
    rw [Finset.sum_congr rfl (fun g _ => hterm g)]
    rw [Finset.sum_add_distrib]
    simp only [Finset.sum_const, Finset.card_univ, smul_eq_mul, mul_one]
    rw [Finset.sum_ite_eq']
    simp only [Finset.mem_univ, if_true]
    rw [← Nat.card_eq_fintype_card, hcardH]
    have := hr.out.pos
    omega
  have hH6 : Fintype.card H = 6 := by rw [← Nat.card_eq_fintype_card]; exact hcardH
  rw [hsum, hH6] at hb
  have hq : Fintype.card (MulAction.orbitRel.Quotient H (ZMod r)) = Nat.card (MulAction.orbitRel.Quotient H (ZMod r)) := Nat.card_eq_fintype_card.symm
  rw [hq] at hb
  omega

include h h5 in
/-- The action of the order-6 scalar group on nonzero elements is free. -/
theorem free_on_nonzero (g : Subgroup.zpowers (gen l (lam_ne_zero l h))) (hg : g ≠ 1)
    (a : ZMod r) (ha : a ≠ 0) : g • a ≠ a := by
  intro hfix
  have hmem : a ∈ MulAction.fixedBy (ZMod r) g := hfix
  have hne : ((g : (ZMod r)ˣ) : ZMod r) ≠ 1 := by
    intro h1
    apply hg
    apply Subtype.ext
    apply Units.ext
    simpa using h1
  have h0 := hfix
  rw [Subgroup.smul_def, Units.smul_def, smul_eq_mul] at h0
  have : (((g : (ZMod r)ˣ) : ZMod r) - 1) * a = 0 := by linear_combination h0
  rcases mul_eq_zero.mp this with h1 | h1
  · exact hne (sub_eq_zero.mp h1)
  · exact ha h1

end Orbit

end G6Free
