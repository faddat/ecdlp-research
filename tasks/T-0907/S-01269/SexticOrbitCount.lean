import Mathlib

/-!
# T-0907 (R7.3): Free Action of the Order-6 Scalar Group on `(ZMod r)ˣ` and Orbit Count `(r - 1) / 6`

For any prime `r ≥ 7` and `lam : ZMod r` satisfying `lam ^ 2 + lam + 1 = 0`, we formalize
with zero `sorry` and standard axioms only:
1. `negLamUnit`: the unit `g = -lam` in `(ZMod r)ˣ` with `g ^ 3 = -1` and `g ^ 6 = 1`.
2. `orderOf_negLamUnit`: `orderOf g = 6` (excluding orders `1, 2, 3`).
3. `card_sexticGroup`: `Fintype.card (Subgroup.zpowers g) = 6`.
4. `six_dvd_r_sub_one`: `6 ∣ r - 1` (via `orderOf_dvd_card`, `ZMod.card_units_eq_totient`,
   and `Nat.totient_prime`).
5. `sexticGroup_action_free`: the left multiplication action of `H = Subgroup.zpowers g`
   on `(ZMod r)ˣ` is free (`h • x = x ↔ h = 1`, trivial stabilizers).
6. `card_orbits_units`: `Fintype.card (MulAction.orbitRel.Quotient H (ZMod r)ˣ) = (r - 1) / 6`
   via Burnside's lemma (`MulAction.sum_card_fixedBy_eq_card_orbits_mul_card_group`),
   together with `card_orbits_units_mul_six : |orbits| * 6 = r - 1`.
7. `card_orbits_nonzero`: exact orbit count `(r - 1) / 6` on nonzero residues `{x : ZMod r // x ≠ 0}`.
8. Decidable sanity checks for `r = 7, 13, 19`.
-/

namespace SexticOrbitCount

section GeneralPrime

variable {r : ℕ} [Fact (Nat.Prime r)]

private lemma lam_cube_eq_one (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    lam ^ 3 = 1 := by
  linear_combination (lam - 1) * hlam

private lemma neg_lam_pow_six (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    (-lam) ^ 6 = 1 := by
  have h3 := lam_cube_eq_one lam hlam
  calc (-lam) ^ 6 = (lam ^ 3) ^ 2 := by ring
    _ = 1 ^ 2 := by rw [h3]
    _ = 1 := by ring

/-- The unit `g = -lam` in `(ZMod r)ˣ` when `lam^2 + lam + 1 = 0`. -/
def negLamUnit (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) : (ZMod r)ˣ where
  val := -lam
  inv := -(lam ^ 2)
  val_inv := by
    have h3 := lam_cube_eq_one lam hlam
    calc (-lam) * -(lam ^ 2) = lam ^ 3 := by ring
      _ = 1 := h3
  inv_val := by
    have h3 := lam_cube_eq_one lam hlam
    calc -(lam ^ 2) * (-lam) = lam ^ 3 := by ring
      _ = 1 := h3

@[simp]
lemma negLamUnit_val (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    ((negLamUnit lam hlam : (ZMod r)ˣ) : ZMod r) = -lam := rfl

theorem negLamUnit_pow_three (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    (negLamUnit lam hlam) ^ 3 = -1 := by
  ext
  simp only [Units.val_pow_eq_pow_val, negLamUnit_val, Units.val_neg, Units.val_one]
  have h3 := lam_cube_eq_one lam hlam
  calc (-lam) ^ 3 = -(lam ^ 3) := by ring
    _ = -1 := by rw [h3]

theorem negLamUnit_pow_six (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    (negLamUnit lam hlam) ^ 6 = 1 := by
  ext
  simp only [Units.val_pow_eq_pow_val, negLamUnit_val, Units.val_one]
  exact neg_lam_pow_six lam hlam

private lemma two_ne_zero_zmod (hr : 7 ≤ r) : (2 : ZMod r) ≠ 0 := by
  intro h2
  have hdvd : r ∣ 2 := (ZMod.natCast_eq_zero_iff 2 r).mp (by simpa using h2)
  have hle : r ≤ 2 := Nat.le_of_dvd (by decide) hdvd
  omega

private lemma three_ne_zero_zmod (hr : 7 ≤ r) : (3 : ZMod r) ≠ 0 := by
  intro h3
  have hdvd : r ∣ 3 := (ZMod.natCast_eq_zero_iff 3 r).mp (by simpa using h3)
  have hle : r ≤ 3 := Nat.le_of_dvd (by decide) hdvd
  omega

theorem orderOf_negLamUnit (hr : 7 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    orderOf (negLamUnit lam hlam) = 6 := by
  set g := negLamUnit lam hlam
  have hg6 : g ^ 6 = 1 := negLamUnit_pow_six lam hlam
  have hdvd : orderOf g ∣ 6 := orderOf_dvd_of_pow_eq_one hg6
  have hpos : 0 < orderOf g := orderOf_pos g
  have hne1 : orderOf g ≠ 1 := by
    intro h1
    have hg1 : g = 1 := orderOf_eq_one_iff.mp h1
    have hval : (-lam : ZMod r) = 1 := by simpa [g] using congrArg Units.val hg1
    have hzero : (1 : ZMod r) = 0 := by linear_combination hlam + lam * hval
    exact one_ne_zero hzero
  have hne2 : orderOf g ≠ 2 := by
    intro h2
    have hg2 : g ^ 2 = 1 := by rw [← h2]; exact pow_orderOf_eq_one g
    have hval : (-lam : ZMod r) ^ 2 = 1 := by simpa [g] using congrArg Units.val hg2
    have hlam2 : lam ^ 2 = 1 := by linear_combination hval
    have hlam_eq : lam + 2 = 0 := by linear_combination hlam - hlam2
    have h3 : (3 : ZMod r) = 0 := by linear_combination hlam2 - (lam - 2) * hlam_eq
    exact three_ne_zero_zmod hr h3
  have hne3 : orderOf g ≠ 3 := by
    intro h3
    have hg3 : g ^ 3 = 1 := by rw [← h3]; exact pow_orderOf_eq_one g
    have hneg : (-1 : (ZMod r)ˣ) = 1 := by rw [← negLamUnit_pow_three lam hlam]; exact hg3
    have hval : (-1 : ZMod r) = 1 := by simpa using congrArg Units.val hneg
    have h2 : (2 : ZMod r) = 0 := by linear_combination -hval
    exact two_ne_zero_zmod hr h2
  have hle6 : orderOf g ≤ 6 := Nat.le_of_dvd (by decide) hdvd
  interval_cases h : orderOf g <;> simp_all

/-- The order-6 sextic subgroup `H = ⟨-lam⟩ ≤ (ZMod r)ˣ`. -/
abbrev sexticGroup (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) : Subgroup (ZMod r)ˣ :=
  Subgroup.zpowers (negLamUnit lam hlam)

theorem card_sexticGroup (hr : 7 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    Fintype.card (sexticGroup lam hlam) = 6 := by
  rw [Fintype.card_zpowers, orderOf_negLamUnit hr lam hlam]

theorem card_zmod_units_eq : Fintype.card (ZMod r)ˣ = r - 1 := by
  rw [ZMod.card_units_eq_totient, Nat.totient_prime Fact.out]

theorem six_dvd_r_sub_one (hr : 7 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    6 ∣ r - 1 := by
  have hd := orderOf_dvd_card (x := negLamUnit lam hlam)
  rw [orderOf_negLamUnit hr lam hlam, card_zmod_units_eq] at hd
  exact hd

/-- Left multiplication by `H = ⟨-lam⟩` on `(ZMod r)ˣ` is free. -/
theorem sexticGroup_action_free (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0)
    (h : sexticGroup lam hlam) (x : (ZMod r)ˣ) :
    h • x = x ↔ h = 1 := by
  constructor
  · intro hx
    have hmul : (h : (ZMod r)ˣ) * x = 1 * x := by rw [one_mul]; exact hx
    exact Subtype.ext (mul_right_cancel hmul)
  · rintro rfl
    exact one_smul _ x

theorem stabilizer_sexticGroup_eq_bot (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0)
    (x : (ZMod r)ˣ) :
    MulAction.stabilizer (sexticGroup lam hlam) x = ⊥ := by
  ext h
  simp [MulAction.mem_stabilizer_iff, sexticGroup_action_free lam hlam h x]

/-- Exact orbit-count identity via Burnside's lemma: `|orbits| * 6 = r - 1`. -/
theorem card_orbits_units_mul_six (hr : 7 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    Fintype.card (MulAction.orbitRel.Quotient (sexticGroup lam hlam) (ZMod r)ˣ) * 6 = r - 1 := by
  classical
  set H := sexticGroup lam hlam
  have hburn := MulAction.sum_card_fixedBy_eq_card_orbits_mul_card_group H (ZMod r)ˣ
  have hsum : (∑ h : H, Fintype.card (MulAction.fixedBy (ZMod r)ˣ h)) = Fintype.card (ZMod r)ˣ := by
    rw [Finset.sum_eq_single (1 : H)]
    · exact Fintype.card_congr
        { toFun := Subtype.val
          invFun := fun x => ⟨x, one_smul _ x⟩
          left_inv := fun _ => rfl
          right_inv := fun _ => rfl }
    · intro h _ hne
      exact Fintype.card_eq_zero_iff.mpr ⟨fun ⟨x, hx⟩ => hne ((sexticGroup_action_free lam hlam h x).mp hx)⟩
    · intro hmem; exact absurd (Finset.mem_univ 1) hmem
  rw [hsum, card_zmod_units_eq, card_sexticGroup hr lam hlam] at hburn
  exact hburn.symm

/-- Exact orbit count on `(ZMod r)ˣ`: `|orbits| = (r - 1) / 6`. -/
theorem card_orbits_units (hr : 7 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    Fintype.card (MulAction.orbitRel.Quotient (sexticGroup lam hlam) (ZMod r)ˣ) = (r - 1) / 6 := by
  have hmul := card_orbits_units_mul_six hr lam hlam
  omega

/-- Action of `H = ⟨-lam⟩` on nonzero residues `{x : ZMod r // x ≠ 0}` by multiplication. -/
instance sexticMulActionNonzero (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    MulAction (sexticGroup lam hlam) {x : ZMod r // x ≠ 0} where
  smul h x := ⟨((h : (ZMod r)ˣ) : ZMod r) * x.1, mul_ne_zero ((h : (ZMod r)ˣ).ne_zero) x.2⟩
  one_smul x := Subtype.ext (one_mul x.1)
  mul_smul h₁ h₂ x := Subtype.ext (mul_assoc _ _ _)

theorem sexticGroup_action_nonzero_free (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0)
    (h : sexticGroup lam hlam) (x : {x : ZMod r // x ≠ 0}) :
    h • x = x ↔ h = 1 := by
  constructor
  · intro hx
    have hval : ((h : (ZMod r)ˣ) : ZMod r) * x.1 = 1 * x.1 := by
      simpa [HSMul.hSMul, SMul.smul] using congrArg Subtype.val hx
    have hu : ((h : (ZMod r)ˣ) : ZMod r) = 1 := mul_right_cancel₀ x.2 hval
    exact Subtype.ext (Units.ext hu)
  · rintro rfl
    exact one_smul _ x

theorem card_nonzero_eq : Fintype.card {x : ZMod r // x ≠ 0} = r - 1 := by
  classical
  let e : (ZMod r)ˣ ≃ {x : ZMod r // x ≠ 0} :=
    { toFun := fun u => ⟨(u : ZMod r), u.ne_zero⟩
      invFun := fun x => Units.mk0 x.1 x.2
      left_inv := fun u => Units.ext rfl
      right_inv := fun x => Subtype.ext rfl }
  rw [← Fintype.card_congr e, card_zmod_units_eq]

/-- Exact orbit count on nonzero residues `{x : ZMod r // x ≠ 0}`: `|orbits| = (r - 1) / 6`. -/
theorem card_orbits_nonzero (hr : 7 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0)
    [Fintype (MulAction.orbitRel.Quotient (sexticGroup lam hlam) {x : ZMod r // x ≠ 0})] :
    Fintype.card (MulAction.orbitRel.Quotient (sexticGroup lam hlam) {x : ZMod r // x ≠ 0}) =
      (r - 1) / 6 := by
  classical
  set H := sexticGroup lam hlam
  have hburn := MulAction.sum_card_fixedBy_eq_card_orbits_mul_card_group H {x : ZMod r // x ≠ 0}
  have hsum : (∑ h : H, Fintype.card (MulAction.fixedBy {x : ZMod r // x ≠ 0} h)) =
      Fintype.card {x : ZMod r // x ≠ 0} := by
    rw [Finset.sum_eq_single (1 : H)]
    · exact Fintype.card_congr
        { toFun := Subtype.val
          invFun := fun x => ⟨x, one_smul _ x⟩
          left_inv := fun _ => rfl
          right_inv := fun _ => rfl }
    · intro h _ hne
      exact Fintype.card_eq_zero_iff.mpr ⟨fun ⟨x, hx⟩ => hne ((sexticGroup_action_nonzero_free lam hlam h x).mp hx)⟩
    · intro hmem; exact absurd (Finset.mem_univ 1) hmem
  rw [hsum, card_nonzero_eq, card_sexticGroup hr lam hlam] at hburn
  have hmul : Fintype.card (MulAction.orbitRel.Quotient H {x : ZMod r // x ≠ 0}) * 6 = r - 1 := by
    convert hburn.symm
  change Fintype.card (MulAction.orbitRel.Quotient H {x : ZMod r // x ≠ 0}) = (r - 1) / 6
  omega

end GeneralPrime

/-! ## Decidable Sanity Checks for `r = 7, 13, 19` -/

theorem sanity_r7 :
    Nat.Prime 7 ∧ 7 ≤ 7 ∧ ((2 : ZMod 7) ^ 2 + 2 + 1 = 0) ∧ 6 ∣ (7 - 1) ∧ (7 - 1) / 6 = 1 := by
  decide

theorem sanity_r13 :
    Nat.Prime 13 ∧ 7 ≤ 13 ∧ ((3 : ZMod 13) ^ 2 + 3 + 1 = 0) ∧ 6 ∣ (13 - 1) ∧ (13 - 1) / 6 = 2 := by
  decide

theorem sanity_r19 :
    Nat.Prime 19 ∧ 7 ≤ 19 ∧ ((7 : ZMod 19) ^ 2 + 7 + 1 = 0) ∧ 6 ∣ (19 - 1) ∧ (19 - 1) / 6 = 3 := by
  decide

private lemma root_r7 : (2 : ZMod 7) ^ 2 + 2 + 1 = 0 := by decide
private lemma root_r13 : (3 : ZMod 13) ^ 2 + 3 + 1 = 0 := by decide
private lemma root_r19 : (7 : ZMod 19) ^ 2 + 7 + 1 = 0 := by decide

theorem sanity_orbits_r7 [Fact (Nat.Prime 7)] :
    Fintype.card (MulAction.orbitRel.Quotient (sexticGroup (2 : ZMod 7) root_r7) (ZMod 7)ˣ) = 1 :=
  card_orbits_units (r := 7) (by omega) (2 : ZMod 7) root_r7

theorem sanity_orbits_r13 [Fact (Nat.Prime 13)] :
    Fintype.card (MulAction.orbitRel.Quotient (sexticGroup (3 : ZMod 13) root_r13) (ZMod 13)ˣ) = 2 :=
  card_orbits_units (r := 13) (by omega) (3 : ZMod 13) root_r13

theorem sanity_orbits_r19 [Fact (Nat.Prime 19)] :
    Fintype.card (MulAction.orbitRel.Quotient (sexticGroup (7 : ZMod 19) root_r19) (ZMod 19)ˣ) = 3 :=
  card_orbits_units (r := 19) (by omega) (7 : ZMod 19) root_r19

end SexticOrbitCount
