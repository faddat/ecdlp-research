import Mathlib

/-!
# T-0939 (R11.3): Free Action of the Order-4 Scalar Group and Orbit Count `(r - 1) / 4` on `ZMod r`

For any prime `r ≥ 5` and `lam : ZMod r` with `lam ^ 2 = -1`, we prove in Lean 4
(with 0 `sorry` and standard axioms only):
1. `orderOf_lamUnit`: the unit `g = lam` in `(ZMod r)ˣ` has exact order `4`.
2. `quarticList_nodup` and `card_quarticFinset`: the four scalars `{1, -1, lam, -lam}`
   are pairwise distinct (cardinality `4`) and coincide with `G = Subgroup.zpowers lam`.
3. `card_quarticGroup` and `four_dvd_r_sub_one`: `Fintype.card G = 4` and `4 ∣ r - 1`.
4. `quarticGroup_action_free` and `quarticGroup_action_nonzero_free`: `G` acts freely on
   `(ZMod r)ˣ` and on nonzero elements `{x : ZMod r // x ≠ 0}` (trivial stabilizers).
5. `card_orbits_units` and `card_orbits_nonzero`: the number of orbits of `G` on `(ZMod r)ˣ`
   and on `{x : ZMod r // x ≠ 0}` is exactly `(r - 1) / 4`, with `|orbits| * 4 = r - 1`.
-/

namespace QuarticFreeAction

section GeneralPrime

variable {r : ℕ} [Fact (Nat.Prime r)]

/-- The unit `g = lam` in `(ZMod r)ˣ` when `lam ^ 2 = -1`. -/
def lamUnit (lam : ZMod r) (hlam : lam ^ 2 = -1) : (ZMod r)ˣ where
  val := lam
  inv := -lam
  val_inv := by
    calc lam * (-lam) = -(lam ^ 2) := by ring
      _ = -(-1) := by rw [hlam]
      _ = 1 := by ring
  inv_val := by
    calc (-lam) * lam = -(lam ^ 2) := by ring
      _ = -(-1) := by rw [hlam]
      _ = 1 := by ring

@[simp]
lemma lamUnit_val (lam : ZMod r) (hlam : lam ^ 2 = -1) :
    ((lamUnit lam hlam : (ZMod r)ˣ) : ZMod r) = lam := rfl

theorem lamUnit_pow_two (lam : ZMod r) (hlam : lam ^ 2 = -1) :
    (lamUnit lam hlam) ^ 2 = -1 := by
  ext
  simp only [Units.val_pow_eq_pow_val, lamUnit_val, Units.val_neg, Units.val_one]
  exact hlam

theorem lamUnit_pow_four (lam : ZMod r) (hlam : lam ^ 2 = -1) :
    (lamUnit lam hlam) ^ 4 = 1 := by
  ext
  simp only [Units.val_pow_eq_pow_val, lamUnit_val, Units.val_one]
  calc lam ^ 4 = (lam ^ 2) ^ 2 := by ring
    _ = (-1) ^ 2 := by rw [hlam]
    _ = 1 := by ring

private lemma two_ne_zero_zmod (hr : 5 ≤ r) : (2 : ZMod r) ≠ 0 := by
  intro h2
  have hdvd : r ∣ 2 := (ZMod.natCast_eq_zero_iff 2 r).mp (by simpa using h2)
  have hle : r ≤ 2 := Nat.le_of_dvd (by decide) hdvd
  omega

/-- Exact order of `g = lam` in `(ZMod r)ˣ` is 4 for prime `r ≥ 5`. -/
theorem orderOf_lamUnit (hr : 5 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 = -1) :
    orderOf (lamUnit lam hlam) = 4 := by
  set g := lamUnit lam hlam
  have hg4 : g ^ 4 = 1 := lamUnit_pow_four lam hlam
  have hdvd : orderOf g ∣ 4 := orderOf_dvd_of_pow_eq_one hg4
  have hpos : 0 < orderOf g := orderOf_pos g
  have hne1 : orderOf g ≠ 1 := by
    intro h1
    have hg1 : g = 1 := orderOf_eq_one_iff.mp h1
    have hval : (lam : ZMod r) = 1 := by simpa [g] using congrArg Units.val hg1
    have h2 : (2 : ZMod r) = 0 := by rw [hval] at hlam; linear_combination hlam
    exact two_ne_zero_zmod hr h2
  have hne2 : orderOf g ≠ 2 := by
    intro h2
    have hg2 : g ^ 2 = 1 := by rw [← h2]; exact pow_orderOf_eq_one g
    have hneg : (-1 : (ZMod r)ˣ) = 1 := by rw [← lamUnit_pow_two lam hlam]; exact hg2
    have hval : (-1 : ZMod r) = 1 := by simpa using congrArg Units.val hneg
    have h2z : (2 : ZMod r) = 0 := by linear_combination -hval
    exact two_ne_zero_zmod hr h2z
  have hle4 : orderOf g ≤ 4 := Nat.le_of_dvd (by decide) hdvd
  interval_cases h : orderOf g <;> simp_all

/-! ### Pairwise Distinctness of `{1, -1, lam, -lam}` -/

theorem pow_lam_injOn (hr : 5 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 = -1)
    {i j : ℕ} (hi : i < 4) (hj : j < 4) (heq : lam ^ i = lam ^ j) : i = j := by
  set g := lamUnit lam hlam
  have hord : orderOf g = 4 := orderOf_lamUnit hr lam hlam
  have hgu : g ^ i = g ^ j := by
    ext
    simpa [g, Units.val_pow_eq_pow_val] using heq
  have hmod : i ≡ j [MOD orderOf g] := pow_eq_pow_iff_modEq.mp hgu
  rw [hord] at hmod
  change i % 4 = j % 4 at hmod
  omega

private lemma lam_pows (lam : ZMod r) (hlam : lam ^ 2 = -1) :
    lam ^ 0 = 1 ∧ lam ^ 1 = lam ∧ lam ^ 2 = -1 ∧ lam ^ 3 = -lam := by
  refine ⟨by ring, by ring, hlam, ?_⟩
  calc lam ^ 3 = (lam ^ 2) * lam := by ring
    _ = (-1) * lam := by rw [hlam]
    _ = -lam := by ring

theorem quarticList_nodup (hr : 5 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 = -1) :
    ([1, -1, lam, -lam] : List (ZMod r)).Nodup := by
  have ⟨h0, h1, h2, h3⟩ := lam_pows lam hlam
  have hmap : ([1, -1, lam, -lam] : List (ZMod r)) =
      ([0, 2, 1, 3] : List ℕ).map (fun i => lam ^ i) := by
    simp only [List.map_cons, List.map_nil, h0, h1, h2, h3]
  rw [hmap, List.nodup_map_iff_inj_on (by decide)]
  intro i hi j hj heq
  have hi4 : i < 4 := by simp at hi; omega
  have hj4 : j < 4 := by simp at hj; omega
  exact pow_lam_injOn hr lam hlam hi4 hj4 heq

theorem card_quarticFinset (hr : 5 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 = -1) :
    ({1, -1, lam, -lam} : Finset (ZMod r)).card = 4 := by
  have hnd := quarticList_nodup hr lam hlam
  have hto : ([1, -1, lam, -lam] : List (ZMod r)).toFinset =
      ({1, -1, lam, -lam} : Finset (ZMod r)) := by
    ext x; simp
  rw [← hto, List.toFinset_card_of_nodup hnd]
  rfl

/-! ### Subgroup `G = ⟨lam⟩`, Divisibility `4 ∣ r - 1`, Free Action, and Orbit Count `(r - 1) / 4` -/

abbrev quarticGroup (lam : ZMod r) (hlam : lam ^ 2 = -1) : Subgroup (ZMod r)ˣ :=
  Subgroup.zpowers (lamUnit lam hlam)

theorem card_quarticGroup (hr : 5 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 = -1) :
    Fintype.card (quarticGroup lam hlam) = 4 := by
  rw [Fintype.card_zpowers, orderOf_lamUnit hr lam hlam]

theorem card_zmod_units_eq : Fintype.card (ZMod r)ˣ = r - 1 := by
  rw [ZMod.card_units_eq_totient, Nat.totient_prime Fact.out]

/-- Lagrange divisibility: `4 ∣ r - 1`. -/
theorem four_dvd_r_sub_one (hr : 5 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 = -1) :
    4 ∣ r - 1 := by
  have hd := orderOf_dvd_card (x := lamUnit lam hlam)
  rw [orderOf_lamUnit hr lam hlam, card_zmod_units_eq] at hd
  exact hd

/-- Left multiplication by `G = ⟨lam⟩` on `(ZMod r)ˣ` is free. -/
theorem quarticGroup_action_free (lam : ZMod r) (hlam : lam ^ 2 = -1)
    (h : quarticGroup lam hlam) (x : (ZMod r)ˣ) :
    h • x = x ↔ h = 1 := by
  constructor
  · intro hx
    have hmul : (h : (ZMod r)ˣ) * x = 1 * x := by rw [one_mul]; exact hx
    exact Subtype.ext (mul_right_cancel hmul)
  · rintro rfl
    exact one_smul _ x

theorem stabilizer_quarticGroup_eq_bot (lam : ZMod r) (hlam : lam ^ 2 = -1)
    (x : (ZMod r)ˣ) :
    MulAction.stabilizer (quarticGroup lam hlam) x = ⊥ := by
  ext h
  simp [MulAction.mem_stabilizer_iff, quarticGroup_action_free lam hlam h x]

/-- Exact orbit-count identity on `(ZMod r)ˣ`: `|orbits| * 4 = r - 1`. -/
theorem card_orbits_units_mul_four (hr : 5 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 = -1) :
    Fintype.card (MulAction.orbitRel.Quotient (quarticGroup lam hlam) (ZMod r)ˣ) * 4 = r - 1 := by
  classical
  set H := quarticGroup lam hlam
  have hburn := MulAction.sum_card_fixedBy_eq_card_orbits_mul_card_group H (ZMod r)ˣ
  have hsum : (∑ h : H, Fintype.card (MulAction.fixedBy (ZMod r)ˣ h)) = Fintype.card (ZMod r)ˣ := by
    rw [Finset.sum_eq_single (1 : H)]
    · exact Fintype.card_congr
        { toFun := Subtype.val
          invFun := fun x => ⟨x, one_smul _ x⟩
          left_inv := fun _ => rfl
          right_inv := fun _ => rfl }
    · intro h _ hne
      exact Fintype.card_eq_zero_iff.mpr
        ⟨fun ⟨x, hx⟩ => hne ((quarticGroup_action_free lam hlam h x).mp hx)⟩
    · intro hmem; exact absurd (Finset.mem_univ 1) hmem
  rw [hsum, card_zmod_units_eq, card_quarticGroup hr lam hlam] at hburn
  exact hburn.symm

/-- Exact orbit count on `(ZMod r)ˣ`: `|orbits| = (r - 1) / 4`. -/
theorem card_orbits_units (hr : 5 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 = -1) :
    Fintype.card (MulAction.orbitRel.Quotient (quarticGroup lam hlam) (ZMod r)ˣ) = (r - 1) / 4 := by
  have hmul := card_orbits_units_mul_four hr lam hlam
  omega

/-- Action of `G = ⟨lam⟩` on nonzero residues `{x : ZMod r // x ≠ 0}` by multiplication. -/
instance quarticMulActionNonzero (lam : ZMod r) (hlam : lam ^ 2 = -1) :
    MulAction (quarticGroup lam hlam) {x : ZMod r // x ≠ 0} where
  smul h x := ⟨((h : (ZMod r)ˣ) : ZMod r) * x.1, mul_ne_zero ((h : (ZMod r)ˣ).ne_zero) x.2⟩
  one_smul x := Subtype.ext (one_mul x.1)
  mul_smul h₁ h₂ x := Subtype.ext (mul_assoc _ _ _)

/-- Free action of `G` on nonzero elements `{x : ZMod r // x ≠ 0}`. -/
theorem quarticGroup_action_nonzero_free (lam : ZMod r) (hlam : lam ^ 2 = -1)
    (h : quarticGroup lam hlam) (x : {x : ZMod r // x ≠ 0}) :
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

/-- Exact orbit count on nonzero residues `{x : ZMod r // x ≠ 0}`: `|orbits| = (r - 1) / 4`. -/
theorem card_orbits_nonzero (hr : 5 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 = -1)
    [Fintype (MulAction.orbitRel.Quotient (quarticGroup lam hlam) {x : ZMod r // x ≠ 0})] :
    Fintype.card (MulAction.orbitRel.Quotient (quarticGroup lam hlam) {x : ZMod r // x ≠ 0}) =
      (r - 1) / 4 := by
  classical
  set H := quarticGroup lam hlam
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
      exact Fintype.card_eq_zero_iff.mpr
        ⟨fun ⟨x, hx⟩ => hne ((quarticGroup_action_nonzero_free lam hlam h x).mp hx)⟩
    · intro hmem; exact absurd (Finset.mem_univ 1) hmem
  rw [hsum, card_nonzero_eq, card_quarticGroup hr lam hlam] at hburn
  have hmul : Fintype.card (MulAction.orbitRel.Quotient H {x : ZMod r // x ≠ 0}) * 4 = r - 1 := by
    convert hburn.symm
  change Fintype.card (MulAction.orbitRel.Quotient H {x : ZMod r // x ≠ 0}) = (r - 1) / 4
  omega

end GeneralPrime

end QuarticFreeAction
