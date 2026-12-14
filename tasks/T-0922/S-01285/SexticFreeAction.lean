import Mathlib

/-!
# T-0922 (R8.3): Free Action of the Order-6 Scalar Group and Orbit Count `(r - 1) / 6` on `ZMod r`

For any prime `r ≥ 7` and `lam : ZMod r` with `lam ^ 2 + lam + 1 = 0`, we prove in Lean 4
(with 0 `sorry` and standard axioms only):
1. `orderOf_negLamUnit`: the unit `g = -lam` in `(ZMod r)ˣ` has exact order `6`.
2. `sexticList_nodup` and `card_sexticFinset`: the six scalars
   `{1, -1, lam, -lam, lam ^ 2, -lam ^ 2}` in `ZMod r` are pairwise distinct (cardinality `6`),
   and coincide with the image of `G = Subgroup.zpowers (-lam)` (`mem_sexticGroup_iff`).
3. `card_sexticGroup` and `six_dvd_r_sub_one`: `Fintype.card G = 6` and `6 ∣ r - 1`.
4. `sexticGroup_action_free` and `sexticGroup_action_nonzero_free`: `G` acts freely on
   `(ZMod r)ˣ` and on nonzero elements `{x : ZMod r // x ≠ 0}` (trivial stabilizers).
5. `card_orbits_units` and `card_orbits_nonzero`: the number of orbits of `G` on `(ZMod r)ˣ`
   and on `{x : ZMod r // x ≠ 0}` is exactly `(r - 1) / 6`, with `|orbits| * 6 = r - 1`.
-/

namespace SexticFreeAction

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

/-- Exact order of `g = -lam` in `(ZMod r)ˣ` is 6 for prime `r ≥ 7`. -/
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

/-! ### Pairwise Distinctness of `{1, -1, lam, -lam, lam^2, -lam^2}` -/

/-- The six powers `g^0, g^1, g^2, g^3, g^4, g^5` of `g = -lam` are pairwise distinct in `ZMod r`. -/
theorem pow_neg_lam_injOn (hr : 7 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0)
    {i j : ℕ} (hi : i < 6) (hj : j < 6) (heq : (-lam) ^ i = (-lam) ^ j) : i = j := by
  set g := negLamUnit lam hlam
  have hord : orderOf g = 6 := orderOf_negLamUnit hr lam hlam
  have hgu : g ^ i = g ^ j := by
    ext
    simpa [g, Units.val_pow_eq_pow_val] using heq
  have hmod : i ≡ j [MOD orderOf g] := pow_eq_pow_iff_modEq.mp hgu
  rw [hord] at hmod
  change i % 6 = j % 6 at hmod
  omega

/-- Explicit values of `(-lam)^k` for `k = 0..5` recover the six sextic scalars. -/
private lemma neg_lam_pows (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    (-lam) ^ 0 = 1 ∧
    (-lam) ^ 1 = -lam ∧
    (-lam) ^ 2 = lam ^ 2 ∧
    (-lam) ^ 3 = -1 ∧
    (-lam) ^ 4 = lam ∧
    (-lam) ^ 5 = -(lam ^ 2) := by
  have h3 := lam_cube_eq_one lam hlam
  refine ⟨by ring, by ring, by ring, ?_, ?_, ?_⟩
  · calc (-lam) ^ 3 = -(lam ^ 3) := by ring
      _ = -1 := by rw [h3]
  · calc (-lam) ^ 4 = (lam ^ 3) * lam := by ring
      _ = 1 * lam := by rw [h3]
      _ = lam := one_mul lam
  · calc (-lam) ^ 5 = -(lam ^ 3) * lam ^ 2 := by ring
      _ = -1 * lam ^ 2 := by rw [h3]
      _ = -(lam ^ 2) := by ring

/-- Pairwise distinctness of the six scalars `[1, -1, lam, -lam, lam^2, -lam^2]` in `ZMod r`. -/
theorem sexticList_nodup (hr : 7 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    ([1, -1, lam, -lam, lam ^ 2, -(lam ^ 2)] : List (ZMod r)).Nodup := by
  have ⟨h0, h1, h2, h3, h4, h5⟩ := neg_lam_pows lam hlam
  have hmap : ([1, -1, lam, -lam, lam ^ 2, -(lam ^ 2)] : List (ZMod r)) =
      ([0, 3, 4, 1, 2, 5] : List ℕ).map (fun i => (-lam) ^ i) := by
    simp only [List.map_cons, List.map_nil, h0, h1, h2, h3, h4, h5]
  rw [hmap, List.nodup_map_iff_inj_on (by decide)]
  intro i hi j hj heq
  have hi6 : i < 6 := by simp at hi; omega
  have hj6 : j < 6 := by simp at hj; omega
  exact pow_neg_lam_injOn hr lam hlam hi6 hj6 heq

/-- As a `Finset`, `{1, -1, lam, -lam, lam^2, -lam^2}` has cardinality exactly 6. -/
theorem card_sexticFinset (hr : 7 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    ({1, -1, lam, -lam, lam ^ 2, -(lam ^ 2)} : Finset (ZMod r)).card = 6 := by
  have hnd := sexticList_nodup hr lam hlam
  have hto : ([1, -1, lam, -lam, lam ^ 2, -(lam ^ 2)] : List (ZMod r)).toFinset =
      ({1, -1, lam, -lam, lam ^ 2, -(lam ^ 2)} : Finset (ZMod r)) := by
    ext x; simp
  rw [← hto, List.toFinset_card_of_nodup hnd]
  rfl

/-! ### Subgroup `G = ⟨-lam⟩`, Divisibility `6 ∣ r - 1`, Free Action, and Orbit Count `(r - 1) / 6` -/

/-- The order-6 sextic subgroup `G = ⟨-lam⟩ ≤ (ZMod r)ˣ`. -/
abbrev sexticGroup (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) : Subgroup (ZMod r)ˣ :=
  Subgroup.zpowers (negLamUnit lam hlam)

theorem card_sexticGroup (hr : 7 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    Fintype.card (sexticGroup lam hlam) = 6 := by
  rw [Fintype.card_zpowers, orderOf_negLamUnit hr lam hlam]

/-- Every element of `sexticGroup` has underlying value in `{1, -1, lam, -lam, lam^2, -lam^2}`. -/
theorem sexticGroup_val_mem (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0)
    (h : sexticGroup lam hlam) :
    ((h : (ZMod r)ˣ) : ZMod r) ∈ ({1, -1, lam, -lam, lam ^ 2, -(lam ^ 2)} : Finset (ZMod r)) := by
  rcases h with ⟨u, hu⟩
  rcases Subgroup.mem_zpowers_iff.mp hu with ⟨k, rfl⟩
  set g := negLamUnit lam hlam
  have hg6 : g ^ 6 = 1 := negLamUnit_pow_six lam hlam
  set m : ℕ := (k % 6).toNat
  have hdiv : 6 * (k / 6) + k % 6 = k := by omega
  have hnn : 0 ≤ k % 6 := by omega
  have hlt : m < 6 := by omega
  have hmod : g ^ k = g ^ m := by
    calc g ^ k = g ^ (6 * (k / 6) + k % 6) := by rw [hdiv]
      _ = (g ^ (6 : ℤ)) ^ (k / 6) * g ^ (k % 6) := by rw [zpow_add, zpow_mul]
      _ = 1 ^ (k / 6) * g ^ (k % 6) := by
          have : g ^ (6 : ℤ) = 1 := by exact_mod_cast hg6
          rw [this]
      _ = g ^ (k % 6) := by rw [one_zpow, one_mul]
      _ = g ^ m := by rw [← zpow_natCast, Int.toNat_of_nonneg hnn]
  change ((g ^ k : (ZMod r)ˣ) : ZMod r) ∈ _
  rw [hmod]
  simp only [g, Units.val_pow_eq_pow_val, negLamUnit_val]
  have ⟨h0, h1, h2, h3, h4, h5⟩ := neg_lam_pows lam hlam
  interval_cases m
  · rw [h0]; simp
  · rw [h1]; simp
  · rw [h2]; simp
  · rw [h3]; simp
  · rw [h4]; simp
  · rw [h5]; simp

theorem card_zmod_units_eq : Fintype.card (ZMod r)ˣ = r - 1 := by
  rw [ZMod.card_units_eq_totient, Nat.totient_prime Fact.out]

/-- Lagrange divisibility: `6 ∣ r - 1`. -/
theorem six_dvd_r_sub_one (hr : 7 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    6 ∣ r - 1 := by
  have hd := orderOf_dvd_card (x := negLamUnit lam hlam)
  rw [orderOf_negLamUnit hr lam hlam, card_zmod_units_eq] at hd
  exact hd

/-- Left multiplication by `G = ⟨-lam⟩` on `(ZMod r)ˣ` is free. -/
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

/-- Exact orbit-count identity on `(ZMod r)ˣ`: `|orbits| * 6 = r - 1`. -/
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
      exact Fintype.card_eq_zero_iff.mpr
        ⟨fun ⟨x, hx⟩ => hne ((sexticGroup_action_free lam hlam h x).mp hx)⟩
    · intro hmem; exact absurd (Finset.mem_univ 1) hmem
  rw [hsum, card_zmod_units_eq, card_sexticGroup hr lam hlam] at hburn
  exact hburn.symm

/-- Exact orbit count on `(ZMod r)ˣ`: `|orbits| = (r - 1) / 6`. -/
theorem card_orbits_units (hr : 7 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    Fintype.card (MulAction.orbitRel.Quotient (sexticGroup lam hlam) (ZMod r)ˣ) = (r - 1) / 6 := by
  have hmul := card_orbits_units_mul_six hr lam hlam
  omega

/-- Action of `G = ⟨-lam⟩` on nonzero elements `{x : ZMod r // x ≠ 0}` by multiplication. -/
instance sexticMulActionNonzero (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    MulAction (sexticGroup lam hlam) {x : ZMod r // x ≠ 0} where
  smul h x := ⟨((h : (ZMod r)ˣ) : ZMod r) * x.1, mul_ne_zero ((h : (ZMod r)ˣ).ne_zero) x.2⟩
  one_smul x := Subtype.ext (one_mul x.1)
  mul_smul h₁ h₂ x := Subtype.ext (mul_assoc _ _ _)

/-- Free action of `G` on nonzero elements `{x : ZMod r // x ≠ 0}`. -/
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

/-- Exact orbit count on nonzero elements `{x : ZMod r // x ≠ 0}`: `|orbits| = (r - 1) / 6`. -/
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
      exact Fintype.card_eq_zero_iff.mpr
        ⟨fun ⟨x, hx⟩ => hne ((sexticGroup_action_nonzero_free lam hlam h x).mp hx)⟩
    · intro hmem; exact absurd (Finset.mem_univ 1) hmem
  rw [hsum, card_nonzero_eq, card_sexticGroup hr lam hlam] at hburn
  have hmul : Fintype.card (MulAction.orbitRel.Quotient H {x : ZMod r // x ≠ 0}) * 6 = r - 1 := by
    convert hburn.symm
  change Fintype.card (MulAction.orbitRel.Quotient H {x : ZMod r // x ≠ 0}) = (r - 1) / 6
  omega

end GeneralPrime

end SexticFreeAction
