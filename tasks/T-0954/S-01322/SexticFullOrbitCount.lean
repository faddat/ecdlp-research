import Mathlib

/-!
# T-0954 (R11.3): Exact `(r - 1) / 6 + 1` Orbit Count for `G₆ = ⟨-λ⟩` Acting on `ZMod r`

For any prime `r ≥ 7` and `lam : ZMod r` with `lam ^ 2 + lam + 1 = 0`, we formalize
in Lean 4 (0 `sorry`, standard axioms only):
1. `orderOf_negLamUnit`: `orderOf (-lam) = 6` in `(ZMod r)ˣ`, `Fintype.card G₆ = 6`,
   and pairwise distinctness of `[1, -1, lam, -lam, lam^2, -lam^2]`.
2. `six_dvd_r_sub_one`: `6 ∣ r - 1` via Lagrange's theorem and `ZMod.card_units_eq_totient`.
3. `orbit_zero_eq_singleton` and `card_orbit_zero`: the fixed orbit of `0 : ZMod r` is `{0}` (size 1).
4. `card_orbit_nonzero`: every nonzero `x : ZMod r` has trivial stabilizer and orbit of size `6`.
5. `card_orbits_nonzero`: `Fintype.card (MulAction.orbitRel.Quotient G₆ {x : ZMod r // x ≠ 0}) = (r - 1) / 6`.
6. `card_orbits_zmod` and `card_orbitFinset_zmod`: the exact full orbit count on all of `ZMod r` is
   `Fintype.card (MulAction.orbitRel.Quotient G₆ (ZMod r)) = (r - 1) / 6 + 1`,
   and equivalently `Finset.card (Finset.univ.image (fun x : ZMod r => (MulAction.orbit G₆ x).toFinset)) = (r - 1) / 6 + 1`.
-/

namespace SexticFullOrbitCount

section GeneralPrime

open scoped Classical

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

/-- The order-6 sextic subgroup `G₆ = ⟨-lam⟩ ≤ (ZMod r)ˣ`. -/
abbrev sexticGroup (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) : Subgroup (ZMod r)ˣ :=
  Subgroup.zpowers (negLamUnit lam hlam)

theorem card_sexticGroup (hr : 7 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    Fintype.card (sexticGroup lam hlam) = 6 := by
  rw [Fintype.card_zpowers, orderOf_negLamUnit hr lam hlam]

theorem card_zmod_units_eq : Fintype.card (ZMod r)ˣ = r - 1 := by
  rw [ZMod.card_units_eq_totient, Nat.totient_prime Fact.out]

/-- Lagrange divisibility: `6 ∣ r - 1`. -/
theorem six_dvd_r_sub_one (hr : 7 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    6 ∣ r - 1 := by
  have hd := orderOf_dvd_card (x := negLamUnit lam hlam)
  rw [orderOf_negLamUnit hr lam hlam, card_zmod_units_eq] at hd
  exact hd

/-- Pairwise distinctness of the six scalars `[1, -1, lam, -lam, lam^2, -lam^2]` in `ZMod r`. -/
theorem sexticList_nodup (hr : 7 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    ([1, -1, lam, -lam, lam ^ 2, -(lam ^ 2)] : List (ZMod r)).Nodup := by
  have h3 := lam_cube_eq_one lam hlam
  have hmap : ([1, -1, lam, -lam, lam ^ 2, -(lam ^ 2)] : List (ZMod r)) =
      ([0, 3, 4, 1, 2, 5] : List ℕ).map (fun i => (-lam) ^ i) := by
    simp only [List.map_cons, List.map_nil]
    refine congrArg₂ List.cons (by ring) (congrArg₂ List.cons ?_ (congrArg₂ List.cons ?_
      (congrArg₂ List.cons (by ring) (congrArg₂ List.cons (by ring) (congrArg₂ List.cons ?_ rfl)))))
    · calc (-1 : ZMod r) = -(lam ^ 3) := by rw [h3]
        _ = (-lam) ^ 3 := by ring
    · calc lam = (lam ^ 3) * lam := by rw [h3, one_mul]
        _ = (-lam) ^ 4 := by ring
    · calc -(lam ^ 2) = -(lam ^ 3) * lam ^ 2 := by rw [h3]; ring
        _ = (-lam) ^ 5 := by ring
  rw [hmap, List.nodup_map_iff_inj_on (by decide)]
  intro i hi j hj heq
  have hi6 : i < 6 := by simp at hi; omega
  have hj6 : j < 6 := by simp at hj; omega
  set g := negLamUnit lam hlam
  have hgu : g ^ i = g ^ j := by
    ext
    simpa [g, Units.val_pow_eq_pow_val] using heq
  have hmod : i ≡ j [MOD orderOf g] := pow_eq_pow_iff_modEq.mp hgu
  rw [orderOf_negLamUnit hr lam hlam] at hmod
  change i % 6 = j % 6 at hmod
  omega

/-- The `x ^ 6` scalar-class invariant under `G₆`: `(h • x)^6 = x^6` for all `h ∈ G₆`. -/
theorem pow_six_smul_invariant (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0)
    (h : sexticGroup lam hlam) (x : ZMod r) :
    (h • x) ^ 6 = x ^ 6 := by
  rcases h with ⟨u, hu⟩
  rcases Subgroup.mem_zpowers_iff.mp hu with ⟨k, rfl⟩
  have hval : (((negLamUnit lam hlam) ^ k : (ZMod r)ˣ) : ZMod r) ^ 6 = 1 := by
    have h6 : (negLamUnit lam hlam) ^ 6 = 1 := negLamUnit_pow_six lam hlam
    have hzk : ((negLamUnit lam hlam) ^ k) ^ (6 : ℕ) = 1 := by
      rw [← zpow_natCast, ← zpow_mul, mul_comm, zpow_mul, zpow_natCast, h6, one_zpow]
    simpa [Units.val_pow_eq_pow_val] using congrArg Units.val hzk
  change ((((negLamUnit lam hlam) ^ k : (ZMod r)ˣ) : ZMod r) * x) ^ 6 = x ^ 6
  rw [mul_pow, hval, one_mul]

/-! ### Action of `G₆` on `ZMod r`: Fixed Orbit `{0}` and Free Size-6 Orbits on `(ZMod r) \ {0}` -/

/-- `0` is fixed by every element of `G₆`. -/
theorem smul_zero_eq (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0)
    (h : sexticGroup lam hlam) : h • (0 : ZMod r) = 0 := by
  change ((h : (ZMod r)ˣ) : ZMod r) * 0 = 0
  ring

/-- The orbit of `0 : ZMod r` under `G₆` is the singleton `{0}`. -/
theorem orbit_zero_eq_singleton (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    MulAction.orbit (sexticGroup lam hlam) (0 : ZMod r) = {0} := by
  ext y
  simp only [MulAction.mem_orbit_iff, Set.mem_singleton_iff]
  constructor
  · rintro ⟨h, rfl⟩
    exact smul_zero_eq lam hlam h
  · rintro rfl
    exact ⟨1, one_smul _ _⟩

/-- The orbit of `0` has cardinality `1`. -/
theorem card_orbit_zero (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    Fintype.card (MulAction.orbit (sexticGroup lam hlam) (0 : ZMod r)) = 1 := by
  classical
  simp [orbit_zero_eq_singleton lam hlam]

/-- Characterization of fixed points of `h ∈ G₆` on `ZMod r`:
    for `h ≠ 1`, the unique fixed point is `0`. -/
theorem smul_eq_self_iff (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0)
    (h : sexticGroup lam hlam) (x : ZMod r) :
    h • x = x ↔ h = 1 ∨ x = 0 := by
  constructor
  · intro hx
    by_cases hx0 : x = 0
    · exact Or.inr hx0
    · left
      have hmul : ((h : (ZMod r)ˣ) : ZMod r) * x = 1 * x := by
        rw [one_mul]; exact hx
      have hu : ((h : (ZMod r)ˣ) : ZMod r) = 1 := mul_right_cancel₀ hx0 hmul
      exact Subtype.ext (Units.ext hu)
  · rintro (rfl | rfl)
    · exact one_smul _ x
    · exact smul_zero_eq lam hlam h

/-- Every nonzero `x : ZMod r` has trivial stabilizer under `G₆`. -/
theorem stabilizer_nonzero_eq_bot (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0)
    {x : ZMod r} (hx : x ≠ 0) :
    MulAction.stabilizer (sexticGroup lam hlam) x = ⊥ := by
  ext h
  simp [MulAction.mem_stabilizer_iff, smul_eq_self_iff lam hlam h x, hx]

/-- Every nonzero `x : ZMod r` has a `G₆`-orbit of cardinality exactly `6`. -/
theorem card_orbit_nonzero (hr : 7 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0)
    {x : ZMod r} (hx : x ≠ 0) :
    Fintype.card (MulAction.orbit (sexticGroup lam hlam) x) = 6 := by
  have hst := MulAction.card_orbit_mul_card_stabilizer_eq_card_group (sexticGroup lam hlam) x
  have hstab : Fintype.card (MulAction.stabilizer (sexticGroup lam hlam) x) = 1 := by
    have heq := stabilizer_nonzero_eq_bot lam hlam hx
    exact Fintype.card_eq_one_iff.mpr ⟨1, fun ⟨h, hh⟩ => by
      have : h ∈ (⊥ : Subgroup (sexticGroup lam hlam)) := heq ▸ hh
      exact Subtype.ext (Subgroup.mem_bot.mp this)⟩
  rw [hstab, mul_one, card_sexticGroup hr lam hlam] at hst
  exact hst

/-- For every `h ≠ 1` in `G₆`, `fixedBy (ZMod r) h` has cardinality `1` (namely `{0}`). -/
theorem card_fixedBy_ne_one (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0)
    {h : sexticGroup lam hlam} (hne : h ≠ 1) :
    Fintype.card (MulAction.fixedBy (ZMod r) h) = 1 := by
  classical
  have heq : MulAction.fixedBy (ZMod r) h = {0} := by
    ext x
    simp [MulAction.mem_fixedBy, smul_eq_self_iff lam hlam h x, hne]
  simp [heq]

/-- Burnside identity on all of `ZMod r`:
    `|orbits(G₆, ZMod r)| * 6 = r + 5`. -/
theorem card_orbits_zmod_mul_six (hr : 7 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    Fintype.card (MulAction.orbitRel.Quotient (sexticGroup lam hlam) (ZMod r)) * 6 = r + 5 := by
  classical
  set H := sexticGroup lam hlam
  have hburn := MulAction.sum_card_fixedBy_eq_card_orbits_mul_card_group H (ZMod r)
  have hcardH : Fintype.card H = 6 := card_sexticGroup hr lam hlam
  rw [hcardH] at hburn
  rw [← hburn]
  have hsplit := Finset.add_sum_erase Finset.univ
    (fun h : H => Fintype.card (MulAction.fixedBy (ZMod r) h)) (Finset.mem_univ (1 : H))
  rw [← hsplit]
  have h1 : Fintype.card (MulAction.fixedBy (ZMod r) (1 : H)) = r := by
    calc Fintype.card (MulAction.fixedBy (ZMod r) (1 : H))
        = Fintype.card (ZMod r) := Fintype.card_congr
            { toFun := Subtype.val
              invFun := fun x => ⟨x, one_smul _ x⟩
              left_inv := fun _ => rfl
              right_inv := fun _ => rfl }
      _ = r := ZMod.card r
  have hrest : (∑ h ∈ Finset.univ.erase (1 : H),
      Fintype.card (MulAction.fixedBy (ZMod r) h)) = 5 := by
    have hcongr : (∑ h ∈ Finset.univ.erase (1 : H),
        Fintype.card (MulAction.fixedBy (ZMod r) h)) =
        ∑ _h ∈ Finset.univ.erase (1 : H), 1 := by
      refine Finset.sum_congr rfl ?_
      intro h hh
      exact card_fixedBy_ne_one lam hlam (Finset.mem_erase.mp hh).1
    rw [hcongr, Finset.sum_const, smul_eq_mul, mul_one,
      Finset.card_erase_of_mem (Finset.mem_univ _), Finset.card_univ, hcardH]
  rw [h1, hrest]

/-- Exact full orbit count on `ZMod r`:
    `Fintype.card (MulAction.orbitRel.Quotient G₆ (ZMod r)) = (r - 1) / 6 + 1`. -/
theorem card_orbits_zmod (hr : 7 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    Fintype.card (MulAction.orbitRel.Quotient (sexticGroup lam hlam) (ZMod r)) = (r - 1) / 6 + 1 := by
  have hmul := card_orbits_zmod_mul_six hr lam hlam
  have hdvd : 6 ∣ r - 1 := six_dvd_r_sub_one hr lam hlam
  omega

/-- Equivalent `Finset.card` formulation of the orbit-set quotient on `ZMod r`:
    the `Finset` of distinct `G₆`-orbits has cardinality `(r - 1) / 6 + 1`. -/
theorem card_orbitFinset_zmod (hr : 7 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    (Finset.univ.image (fun x : ZMod r =>
      (MulAction.orbit (sexticGroup lam hlam) x).toFinset)).card = (r - 1) / 6 + 1 := by
  set H := sexticGroup lam hlam
  let f : MulAction.orbitRel.Quotient H (ZMod r) → Finset (ZMod r) :=
    Quotient.lift (fun x : ZMod r => (MulAction.orbit H x).toFinset) (by
      intro x y hxy
      ext z
      simp only [Set.mem_toFinset]
      have horb : MulAction.orbit H x = MulAction.orbit H y :=
        MulAction.orbit_eq_iff.mpr hxy
      rw [horb])
  have hinj : Function.Injective f := by
    intro q1 q2 hq
    refine Quotient.inductionOn₂ q1 q2 (fun x y hxy => ?_) hq
    apply Quotient.sound
    change (MulAction.orbit H x).toFinset = (MulAction.orbit H y).toFinset at hxy
    have h1 : x ∈ (MulAction.orbit H x).toFinset :=
      Set.mem_toFinset.mpr (MulAction.mem_orbit_self x)
    rw [hxy] at h1
    exact MulAction.orbit_eq_iff.mp (MulAction.orbit_eq_iff.mpr (Set.mem_toFinset.mp h1))
  have himg : Finset.univ.image (fun x : ZMod r => (MulAction.orbit H x).toFinset) =
      Finset.univ.image f := by
    ext s
    simp only [Finset.mem_image, Finset.mem_univ, true_and]
    constructor
    · rintro ⟨x, rfl⟩
      exact ⟨Quotient.mk'' x, rfl⟩
    · rintro ⟨q, rfl⟩
      refine Quotient.inductionOn q (fun x => ⟨x, rfl⟩)
  rw [himg, Finset.card_image_of_injective _ hinj, Finset.card_univ]
  exact card_orbits_zmod hr lam hlam

/-- Exact nonzero orbit count: `{x : ZMod r // x ≠ 0}` has `(r - 1) / 6` orbits of size 6. -/
instance nonzeroMulAction (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    MulAction (sexticGroup lam hlam) {x : ZMod r // x ≠ 0} where
  smul h x := ⟨((h : (ZMod r)ˣ) : ZMod r) * x.1,
    mul_ne_zero (Units.ne_zero _) x.2⟩
  one_smul x := Subtype.ext (one_mul x.1)
  mul_smul h₁ h₂ x := Subtype.ext (mul_assoc _ _ _)

theorem card_orbits_nonzero (hr : 7 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    Fintype.card (MulAction.orbitRel.Quotient (sexticGroup lam hlam) {x : ZMod r // x ≠ 0}) =
      (r - 1) / 6 := by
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
        ⟨fun ⟨⟨x, hx⟩, hfix⟩ => by
          have hmul : ((h : (ZMod r)ˣ) : ZMod r) * x = 1 * x := by
            rw [one_mul]
            exact congrArg Subtype.val hfix
          exact hne (Subtype.ext (Units.ext (mul_right_cancel₀ hx hmul)))⟩
    · intro hmem; exact absurd (Finset.mem_univ _) hmem
  have hcard_nz : Fintype.card {x : ZMod r // x ≠ 0} = r - 1 := by
    have hequiv : {x : ZMod r // x ≠ 0} ≃ (ZMod r)ˣ :=
      { toFun := fun x => Units.mk0 x.1 x.2
        invFun := fun u => ⟨u.1, Units.ne_zero u⟩
        left_inv := fun _ => rfl
        right_inv := fun _ => by ext; rfl }
    rw [Fintype.card_congr hequiv, card_zmod_units_eq]
  rw [hsum, hcard_nz, card_sexticGroup hr lam hlam] at hburn
  dsimp only [H] at hburn
  calc Fintype.card (MulAction.orbitRel.Quotient (sexticGroup lam hlam) {x : ZMod r // x ≠ 0})
      = Fintype.card (MulAction.orbitRel.Quotient (sexticGroup lam hlam) {x : ZMod r // x ≠ 0}) * 6 / 6 :=
        (Nat.mul_div_cancel _ (by decide)).symm
    _ = (r - 1) / 6 := by rw [← hburn]

end GeneralPrime

/-! ### Concrete Sanity Checks for `r = 7, 13, 19` -/

section ConcreteChecks
open scoped Classical

private instance : Fact (Nat.Prime 7) := ⟨by decide⟩
private instance : Fact (Nat.Prime 13) := ⟨by decide⟩
private instance : Fact (Nat.Prime 19) := ⟨by decide⟩

theorem sanity_r7 :
    Fintype.card (MulAction.orbitRel.Quotient
      (sexticGroup (2 : ZMod 7) (by decide)) (ZMod 7)) = 2 := by
  simpa using card_orbits_zmod (r := 7) (by decide) (2 : ZMod 7) (by decide)

theorem sanity_r13 :
    Fintype.card (MulAction.orbitRel.Quotient
      (sexticGroup (3 : ZMod 13) (by decide)) (ZMod 13)) = 3 := by
  simpa using card_orbits_zmod (r := 13) (by decide) (3 : ZMod 13) (by decide)

theorem sanity_r19 :
    Fintype.card (MulAction.orbitRel.Quotient
      (sexticGroup (7 : ZMod 19) (by decide)) (ZMod 19)) = 4 := by
  simpa using card_orbits_zmod (r := 19) (by decide) (7 : ZMod 19) (by decide)

end ConcreteChecks

end SexticFullOrbitCount
