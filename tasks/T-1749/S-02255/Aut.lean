import Mathlib

namespace AutTrichotomy

variable {K : Type*} [Field K]

/-- number of elements of an explicit list-like set -/
lemma ncard_ins {α : Type*} {x : α} {s : Set α} (hx : x ∉ s) (hs : s.Finite) :
    (insert x s).ncard = s.ncard + 1 := by
  exact Set.ncard_insert_of_notMem hx hs

lemma card_two (h2 : (2:K) ≠ 0) : ({1, -1} : Set K).ncard = 2 := by
  have : (1:K) ≠ -1 := by
    intro h
    apply h2
    linear_combination h
  exact Set.ncard_pair this

lemma card_four (h2 : (2:K) ≠ 0) (i : K) (hi : i ^ 2 = -1) :
    ({1, -1, i, -i} : Set K).ncard = 4 := by
  have h1 : (1:K) ≠ -1 := by
    intro h; apply h2; linear_combination h
  have hi0 : i ≠ 0 := by
    intro h; rw [h] at hi; norm_num at hi
  have a1 : (i:K) ≠ 1 := by
    intro h; rw [h] at hi; apply h2; linear_combination hi
  have a2 : (i:K) ≠ -1 := by
    intro h; rw [h] at hi; apply h2; linear_combination hi
  have a3 : (-i:K) ≠ 1 := by
    intro h; have : i = -1 := by linear_combination -h
    exact a2 this
  have a4 : (-i:K) ≠ -1 := by
    intro h; have : i = 1 := by linear_combination -h
    exact a1 this
  have a5 : (i:K) ≠ -i := by
    intro h; apply hi0; apply (mul_left_cancel₀ h2); linear_combination h
  have e1 : ({-i} : Set K).ncard = 1 := Set.ncard_singleton _
  have e2 : ({i, -i} : Set K).ncard = 2 := Set.ncard_pair a5
  have e3 : (insert (-1:K) ({i, -i} : Set K)).ncard = 3 := by
    rw [ncard_ins (by simp [Ne.symm a2, Ne.symm a4]) (by simp), e2]
  show (insert (1:K) (insert (-1:K) ({i, -i} : Set K))).ncard = 4
  rw [ncard_ins (by simp [Ne.symm a1, Ne.symm a3, h1]) (by simp), e3]


/-- the elements `u` with `u^4 a = a` and `u^6 b = b`, as a subset of the field -/
def S (a b : K) : Set K := {x | x ^ 4 * a = a ∧ x ^ 6 * b = b}

lemma sq_eq_one_iff {x : K} : x ^ 2 = 1 ↔ x = 1 ∨ x = -1 := by
  constructor
  · intro h
    have : (x - 1) * (x + 1) = 0 := by linear_combination h
    rcases mul_eq_zero.mp this with h | h
    · left; linear_combination h
    · right; linear_combination h
  · rintro (h | h) <;> rw [h] <;> norm_num

lemma S_both (a b : K) (ha : a ≠ 0) (hb : b ≠ 0) : S a b = {1, -1} := by
  ext x
  simp only [S, Set.mem_setOf_eq, Set.mem_insert_iff, Set.mem_singleton_iff]
  constructor
  · rintro ⟨h4, h6⟩
    have h4' : x ^ 4 = 1 := by
      have := mul_right_cancel₀ ha (h4.trans (one_mul a).symm); exact this
    have h6' : x ^ 6 = 1 := by
      have := mul_right_cancel₀ hb (h6.trans (one_mul b).symm); exact this
    have : x ^ 2 = 1 := by linear_combination h6' - x ^ 2 * h4'
    exact sq_eq_one_iff.mp this
  · rintro (h | h) <;> rw [h] <;> constructor <;> norm_num

lemma S_b0 (a : K) (ha : a ≠ 0) : S a 0 = {x | x ^ 4 = 1} := by
  ext x
  simp only [S, Set.mem_setOf_eq, mul_zero, and_true]
  constructor
  · intro h4; exact mul_right_cancel₀ ha (h4.trans (one_mul a).symm)
  · intro h; rw [h, one_mul]

lemma S_a0 (b : K) (hb : b ≠ 0) : S 0 b = {x | x ^ 6 = 1} := by
  ext x
  simp only [S, Set.mem_setOf_eq, mul_zero, true_and]
  constructor
  · intro h; exact mul_right_cancel₀ hb (h.trans (one_mul b).symm)
  · intro h; rw [h, one_mul]

lemma fourth_roots_noi (h2 : (2:K) ≠ 0) (hno : ¬ ∃ i : K, i ^ 2 = -1) :
    {x : K | x ^ 4 = 1} = {1, -1} := by
  ext x
  simp only [Set.mem_setOf_eq, Set.mem_insert_iff, Set.mem_singleton_iff]
  constructor
  · intro h
    have : (x ^ 2 - 1) * (x ^ 2 + 1) = 0 := by linear_combination h
    rcases mul_eq_zero.mp this with h | h
    · exact sq_eq_one_iff.mp (by linear_combination h)
    · exact absurd ⟨x, by linear_combination h⟩ hno
  · rintro (h | h) <;> rw [h] <;> norm_num

lemma fourth_roots_i (i : K) (hi : i ^ 2 = -1) :
    {x : K | x ^ 4 = 1} = {1, -1, i, -i} := by
  ext x
  simp only [Set.mem_setOf_eq, Set.mem_insert_iff, Set.mem_singleton_iff]
  constructor
  · intro h
    have : (x ^ 2 - 1) * (x ^ 2 + 1) = 0 := by linear_combination h
    rcases mul_eq_zero.mp this with h | h
    · rcases sq_eq_one_iff.mp (by linear_combination h) with h | h
      · exact Or.inl h
      · exact Or.inr (Or.inl h)
    · have : (x - i) * (x + i) = 0 := by linear_combination h - hi
      rcases mul_eq_zero.mp this with h | h
      · exact Or.inr (Or.inr (Or.inl (by linear_combination h)))
      · exact Or.inr (Or.inr (Or.inr (by linear_combination h)))
  · rintro (h | h | h | h) <;> rw [h]
    · norm_num
    · norm_num
    · linear_combination (i ^ 2 - 1) * hi
    · linear_combination (i ^ 2 - 1) * hi


lemma sixth_roots_noω (h2 : (2:K) ≠ 0) (hno : ¬ ∃ ω : K, ω ^ 2 + ω + 1 = 0) :
    {x : K | x ^ 6 = 1} = {1, -1} := by
  ext x
  simp only [Set.mem_setOf_eq, Set.mem_insert_iff, Set.mem_singleton_iff]
  constructor
  · intro h
    have : (x - 1) * (x + 1) * ((x ^ 2 + x + 1) * (x ^ 2 - x + 1)) = 0 := by
      linear_combination h
    rcases mul_eq_zero.mp this with h | h
    · rcases mul_eq_zero.mp h with h | h
      · left; linear_combination h
      · right; linear_combination h
    · rcases mul_eq_zero.mp h with h | h
      · exact absurd ⟨x, h⟩ hno
      · exact absurd ⟨-x, by linear_combination h⟩ hno
  · rintro (h | h) <;> rw [h] <;> norm_num

lemma sixth_roots_ω (ω : K) (hω : ω ^ 2 + ω + 1 = 0) :
    {x : K | x ^ 6 = 1} = {1, -1, ω, -ω, -1 - ω, 1 + ω} := by
  ext x
  simp only [Set.mem_setOf_eq, Set.mem_insert_iff, Set.mem_singleton_iff]
  constructor
  · intro h
    have e1 : (x - ω) * (x + 1 + ω) = x ^ 2 + x + 1 := by linear_combination (-1 : K) * hω
    have e2 : (x + ω) * (x - 1 - ω) = x ^ 2 - x + 1 := by linear_combination (-1 : K) * hω
    have : (x - 1) * ((x + 1) * ((x - ω) * ((x + 1 + ω) * ((x + ω) * (x - 1 - ω))))) = 0 := by
      have : (x - 1) * ((x + 1) * ((x - ω) * ((x + 1 + ω) * ((x + ω) * (x - 1 - ω)))))
          = (x - 1) * (x + 1) * ((x - ω) * (x + 1 + ω)) * ((x + ω) * (x - 1 - ω)) := by ring
      rw [this, e1, e2]; linear_combination h
    rcases mul_eq_zero.mp this with h | h
    · exact Or.inl (by linear_combination h)
    rcases mul_eq_zero.mp h with h | h
    · exact Or.inr (Or.inl (by linear_combination h))
    rcases mul_eq_zero.mp h with h | h
    · exact Or.inr (Or.inr (Or.inl (by linear_combination h)))
    rcases mul_eq_zero.mp h with h | h
    · exact Or.inr (Or.inr (Or.inr (Or.inr (Or.inl (by linear_combination h)))))
    rcases mul_eq_zero.mp h with h | h
    · exact Or.inr (Or.inr (Or.inr (Or.inl (by linear_combination h))))
    · exact Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (by linear_combination h)))))
  · rintro (h | h | h | h | h | h) <;> rw [h]
    · norm_num
    · norm_num
    · linear_combination (ω - 1) * (ω ^ 3 + 1) * hω
    · linear_combination (ω - 1) * (ω ^ 3 + 1) * hω
    · have hx : (-1 - ω) ^ 2 + (-1 - ω) + 1 = 0 := by linear_combination hω
      linear_combination ((-1 - ω) - 1) * ((-1 - ω) ^ 3 + 1) * hx
    · have hx : (1 + ω) ^ 2 - (1 + ω) + 1 = 0 := by linear_combination hω
      linear_combination ((1 + ω) + 1) * ((1 + ω) ^ 3 - 1) * hx


lemma card_six (h2 : (2:K) ≠ 0) (h3 : (3:K) ≠ 0) (ω : K) (hω : ω ^ 2 + ω + 1 = 0) :
    ({1, -1, ω, -ω, -1 - ω, 1 + ω} : Set K).ncard = 6 := by
  have f0 : ω ≠ 0 := by
    intro h; rw [h] at hω; exact one_ne_zero (by linear_combination hω)
  have f1 : ω ≠ 1 := by
    intro h; apply h3; linear_combination hω - (ω + 2) * h
  have f2 : ω ≠ -1 := by
    intro h; rw [h] at hω; exact one_ne_zero (by linear_combination hω)
  have f3 : 2 * ω + 1 ≠ 0 := by
    intro h; apply h3; linear_combination 4 * hω - (2 * ω + 1) * h
  have f4 : ω ≠ -2 := by
    intro h; apply h3; linear_combination hω - (ω - 1) * h
  have t6 : ({1 + ω} : Set K).ncard = 1 := Set.ncard_singleton _
  have t5 : ({-1 - ω, 1 + ω} : Set K).ncard = 2 := by
    apply Set.ncard_pair
    intro h; exact f2 (mul_left_cancel₀ h2 (by linear_combination -h))
  have t4 : (insert (-ω) ({-1 - ω, 1 + ω} : Set K)).ncard = 3 := by
    rw [ncard_ins _ (by simp), t5]
    simp only [Set.mem_insert_iff, Set.mem_singleton_iff, not_or]
    refine ⟨?_, ?_⟩
    · intro h; exact one_ne_zero (by linear_combination h)
    · intro h; exact f3 (by linear_combination -h)
  have t3 : (insert ω (insert (-ω) ({-1 - ω, 1 + ω} : Set K))).ncard = 4 := by
    rw [ncard_ins _ (by simp), t4]
    simp only [Set.mem_insert_iff, Set.mem_singleton_iff, not_or]
    refine ⟨?_, ?_, ?_⟩
    · intro h; exact f0 (mul_left_cancel₀ h2 (by linear_combination h))
    · intro h; exact f3 (by linear_combination h)
    · intro h; exact one_ne_zero (by linear_combination -h)
  have t2 : (insert (-1:K) (insert ω (insert (-ω) ({-1 - ω, 1 + ω} : Set K)))).ncard = 5 := by
    rw [ncard_ins _ (by simp), t3]
    simp only [Set.mem_insert_iff, Set.mem_singleton_iff, not_or]
    refine ⟨?_, ?_, ?_, ?_⟩
    · intro h; exact f2 (by linear_combination -h)
    · intro h; exact f1 (by linear_combination h)
    · intro h; exact f0 (by linear_combination h)
    · intro h; exact f4 (by linear_combination -h)
  show (insert (1:K) (insert (-1:K) (insert ω (insert (-ω) ({-1 - ω, 1 + ω} : Set K))))).ncard = 6
  rw [ncard_ins _ (by simp), t2]
  simp only [Set.mem_insert_iff, Set.mem_singleton_iff, not_or]
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · intro h; exact h2 (by linear_combination h)
  · intro h; exact f1 (by linear_combination -h)
  · intro h; exact f2 (by linear_combination h)
  · intro h; exact f4 (by linear_combination h)
  · intro h; exact f0 (by linear_combination -h)


lemma ncard_S_both (h2 : (2:K) ≠ 0) (a b : K) (ha : a ≠ 0) (hb : b ≠ 0) : (S a b).ncard = 2 := by
  rw [S_both a b ha hb]; exact card_two h2

lemma ncard_S_b0_i (h2 : (2:K) ≠ 0) (a : K) (ha : a ≠ 0) (i : K) (hi : i ^ 2 = -1) :
    (S a 0).ncard = 4 := by
  rw [S_b0 a ha, fourth_roots_i i hi]; exact card_four h2 i hi

lemma ncard_S_b0_noi (h2 : (2:K) ≠ 0) (a : K) (ha : a ≠ 0) (hno : ¬ ∃ i : K, i ^ 2 = -1) :
    (S a 0).ncard = 2 := by
  rw [S_b0 a ha, fourth_roots_noi h2 hno]; exact card_two h2

lemma ncard_S_a0_ω (h2 : (2:K) ≠ 0) (h3 : (3:K) ≠ 0) (b : K) (hb : b ≠ 0) (ω : K)
    (hω : ω ^ 2 + ω + 1 = 0) : (S 0 b).ncard = 6 := by
  rw [S_a0 b hb, sixth_roots_ω ω hω]; exact card_six h2 h3 ω hω

lemma ncard_S_a0_noω (h2 : (2:K) ≠ 0) (b : K) (hb : b ≠ 0)
    (hno : ¬ ∃ ω : K, ω ^ 2 + ω + 1 = 0) : (S 0 b).ncard = 2 := by
  rw [S_a0 b hb, sixth_roots_noω h2 hno]; exact card_two h2

lemma pow_swap {u v : K} (huv : u * v = 1) (n : ℕ) (c : K) (h : u ^ n * c = c) : v ^ n * c = c := by
  calc v ^ n * c = v ^ n * (u ^ n * c) := by rw [h]
    _ = (u * v) ^ n * c := by ring
    _ = c := by rw [huv, one_pow, one_mul]

/-- The group of units `u` with `u^4 a = a` and `u^6 b = b`, as a subtype of `Kˣ`. -/
abbrev UG (a b : K) : Type _ := {u : Kˣ // (u : K) ^ 4 * a = a ∧ (u : K) ^ 6 * b = b}

noncomputable def UGequiv (a b : K) (hab : a ≠ 0 ∨ b ≠ 0) : UG a b ≃ {x : K // x ∈ S a b} where
  toFun u := ⟨u.1, u.2⟩
  invFun x := ⟨Units.mk0 x.1 (by
      obtain ⟨x, h4, h6⟩ := x
      rintro rfl
      rcases hab with ha | hb
      · apply ha; simpa using h4.symm
      · apply hb; simpa using h6.symm), x.2⟩
  left_inv u := by apply Subtype.ext; apply Units.ext; rfl
  right_inv x := by apply Subtype.ext; rfl

lemma natCard_UG (a b : K) (hab : a ≠ 0 ∨ b ≠ 0) : Nat.card (UG a b) = (S a b).ncard := by
  rw [Nat.card_congr (UGequiv a b hab)]
  exact Nat.card_coe_set_eq _


open WeierstrassCurve in
/-- For a short Weierstrass curve (`a₁ = a₂ = a₃ = 0`) in characteristic different from 2 and 3,
a change of variables fixes the curve iff `r = s = t = 0`, `u⁴a₄ = a₄` and `u⁶a₆ = a₆`. -/
lemma smul_eq_iff (h2 : (2:K) ≠ 0) (h3 : (3:K) ≠ 0) (W : WeierstrassCurve K)
    (hW1 : W.a₁ = 0) (hW2 : W.a₂ = 0) (hW3 : W.a₃ = 0) (C : VariableChange K) :
    C • W = W ↔ C.r = 0 ∧ C.s = 0 ∧ C.t = 0 ∧ (C.u : K) ^ 4 * W.a₄ = W.a₄ ∧
      (C.u : K) ^ 6 * W.a₆ = W.a₆ := by
  have huv : (C.u : K) * ((C.u⁻¹ : Kˣ) : K) = 1 := by
    rw [← Units.val_mul]; simp
  have hvu : ((C.u⁻¹ : Kˣ) : K) * (C.u : K) = 1 := by rw [mul_comm]; exact huv
  have hv : ((C.u⁻¹ : Kˣ) : K) ≠ 0 := by
    intro h; rw [h, mul_zero] at huv; exact zero_ne_one huv
  constructor
  · intro h
    have e1 : (C • W).a₁ = W.a₁ := by rw [h]
    have e2 : (C • W).a₂ = W.a₂ := by rw [h]
    have e3 : (C • W).a₃ = W.a₃ := by rw [h]
    have e4 : (C • W).a₄ = W.a₄ := by rw [h]
    have e6 : (C • W).a₆ = W.a₆ := by rw [h]
    rw [variableChange_a₁, hW1] at e1
    rw [variableChange_a₃, hW1, hW3] at e3
    rw [variableChange_a₂, hW1, hW2] at e2
    rw [variableChange_a₄, hW1, hW2, hW3] at e4
    rw [variableChange_a₆, hW1, hW2, hW3] at e6
    have hs : C.s = 0 := by
      have := (mul_eq_zero.mp e1).resolve_left hv
      exact mul_left_cancel₀ h2 (by linear_combination this)
    have ht : C.t = 0 := by
      have := (mul_eq_zero.mp e3).resolve_left (pow_ne_zero 3 hv)
      exact mul_left_cancel₀ h2 (by linear_combination this)
    have hr : C.r = 0 := by
      have := (mul_eq_zero.mp e2).resolve_left (pow_ne_zero 2 hv)
      rw [hs] at this
      exact mul_left_cancel₀ h3 (by linear_combination this)
    simp only [hs, hr, ht] at e4 e6
    refine ⟨hr, hs, ht, ?_, ?_⟩
    · have := pow_swap (u := ((C.u⁻¹ : Kˣ) : K)) (v := (C.u : K)) hvu 4 W.a₄ (by linear_combination e4)
      exact this
    · have := pow_swap (u := ((C.u⁻¹ : Kˣ) : K)) (v := (C.u : K)) hvu 6 W.a₆ (by linear_combination e6)
      exact this
  · rintro ⟨hr, hs, ht, h4, h6⟩
    have h4' := pow_swap huv 4 W.a₄ h4
    have h6' := pow_swap huv 6 W.a₆ h6
    ext
    · rw [variableChange_a₁, hW1, hs]; simp
    · rw [variableChange_a₂, hW1, hW2, hs, hr]; simp
    · rw [variableChange_a₃, hW1, hW3, hr, ht]; simp
    · rw [variableChange_a₄, hW1, hW2, hW3]; simp only [hs, hr, ht]; linear_combination h4'
    · rw [variableChange_a₆, hW1, hW2, hW3]; simp only [hs, hr, ht]; linear_combination h6'


open WeierstrassCurve in
/-- The automorphism group of `W` over `K`: the stabiliser of `W` in the group of admissible
changes of variables. -/
abbrev Aut (W : WeierstrassCurve K) : Subgroup (VariableChange K) :=
  MulAction.stabilizer (VariableChange K) W

open WeierstrassCurve in
/-- For a short Weierstrass curve the automorphism group is in bijection with `UG a₄ a₆`. -/
def stabEquiv (h2 : (2:K) ≠ 0) (h3 : (3:K) ≠ 0) (W : WeierstrassCurve K)
    (hW1 : W.a₁ = 0) (hW2 : W.a₂ = 0) (hW3 : W.a₃ = 0) : Aut W ≃ UG W.a₄ W.a₆ where
  toFun C := ⟨C.1.u, ((smul_eq_iff h2 h3 W hW1 hW2 hW3 C.1).mp (MulAction.mem_stabilizer_iff.mp C.2)).2.2.2⟩
  invFun u := ⟨⟨u.1, 0, 0, 0⟩, MulAction.mem_stabilizer_iff.mpr
    ((smul_eq_iff h2 h3 W hW1 hW2 hW3 _).mpr ⟨rfl, rfl, rfl, u.2.1, u.2.2⟩)⟩
  left_inv C := by
    obtain ⟨hr, hs, ht, -, -⟩ := (smul_eq_iff h2 h3 W hW1 hW2 hW3 C.1).mp
      (MulAction.mem_stabilizer_iff.mp C.2)
    apply Subtype.ext
    apply VariableChange.ext <;> simp [hr, hs, ht]
  right_inv u := rfl

open WeierstrassCurve in
lemma natCard_aut_short (h2 : (2:K) ≠ 0) (h3 : (3:K) ≠ 0) (W : WeierstrassCurve K)
    (hW1 : W.a₁ = 0) (hW2 : W.a₂ = 0) (hW3 : W.a₃ = 0) (hab : W.a₄ ≠ 0 ∨ W.a₆ ≠ 0) :
    Nat.card (Aut W) = (S W.a₄ W.a₆).ncard := by
  rw [Nat.card_congr (stabEquiv h2 h3 W hW1 hW2 hW3)]
  exact natCard_UG _ _ hab

open WeierstrassCurve in
/-- conjugate stabilisers have the same cardinality -/
lemma natCard_aut_smul (W : WeierstrassCurve K) (C0 : VariableChange K) :
    Nat.card (Aut (C0 • W)) = Nat.card (Aut W) := by
  apply Nat.card_congr
  exact
    { toFun := fun C => ⟨C0⁻¹ * C.1 * C0, by
        have := MulAction.mem_stabilizer_iff.mp C.2
        refine MulAction.mem_stabilizer_iff.mpr ?_
        rw [mul_smul, mul_smul, this, inv_smul_smul]⟩
      invFun := fun C => ⟨C0 * C.1 * C0⁻¹, by
        have := MulAction.mem_stabilizer_iff.mp C.2
        refine MulAction.mem_stabilizer_iff.mpr ?_
        rw [mul_smul, mul_smul, inv_smul_smul, this]⟩
      left_inv := fun C => by apply Subtype.ext; simp [mul_assoc]
      right_inv := fun C => by apply Subtype.ext; simp [mul_assoc] }

open WeierstrassCurve in
lemma exists_short (h2 : (2:K) ≠ 0) (h3 : (3:K) ≠ 0) (W : WeierstrassCurve K) :
    ∃ C0 : VariableChange K, (C0 • W).a₁ = 0 ∧ (C0 • W).a₂ = 0 ∧ (C0 • W).a₃ = 0 := by
  set s : K := -W.a₁ / 2 with hs
  set r : K := (s * W.a₁ + s ^ 2 - W.a₂) / 3 with hr
  set t : K := -(W.a₃ + r * W.a₁) / 2 with ht
  refine ⟨⟨1, r, s, t⟩, ?_, ?_, ?_⟩
  · rw [variableChange_a₁]; simp only [inv_one, Units.val_one, one_mul]
    rw [hs]; field_simp; ring
  · rw [variableChange_a₂]; simp only [inv_one, Units.val_one, one_pow, one_mul]
    rw [hr]; field_simp; ring
  · rw [variableChange_a₃]; simp only [inv_one, Units.val_one, one_pow, one_mul]
    rw [ht]; field_simp; ring


lemma ncard_S_trichotomy (h2 : (2:K) ≠ 0) (h3 : (3:K) ≠ 0) (a b : K) (hab : ¬ (a = 0 ∧ b = 0)) :
    ((S a b).ncard = 2 ∨ (S a b).ncard = 4 ∨ (S a b).ncard = 6) ∧
    ((S a b).ncard = 4 → b = 0) ∧ ((S a b).ncard = 6 → a = 0) ∧
    (a ≠ 0 → b ≠ 0 → (S a b).ncard = 2) ∧
    ((∃ i : K, i ^ 2 = -1) → a ≠ 0 → b = 0 → (S a b).ncard = 4) ∧
    ((∃ ω : K, ω ^ 2 + ω + 1 = 0) → a = 0 → b ≠ 0 → (S a b).ncard = 6) := by
  by_cases ha : a = 0
  · have hb : b ≠ 0 := fun hb => hab ⟨ha, hb⟩
    subst ha
    by_cases hω : ∃ ω : K, ω ^ 2 + ω + 1 = 0
    · obtain ⟨ω, hω⟩ := hω
      have := ncard_S_a0_ω h2 h3 b hb ω hω
      refine ⟨Or.inr (Or.inr this), fun h => by omega, fun _ => rfl, fun h => absurd rfl h, fun _ h => absurd rfl h, fun _ _ _ => this⟩
    · have := ncard_S_a0_noω h2 b hb hω
      refine ⟨Or.inl this, fun h => by omega, fun h => by omega, fun h => absurd rfl h, fun _ h => absurd rfl h, fun h => absurd h hω⟩
  · by_cases hb : b = 0
    · subst hb
      by_cases hi : ∃ i : K, i ^ 2 = -1
      · obtain ⟨i, hi⟩ := hi
        have := ncard_S_b0_i h2 a ha i hi
        refine ⟨Or.inr (Or.inl this), fun _ => rfl, fun h => by omega, fun _ h => absurd rfl h, fun _ _ _ => this, fun _ h => absurd h ha⟩
      · have := ncard_S_b0_noi h2 a ha hi
        refine ⟨Or.inl this, fun h => by omega, fun h => by omega, fun _ h => absurd rfl h, fun h => absurd h hi, fun _ h => absurd h ha⟩
    · have := ncard_S_both h2 a b ha hb
      refine ⟨Or.inl this, fun h => by omega, fun h => by omega, fun _ _ => this, fun _ _ h => absurd h hb, fun _ h => absurd h ha⟩

open WeierstrassCurve in
lemma short_invariants (h2 : (2:K) ≠ 0) (h3 : (3:K) ≠ 0) (W : WeierstrassCurve K) [W.IsElliptic]
    (hW1 : W.a₁ = 0) (hW2 : W.a₂ = 0) (hW3 : W.a₃ = 0) :
    ¬ (W.a₄ = 0 ∧ W.a₆ = 0) ∧ (W.j = 0 ↔ W.a₄ = 0) ∧ (W.j = 1728 ↔ W.a₆ = 0) := by
  have h48 : (48:K) ≠ 0 := by
    have : (48:K) = 2 ^ 4 * 3 := by norm_num
    rw [this]; exact mul_ne_zero (pow_ne_zero 4 h2) h3
  have h864 : (864:K) ≠ 0 := by
    have : (864:K) = 2 ^ 5 * 3 ^ 3 := by norm_num
    rw [this]; exact mul_ne_zero (pow_ne_zero 5 h2) (pow_ne_zero 3 h3)
  have hc4 : W.c₄ = -48 * W.a₄ := by
    simp only [c₄, b₂, b₄, hW1, hW2, hW3]; ring
  have hc6 : W.c₆ = -864 * W.a₆ := by
    simp only [c₆, b₂, b₄, b₆, hW1, hW2, hW3]; ring
  have hΔ : W.Δ ≠ 0 := W.isUnit_Δ.ne_zero
  have hΔ' : W.Δ = -64 * W.a₄ ^ 3 - 432 * W.a₆ ^ 2 := by
    simp only [Δ, b₂, b₄, b₆, b₈, hW1, hW2, hW3]; ring
  refine ⟨?_, ?_, ?_⟩
  · rintro ⟨h4, h6⟩
    apply hΔ; rw [hΔ', h4, h6]; ring
  · rw [j_eq_zero_iff, hc4]
    constructor
    · intro h; exact (mul_eq_zero.mp h).resolve_left (by simpa using h48)
    · intro h; rw [h]; ring
  · have hj : W.j = 1728 + W.Δ⁻¹ * W.c₆ ^ 2 := by
      rw [j_eq]
      field_simp
      linear_combination (-1 : K) * W.c_relation
    rw [hj, hc6]
    constructor
    · intro h
      have : W.Δ⁻¹ * (-864 * W.a₆) ^ 2 = 0 := by linear_combination h
      rcases mul_eq_zero.mp this with h | h
      · exact absurd h (inv_ne_zero hΔ)
      · have := pow_eq_zero_iff (two_ne_zero) |>.mp h
        exact (mul_eq_zero.mp this).resolve_left (by simpa using h864)
    · intro h; rw [h]; ring


open WeierstrassCurve in
/-- Order trichotomy for the automorphism group of an elliptic curve over a field of
characteristic different from 2 and 3. -/
theorem aut_trichotomy (h2 : (2:K) ≠ 0) (h3 : (3:K) ≠ 0) (W : WeierstrassCurve K) [W.IsElliptic] :
    (Nat.card (Aut W) = 2 ∨ Nat.card (Aut W) = 4 ∨ Nat.card (Aut W) = 6) ∧
    (Nat.card (Aut W) = 4 → W.j = 1728) ∧ (Nat.card (Aut W) = 6 → W.j = 0) ∧
    (W.j ≠ 0 → W.j ≠ 1728 → Nat.card (Aut W) = 2) ∧
    ((∃ i : K, i ^ 2 = -1) → W.j = 1728 → Nat.card (Aut W) = 4) ∧
    ((∃ ω : K, ω ^ 2 + ω + 1 = 0) → W.j = 0 → Nat.card (Aut W) = 6) := by
  obtain ⟨C0, e1, e2, e3⟩ := exists_short h2 h3 W
  have hj : (C0 • W).j = W.j := variableChange_j W C0
  obtain ⟨hab, hj0, hj1⟩ := short_invariants h2 h3 (C0 • W) e1 e2 e3
  have hcard : Nat.card (Aut W) = (S (C0 • W).a₄ (C0 • W).a₆).ncard := by
    rw [← natCard_aut_smul W C0]
    apply natCard_aut_short h2 h3 _ e1 e2 e3
    by_cases ha : (C0 • W).a₄ = 0
    · right; exact fun hb => hab ⟨ha, hb⟩
    · left; exact ha
  rw [hj] at hj0 hj1
  obtain ⟨t1, t2, t3, t4, t5, t6⟩ := ncard_S_trichotomy h2 h3 (C0 • W).a₄ (C0 • W).a₆ hab
  rw [← hcard] at t1 t2 t3 t4 t5 t6
  refine ⟨t1, fun h => hj1.mpr (t2 h), fun h => hj0.mpr (t3 h), ?_, ?_, ?_⟩
  · intro hj0' hj1'
    exact t4 (fun h => hj0' (hj0.mpr h)) (fun h => hj1' (hj1.mpr h))
  · intro hi hj'
    have hb := hj1.mp hj'
    have ha : (C0 • W).a₄ ≠ 0 := fun ha => hab ⟨ha, hb⟩
    exact t5 hi ha hb
  · intro hω hj'
    have ha := hj0.mp hj'
    have hb : (C0 • W).a₆ ≠ 0 := fun hb => hab ⟨ha, hb⟩
    exact t6 hω ha hb

open WeierstrassCurve in
/-- Over an algebraically closed field the trichotomy is sharp. -/
theorem aut_card_alg_closed [IsAlgClosed K] (h2 : (2:K) ≠ 0) (h3 : (3:K) ≠ 0)
    (W : WeierstrassCurve K) [W.IsElliptic] :
    (Nat.card (Aut W) = 4 ↔ W.j = 1728) ∧ (Nat.card (Aut W) = 6 ↔ W.j = 0) ∧
    (W.j ≠ 0 → W.j ≠ 1728 → Nat.card (Aut W) = 2) := by
  obtain ⟨-, t2, t3, t4, t5, t6⟩ := aut_trichotomy h2 h3 W
  obtain ⟨z, hz⟩ := IsAlgClosed.isSquare (-1 : K)
  obtain ⟨s, hs⟩ := IsAlgClosed.isSquare (-3 : K)
  have hi : ∃ i : K, i ^ 2 = -1 := ⟨z, by rw [hz]; ring⟩
  have hω : ∃ ω : K, ω ^ 2 + ω + 1 = 0 := by
    refine ⟨(-1 + s) / 2, ?_⟩
    field_simp
    linear_combination (-1 : K) * hs
  exact ⟨⟨t2, fun h => t5 hi h⟩, ⟨t3, fun h => t6 hω h⟩, t4⟩

/-- The action of `u ∈ Kˣ` on pairs `(x, y)` induced by `(x,y) ↦ (u²x + r, u³y + u²sx + t)` with
`r = s = t = 0`, which is the form taken by every automorphism of a short Weierstrass curve. -/
def ptSmul (u : Kˣ) (p : K × K) : K × K := ((u : K) ^ 2 * p.1, (u : K) ^ 3 * p.2)

lemma ptSmul_mul (u v : Kˣ) (p : K × K) : ptSmul (u * v) p = ptSmul u (ptSmul v p) := by
  simp only [ptSmul, Units.val_mul]; ext <;> simp <;> ring

lemma ptSmul_one (p : K × K) : ptSmul 1 p = p := by simp [ptSmul]

/-- Automorphisms of a short Weierstrass curve preserve the equation `y² = x³ + a x + b`. -/
lemma ptSmul_preserves (a b : K) (u : UG a b) (x y : K) (h : y ^ 2 = x ^ 3 + a * x + b) :
    (ptSmul u.1 (x, y)).2 ^ 2 = (ptSmul u.1 (x, y)).1 ^ 3 + a * (ptSmul u.1 (x, y)).1 + b := by
  obtain ⟨u, h4, h6⟩ := u
  simp only [ptSmul]
  have : (u : K) ^ 6 * y ^ 2 = (u : K) ^ 6 * (x ^ 3 + a * x + b) := by rw [h]
  linear_combination this + (u : K) ^ 2 * x * h4 + h6


lemma ncard_range_le {α β : Type*} [Finite α] (f : α → β) : (Set.range f).ncard ≤ Nat.card α := by
  rw [← Nat.card_coe_set_eq]
  apply Nat.card_le_card_of_surjective (fun a : α => (⟨f a, a, rfl⟩ : Set.range f))
  rintro ⟨_, a, rfl⟩
  exact ⟨a, rfl⟩

open WeierstrassCurve in
/-- The action of a change of variables on pairs `(x, y)`: `(x, y) ↦ (u²x + r, u³y + u²sx + t)`. -/
def ptAct (C : VariableChange K) (p : K × K) : K × K :=
  ((C.u : K) ^ 2 * p.1 + C.r, (C.u : K) ^ 3 * p.2 + (C.u : K) ^ 2 * C.s * p.1 + C.t)

open WeierstrassCurve in
/-- Orbit bound for the action of the automorphism group on points: every orbit of `Aut W` on
pairs `(x, y)` has at most 6 elements, and at most `|Aut W|` elements. -/
theorem orbit_card_le_six (h2 : (2:K) ≠ 0) (h3 : (3:K) ≠ 0) (W : WeierstrassCurve K)
    [W.IsElliptic] (p : K × K) :
    (Set.range (fun C : Aut W => ptAct C.1 p)).ncard ≤ Nat.card (Aut W) ∧
    (Set.range (fun C : Aut W => ptAct C.1 p)).ncard ≤ 6 := by
  have hc := (aut_trichotomy h2 h3 W).1
  have hfin : Finite (Aut W) := Nat.finite_of_card_ne_zero (by omega)
  have := ncard_range_le (fun C : Aut W => ptAct C.1 p)
  refine ⟨this, ?_⟩
  omega

open WeierstrassCurve in
/-- The same bound for the concrete action `(x, y) ↦ (u²x, u³y)` of the units `u` with
`u⁴a = a`, `u⁶b = b` on a short curve `y² = x³ + a x + b`. -/
theorem orbit_card_le_six_short (h2 : (2:K) ≠ 0) (h3 : (3:K) ≠ 0) (a b : K)
    (hab : ¬ (a = 0 ∧ b = 0)) (p : K × K) :
    (Set.range (fun u : UG a b => ptSmul u.1 p)).ncard ≤ 6 := by
  have hab' : a ≠ 0 ∨ b ≠ 0 := by
    by_cases ha : a = 0
    · right; exact fun hb => hab ⟨ha, hb⟩
    · left; exact ha
  have h1 := (ncard_S_trichotomy h2 h3 a b hab).1
  have h2' := natCard_UG a b hab'
  have hfin : Finite (UG a b) := Nat.finite_of_card_ne_zero (by omega)
  have := ncard_range_le (fun u : UG a b => ptSmul u.1 p)
  omega

/-- If the class size `A` is a positive natural number at most 6 then the folded constant
`sqrt(π/(2A))` is at least `sqrt(π/12)`. -/
theorem fold_const_ge (A : ℕ) (hA : 0 < A) (h6 : A ≤ 6) :
    Real.sqrt (Real.pi / 12) ≤ Real.sqrt (Real.pi / (2 * A)) := by
  apply Real.sqrt_le_sqrt
  have hA' : (0:ℝ) < A := by exact_mod_cast hA
  have h6' : (A:ℝ) ≤ 6 := by exact_mod_cast h6
  have hπ := Real.pi_pos
  rw [div_le_div_iff₀ (by norm_num) (by positivity)]
  nlinarith

end AutTrichotomy
