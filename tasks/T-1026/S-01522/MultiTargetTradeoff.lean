import Mathlib

open scoped BigOperators

namespace MultiTargetTradeoff

/-!
# Finite Multi-Target Preprocessing Lower Bounds in the Non-Adaptive GGM

Unconditional finite multi-target preprocessing lower bounds over a prime-order
cyclic group `ZMod r` (`Fact r.Prime`) in the straight-line non-adaptive generic
group model with uniform random encoding `sigma : Equiv.Perm (ZMod r)` and
deterministic `S`-bit advice `advice : Equiv.Perm (ZMod r) → Fin (2 ^ S)`.
-/

/-- An affine form `c0 + ∑ j, coeff j * x j` over `ZMod r` in `M` target variables. -/
structure JointForm (r M : ℕ) where
  c0 : ZMod r
  coeff : Fin M → ZMod r
  deriving DecidableEq

/-- Evaluate a `JointForm` at an `M`-tuple of secrets `x : Fin M → ZMod r`. -/
def JointForm.eval {r M : ℕ} (f : JointForm r M) (x : Fin M → ZMod r) : ZMod r :=
  f.c0 + ∑ j : Fin M, f.coeff j * x j

/-- Difference of two affine forms. -/
def JointForm.sub {r M : ℕ} (f g : JointForm r M) : JointForm r M where
  c0 := f.c0 - g.c0
  coeff := fun j => f.coeff j - g.coeff j

lemma JointForm.eval_sub {r M : ℕ} (f g : JointForm r M) (x : Fin M → ZMod r) :
    (f.sub g).eval x = f.eval x - g.eval x := by
  simp only [JointForm.eval, JointForm.sub]
  have hsum : (∑ j : Fin M, (f.coeff j - g.coeff j) * x j) =
      (∑ j : Fin M, f.coeff j * x j) - ∑ j : Fin M, g.coeff j * x j := by
    rw [← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl fun j _ => by ring
  rw [hsum]; ring

/-- A form is constant if all target coefficients are zero. -/
def JointForm.isConst {r M : ℕ} (f : JointForm r M) : Prop :=
  ∀ j : Fin M, f.coeff j = 0

instance {r M : ℕ} (f : JointForm r M) : Decidable f.isConst := by
  unfold JointForm.isConst; infer_instance

lemma JointForm.eval_of_isConst {r M : ℕ} {f : JointForm r M} (hf : f.isConst)
    (x : Fin M → ZMod r) : f.eval x = f.c0 := by
  have h0 : ∀ j : Fin M, f.coeff j = 0 := hf
  simp [JointForm.eval, h0]

/-- The generator form `1` (representing `P = [1]P`). -/
def genForm (r M : ℕ) : JointForm r M := ⟨1, fun _ => 0⟩

/-- The `j`-th target form `x_j` (representing `Q_j = [x_j]P`). -/
def targetForm (r M : ℕ) (j : Fin M) : JointForm r M :=
  ⟨0, fun k => if k = j then 1 else 0⟩

/-- A non-adaptive straight-line `T`-query joint `M`-target generic group algorithm. -/
structure JointAlgo (r M T : ℕ) where
  forms : Fin T → JointForm r M
  guess : (Fin (T + M + 1) → ZMod r) → Fin M → ZMod r

/-- The full list of `T + M + 1` held affine forms of `A`: `1`, `x_0..x_{M-1}`, `forms`. -/
def JointAlgo.allForms {r M T : ℕ} (A : JointAlgo r M T) (i : Fin (T + M + 1)) :
    JointForm r M :=
  if h0 : i.val = 0 then genForm r M
  else if h1 : i.val ≤ M then targetForm r M ⟨i.val - 1, by omega⟩
  else A.forms ⟨i.val - M - 1, by omega⟩

/-- Observed encoding labels of `A` under permutation `σ` and secret tuple `x`. -/
def JointAlgo.labels {r M T : ℕ} (A : JointAlgo r M T) (σ : Equiv.Perm (ZMod r))
    (x : Fin M → ZMod r) : Fin (T + M + 1) → ZMod r :=
  fun i => σ ((A.allForms i).eval x)

/-- Algorithm `A` wins on `(σ, x)` if it recovers at least one target discrete log. -/
def JointAlgo.winsAny {r M T : ℕ} (A : JointAlgo r M T) (σ : Equiv.Perm (ZMod r))
    (x : Fin M → ZMod r) : Prop :=
  ∃ j : Fin M, A.guess (A.labels σ x) j = x j

instance {r M T : ℕ} (A : JointAlgo r M T) (σ : Equiv.Perm (ZMod r))
    (x : Fin M → ZMod r) : Decidable (A.winsAny σ x) := by
  unfold JointAlgo.winsAny; infer_instance

/-- Deterministic `S`-bit preprocessing algorithm for `M` targets with joint budget `T`. -/
structure PreprocJointAlgo (r M S T : ℕ) where
  advice : Equiv.Perm (ZMod r) → Fin (2 ^ S)
  online : Fin (2 ^ S) → JointAlgo r M T

/-- Number of winning secret tuples `x` for a fixed `(A, σ)`. -/
noncomputable def winCount {r M T : ℕ} [NeZero r] (A : JointAlgo r M T)
    (σ : Equiv.Perm (ZMod r)) : ℕ :=
  (Finset.univ.filter fun x : Fin M → ZMod r => A.winsAny σ x).card

/-- Total winning `(σ, x)` pairs for a fixed zero-advice `JointAlgo`. -/
noncomputable def totalWinsZero {r M T : ℕ} [NeZero r] (A : JointAlgo r M T) : ℕ :=
  ∑ σ : Equiv.Perm (ZMod r), winCount A σ

/-- Total winning `(σ, x)` pairs for a `PreprocJointAlgo`. -/
noncomputable def totalWinsPreproc {r M S T : ℕ} [NeZero r]
    (P : PreprocJointAlgo r M S T) : ℕ :=
  ∑ σ : Equiv.Perm (ZMod r), winCount (P.online (P.advice σ)) σ

/-- Any-target success probability of a zero-advice `JointAlgo`. -/
noncomputable def zeroSuccessProb {r M T : ℕ} [NeZero r]
    (A : JointAlgo r M T) : ℝ :=
  (totalWinsZero A : ℝ) / ((Nat.factorial r : ℝ) * (r : ℝ) ^ M)

/-- Any-target success probability of a `PreprocJointAlgo`. -/
noncomputable def preprocSuccessProb {r M S T : ℕ} [NeZero r]
    (P : PreprocJointAlgo r M S T) : ℝ :=
  (totalWinsPreproc P : ℝ) / ((Nat.factorial r : ℝ) * (r : ℝ) ^ M)

/-! ## Section 1: Affine Solution Counting over Prime `ZMod r` -/

lemma card_affine_eq_le {r M : ℕ} [Fact r.Prime] (f : JointForm r M)
    (hnc : ¬ f.isConst) (v : ZMod r) :
    (Finset.univ.filter fun x : Fin M → ZMod r => f.eval x = v).card ≤ r ^ (M - 1) := by
  have : NeZero r := ⟨(Fact.out : r.Prime).ne_zero⟩
  have hne : ∃ j0 : Fin M, f.coeff j0 ≠ 0 := by
    by_contra h; push_neg at h; exact hnc h
  rcases hne with ⟨j0, hj0⟩
  let S := Finset.univ.filter fun x : Fin M → ZMod r => f.eval x = v
  let rest : (Fin M → ZMod r) → ({j : Fin M // j ≠ j0} → ZMod r) := fun x k => x k.1
  have hinj : Set.InjOn rest (S : Set (Fin M → ZMod r)) := by
    intro x hx y hy hxy
    simp only [S, Finset.mem_coe, Finset.mem_filter, Finset.mem_univ, true_and] at hx hy
    funext j
    by_cases hj : j = j0
    · rw [hj]
      have hsum_eq :
          (∑ k ∈ Finset.univ.erase j0, f.coeff k * x k) =
          (∑ k ∈ Finset.univ.erase j0, f.coeff k * y k) :=
        Finset.sum_congr rfl fun k hk => by
          have hxk : x k = y k := congr_fun hxy ⟨k, (Finset.mem_erase.mp hk).1⟩
          rw [hxk]
      have hx' : f.c0 + f.coeff j0 * x j0 + ∑ k ∈ Finset.univ.erase j0, f.coeff k * x k = v := by
        have h1 := hx; unfold JointForm.eval at h1
        rw [← Finset.add_sum_erase _ _ (Finset.mem_univ j0), ← add_assoc] at h1; exact h1
      have hy' : f.c0 + f.coeff j0 * y j0 + ∑ k ∈ Finset.univ.erase j0, f.coeff k * y k = v := by
        have h1 := hy; unfold JointForm.eval at h1
        rw [← Finset.add_sum_erase _ _ (Finset.mem_univ j0), ← add_assoc] at h1; exact h1
      have hmul : f.coeff j0 * x j0 = f.coeff j0 * y j0 := by
        rw [hsum_eq] at hx'
        exact add_left_cancel (add_right_cancel (hx'.trans hy'.symm))
      exact mul_left_cancel₀ hj0 hmul
    · exact congr_fun hxy ⟨j, hj⟩
  have hcard_le := Finset.card_le_card_of_injOn rest (fun _ _ => Finset.mem_univ _) hinj
  have htarget : (Finset.univ : Finset ({j : Fin M // j ≠ j0} → ZMod r)).card = r ^ (M - 1) := by
    rw [Finset.card_univ, Fintype.card_fun, ZMod.card]
    have hsub : Fintype.card {j : Fin M // j ≠ j0} = M - 1 := by
      rw [Fintype.card_subtype_compl, Fintype.card_fin]
      simp [Fintype.card_subtype_eq]
    rw [hsub]
  exact hcard_le.trans_eq htarget

lemma card_match_any_le {r M : ℕ} [Fact r.Prime] (g : Fin M → ZMod r) :
    (Finset.univ.filter fun x : Fin M → ZMod r => ∃ j : Fin M, g j = x j).card ≤
      M * r ^ (M - 1) := by
  have : NeZero r := ⟨(Fact.out : r.Prime).ne_zero⟩
  have hsub : (Finset.univ.filter fun x : Fin M → ZMod r => ∃ j : Fin M, g j = x j) ⊆
      Finset.univ.biUnion (fun j : Fin M => Finset.univ.filter fun x : Fin M → ZMod r =>
        (targetForm r M j).eval x = g j) := by
    intro x hx
    simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_biUnion] at hx ⊢
    rcases hx with ⟨j, hj⟩
    exact ⟨j, by simp [targetForm, JointForm.eval, hj]⟩
  calc (Finset.univ.filter fun x : Fin M → ZMod r => ∃ j : Fin M, g j = x j).card
      ≤ (Finset.univ.biUnion (fun j : Fin M => Finset.univ.filter fun x : Fin M → ZMod r =>
          (targetForm r M j).eval x = g j)).card := Finset.card_le_card hsub
    _ ≤ ∑ j : Fin M, (Finset.univ.filter fun x : Fin M → ZMod r =>
          (targetForm r M j).eval x = g j).card := Finset.card_biUnion_le
    _ ≤ ∑ _j : Fin M, r ^ (M - 1) :=
        Finset.sum_le_sum fun j _ => card_affine_eq_le (targetForm r M j)
          (fun h => by have h1 := h j; simp [targetForm] at h1) (g j)
    _ = M * r ^ (M - 1) := by simp

/-! ## Section 2: Permutation Extension Fiber Counting -/

def extPerms {α : Type*} [Fintype α] [DecidableEq α] (D : Finset α)
    (τ : Equiv.Perm α) : Finset (Equiv.Perm α) :=
  Finset.univ.filter fun σ : Equiv.Perm α => ∀ d ∈ D, σ d = τ d

lemma card_extPerms_eq {α : Type*} [Fintype α] [DecidableEq α]
    (D : Finset α) (τ : Equiv.Perm α) :
    (extPerms D τ).card = Nat.factorial (Fintype.card α - D.card) := by
  let S : Finset α := Finset.univ \ D
  have hScard : S.card = Fintype.card α - D.card := by simp [S, Finset.card_sdiff]
  have hbij : (extPerms D τ).card = Fintype.card (Equiv.Perm {a : α // a ∈ S}) := by
    rw [← Finset.card_univ]
    refine Finset.card_bij (fun σ hσ =>
      { toFun := fun a =>
          ⟨τ.symm (σ a.1), by
            simp only [S, Finset.mem_sdiff, Finset.mem_univ, true_and]
            intro hmem
            simp only [extPerms, Finset.mem_filter, Finset.mem_univ, true_and] at hσ
            have h1 : σ (τ.symm (σ a.1)) = τ (τ.symm (σ a.1)) := hσ _ hmem
            rw [Equiv.apply_symm_apply] at h1
            have h2 : τ.symm (σ a.1) = a.1 := σ.injective h1
            rw [h2] at hmem
            exact (Finset.mem_sdiff.mp a.2).2 hmem⟩
        invFun := fun a =>
          ⟨σ.symm (τ a.1), by
            simp only [S, Finset.mem_sdiff, Finset.mem_univ, true_and]
            intro hmem
            simp only [extPerms, Finset.mem_filter, Finset.mem_univ, true_and] at hσ
            have h1 : σ (σ.symm (τ a.1)) = τ (σ.symm (τ a.1)) := hσ _ hmem
            rw [Equiv.apply_symm_apply] at h1
            have h2 : a.1 = σ.symm (τ a.1) := τ.injective h1
            rw [← h2] at hmem
            exact (Finset.mem_sdiff.mp a.2).2 hmem⟩
        left_inv := fun a => by ext; simp
        right_inv := fun a => by ext; simp })
      (fun _ _ => Finset.mem_univ _)
      (fun σ1 hσ1 σ2 hσ2 heq => by
        simp only [extPerms, Finset.mem_filter, Finset.mem_univ, true_and] at hσ1 hσ2
        ext a
        by_cases ha : a ∈ D
        · rw [hσ1 a ha, hσ2 a ha]
        · have hmem : a ∈ S := by simp [S, ha]
          have h1 := congr_arg (fun e : Equiv.Perm {x // x ∈ S} => (e ⟨a, hmem⟩).1) heq
          dsimp at h1; exact τ.symm.injective h1)
      (fun e _ => by
        let σ0 : α → α := fun a => if h : a ∈ S then τ (e ⟨a, h⟩).1 else τ a
        let σ0_inv : α → α := fun b =>
          if h : τ.symm b ∈ S then (e.symm ⟨τ.symm b, h⟩).1 else τ.symm b
        have hleft : Function.LeftInverse σ0_inv σ0 := by
          intro a; dsimp only [σ0, σ0_inv]
          by_cases h : a ∈ S
          · simp only [h, ↓reduceDIte, Equiv.symm_apply_apply]
            have h2 : (e ⟨a, h⟩).1 ∈ S := (e ⟨a, h⟩).2; simp [h2]
          · simp [h]
        have hright : Function.RightInverse σ0_inv σ0 := by
          intro b; dsimp only [σ0, σ0_inv]
          by_cases h : τ.symm b ∈ S
          · simp only [h, ↓reduceDIte]
            have h2 : (e.symm ⟨τ.symm b, h⟩).1 ∈ S := (e.symm ⟨τ.symm b, h⟩).2; simp [h2]
          · simp [h]
        refine ⟨⟨σ0, σ0_inv, hleft, hright⟩, ?_, ?_⟩
        · simp only [extPerms, Finset.mem_filter, Finset.mem_univ, true_and]
          intro d hd
          have hns : d ∉ S := by simp [S, hd]
          change (if h : d ∈ S then τ (e ⟨d, h⟩).1 else τ d) = τ d; simp [hns]
        · ext a
          change τ.symm (if h : a.1 ∈ S then τ (e ⟨a.1, h⟩).1 else τ a.1) = (e a).1
          simp [a.2])
  rw [hbij, Fintype.card_perm, Fintype.card_coe, hScard]

/-- Secret `x` is fresh-good relative to `D` if no two forms with distinct coefficients
    collide at `x` and no nonconstant form evaluates into `D` at `x`. -/
def JointAlgo.isFreshGood {r M T : ℕ} (A : JointAlgo r M T) (D : Finset (ZMod r))
    (x : Fin M → ZMod r) : Prop :=
  (∀ i j : Fin (T + M + 1),
    (A.allForms i).coeff ≠ (A.allForms j).coeff →
      (A.allForms i).eval x ≠ (A.allForms j).eval x) ∧
  (∀ i : Fin (T + M + 1), ¬ (A.allForms i).isConst → (A.allForms i).eval x ∉ D)

instance {r M T : ℕ} (A : JointAlgo r M T) (D : Finset (ZMod r))
    (x : Fin M → ZMod r) : Decidable (A.isFreshGood D x) := by
  unfold JointAlgo.isFreshGood; infer_instance

/-- Unified symmetry lemma (works for ANY `D : Finset (ZMod r)`, including `D = ∅`):
    if `x` and `y` are both fresh-good relative to `D`, there is a permutation `π` fixing
    `D` pointwise and mapping `eval_i(x)` to `eval_i(y)` for every `i`. -/
lemma exists_perm_fix_D_map_eval {r M T : ℕ} [NeZero r]
    (A : JointAlgo r M T) (D : Finset (ZMod r))
    (x y : Fin M → ZMod r)
    (hx : A.isFreshGood D x) (hy : A.isFreshGood D y) :
    ∃ π : Equiv.Perm (ZMod r),
      (∀ d ∈ D, π d = d) ∧
      (∀ i : Fin (T + M + 1), π ((A.allForms i).eval x) = (A.allForms i).eval y) := by
  have heq_iff : ∀ i j : Fin (T + M + 1),
      (A.allForms i).eval x = (A.allForms j).eval x ↔
      (A.allForms i).eval y = (A.allForms j).eval y := by
    intro i j; constructor <;> intro hij
    · by_cases hc : (A.allForms i).coeff = (A.allForms j).coeff
      · have hc0 : (A.allForms i).c0 = (A.allForms j).c0 := by
          simp only [JointForm.eval, hc] at hij; exact add_right_cancel hij
        simp only [JointForm.eval, hc, hc0]
      · exact False.elim (hx.1 i j hc hij)
    · by_cases hc : (A.allForms i).coeff = (A.allForms j).coeff
      · have hc0 : (A.allForms i).c0 = (A.allForms j).c0 := by
          simp only [JointForm.eval, hc] at hij; exact add_right_cancel hij
        simp only [JointForm.eval, hc, hc0]
      · exact False.elim (hy.1 i j hc hij)
  have hconst_of_xD : ∀ i : Fin (T + M + 1), (A.allForms i).eval x ∈ D → (A.allForms i).isConst :=
    fun i hm => by by_contra hnc; exact hx.2 i hnc hm
  have hconst_of_yD : ∀ i : Fin (T + M + 1), (A.allForms i).eval y ∈ D → (A.allForms i).isConst :=
    fun i hm => by by_contra hnc; exact hy.2 i hnc hm
  let ImgX : Finset (ZMod r) := Finset.univ.image (fun i => (A.allForms i).eval x)
  let ImgY : Finset (ZMod r) := Finset.univ.image (fun i => (A.allForms i).eval y)
  let S1 : Finset (ZMod r) := D ∪ ImgX
  let S2 : Finset (ZMod r) := D ∪ ImgY
  classical
  let f : ZMod r → ZMod r := fun z =>
    if z ∈ D then z
    else if h : ∃ i : Fin (T + M + 1), (A.allForms i).eval x = z then
      (A.allForms (Classical.choose h)).eval y
    else z
  have hf_D : ∀ d ∈ D, f d = d := fun d hd => by simp [f, hd]
  have hf_eval : ∀ i : Fin (T + M + 1),
      f ((A.allForms i).eval x) = (A.allForms i).eval y := by
    intro i
    by_cases hm : (A.allForms i).eval x ∈ D
    · have hc := hconst_of_xD i hm
      rw [hf_D _ hm, JointForm.eval_of_isConst hc, JointForm.eval_of_isConst hc]
    · have hex : ∃ j : Fin (T + M + 1), (A.allForms j).eval x = (A.allForms i).eval x := ⟨i, rfl⟩
      simp only [f, hm, ↓reduceIte, hex, ↓reduceDIte]
      exact (heq_iff (Classical.choose hex) i).mp (Classical.choose_spec hex)
  have hf_inj : Set.InjOn f (S1 : Set (ZMod r)) := by
    intro a ha b hb hab
    simp only [S1, ImgX, Finset.mem_coe, Finset.mem_union, Finset.mem_image,
      Finset.mem_univ, true_and] at ha hb
    by_cases haD : a ∈ D <;> by_cases hbD : b ∈ D
    · rw [hf_D a haD, hf_D b hbD] at hab; exact hab
    · rcases hb with hb' | ⟨j, rfl⟩
      · exact False.elim (hbD hb')
      · rw [hf_D a haD, hf_eval j] at hab
        have hcy := hconst_of_yD j (hab ▸ haD)
        have hxeq : (A.allForms j).eval x = a := by
          rw [JointForm.eval_of_isConst hcy, ← JointForm.eval_of_isConst hcy y, ← hab]
        exact False.elim (hbD (hxeq.symm ▸ haD))
    · rcases ha with ha' | ⟨i, rfl⟩
      · exact False.elim (haD ha')
      · rw [hf_eval i, hf_D b hbD] at hab
        have hcy := hconst_of_yD i (hab.symm ▸ hbD)
        have hxeq : (A.allForms i).eval x = b := by
          rw [JointForm.eval_of_isConst hcy, ← JointForm.eval_of_isConst hcy y, hab]
        exact False.elim (haD (hxeq.symm ▸ hbD))
    · rcases ha with ha' | ⟨i, rfl⟩
      · exact False.elim (haD ha')
      · rcases hb with hb' | ⟨j, rfl⟩
        · exact False.elim (hbD hb')
        · rw [hf_eval i, hf_eval j] at hab
          exact (heq_iff i j).mpr hab
  have hf_img : S1.image f = S2 := by
    ext w
    simp only [Finset.mem_image, S1, S2, ImgX, ImgY, Finset.mem_union, Finset.mem_image,
      Finset.mem_univ, true_and]
    constructor
    · rintro ⟨a, haD | ⟨i, rfl⟩, rfl⟩
      · left; rw [hf_D a haD]; exact haD
      · right; exact ⟨i, (hf_eval i).symm⟩
    · rintro (hwD | ⟨i, rfl⟩)
      · exact ⟨w, Or.inl hwD, hf_D w hwD⟩
      · exact ⟨(A.allForms i).eval x, Or.inr ⟨i, rfl⟩, hf_eval i⟩
  have hcard_eq : (Finset.univ \ S1).card = (Finset.univ \ S2).card := by
    rw [Finset.card_sdiff, Finset.card_sdiff, Finset.inter_univ, Finset.inter_univ]
    have hS : S1.card = S2.card := by rw [← hf_img, Finset.card_image_of_injOn hf_inj]
    rw [hS]
  have heq_compl : Nonempty ({z : ZMod r // z ∈ Finset.univ \ S1} ≃
      {z : ZMod r // z ∈ Finset.univ \ S2}) :=
    ⟨Fintype.equivOfCardEq (by rw [Fintype.card_coe, Fintype.card_coe, hcard_eq])⟩
  rcases heq_compl with ⟨e_compl⟩
  have hf_mem : ∀ a ∈ S1, f a ∈ S2 := fun a ha => by
    rw [← hf_img]; exact Finset.mem_image_of_mem f ha
  let eS : {z : ZMod r // z ∈ S1} ≃ {z : ZMod r // z ∈ S2} :=
    Equiv.ofBijective (fun a => ⟨f a.1, hf_mem a.1 a.2⟩)
      ⟨fun a b h => Subtype.ext (hf_inj a.2 b.2 (congr_arg Subtype.val h)),
       fun b => by
         have hb : b.1 ∈ S1.image f := hf_img.symm ▸ b.2
         rcases Finset.mem_image.mp hb with ⟨a, ha, hfa⟩
         exact ⟨⟨a, ha⟩, Subtype.ext hfa⟩⟩
  let π : Equiv.Perm (ZMod r) :=
    { toFun := fun z => if h : z ∈ S1 then (eS ⟨z, h⟩).1 else (e_compl ⟨z, by simp [h]⟩).1
      invFun := fun w => if h : w ∈ S2 then (eS.symm ⟨w, h⟩).1 else (e_compl.symm ⟨w, by simp [h]⟩).1
      left_inv := fun z => by
        by_cases h : z ∈ S1
        · have h2 : (eS ⟨z, h⟩).1 ∈ S2 := (eS ⟨z, h⟩).2; simp [h, h2]
        · have h2 : (e_compl ⟨z, by simp [h]⟩).1 ∉ S2 :=
            (Finset.mem_sdiff.mp (e_compl ⟨z, by simp [h]⟩).2).2
          simp [h, h2]
      right_inv := fun w => by
        by_cases h : w ∈ S2
        · have h1 : (eS.symm ⟨w, h⟩).1 ∈ S1 := (eS.symm ⟨w, h⟩).2; simp [h, h1]
        · have h1 : (e_compl.symm ⟨w, by simp [h]⟩).1 ∉ S1 :=
            (Finset.mem_sdiff.mp (e_compl.symm ⟨w, by simp [h]⟩).2).2
          simp [h, h1] }
  refine ⟨π, ?_, ?_⟩
  · intro d hd
    have h1 : d ∈ S1 := Finset.mem_union_left _ hd
    change (if h : d ∈ S1 then (eS ⟨d, h⟩).1 else _) = d
    simp only [h1, ↓reduceDIte]; exact hf_D d hd
  · intro i
    have h1 : (A.allForms i).eval x ∈ S1 :=
      Finset.mem_union_right _ (Finset.mem_image_of_mem _ (Finset.mem_univ i))
    change (if h : (A.allForms i).eval x ∈ S1 then (eS ⟨(A.allForms i).eval x, h⟩).1 else _) =
      (A.allForms i).eval y
    simp only [h1, ↓reduceDIte]; exact hf_eval i

lemma sum_freshGood_wins_le {r M T : ℕ} [Fact r.Prime]
    (A : JointAlgo r M T) (D : Finset (ZMod r)) (τ : Equiv.Perm (ZMod r)) :
    (∑ σ ∈ extPerms D τ,
      (Finset.univ.filter fun x : Fin M → ZMod r => A.isFreshGood D x ∧ A.winsAny σ x).card) ≤
    (extPerms D τ).card * (M * r ^ (M - 1)) := by
  have : NeZero r := ⟨(Fact.out : r.Prime).ne_zero⟩
  let FG := Finset.univ.filter fun x : Fin M → ZMod r => A.isFreshGood D x
  by_cases hFG : FG.Nonempty
  · rcases hFG with ⟨x0, hx0⟩
    have hx0_good : A.isFreshGood D x0 := (Finset.mem_filter.mp hx0).2
    have hswap :
        (∑ σ ∈ extPerms D τ,
          (Finset.univ.filter fun x : Fin M → ZMod r => A.isFreshGood D x ∧ A.winsAny σ x).card) =
        ∑ x ∈ FG, ((extPerms D τ).filter fun σ => A.winsAny σ x).card := by
      simp_rw [Finset.card_filter]; rw [Finset.sum_comm]
      have hrew :
          (∑ x : Fin M → ZMod r, ∑ σ ∈ extPerms D τ,
            if A.isFreshGood D x ∧ A.winsAny σ x then 1 else 0) =
          ∑ x : Fin M → ZMod r,
            if A.isFreshGood D x then ∑ σ ∈ extPerms D τ, if A.winsAny σ x then 1 else 0 else 0 := by
        refine Finset.sum_congr rfl fun x _ => ?_
        by_cases hxg : A.isFreshGood D x <;> simp [hxg]
      rw [hrew, ← Finset.sum_filter]
    rw [hswap]
    have hperx : ∀ x ∈ FG,
        ((extPerms D τ).filter fun σ => A.winsAny σ x).card =
        ((extPerms D τ).filter fun σ => ∃ j : Fin M, A.guess (A.labels σ x0) j = x j).card := by
      intro x hx
      have hxg : A.isFreshGood D x := (Finset.mem_filter.mp hx).2
      rcases exists_perm_fix_D_map_eval A D x0 x hx0_good hxg with ⟨π, hπD, hπeval⟩
      refine Finset.card_bij (fun σ _ => π.trans σ)
        (fun σ hσ => ?_)
        (fun σ1 _ σ2 _ heq => by
          ext z
          have h1 := congr_arg (fun e : Equiv.Perm (ZMod r) => e (π.symm z)) heq
          simpa using h1)
        (fun σ' hσ' => ?_)
      · simp only [Finset.mem_filter, extPerms, Finset.mem_univ, true_and] at hσ ⊢
        refine ⟨fun d hd => by change σ (π d) = τ d; rw [hπD d hd, hσ.1 d hd], ?_⟩
        rcases hσ.2 with ⟨j, hj⟩
        have hlab : A.labels (π.trans σ) x0 = A.labels σ x := by
          funext i; change σ (π ((A.allForms i).eval x0)) = σ ((A.allForms i).eval x); rw [hπeval i]
        exact ⟨j, hlab.symm ▸ hj⟩
      · simp only [Finset.mem_filter, extPerms, Finset.mem_univ, true_and] at hσ' ⊢
        refine ⟨π.symm.trans σ', ⟨fun d hd => ?_, ?_⟩, by ext z; simp⟩
        · change σ' (π.symm d) = τ d
          have hπsymm : π.symm d = d := π.injective (by rw [Equiv.apply_symm_apply, hπD d hd])
          rw [hπsymm, hσ'.1 d hd]
        · rcases hσ'.2 with ⟨j, hj⟩
          have hlab : A.labels (π.symm.trans σ') x = A.labels σ' x0 := by
            funext i; change σ' (π.symm ((A.allForms i).eval x)) = σ' ((A.allForms i).eval x0)
            rw [← hπeval i, Equiv.symm_apply_apply]
          exact ⟨j, hlab.symm ▸ hj⟩
    rw [Finset.sum_congr rfl hperx]
    simp_rw [Finset.card_filter]; rw [Finset.sum_comm]
    calc ∑ σ ∈ extPerms D τ, ∑ x ∈ FG,
            (if ∃ j : Fin M, A.guess (A.labels σ x0) j = x j then 1 else 0)
        ≤ ∑ σ ∈ extPerms D τ, ∑ x : Fin M → ZMod r,
            (if ∃ j : Fin M, A.guess (A.labels σ x0) j = x j then 1 else 0) :=
          Finset.sum_le_sum fun _ _ => Finset.sum_le_univ_sum_of_nonneg fun _ => Nat.zero_le _
      _ = ∑ σ ∈ extPerms D τ,
            (Finset.univ.filter fun x : Fin M → ZMod r =>
              ∃ j : Fin M, A.guess (A.labels σ x0) j = x j).card :=
          Finset.sum_congr rfl fun _ _ => (Finset.card_filter _ _).symm
      _ ≤ ∑ _σ ∈ extPerms D τ, (M * r ^ (M - 1)) :=
          Finset.sum_le_sum fun σ _ => card_match_any_le (A.guess (A.labels σ x0))
      _ = (extPerms D τ).card * (M * r ^ (M - 1)) := by simp
  · rw [Finset.not_nonempty_iff_eq_empty] at hFG
    have hzero : ∀ σ ∈ extPerms D τ,
        (Finset.univ.filter fun x : Fin M → ZMod r => A.isFreshGood D x ∧ A.winsAny σ x).card = 0 := by
      intro σ _
      rw [Finset.card_eq_zero, Finset.filter_eq_empty_iff]
      intro x _ h
      have hmem : x ∈ FG := Finset.mem_filter.mpr ⟨Finset.mem_univ _, h.1⟩
      rw [hFG] at hmem; exact Finset.notMem_empty x hmem
    rw [Finset.sum_eq_zero hzero]; exact Nat.zero_le _

lemma card_not_freshGood_le {r M T : ℕ} [Fact r.Prime]
    (A : JointAlgo r M T) (D : Finset (ZMod r)) :
    (Finset.univ.filter fun x : Fin M → ZMod r => ¬ A.isFreshGood D x).card ≤
      (Nat.choose (T + M + 1) 2 + (T + M + 1) * D.card) * r ^ (M - 1) := by
  have : NeZero r := ⟨(Fact.out : r.Prime).ne_zero⟩
  let N := T + M + 1
  let Pairs := Finset.univ.filter fun p : Fin N × Fin N => p.1 < p.2
  let BadColl := Pairs.biUnion fun p =>
    if (A.allForms p.1).coeff ≠ (A.allForms p.2).coeff then
      Finset.univ.filter fun x : Fin M → ZMod r =>
        ((A.allForms p.1).sub (A.allForms p.2)).eval x = 0
    else ∅
  let BadHit := (Finset.univ : Finset (Fin N)).biUnion fun i =>
    D.biUnion fun d =>
      if ¬ (A.allForms i).isConst then
        Finset.univ.filter fun x : Fin M → ZMod r => (A.allForms i).eval x = d
      else ∅
  have hsub : (Finset.univ.filter fun x : Fin M → ZMod r => ¬ A.isFreshGood D x) ⊆
      BadColl ∪ BadHit := by
    intro x hx
    simp only [Finset.mem_filter, Finset.mem_univ, true_and, JointAlgo.isFreshGood,
      not_and_or, not_forall, not_not] at hx
    rcases hx with ⟨i, j, hne, heq⟩ | ⟨i, hnc, hmem⟩
    · apply Finset.mem_union_left
      simp only [BadColl, Finset.mem_biUnion]
      rcases lt_trichotomy i j with hij | rfl | hji
      · refine ⟨(i, j), Finset.mem_filter.mpr ⟨Finset.mem_univ _, hij⟩, ?_⟩
        simp only [hne, ne_eq, not_false_eq_true, ↓reduceIte, Finset.mem_filter,
          Finset.mem_univ, true_and, JointForm.eval_sub, heq, sub_self]
      · exact False.elim (hne rfl)
      · refine ⟨(j, i), Finset.mem_filter.mpr ⟨Finset.mem_univ _, hji⟩, ?_⟩
        have hne' : (A.allForms j).coeff ≠ (A.allForms i).coeff := hne.symm
        simp only [hne', ne_eq, not_false_eq_true, ↓reduceIte, Finset.mem_filter,
          Finset.mem_univ, true_and, JointForm.eval_sub, heq, sub_self]
    · apply Finset.mem_union_right
      simp only [BadHit, Finset.mem_biUnion]
      refine ⟨i, Finset.mem_univ _, (A.allForms i).eval x, hmem, ?_⟩
      simp [hnc]
  have hPairs_card : Pairs.card = Nat.choose N 2 := by
    have hbij : Pairs.card = (Finset.powersetCard 2 (Finset.univ : Finset (Fin N))).card := by
      refine Finset.card_bij (fun p _ => {p.1, p.2})
        (fun p hp => by
          simp only [Pairs, Finset.mem_filter, Finset.mem_univ, true_and] at hp
          rw [Finset.mem_powersetCard]
          exact ⟨Finset.subset_univ _, Finset.card_pair (ne_of_lt hp)⟩)
        (fun p1 hp1 p2 hp2 heq => by
          simp only [Pairs, Finset.mem_filter, Finset.mem_univ, true_and] at hp1 hp2
          have hmem1 : p1.1 ∈ ({p2.1, p2.2} : Finset (Fin N)) := by rw [← heq]; simp
          have hmem2 : p1.2 ∈ ({p2.1, p2.2} : Finset (Fin N)) := by rw [← heq]; simp
          simp only [Finset.mem_insert, Finset.mem_singleton] at hmem1 hmem2
          rcases hmem1 with h1 | h1 <;> rcases hmem2 with h2 | h2
          · rw [h1, h2] at hp1; exact False.elim (lt_irrefl _ hp1)
          · exact Prod.ext h1 h2
          · rw [h1, h2] at hp1; exact False.elim (lt_asymm hp1 hp2)
          · rw [h1, h2] at hp1; exact False.elim (lt_irrefl _ hp1))
        (fun s hs => by
          rw [Finset.mem_powersetCard] at hs
          rcases Finset.card_eq_two.mp hs.2 with ⟨a, b, hab, rfl⟩
          rcases lt_or_gt_of_ne hab with hlt | hgt
          · exact ⟨(a, b), Finset.mem_filter.mpr ⟨Finset.mem_univ _, hlt⟩, rfl⟩
          · exact ⟨(b, a), Finset.mem_filter.mpr ⟨Finset.mem_univ _, hgt⟩, Finset.pair_comm b a⟩)
    rw [hbij, Finset.card_powersetCard, Finset.card_univ, Fintype.card_fin]
  have hBadColl : BadColl.card ≤ Nat.choose N 2 * r ^ (M - 1) := by
    calc BadColl.card
        ≤ ∑ p ∈ Pairs, (if (A.allForms p.1).coeff ≠ (A.allForms p.2).coeff then
            Finset.univ.filter fun x : Fin M → ZMod r =>
              ((A.allForms p.1).sub (A.allForms p.2)).eval x = 0
          else ∅).card := Finset.card_biUnion_le
      _ ≤ ∑ _p ∈ Pairs, r ^ (M - 1) := by
          refine Finset.sum_le_sum fun p _ => ?_
          split_ifs with hne
          · exact card_affine_eq_le _ (fun hc => hne (funext fun j => sub_eq_zero.mp (hc j))) 0
          · simp
      _ = Nat.choose N 2 * r ^ (M - 1) := by simp [hPairs_card]
  have hBadHit : BadHit.card ≤ N * D.card * r ^ (M - 1) := by
    calc BadHit.card
        ≤ ∑ i : Fin N, (D.biUnion fun d =>
            if ¬ (A.allForms i).isConst then
              Finset.univ.filter fun x : Fin M → ZMod r => (A.allForms i).eval x = d
            else ∅).card := Finset.card_biUnion_le
      _ ≤ ∑ i : Fin N, ∑ d ∈ D, (if ¬ (A.allForms i).isConst then
            Finset.univ.filter fun x : Fin M → ZMod r => (A.allForms i).eval x = d
          else ∅).card := Finset.sum_le_sum fun _ _ => Finset.card_biUnion_le
      _ ≤ ∑ _i : Fin N, ∑ _d ∈ D, r ^ (M - 1) := by
          refine Finset.sum_le_sum fun i _ => Finset.sum_le_sum fun d _ => ?_
          by_cases hc : (A.allForms i).isConst
          · simp [hc]
          · simp only [hc, not_false_eq_true, ↓reduceIte]
            exact card_affine_eq_le (A.allForms i) hc d
      _ = N * D.card * r ^ (M - 1) := by simp [mul_assoc]
  calc (Finset.univ.filter fun x : Fin M → ZMod r => ¬ A.isFreshGood D x).card
      ≤ (BadColl ∪ BadHit).card := Finset.card_le_card hsub
    _ ≤ BadColl.card + BadHit.card := Finset.card_union_le _ _
    _ ≤ Nat.choose N 2 * r ^ (M - 1) + N * D.card * r ^ (M - 1) := Nat.add_le_add hBadColl hBadHit
    _ = (Nat.choose N 2 + N * D.card) * r ^ (M - 1) := by ring

lemma sum_extPerms_winCount_le {r M T : ℕ} [Fact r.Prime]
    (A : JointAlgo r M T) (D : Finset (ZMod r)) (τ : Equiv.Perm (ZMod r)) :
    (∑ σ ∈ extPerms D τ, winCount A σ) ≤
      (extPerms D τ).card *
        ((Nat.choose (T + M + 1) 2 + (T + M + 1) * D.card + M) * r ^ (M - 1)) := by
  have : NeZero r := ⟨(Fact.out : r.Prime).ne_zero⟩
  have hsplit : ∀ σ : Equiv.Perm (ZMod r),
      winCount A σ ≤
        (Finset.univ.filter fun x : Fin M → ZMod r => ¬ A.isFreshGood D x).card +
        (Finset.univ.filter fun x : Fin M → ZMod r => A.isFreshGood D x ∧ A.winsAny σ x).card := by
    intro σ; unfold winCount
    have hsub : (Finset.univ.filter fun x : Fin M → ZMod r => A.winsAny σ x) ⊆
        (Finset.univ.filter fun x => ¬ A.isFreshGood D x) ∪
        (Finset.univ.filter fun x => A.isFreshGood D x ∧ A.winsAny σ x) := by
      intro x hx
      simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_union] at hx ⊢
      by_cases hg : A.isFreshGood D x
      · exact Or.inr ⟨hg, hx⟩
      · exact Or.inl hg
    exact (Finset.card_le_card hsub).trans (Finset.card_union_le _ _)
  calc ∑ σ ∈ extPerms D τ, winCount A σ
      ≤ ∑ σ ∈ extPerms D τ,
          ((Finset.univ.filter fun x : Fin M → ZMod r => ¬ A.isFreshGood D x).card +
           (Finset.univ.filter fun x : Fin M → ZMod r => A.isFreshGood D x ∧ A.winsAny σ x).card) :=
        Finset.sum_le_sum fun σ _ => hsplit σ
    _ = (extPerms D τ).card *
          (Finset.univ.filter fun x : Fin M → ZMod r => ¬ A.isFreshGood D x).card +
        ∑ σ ∈ extPerms D τ,
          (Finset.univ.filter fun x : Fin M → ZMod r => A.isFreshGood D x ∧ A.winsAny σ x).card := by
        rw [Finset.sum_add_distrib, Finset.sum_const, smul_eq_mul]
    _ ≤ (extPerms D τ).card *
          ((Nat.choose (T + M + 1) 2 + (T + M + 1) * D.card) * r ^ (M - 1)) +
        (extPerms D τ).card * (M * r ^ (M - 1)) :=
        Nat.add_le_add (Nat.mul_le_mul_left _ (card_not_freshGood_le A D))
          (sum_freshGood_wins_le A D τ)
    _ = (extPerms D τ).card *
          ((Nat.choose (T + M + 1) 2 + (T + M + 1) * D.card + M) * r ^ (M - 1)) := by ring

/-! ## Section 3: Unconditional S = 0 Joint M-Target Bound (R4.2 / R8.1 Recovery) -/

theorem totalWinsZero_le {r M T : ℕ} [Fact r.Prime] (A : JointAlgo r M T) :
    totalWinsZero A ≤
      Nat.factorial r * ((Nat.choose (T + M + 1) 2 + M) * r ^ (M - 1)) := by
  have : NeZero r := ⟨(Fact.out : r.Prime).ne_zero⟩
  have h := sum_extPerms_winCount_le A ∅ (Equiv.refl (ZMod r))
  have hext : extPerms (∅ : Finset (ZMod r)) (Equiv.refl (ZMod r)) = Finset.univ := by
    ext σ; simp [extPerms]
  rw [hext, Finset.card_univ, Fintype.card_perm, ZMod.card, Finset.card_empty,
    mul_zero, add_zero] at h
  exact h

theorem zeroSuccessProb_le {r M T : ℕ} [Fact r.Prime] (hM : 1 ≤ M)
    (A : JointAlgo r M T) :
    zeroSuccessProb A ≤ ((Nat.choose (T + M + 1) 2 + M : ℕ) : ℝ) / (r : ℝ) := by
  have : NeZero r := ⟨(Fact.out : r.Prime).ne_zero⟩
  have hr_pos : (0 : ℝ) < (r : ℝ) := Nat.cast_pos.mpr (Fact.out : r.Prime).pos
  have hfac_pos : (0 : ℝ) < (Nat.factorial r : ℝ) := Nat.cast_pos.mpr (Nat.factorial_pos r)
  have hrM_pos : (0 : ℝ) < (r : ℝ) ^ M := pow_pos hr_pos M
  have hpow : (r : ℝ) ^ (M - 1) * (r : ℝ) = (r : ℝ) ^ M := by
    rw [← pow_succ, Nat.sub_add_cancel hM]
  unfold zeroSuccessProb
  rw [div_le_div_iff₀ (mul_pos hfac_pos hrM_pos) hr_pos]
  have hnat : (totalWinsZero A : ℝ) ≤
      (Nat.factorial r : ℝ) * (((Nat.choose (T + M + 1) 2 + M : ℕ) : ℝ) * (r : ℝ) ^ (M - 1)) := by
    exact_mod_cast totalWinsZero_le A
  calc (totalWinsZero A : ℝ) * (r : ℝ)
      ≤ (Nat.factorial r : ℝ) *
          (((Nat.choose (T + M + 1) 2 + M : ℕ) : ℝ) * (r : ℝ) ^ (M - 1)) * (r : ℝ) :=
        mul_le_mul_of_nonneg_right hnat (le_of_lt hr_pos)
    _ = ((Nat.choose (T + M + 1) 2 + M : ℕ) : ℝ) *
          ((Nat.factorial r : ℝ) * ((r : ℝ) ^ (M - 1) * (r : ℝ))) := by ring
    _ = ((Nat.choose (T + M + 1) 2 + M : ℕ) : ℝ) *
          ((Nat.factorial r : ℝ) * (r : ℝ) ^ M) := by rw [hpow]

theorem r8_single_target_recovery {r T : ℕ} [Fact r.Prime] (A : JointAlgo r 1 T) :
    zeroSuccessProb A ≤ ((Nat.choose (T + 2) 2 + 1 : ℕ) : ℝ) / (r : ℝ) := by
  simpa using zeroSuccessProb_le (M := 1) (le_refl 1) A

/-! ## Section 4: Multi-Instance Product Bound & Unconditional S ≥ 1 CGK Extension -/

lemma choose_add_M_le_sq {T M : ℕ} (hM : 1 ≤ M) :
    Nat.choose (T + M + 1) 2 + M ≤ (T + M + 1) ^ 2 := by
  set N := T + M + 1
  have h1 : Nat.choose N 2 = N * (N - 1) / 2 := Nat.choose_two_right N
  have h2 : 2 * (N * (N - 1) / 2) ≤ N * (N - 1) := Nat.mul_div_le _ 2
  have h3 : N * (N - 1) ≤ N * N := Nat.mul_le_mul_left N (Nat.sub_le N 1)
  have h4 : N * N = N ^ 2 := (sq N).symm
  have hMN : M ≤ N := by omega
  have hN1 : 1 ≤ N := by omega
  have h5 : 2 * (Nat.choose N 2 + M) ≤ 2 * N ^ 2 := by
    have h6 : N * (N - 1) + 2 * N = N * N + N := by
      cases N with
      | zero => omega
      | succ n => simp [Nat.add_mul, Nat.mul_add]; ring
    omega
  omega

def touchedSet {r M T k : ℕ} (A : JointAlgo r M T) (xs : Fin k → (Fin M → ZMod r)) :
    Finset (ZMod r) :=
  Finset.univ.biUnion fun u : Fin k =>
    Finset.univ.image fun i : Fin (T + M + 1) => (A.allForms i).eval (xs u)

lemma card_touchedSet_le {r M T k : ℕ} (A : JointAlgo r M T)
    (xs : Fin k → (Fin M → ZMod r)) :
    (touchedSet A xs).card ≤ k * (T + M + 1) := by
  calc (touchedSet A xs).card
      ≤ ∑ u : Fin k, (Finset.univ.image fun i : Fin (T + M + 1) => (A.allForms i).eval (xs u)).card :=
        Finset.card_biUnion_le
    _ ≤ ∑ _u : Fin k, (Finset.univ : Finset (Fin (T + M + 1))).card :=
        Finset.sum_le_sum fun _ _ => Finset.card_image_le
    _ = k * (T + M + 1) := by simp

lemma sum_filter_le_of_extPerms_bound {α : Type*} [Fintype α] [DecidableEq α]
    (D : Finset α) (P : Equiv.Perm α → Prop) [DecidablePred P]
    (hP : ∀ σ1 σ2 : Equiv.Perm α, (∀ d ∈ D, σ1 d = σ2 d) → (P σ1 ↔ P σ2))
    (f : Equiv.Perm α → ℕ) (B : ℕ)
    (hB : ∀ τ : Equiv.Perm α, (∑ σ ∈ extPerms D τ, f σ) ≤ (extPerms D τ).card * B) :
    (∑ σ ∈ Finset.univ.filter P, f σ) ≤ (Finset.univ.filter P).card * B := by
  let c := Nat.factorial (Fintype.card α - D.card)
  have hc_pos : 0 < c := Nat.factorial_pos _
  have h1 : c * (∑ σ ∈ Finset.univ.filter P, f σ) =
      ∑ τ ∈ Finset.univ.filter P, ∑ σ ∈ extPerms D τ, f σ := by
    rw [Finset.mul_sum]
    have hsymm : ∀ σ ∈ Finset.univ.filter P,
        c * f σ = ∑ τ ∈ Finset.univ.filter P, if σ ∈ extPerms D τ then f σ else 0 := by
      intro σ hσ
      have hPσ : P σ := (Finset.mem_filter.mp hσ).2
      rw [← Finset.sum_filter]
      have hfilt : ((Finset.univ.filter P).filter fun τ => σ ∈ extPerms D τ) = extPerms D σ := by
        ext τ
        simp only [Finset.mem_filter, Finset.mem_univ, true_and, extPerms]
        constructor
        · rintro ⟨_, h⟩ d hd; exact (h d hd).symm
        · intro h
          exact ⟨(hP σ τ fun d hd => (h d hd).symm).mp hPσ, fun d hd => (h d hd).symm⟩
      rw [hfilt, Finset.sum_const, smul_eq_mul, card_extPerms_eq]
    rw [Finset.sum_congr rfl hsymm, Finset.sum_comm]
    refine Finset.sum_congr rfl fun τ hτ => ?_
    have hPτ : P τ := (Finset.mem_filter.mp hτ).2
    rw [← Finset.sum_filter]
    have hfilt : ((Finset.univ.filter P).filter fun σ => σ ∈ extPerms D τ) = extPerms D τ := by
      ext σ
      simp only [Finset.mem_filter, Finset.mem_univ, true_and, extPerms]
      constructor
      · exact fun h => h.2
      · intro h; exact ⟨(hP τ σ fun d hd => (h d hd).symm).mp hPτ, h⟩
    rw [hfilt]
  have h2 : ∑ τ ∈ Finset.univ.filter P, ∑ σ ∈ extPerms D τ, f σ ≤
      c * ((Finset.univ.filter P).card * B) := by
    calc ∑ τ ∈ Finset.univ.filter P, ∑ σ ∈ extPerms D τ, f σ
        ≤ ∑ τ ∈ Finset.univ.filter P, (extPerms D τ).card * B :=
          Finset.sum_le_sum fun τ _ => hB τ
      _ = ∑ _τ ∈ Finset.univ.filter P, c * B :=
          Finset.sum_congr rfl fun τ _ => by rw [card_extPerms_eq]
      _ = c * ((Finset.univ.filter P).card * B) := by simp; ring
  exact Nat.le_of_mul_le_mul_left (h1.trans_le h2) hc_pos

theorem sum_winCount_pow_le {r M T : ℕ} [Fact r.Prime] (hM : 1 ≤ M)
    (A : JointAlgo r M T) (k : ℕ) :
    (∑ σ : Equiv.Perm (ZMod r), (winCount A σ) ^ k) ≤
      Nat.factorial r * Nat.factorial k * (((T + M + 1) ^ 2 * r ^ (M - 1)) ^ k) := by
  have : NeZero r := ⟨(Fact.out : r.Prime).ne_zero⟩
  induction k with
  | zero => simp [Fintype.card_perm, ZMod.card]
  | succ k ih =>
    have hpow_card : ∀ σ : Equiv.Perm (ZMod r),
        (winCount A σ) ^ k =
        (Finset.univ.filter fun xs : Fin k → (Fin M → ZMod r) =>
          ∀ u : Fin k, A.winsAny σ (xs u)).card := by
      intro σ
      have h1 : (Finset.univ.filter fun xs : Fin k → (Fin M → ZMod r) =>
          ∀ u : Fin k, A.winsAny σ (xs u)) =
          Fintype.piFinset (fun _ : Fin k => Finset.univ.filter fun x => A.winsAny σ x) := by
        ext xs; simp [Fintype.mem_piFinset]
      rw [h1, Fintype.card_piFinset]; simp [winCount]
    have hswap1 :
        (∑ σ : Equiv.Perm (ZMod r), (winCount A σ) ^ (k + 1)) =
        ∑ xs : Fin k → (Fin M → ZMod r),
          ∑ σ ∈ Finset.univ.filter (fun σ : Equiv.Perm (ZMod r) =>
            ∀ u : Fin k, A.winsAny σ (xs u)), winCount A σ := by
      have hstep : ∀ σ : Equiv.Perm (ZMod r),
          (winCount A σ) ^ (k + 1) =
          ∑ xs : Fin k → (Fin M → ZMod r),
            if (∀ u : Fin k, A.winsAny σ (xs u)) then winCount A σ else 0 := by
        intro σ
        rw [pow_succ, hpow_card σ, ← Finset.sum_filter, Finset.sum_const, smul_eq_mul]
      simp_rw [hstep]; rw [Finset.sum_comm]
      exact Finset.sum_congr rfl fun _ _ => (Finset.sum_filter _ _).symm
    have hswap2 :
        (∑ σ : Equiv.Perm (ZMod r), (winCount A σ) ^ k) =
        ∑ xs : Fin k → (Fin M → ZMod r),
          (Finset.univ.filter (fun σ : Equiv.Perm (ZMod r) =>
            ∀ u : Fin k, A.winsAny σ (xs u))).card := by
      simp_rw [hpow_card, Finset.card_filter]; rw [Finset.sum_comm]
    rw [hswap1]
    have hinner : ∀ xs : Fin k → (Fin M → ZMod r),
        (∑ σ ∈ Finset.univ.filter (fun σ : Equiv.Perm (ZMod r) =>
            ∀ u : Fin k, A.winsAny σ (xs u)), winCount A σ) ≤
        (Finset.univ.filter (fun σ : Equiv.Perm (ZMod r) =>
            ∀ u : Fin k, A.winsAny σ (xs u))).card *
          ((k + 1) * ((T + M + 1) ^ 2 * r ^ (M - 1))) := by
      intro xs
      refine sum_filter_le_of_extPerms_bound (touchedSet A xs)
        (fun σ => ∀ u : Fin k, A.winsAny σ (xs u)) ?_ (winCount A) _ ?_
      · intro σ1 σ2 hagree
        have hlab : ∀ u : Fin k, A.labels σ1 (xs u) = A.labels σ2 (xs u) := by
          intro u; funext i; apply hagree
          simp only [touchedSet, Finset.mem_biUnion, Finset.mem_univ, true_and, Finset.mem_image]
          exact ⟨u, i, rfl⟩
        simp only [JointAlgo.winsAny, hlab]
      · intro τ
        have h1 := sum_extPerms_winCount_le A (touchedSet A xs) τ
        have hcoeff :
            Nat.choose (T + M + 1) 2 + (T + M + 1) * (touchedSet A xs).card + M ≤
            (k + 1) * (T + M + 1) ^ 2 := by
          have hcm := choose_add_M_le_sq (T := T) hM
          have hD := card_touchedSet_le A xs
          have hmul : (T + M + 1) * (touchedSet A xs).card ≤ k * (T + M + 1) ^ 2 := by
            calc (T + M + 1) * (touchedSet A xs).card
                ≤ (T + M + 1) * (k * (T + M + 1)) := Nat.mul_le_mul_left _ hD
              _ = k * (T + M + 1) ^ 2 := by ring
          calc Nat.choose (T + M + 1) 2 + (T + M + 1) * (touchedSet A xs).card + M
              = (Nat.choose (T + M + 1) 2 + M) + (T + M + 1) * (touchedSet A xs).card := by ring
            _ ≤ (T + M + 1) ^ 2 + k * (T + M + 1) ^ 2 := Nat.add_le_add hcm hmul
            _ = (k + 1) * (T + M + 1) ^ 2 := by ring
        calc (∑ σ ∈ extPerms (touchedSet A xs) τ, winCount A σ)
            ≤ (extPerms (touchedSet A xs) τ).card *
                ((Nat.choose (T + M + 1) 2 + (T + M + 1) * (touchedSet A xs).card + M) *
                  r ^ (M - 1)) := h1
          _ ≤ (extPerms (touchedSet A xs) τ).card *
                (((k + 1) * (T + M + 1) ^ 2) * r ^ (M - 1)) :=
              Nat.mul_le_mul_left _ (Nat.mul_le_mul_right _ hcoeff)
          _ = (extPerms (touchedSet A xs) τ).card *
                ((k + 1) * ((T + M + 1) ^ 2 * r ^ (M - 1))) := by ring
    calc ∑ xs : Fin k → (Fin M → ZMod r),
            ∑ σ ∈ Finset.univ.filter (fun σ : Equiv.Perm (ZMod r) =>
              ∀ u : Fin k, A.winsAny σ (xs u)), winCount A σ
        ≤ ∑ xs : Fin k → (Fin M → ZMod r),
            (Finset.univ.filter (fun σ : Equiv.Perm (ZMod r) =>
              ∀ u : Fin k, A.winsAny σ (xs u))).card *
              ((k + 1) * ((T + M + 1) ^ 2 * r ^ (M - 1))) :=
          Finset.sum_le_sum fun xs _ => hinner xs
      _ = (∑ σ : Equiv.Perm (ZMod r), (winCount A σ) ^ k) *
            ((k + 1) * ((T + M + 1) ^ 2 * r ^ (M - 1))) := by rw [← Finset.sum_mul, ← hswap2]
      _ ≤ (Nat.factorial r * Nat.factorial k * (((T + M + 1) ^ 2 * r ^ (M - 1)) ^ k)) *
            ((k + 1) * ((T + M + 1) ^ 2 * r ^ (M - 1))) := Nat.mul_le_mul_right _ ih
      _ = Nat.factorial r * Nat.factorial (k + 1) *
            (((T + M + 1) ^ 2 * r ^ (M - 1)) ^ (k + 1)) := by
          rw [Nat.factorial_succ, pow_succ]; ring

lemma factorial_le_pow_self (k : ℕ) : Nat.factorial k ≤ k ^ k := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [Nat.factorial_succ, pow_succ']
    exact Nat.mul_le_mul_left (k + 1) (ih.trans (Nat.pow_le_pow_left (Nat.le_succ k) k))

lemma pow_sum_le_card_pow_mul_sum_pow {ι : Type*} (s : Finset ι)
    (f : ι → ℝ) (hf : ∀ i ∈ s, 0 ≤ f i) (k : ℕ) (hk : 1 ≤ k) :
    (∑ i ∈ s, f i) ^ k ≤ (s.card : ℝ) ^ (k - 1) * ∑ i ∈ s, (f i) ^ k := by
  by_cases hs : s.card = 0
  · rw [Finset.card_eq_zero.mp hs]; simp [Nat.one_le_iff_ne_zero.mp hk]
  · have hpos : (0 : ℝ) < (s.card : ℝ) := Nat.cast_pos.mpr (Nat.pos_of_ne_zero hs)
    have hconv : ConvexOn ℝ (Set.Ici (0 : ℝ)) (fun x : ℝ => x ^ k) := convexOn_pow k
    have hw : ∀ i ∈ s, (0 : ℝ) ≤ (1 : ℝ) / (s.card : ℝ) := fun _ _ => by positivity
    have hwsum : ∑ _i ∈ s, (1 : ℝ) / (s.card : ℝ) = 1 := by
      rw [Finset.sum_const, nsmul_eq_mul, mul_one_div_cancel (ne_of_gt hpos)]
    have hj := hconv.map_sum_le hw hwsum (fun i hi => hf i hi)
    simp only [smul_eq_mul, ← Finset.mul_sum] at hj
    rw [mul_pow, one_div_pow] at hj
    have hpow : (s.card : ℝ) ^ k = (s.card : ℝ) ^ (k - 1) * (s.card : ℝ) := by
      rw [← pow_succ, Nat.sub_add_cancel hk]
    have h1 := mul_le_mul_of_nonneg_left hj (pow_nonneg (le_of_lt hpos) k)
    rw [← mul_assoc, mul_one_div_cancel (pow_ne_zero k (ne_of_gt hpos)), one_mul] at h1
    calc (∑ i ∈ s, f i) ^ k
        ≤ (s.card : ℝ) ^ k * ((1 / (s.card : ℝ)) * ∑ i ∈ s, (f i) ^ k) := h1
      _ = ((s.card : ℝ) ^ (k - 1) * (s.card : ℝ)) *
            ((1 / (s.card : ℝ)) * ∑ i ∈ s, (f i) ^ k) := by rw [hpow]
      _ = (s.card : ℝ) ^ (k - 1) * ∑ i ∈ s, (f i) ^ k := by field_simp [ne_of_gt hpos]

/-- **Main Model B Theorem:** Unconditional finite multi-target preprocessing bound:
    `preprocSuccessProb P ≤ 2 * S * (T + M + 1)^2 / r` for prime `r`, `M ≥ 1`, `S ≥ 1`. -/
theorem preprocSuccessProb_le {r M S T : ℕ} [Fact r.Prime]
    (hM : 1 ≤ M) (hS : 1 ≤ S) (P : PreprocJointAlgo r M S T) :
    preprocSuccessProb P ≤ (2 * (S : ℝ) * ((T + M + 1 : ℕ) : ℝ) ^ 2) / (r : ℝ) := by
  have : NeZero r := ⟨(Fact.out : r.Prime).ne_zero⟩
  have hr_pos : (0 : ℝ) < (r : ℝ) := Nat.cast_pos.mpr (Fact.out : r.Prime).pos
  have hfac_pos : (0 : ℝ) < (Nat.factorial r : ℝ) := Nat.cast_pos.mpr (Nat.factorial_pos r)
  have hrM_pos : (0 : ℝ) < (r : ℝ) ^ M := pow_pos hr_pos M
  have hperm_card : (Finset.univ : Finset (Equiv.Perm (ZMod r))).card = Nat.factorial r := by
    rw [Finset.card_univ, Fintype.card_perm, ZMod.card]
  have hmoment_nat :
      (∑ σ : Equiv.Perm (ZMod r), (winCount (P.online (P.advice σ)) σ) ^ S) ≤
      2 ^ S * (Nat.factorial r * Nat.factorial S * (((T + M + 1) ^ 2 * r ^ (M - 1)) ^ S)) := by
    calc ∑ σ : Equiv.Perm (ZMod r), (winCount (P.online (P.advice σ)) σ) ^ S
        ≤ ∑ σ : Equiv.Perm (ZMod r), ∑ α : Fin (2 ^ S), (winCount (P.online α) σ) ^ S :=
          Finset.sum_le_sum fun σ _ =>
            Finset.single_le_sum (f := fun α : Fin (2 ^ S) => (winCount (P.online α) σ) ^ S)
              (fun _ _ => Nat.zero_le _) (Finset.mem_univ (P.advice σ))
      _ = ∑ α : Fin (2 ^ S), ∑ σ : Equiv.Perm (ZMod r), (winCount (P.online α) σ) ^ S :=
          Finset.sum_comm
      _ ≤ ∑ _α : Fin (2 ^ S),
            Nat.factorial r * Nat.factorial S * (((T + M + 1) ^ 2 * r ^ (M - 1)) ^ S) :=
          Finset.sum_le_sum fun α _ => sum_winCount_pow_le hM (P.online α) S
      _ = 2 ^ S * (Nat.factorial r * Nat.factorial S * (((T + M + 1) ^ 2 * r ^ (M - 1)) ^ S)) := by
          simp
  have hpm := pow_sum_le_card_pow_mul_sum_pow (Finset.univ : Finset (Equiv.Perm (ZMod r)))
    (fun σ => (winCount (P.online (P.advice σ)) σ : ℝ))
    (fun _ _ => Nat.cast_nonneg _) S hS
  rw [hperm_card] at hpm
  have htot_eq : (∑ σ : Equiv.Perm (ZMod r), (winCount (P.online (P.advice σ)) σ : ℝ)) =
      (totalWinsPreproc P : ℝ) := by unfold totalWinsPreproc; push_cast; rfl
  rw [htot_eq] at hpm
  have hmoment_real :
      (∑ σ : Equiv.Perm (ZMod r), (winCount (P.online (P.advice σ)) σ : ℝ) ^ S) ≤
      (2 : ℝ) ^ S * ((Nat.factorial r : ℝ) * (Nat.factorial S : ℝ) *
        ((((T + M + 1 : ℕ) : ℝ) ^ 2 * (r : ℝ) ^ (M - 1)) ^ S)) := by
    exact_mod_cast hmoment_nat
  have hfacS : (Nat.factorial S : ℝ) ≤ (S : ℝ) ^ S := by exact_mod_cast factorial_le_pow_self S
  have hfac_pow : (Nat.factorial r : ℝ) ^ (S - 1) * (Nat.factorial r : ℝ) =
      (Nat.factorial r : ℝ) ^ S := by rw [← pow_succ, Nat.sub_add_cancel hS]
  have hr_pow : (r : ℝ) ^ (M - 1) * (r : ℝ) = (r : ℝ) ^ M := by
    rw [← pow_succ, Nat.sub_add_cancel hM]
  have hpow_le :
      (preprocSuccessProb P) ^ S ≤
      ((2 * (S : ℝ) * ((T + M + 1 : ℕ) : ℝ) ^ 2) / (r : ℝ)) ^ S := by
    unfold preprocSuccessProb
    rw [div_pow, div_pow, mul_pow]
    rw [div_le_div_iff₀ (mul_pos (pow_pos hfac_pos S) (pow_pos hrM_pos S)) (pow_pos hr_pos S)]
    have hstep1 : (totalWinsPreproc P : ℝ) ^ S ≤
        (Nat.factorial r : ℝ) ^ S *
          ((2 : ℝ) ^ S * (S : ℝ) ^ S * (((T + M + 1 : ℕ) : ℝ) ^ 2 * (r : ℝ) ^ (M - 1)) ^ S) := by
      calc (totalWinsPreproc P : ℝ) ^ S
          ≤ (Nat.factorial r : ℝ) ^ (S - 1) *
              ∑ σ : Equiv.Perm (ZMod r), (winCount (P.online (P.advice σ)) σ : ℝ) ^ S := hpm
        _ ≤ (Nat.factorial r : ℝ) ^ (S - 1) *
              ((2 : ℝ) ^ S * ((Nat.factorial r : ℝ) * (Nat.factorial S : ℝ) *
                ((((T + M + 1 : ℕ) : ℝ) ^ 2 * (r : ℝ) ^ (M - 1)) ^ S))) :=
            mul_le_mul_of_nonneg_left hmoment_real (pow_nonneg (le_of_lt hfac_pos) _)
        _ ≤ (Nat.factorial r : ℝ) ^ (S - 1) *
              ((2 : ℝ) ^ S * ((Nat.factorial r : ℝ) * (S : ℝ) ^ S *
                ((((T + M + 1 : ℕ) : ℝ) ^ 2 * (r : ℝ) ^ (M - 1)) ^ S))) := by gcongr
        _ = ((Nat.factorial r : ℝ) ^ (S - 1) * (Nat.factorial r : ℝ)) *
              ((2 : ℝ) ^ S * (S : ℝ) ^ S *
                ((((T + M + 1 : ℕ) : ℝ) ^ 2 * (r : ℝ) ^ (M - 1)) ^ S)) := by ring
        _ = (Nat.factorial r : ℝ) ^ S *
              ((2 : ℝ) ^ S * (S : ℝ) ^ S *
                ((((T + M + 1 : ℕ) : ℝ) ^ 2 * (r : ℝ) ^ (M - 1)) ^ S)) := by rw [hfac_pow]
    calc (totalWinsPreproc P : ℝ) ^ S * (r : ℝ) ^ S
        ≤ ((Nat.factorial r : ℝ) ^ S *
            ((2 : ℝ) ^ S * (S : ℝ) ^ S *
              ((((T + M + 1 : ℕ) : ℝ) ^ 2 * (r : ℝ) ^ (M - 1)) ^ S))) * (r : ℝ) ^ S :=
          mul_le_mul_of_nonneg_right hstep1 (pow_nonneg (le_of_lt hr_pos) _)
      _ = (2 * (S : ℝ) * ((T + M + 1 : ℕ) : ℝ) ^ 2) ^ S *
            ((Nat.factorial r : ℝ) ^ S * ((r : ℝ) ^ (M - 1) * (r : ℝ)) ^ S) := by
          rw [mul_pow, mul_pow, mul_pow, mul_pow]; ring
      _ = (2 * (S : ℝ) * ((T + M + 1 : ℕ) : ℝ) ^ 2) ^ S *
            ((Nat.factorial r : ℝ) ^ S * ((r : ℝ) ^ M) ^ S) := by rw [hr_pow]
  have hL_nn : 0 ≤ preprocSuccessProb P := by unfold preprocSuccessProb; positivity
  have hR_nn : 0 ≤ (2 * (S : ℝ) * ((T + M + 1 : ℕ) : ℝ) ^ 2) / (r : ℝ) := by positivity
  exact (pow_le_pow_iff_left₀ hL_nn hR_nn (Nat.one_le_iff_ne_zero.mp hS)).mp hpow_le

theorem modelB_tradeoff {r M S T : ℕ} [Fact r.Prime]
    (hM : 1 ≤ M) (hS : 1 ≤ S) (P : PreprocJointAlgo r M S T) :
    (1 / 2 : ℝ) * preprocSuccessProb P * (r : ℝ) ≤
      (S : ℝ) * ((T + M + 1 : ℕ) : ℝ) ^ 2 := by
  have hr_pos : (0 : ℝ) < (r : ℝ) := Nat.cast_pos.mpr (Fact.out : r.Prime).pos
  have h := preprocSuccessProb_le hM hS P
  have hmul := mul_le_mul_of_nonneg_right h (le_of_lt hr_pos)
  rw [div_mul_cancel₀ _ (ne_of_gt hr_pos)] at hmul; linarith

theorem r16_1_single_target_recovery {r S T : ℕ} [Fact r.Prime]
    (hS : 1 ≤ S) (P : PreprocJointAlgo r 1 S T) :
    preprocSuccessProb P ≤ (2 * (S : ℝ) * ((T + 2 : ℕ) : ℝ) ^ 2) / (r : ℝ) := by
  have h := preprocSuccessProb_le (M := 1) (le_refl 1) hS P
  have heq : ((T + 1 + 1 : ℕ) : ℝ) = ((T + 2 : ℕ) : ℝ) := by push_cast; ring
  rwa [heq] at h

theorem r16_1_constant_success {r S T : ℕ} [Fact r.Prime]
    (hS : 1 ≤ S) (P : PreprocJointAlgo r 1 S T)
    (heps : (1 / 2 : ℝ) ≤ preprocSuccessProb P) :
    (r : ℝ) ≤ 4 * (S : ℝ) * ((T + 2 : ℕ) : ℝ) ^ 2 := by
  have hr_pos : (0 : ℝ) < (r : ℝ) := Nat.cast_pos.mpr (Fact.out : r.Prime).pos
  have h := modelB_tradeoff (M := 1) (le_refl 1) hS P
  have heq : ((T + 1 + 1 : ℕ) : ℝ) = ((T + 2 : ℕ) : ℝ) := by push_cast; ring
  rw [heq] at h
  have h1 : (1 / 4 : ℝ) * (r : ℝ) ≤ (1 / 2 : ℝ) * preprocSuccessProb P * (r : ℝ) := by nlinarith
  linarith [h1.trans h]

/-! ## Section 5: Model A (Per-Target Shared-Advice Accounting & Convexity) -/

structure PerTargetPreprocAlgo (r M S : ℕ) (T : Fin M → ℕ) where
  advice : Equiv.Perm (ZMod r) → Fin (2 ^ S)
  online : ∀ j : Fin M, Fin (2 ^ S) → JointAlgo r 1 (T j)

def PerTargetPreprocAlgo.proj {r M S : ℕ} {T : Fin M → ℕ}
    (A : PerTargetPreprocAlgo r M S T) (j : Fin M) : PreprocJointAlgo r 1 S (T j) :=
  ⟨A.advice, A.online j⟩

noncomputable def PerTargetPreprocAlgo.expectedSolved {r M S : ℕ} [NeZero r]
    {T : Fin M → ℕ} (A : PerTargetPreprocAlgo r M S T) : ℝ :=
  ∑ j : Fin M, preprocSuccessProb (A.proj j)

theorem modelA_expectedSolved_le {r M S : ℕ} [Fact r.Prime] (hS : 1 ≤ S)
    {T : Fin M → ℕ} (A : PerTargetPreprocAlgo r M S T) :
    A.expectedSolved ≤
      (2 * (S : ℝ) / (r : ℝ)) * ∑ j : Fin M, ((T j + 2 : ℕ) : ℝ) ^ 2 := by
  have : NeZero r := ⟨(Fact.out : r.Prime).ne_zero⟩
  unfold PerTargetPreprocAlgo.expectedSolved
  rw [Finset.mul_sum]
  refine Finset.sum_le_sum fun j _ => ?_
  have h := r16_1_single_target_recovery hS (A.proj j)
  linarith [show (2 * (S : ℝ) / (r : ℝ)) * ((T j + 2 : ℕ) : ℝ) ^ 2 =
      (2 * (S : ℝ) * ((T j + 2 : ℕ) : ℝ) ^ 2) / (r : ℝ) by ring]

theorem modelA_equal_budget_tradeoff {r M S T_per : ℕ} [Fact r.Prime]
    (hM : 1 ≤ M) (hS : 1 ≤ S)
    (A : PerTargetPreprocAlgo r M S (fun _ => T_per)) :
    (A.expectedSolved / (M : ℝ)) ≤
      (2 * (S : ℝ) * ((T_per + 2 : ℕ) : ℝ) ^ 2) / (r : ℝ) ∧
    (1 / 2 : ℝ) * (A.expectedSolved / (M : ℝ)) * (M : ℝ) ^ 2 * (r : ℝ) ≤
      (S : ℝ) * ((M * T_per + 2 * M : ℕ) : ℝ) ^ 2 := by
  have : NeZero r := ⟨(Fact.out : r.Prime).ne_zero⟩
  have hM_pos : (0 : ℝ) < (M : ℝ) := Nat.cast_pos.mpr hM
  have hr_pos : (0 : ℝ) < (r : ℝ) := Nat.cast_pos.mpr (Fact.out : r.Prime).pos
  have h1 := modelA_expectedSolved_le hS A
  simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul] at h1
  have h2 : A.expectedSolved / (M : ℝ) ≤ (2 * (S : ℝ) * ((T_per + 2 : ℕ) : ℝ) ^ 2) / (r : ℝ) := by
    rw [div_le_iff₀ hM_pos]
    linarith [show (2 * (S : ℝ) / (r : ℝ)) * ((M : ℝ) * ((T_per + 2 : ℕ) : ℝ) ^ 2) =
        (2 * (S : ℝ) * ((T_per + 2 : ℕ) : ℝ) ^ 2) / (r : ℝ) * (M : ℝ) by ring]
  refine ⟨h2, ?_⟩
  have h3 : (1 / 2 : ℝ) * (A.expectedSolved / (M : ℝ)) * (r : ℝ) ≤
      (S : ℝ) * ((T_per + 2 : ℕ) : ℝ) ^ 2 := by
    have hm := mul_le_mul_of_nonneg_right h2 (le_of_lt hr_pos)
    rw [div_mul_cancel₀ _ (ne_of_gt hr_pos)] at hm; linarith
  have h4 := mul_le_mul_of_nonneg_right h3 (sq_nonneg (M : ℝ))
  have hcast : ((M * T_per + 2 * M : ℕ) : ℝ) = (M : ℝ) * ((T_per + 2 : ℕ) : ℝ) := by
    push_cast; ring
  rw [hcast, mul_pow]; linarith

theorem modelA_zero_advice_expectedSolved_le {r M : ℕ} [Fact r.Prime]
    {T : Fin M → ℕ} (A : ∀ j : Fin M, JointAlgo r 1 (T j)) :
    (∑ j : Fin M, zeroSuccessProb (A j)) ≤
      (1 / (r : ℝ)) * ∑ j : Fin M, ((Nat.choose (T j + 2) 2 + 1 : ℕ) : ℝ) := by
  have : NeZero r := ⟨(Fact.out : r.Prime).ne_zero⟩
  rw [Finset.mul_sum]
  refine Finset.sum_le_sum fun j _ => ?_
  have h := r8_single_target_recovery (A j)
  linarith [show (1 / (r : ℝ)) * ((Nat.choose (T j + 2) 2 + 1 : ℕ) : ℝ) =
      ((Nat.choose (T j + 2) 2 + 1 : ℕ) : ℝ) / (r : ℝ) by ring]

theorem budget_allocation_convexity {M : ℕ} (hM : 1 ≤ M) (T : Fin M → ℕ) :
    let T_tot : ℕ := ∑ j : Fin M, T j
    (((T_tot + 2 * M : ℕ) : ℝ) ^ 2) / (M : ℝ) ≤ ∑ j : Fin M, ((T j + 2 : ℕ) : ℝ) ^ 2 ∧
    (∑ j : Fin M, ((T j + 2 : ℕ) : ℝ) ^ 2) ≤
      ((T_tot + 2 : ℕ) : ℝ) ^ 2 + 4 * ((M - 1 : ℕ) : ℝ) := by
  intro T_tot
  have hM_pos : (0 : ℝ) < (M : ℝ) := Nat.cast_pos.mpr hM
  have hsum_shift : (∑ j : Fin M, ((T j + 2 : ℕ) : ℝ)) = ((T_tot + 2 * M : ℕ) : ℝ) := by
    have h1 : (∑ j : Fin M, (T j + 2)) = T_tot + 2 * M := by
      rw [Finset.sum_add_distrib, Finset.sum_const, Finset.card_univ, Fintype.card_fin,
        smul_eq_mul, mul_comm]
    exact_mod_cast h1
  constructor
  · have hpm := pow_sum_le_card_pow_mul_sum_pow (Finset.univ : Finset (Fin M))
      (fun j => ((T j + 2 : ℕ) : ℝ)) (fun _ _ => Nat.cast_nonneg _) 2 (by omega)
    simp only [Finset.card_univ, Fintype.card_fin, Nat.reduceSub, pow_one] at hpm
    rw [hsum_shift] at hpm
    exact (div_le_iff₀ hM_pos).mpr (by linarith)
  · have hsq : (∑ j : Fin M, (T j : ℝ) ^ 2) ≤ ((T_tot : ℕ) : ℝ) ^ 2 := by
      have hnat : (∑ j : Fin M, (T j) ^ 2) ≤ T_tot ^ 2 := by
        have hsum_le : ∀ s : Finset (Fin M), (∑ j ∈ s, (T j) ^ 2) ≤ (∑ j ∈ s, T j) ^ 2 := by
          intro s
          induction s using Finset.cons_induction with
          | empty => simp
          | cons a s ha ih =>
            rw [Finset.sum_cons, Finset.sum_cons]
            have hadd : (T a + ∑ j ∈ s, T j) ^ 2 =
                (T a) ^ 2 + 2 * T a * (∑ j ∈ s, T j) + (∑ j ∈ s, T j) ^ 2 := by ring
            omega
        exact hsum_le Finset.univ
      exact_mod_cast hnat
    have hexpand :
        (∑ j : Fin M, ((T j + 2 : ℕ) : ℝ) ^ 2) =
        (∑ j : Fin M, (T j : ℝ) ^ 2) + 4 * (T_tot : ℝ) + 4 * (M : ℝ) := by
      have h1 : ∀ j : Fin M, ((T j + 2 : ℕ) : ℝ) ^ 2 = (T j : ℝ) ^ 2 + 4 * (T j : ℝ) + 4 := by
        intro j; push_cast; ring
      simp_rw [h1, Finset.sum_add_distrib, ← Finset.mul_sum, Finset.sum_const, Finset.card_univ,
        Fintype.card_fin, nsmul_eq_mul]
      have hTt : (∑ j : Fin M, (T j : ℝ)) = (T_tot : ℝ) := by
        exact_mod_cast (rfl : (∑ j : Fin M, T j) = T_tot)
      rw [hTt]; ring
    rw [hexpand, Nat.cast_sub hM, show ((T_tot + 2 : ℕ) : ℝ) = (T_tot : ℝ) + 2 by push_cast; ring]
    simp only [Nat.cast_one]
    nlinarith

/-! ## Section 6: Total-Work Separation (No `o(sqrt r)` Total Work) -/

theorem total_work_amgm {W_pre T_per c M r : ℝ}
    (hM : 0 ≤ M) (htrade : c * r ≤ W_pre * T_per) :
    4 * c * M * r ≤ (W_pre + M * T_per) ^ 2 := by
  have hsq : 0 ≤ (W_pre - M * T_per) ^ 2 := sq_nonneg _
  nlinarith

theorem combined_total_work_zero_advice_barrier {r M W_pre W_on : ℕ} [Fact r.Prime]
    (hM : 1 ≤ M) (A : JointAlgo r M (W_pre + W_on)) :
    zeroSuccessProb A ≤ ((Nat.choose (W_pre + W_on + M + 1) 2 + M : ℕ) : ℝ) / (r : ℝ) :=
  zeroSuccessProb_le hM A

end MultiTargetTradeoff
