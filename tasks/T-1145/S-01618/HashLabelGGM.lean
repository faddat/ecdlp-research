import Mathlib

open scoped BigOperators

namespace HashLabelGGM

/-!
# Adaptive Label-Reading Generic Group Bound vs. Comparison-Only Memory-M Tradeoff

We formalize:
1. The **full adaptive label-reading generic-group model** `LabelTree r l T` over a prime-order
   group `ZMod r` (`Fact r.Prime`) encoded by a uniform random bijection `σ : Equiv.Perm (ZMod r)`.
   At every step, the algorithm sees the **actual raw encoding label** `σ(f(x)) : ZMod r`
   (subsuming any hash-driven step selection `h(σ(g))` and arbitrary control state / memory `M`),
   and branches arbitrarily on the observed label.
2. **Memory-independent Shoup lower bound (`labelProg_prob_le`):**
   Every adaptive label-reading program making `T` queries solves at most
   `r! * (Nat.choose (T + 2) 2 + 1)` of the `r! * r` pairs `(σ, x)`, i.e.,
   `Pr[success] ≤ (Nat.choose (T + 2) 2 + 1) / r`, independent of memory `M`.
3. **Comparison-only `T * M = Ω(ε r)` barrier (`comp_bound_le_MT_add_two`, `comp_tradeoff`):**
   The `S-01543` comparison-only finite-memory ceiling `compBound T M = 2 + ∑ k < T, min (2 + k) M`
   satisfies `compBound T M ≤ M * T + 2`, forcing `M * T ≥ ε * r - 2`.
4. **Formal separation (`shoup_strictly_exceeds_comp`, `shoup_vs_comp_ratio_unbounded`):**
   At constant memory `M`, the Shoup ceiling `C(T+2,2) + 1` exceeds `compBound T M` strictly
   once `T ≥ 2 * M` and diverges by an arbitrarily large factor `Θ(T / M)`.
-/

/-- An affine form `a + b * x` over `ZMod r`. -/
structure AffineForm (r : ℕ) where
  a : ZMod r
  b : ZMod r
  deriving DecidableEq

/-- Evaluate an affine form at secret `x : ZMod r`. -/
def AffineForm.eval {r : ℕ} (f : AffineForm r) (x : ZMod r) : ZMod r :=
  f.a + f.b * x

/-- Two distinct affine forms over prime `ZMod r` agree on at most one secret `x`. -/
lemma card_agree_le_one {r : ℕ} [Fact r.Prime] (f g : AffineForm r) (hne : f ≠ g) :
    (Finset.univ.filter fun x : ZMod r => f.eval x = g.eval x).card ≤ 1 := by
  have : NeZero r := ⟨(Fact.out : r.Prime).ne_zero⟩
  rw [Finset.card_le_one]
  intro x hx y hy
  rw [Finset.mem_filter] at hx hy
  have hx' : f.a + f.b * x = g.a + g.b * x := hx.2
  have hy' : f.a + f.b * y = g.a + g.b * y := hy.2
  by_cases hb : f.b = g.b
  · exfalso
    apply hne
    have ha : f.a = g.a := by
      rw [hb] at hx'
      exact add_right_cancel hx'
    cases f; cases g; simp_all
  · have hdiff : (f.b - g.b) * (x - y) = 0 := by linear_combination hx' - hy'
    have hnz : f.b - g.b ≠ 0 := sub_ne_zero.mpr hb
    exact sub_eq_zero.mp ((mul_eq_zero.mp hdiff).resolve_left hnz)

/-- Append one element to a `Fin l → α` tuple. -/
def snoc {α : Type*} {l : ℕ} (v : Fin l → α) (x : α) : Fin (l + 1) → α :=
  Fin.snoc v x

/-- An adaptive label-reading decision tree of depth `T` with `l` currently held affine forms.
    At each internal node, the algorithm chooses any new affine form `f` (in particular any
    linear combination of currently held slots) and branches arbitrarily on the raw label
    `w = σ(f.eval x) : ZMod r` returned by the random bijection `σ`. -/
inductive LabelTree (r : ℕ) : ℕ → ℕ → Type where
  | leaf {l : ℕ} (guess : ZMod r) : LabelTree r l 0
  | node {l T : ℕ} (query : AffineForm r) (next : ZMod r → LabelTree r (l + 1) T) :
      LabelTree r l (T + 1)

/-- Run a `LabelTree` under encoding `σ` and secret `x`, returning the final guess. -/
def LabelTree.run {r : ℕ} : {l T : ℕ} → LabelTree r l T → Equiv.Perm (ZMod r) → ZMod r → ZMod r
  | _, _, .leaf g, _, _ => g
  | _, _, .node q next, σ, x => (next (σ (q.eval x))).run σ x

/-- A full adaptive label-reading generic program with `T` queries:
    initially receives the raw labels `σ(1)` (for `P`) and `σ(x)` (for `Q = [x]P`),
    then executes a depth-`T` `LabelTree`. -/
structure LabelProg (r T : ℕ) where
  start : ZMod r → ZMod r → LabelTree r 2 T

/-- Run a `LabelProg` on `(σ, x)`. -/
def LabelProg.run {r T : ℕ} (P : LabelProg r T) (σ : Equiv.Perm (ZMod r)) (x : ZMod r) : ZMod r :=
  (P.start (σ 1) (σ x)).run σ x

/-- Number of permutations `σ` extending a partial injection `fs(x) ↦ obs` on a set `S` of
    size `d`: if `obs` agrees on identical values of `v` and is injective across distinct
    values of `v`, there are exactly `(r - |Im(v)|)!` matching permutations. -/
lemma card_perms_matching {α : Type*} [Fintype α] [DecidableEq α] {l : ℕ}
    (v : Fin l → α) (obs : Fin l → α)
    (hcons : ∀ i j : Fin l, v i = v j ↔ obs i = obs j) :
    (Finset.univ.filter fun σ : Equiv.Perm α => ∀ i : Fin l, σ (v i) = obs i).card =
      Nat.factorial (Fintype.card α - (Finset.univ.image v).card) := by
  let S : Finset α := Finset.univ.image v
  let T : Finset α := Finset.univ.image obs
  -- Construct one witness permutation `τ` sending `v i ↦ obs i`.
  classical
  let f : α → α := fun a =>
    if h : ∃ i : Fin l, v i = a then obs (Classical.choose h) else a
  have hf_v : ∀ i : Fin l, f (v i) = obs i := by
    intro i
    have hex : ∃ j : Fin l, v j = v i := ⟨i, rfl⟩
    simp only [f, hex, ↓reduceDIte]
    exact (hcons (Classical.choose hex) i).mp (Classical.choose_spec hex)
  have hf_inj : Set.InjOn f (S : Set α) := by
    intro a ha b hb hab
    simp only [S, Finset.mem_coe, Finset.mem_image, Finset.mem_univ, true_and] at ha hb
    rcases ha with ⟨i, rfl⟩; rcases hb with ⟨j, rfl⟩
    rw [hf_v i, hf_v j] at hab
    exact (hcons i j).mpr hab
  have hf_img : S.image f = T := by
    ext b
    simp only [Finset.mem_image, S, T, Finset.mem_univ, true_and]
    constructor
    · rintro ⟨a, ⟨i, rfl⟩, rfl⟩; exact ⟨i, (hf_v i).symm⟩
    · rintro ⟨i, rfl⟩; exact ⟨v i, ⟨i, rfl⟩, hf_v i⟩
  have hScard_eq : S.card = T.card := by rw [← hf_img, Finset.card_image_of_injOn hf_inj]
  have hcompl_card : (Finset.univ \ S).card = (Finset.univ \ T).card := by
    rw [Finset.card_sdiff, Finset.card_sdiff, Finset.inter_univ, Finset.inter_univ, hScard_eq]
  have heq_compl : Nonempty ({a : α // a ∈ Finset.univ \ S} ≃ {a : α // a ∈ Finset.univ \ T}) :=
    ⟨Fintype.equivOfCardEq (by rw [Fintype.card_coe, Fintype.card_coe, hcompl_card])⟩
  rcases heq_compl with ⟨e_compl⟩
  have hf_mem : ∀ a ∈ S, f a ∈ T := fun a ha => by rw [← hf_img]; exact Finset.mem_image_of_mem f ha
  let eS : {a : α // a ∈ S} ≃ {a : α // a ∈ T} :=
    Equiv.ofBijective (fun a => ⟨f a.1, hf_mem a.1 a.2⟩)
      ⟨fun a b h => Subtype.ext (hf_inj a.2 b.2 (congr_arg Subtype.val h)),
       fun b => by
         have hb : b.1 ∈ S.image f := hf_img.symm ▸ b.2
         rcases Finset.mem_image.mp hb with ⟨a, ha, hfa⟩
         exact ⟨⟨a, ha⟩, Subtype.ext hfa⟩⟩
  let τ : Equiv.Perm α :=
    { toFun := fun a => if h : a ∈ S then (eS ⟨a, h⟩).1 else (e_compl ⟨a, by simp [h]⟩).1
      invFun := fun b => if h : b ∈ T then (eS.symm ⟨b, h⟩).1 else (e_compl.symm ⟨b, by simp [h]⟩).1
      left_inv := fun a => by
        by_cases h : a ∈ S
        · have h2 : (eS ⟨a, h⟩).1 ∈ T := (eS ⟨a, h⟩).2; simp [h, h2]
        · have h2 : (e_compl ⟨a, by simp [h]⟩).1 ∉ T :=
            (Finset.mem_sdiff.mp (e_compl ⟨a, by simp [h]⟩).2).2
          simp [h, h2]
      right_inv := fun b => by
        by_cases h : b ∈ T
        · have h1 : (eS.symm ⟨b, h⟩).1 ∈ S := (eS.symm ⟨b, h⟩).2; simp [h, h1]
        · have h1 : (e_compl.symm ⟨b, by simp [h]⟩).1 ∉ S :=
            (Finset.mem_sdiff.mp (e_compl.symm ⟨b, by simp [h]⟩).2).2
          simp [h, h1] }
  have hτ_v : ∀ i : Fin l, τ (v i) = obs i := by
    intro i
    have hi : v i ∈ S := Finset.mem_image_of_mem v (Finset.mem_univ i)
    change (if h : v i ∈ S then (eS ⟨v i, h⟩).1 else _) = obs i
    simp only [hi, ↓reduceDIte]
    exact hf_v i
  -- Filter equals `{σ | ∀ a ∈ S, σ a = τ a}`, which bijects with `Equiv.Perm {a // a ∈ univ \ S}`.
  have hfilt_eq :
      (Finset.univ.filter fun σ : Equiv.Perm α => ∀ i : Fin l, σ (v i) = obs i) =
      (Finset.univ.filter fun σ : Equiv.Perm α => ∀ a ∈ S, σ a = τ a) := by
    ext σ
    simp only [Finset.mem_filter, Finset.mem_univ, true_and, S, Finset.mem_image]
    constructor
    · intro h a ha
      rcases ha with ⟨i, rfl⟩
      rw [h i, hτ_v i]
    · intro h i
      rw [h (v i) ⟨i, rfl⟩, hτ_v i]
  rw [hfilt_eq]
  let U : Finset α := Finset.univ \ S
  have hUcard : U.card = Fintype.card α - S.card := by simp [U, Finset.card_sdiff]
  have hbij : (Finset.univ.filter fun σ : Equiv.Perm α => ∀ a ∈ S, σ a = τ a).card =
      Fintype.card (Equiv.Perm {a : α // a ∈ U}) := by
    rw [← Finset.card_univ]
    refine Finset.card_bij (fun σ hσ =>
      { toFun := fun a =>
          ⟨τ.symm (σ a.1), by
            simp only [U, Finset.mem_sdiff, Finset.mem_univ, true_and]
            intro hm
            simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hσ
            have h1 : σ (τ.symm (σ a.1)) = τ (τ.symm (σ a.1)) := hσ _ hm
            rw [Equiv.apply_symm_apply] at h1
            have h2 : τ.symm (σ a.1) = a.1 := σ.injective h1
            rw [h2] at hm
            exact (Finset.mem_sdiff.mp a.2).2 hm⟩
        invFun := fun a =>
          ⟨σ.symm (τ a.1), by
            simp only [U, Finset.mem_sdiff, Finset.mem_univ, true_and]
            intro hm
            simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hσ
            have h1 : σ (σ.symm (τ a.1)) = τ (σ.symm (τ a.1)) := hσ _ hm
            rw [Equiv.apply_symm_apply] at h1
            have h2 : a.1 = σ.symm (τ a.1) := τ.injective h1
            rw [← h2] at hm
            exact (Finset.mem_sdiff.mp a.2).2 hm⟩
        left_inv := fun a => by ext; simp
        right_inv := fun a => by ext; simp })
      (fun _ _ => Finset.mem_univ _)
      (fun σ1 hσ1 σ2 hσ2 heq => by
        simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hσ1 hσ2
        ext a
        by_cases ha : a ∈ S
        · rw [hσ1 a ha, hσ2 a ha]
        · have hm : a ∈ U := by simp [U, ha]
          have h1 := congr_arg (fun e : Equiv.Perm {x // x ∈ U} => (e ⟨a, hm⟩).1) heq
          dsimp at h1; exact τ.symm.injective h1)
      (fun e _ => by
        let σ0 : α → α := fun a => if h : a ∈ U then τ (e ⟨a, h⟩).1 else τ a
        let σ0_inv : α → α := fun b =>
          if h : τ.symm b ∈ U then (e.symm ⟨τ.symm b, h⟩).1 else τ.symm b
        have hleft : Function.LeftInverse σ0_inv σ0 := by
          intro a; dsimp only [σ0, σ0_inv]
          by_cases h : a ∈ U
          · simp only [h, ↓reduceDIte, Equiv.symm_apply_apply]
            have h2 : (e ⟨a, h⟩).1 ∈ U := (e ⟨a, h⟩).2; simp [h2]
          · simp [h]
        have hright : Function.RightInverse σ0_inv σ0 := by
          intro b; dsimp only [σ0, σ0_inv]
          by_cases h : τ.symm b ∈ U
          · simp only [h, ↓reduceDIte]
            have h2 : (e.symm ⟨τ.symm b, h⟩).1 ∈ U := (e.symm ⟨τ.symm b, h⟩).2; simp [h2]
          · simp [h]
        refine ⟨⟨σ0, σ0_inv, hleft, hright⟩, ?_, ?_⟩
        · simp only [Finset.mem_filter, Finset.mem_univ, true_and]
          intro a ha
          have hnu : a ∉ U := by simp [U, ha]
          change (if h : a ∈ U then τ (e ⟨a, h⟩).1 else τ a) = τ a; simp [hnu]
        · ext a
          change τ.symm (if h : a.1 ∈ U then τ (e ⟨a.1, h⟩).1 else τ a.1) = (e a).1
          simp [a.2])
  rw [hbij, Fintype.card_perm, Fintype.card_coe, hUcard]

/-- Consistent `(σ, x)` pairs for a held form tuple `fs` and observed labels `obs`,
    restricted to secrets `x` with no nontrivial collision among `fs`. -/
def validPairs {r l : ℕ} [NeZero r] (fs : Fin l → AffineForm r) (obs : Fin l → ZMod r) :
    Finset (Equiv.Perm (ZMod r) × ZMod r) :=
  Finset.univ.filter fun p =>
    (∀ i : Fin l, p.1 ((fs i).eval p.2) = obs i) ∧
    (∀ i j : Fin l, (fs i).eval p.2 = (fs j).eval p.2 → fs i = fs j)

/-- Helper: if `x` has no nontrivial collisions on `fs`, then `|(univ.image (eval · x))| = |(univ.image fs)|`. -/
lemma card_image_eval_eq {r l : ℕ} (fs : Fin l → AffineForm r) (x : ZMod r)
    (hnc : ∀ i j : Fin l, (fs i).eval x = (fs j).eval x → fs i = fs j) :
    (Finset.univ.image (fun i : Fin l => (fs i).eval x)).card =
      (Finset.univ.image fs).card := by
  have h1 : (Finset.univ.image (fun i : Fin l => (fs i).eval x)) =
      (Finset.univ.image fs).image (fun f : AffineForm r => f.eval x) := by
    ext z; simp
  rw [h1]
  refine Finset.card_image_of_injOn ?_
  intro f hf g hg heq
  simp only [Finset.mem_coe, Finset.mem_image, Finset.mem_univ, true_and] at hf hg
  rcases hf with ⟨i, rfl⟩; rcases hg with ⟨j, rfl⟩
  exact hnc i j heq

/-- **Core Inductive Theorem for Adaptive Label-Reading Decision Trees:**
    For any depth-`T` tree `tr`, held forms `fs : Fin l → AffineForm r` with `d = |Im(fs)|`
    distinct forms, and consistent labels `obs` (`fs i = fs j ↔ obs i = obs j`),
    the number of winning pairs `(σ, x) ∈ validPairs fs obs` is at most
    `(r - d)! * (1 + ∑ k ∈ Finset.range T, (l + k))`. -/
theorem labelTree_valid_wins_le {r : ℕ} [Fact r.Prime] :
    ∀ {T l : ℕ} (tr : LabelTree r l T)
      (fs : Fin l → AffineForm r) (obs : Fin l → ZMod r),
      (∀ i j : Fin l, fs i = fs j ↔ obs i = obs j) →
      ((validPairs fs obs).filter fun p => tr.run p.1 p.2 = p.2).card ≤
        Nat.factorial (r - (Finset.univ.image fs).card) *
          (1 + ∑ k ∈ Finset.range T, (l + k))
  | 0, l, .leaf g, fs, obs, hcons => by
    have : NeZero r := ⟨(Fact.out : r.Prime).ne_zero⟩
    simp only [Finset.range_zero, Finset.sum_empty, add_zero, mul_one, LabelTree.run]
    -- Every winning pair has `p.2 = g`.
    have hsub : ((validPairs fs obs).filter fun p => g = p.2) ⊆
        (Finset.univ.filter fun σ : Equiv.Perm (ZMod r) => ∀ i : Fin l, σ ((fs i).eval g) = obs i).image
          (fun σ => (σ, g)) := by
      intro p hp
      rw [Finset.mem_filter] at hp
      rcases hp with ⟨hvp, hgx⟩
      rw [validPairs, Finset.mem_filter] at hvp
      rcases p with ⟨σ, x⟩
      dsimp at hvp hgx
      subst hgx
      exact Finset.mem_image.mpr ⟨σ, Finset.mem_filter.mpr ⟨Finset.mem_univ _, hvp.2.1⟩, rfl⟩
    by_cases hnc : ∀ i j : Fin l, (fs i).eval g = (fs j).eval g → fs i = fs j
    · have hcons_g : ∀ i j : Fin l, (fs i).eval g = (fs j).eval g ↔ obs i = obs j := by
        intro i j
        constructor
        · intro h; exact (hcons i j).mp (hnc i j h)
        · intro h; rw [(hcons i j).mpr h]
      calc ((validPairs fs obs).filter fun p => g = p.2).card
          ≤ ((Finset.univ.filter fun σ : Equiv.Perm (ZMod r) =>
              ∀ i : Fin l, σ ((fs i).eval g) = obs i).image (fun σ => (σ, g))).card :=
            Finset.card_le_card hsub
        _ ≤ (Finset.univ.filter fun σ : Equiv.Perm (ZMod r) =>
              ∀ i : Fin l, σ ((fs i).eval g) = obs i).card := Finset.card_image_le
        _ = Nat.factorial (r - (Finset.univ.image (fun i : Fin l => (fs i).eval g)).card) := by
            simpa [ZMod.card] using card_perms_matching (fun i => (fs i).eval g) obs hcons_g
        _ = Nat.factorial (r - (Finset.univ.image fs).card) := by
            rw [card_image_eval_eq fs g hnc]
    · calc ((validPairs fs obs).filter fun p => (LabelTree.leaf g).run p.1 p.2 = p.2).card
          = 0 := by
            rw [Finset.card_eq_zero, Finset.filter_eq_empty_iff]
            intro p hp heq
            rw [validPairs, Finset.mem_filter] at hp
            dsimp [LabelTree.run] at heq
            rw [← heq] at hp
            exact hnc hp.2.2
        _ ≤ _ := Nat.zero_le _
  | t + 1, l, .node q next, fs, obs, hcons => by
    have : NeZero r := ⟨(Fact.out : r.Prime).ne_zero⟩
    set d := (Finset.univ.image fs).card
    have hsum_split :
        1 + ∑ k ∈ Finset.range (t + 1), (l + k) =
        l + (1 + ∑ k ∈ Finset.range t, (l + 1 + k)) := by
      rw [Finset.sum_range_succ']
      have hcongr : (∑ k ∈ Finset.range t, (l + (k + 1))) =
          ∑ k ∈ Finset.range t, (l + 1 + k) :=
        Finset.sum_congr rfl fun k _ => by omega
      rw [hcongr]; omega
    rw [hsum_split]
    by_cases hmem : ∃ i0 : Fin l, fs i0 = q
    · -- Case A: `q` is already in `fs`, so `σ(q.eval x) = obs i0` deterministically!
      rcases hmem with ⟨i0, hi0⟩
      let fs' : Fin (l + 1) → AffineForm r := Fin.snoc fs q
      let obs' : Fin (l + 1) → ZMod r := Fin.snoc obs (obs i0)
      have hcons' : ∀ i j : Fin (l + 1), fs' i = fs' j ↔ obs' i = obs' j := by
        intro i j
        refine Fin.lastCases ?_ (fun i' => ?_) i <;> refine Fin.lastCases ?_ (fun j' => ?_) j
        · simp [fs', obs']
        · simp only [fs', obs', Fin.snoc_last, Fin.snoc_castSucc, ← hi0]
          exact hcons i0 j'
        · simp only [fs', obs', Fin.snoc_last, Fin.snoc_castSucc, ← hi0]
          exact hcons i' i0
        · simp only [fs', obs', Fin.snoc_castSucc]
          exact hcons i' j'
      have himg' : Finset.univ.image fs' = Finset.univ.image fs := by
        ext f
        simp only [Finset.mem_image, Finset.mem_univ, true_and, fs']
        constructor
        · rintro ⟨i, rfl⟩
          refine Fin.lastCases ?_ (fun i' => ⟨i', by simp⟩) i
          exact ⟨i0, by simp [hi0]⟩
        · rintro ⟨i', rfl⟩
          exact ⟨i'.castSucc, by simp⟩
      have hsub : ((validPairs fs obs).filter fun p => (LabelTree.node q next).run p.1 p.2 = p.2) ⊆
          (validPairs fs' obs').filter fun p => (next (obs i0)).run p.1 p.2 = p.2 := by
        intro p hp
        rw [Finset.mem_filter] at hp
        rcases hp with ⟨hvp, hwin⟩
        rw [validPairs, Finset.mem_filter] at hvp
        rcases hvp.2 with ⟨hobs, hnc⟩
        dsimp [LabelTree.run] at hwin
        have hq : p.1 (q.eval p.2) = obs i0 := by rw [← hi0]; exact hobs i0
        rw [Finset.mem_filter]
        refine ⟨?_, ?_⟩
        · rw [validPairs, Finset.mem_filter]
          refine ⟨Finset.mem_univ _, fun i => ?_, ?_⟩
          · refine Fin.lastCases ?_ (fun i' => ?_) i
            · simp [fs', obs', hq]
            · simp [fs', obs', hobs i']
          · intro i j
            refine Fin.lastCases ?_ (fun i' => ?_) i <;> refine Fin.lastCases ?_ (fun j' => ?_) j <;> intro hij
            · simp [fs']
            · simp only [fs', Fin.snoc_last, Fin.snoc_castSucc, ← hi0] at hij ⊢
              exact hnc i0 j' hij
            · simp only [fs', Fin.snoc_last, Fin.snoc_castSucc, ← hi0] at hij ⊢
              exact hnc i' i0 hij
            · simp only [fs', Fin.snoc_castSucc] at hij ⊢
              exact hnc i' j' hij
        · rw [hq] at hwin; exact hwin
      have hih := labelTree_valid_wins_le (next (obs i0)) fs' obs' hcons'
      rw [himg'] at hih
      calc ((validPairs fs obs).filter fun p => (LabelTree.node q next).run p.1 p.2 = p.2).card
          ≤ ((validPairs fs' obs').filter fun p => (next (obs i0)).run p.1 p.2 = p.2).card :=
            Finset.card_le_card hsub
        _ ≤ Nat.factorial (r - d) * (1 + ∑ k ∈ Finset.range t, (l + 1 + k)) := hih
        _ ≤ Nat.factorial (r - d) * (l + (1 + ∑ k ∈ Finset.range t, (l + 1 + k))) :=
            Nat.mul_le_mul_left _ (Nat.le_add_left _ _)
    · -- Case B: `q` is NOT in `fs`, so `|Im(fs')| = d + 1`.
      push Not at hmem
      let fs' : Fin (l + 1) → AffineForm r := Fin.snoc fs q
      have himg' : (Finset.univ.image fs').card = d + 1 := by
        have heq : Finset.univ.image fs' = insert q (Finset.univ.image fs) := by
          ext f
          simp only [Finset.mem_image, Finset.mem_univ, true_and, Finset.mem_insert, fs']
          constructor
          · rintro ⟨i, rfl⟩
            refine Fin.lastCases (Or.inl (by simp)) (fun i' => Or.inr ⟨i', by simp⟩) i
          · rintro (rfl | ⟨i', rfl⟩)
            · exact ⟨Fin.last l, by simp⟩
            · exact ⟨i'.castSucc, by simp⟩
        have hq_nmem : q ∉ Finset.univ.image fs := by
          simp only [Finset.mem_image, Finset.mem_univ, true_and, not_exists]
          exact hmem
        rw [heq, Finset.card_insert_of_notMem hq_nmem]
      -- Split winning pairs into colliding (`∃ i, q.eval x = (fs i).eval x`) vs fresh.
      let Coll := (validPairs fs obs).filter fun p => ∃ i : Fin l, q.eval p.2 = (fs i).eval p.2
      let Fresh := (validPairs fs obs).filter fun p =>
        (∀ i : Fin l, q.eval p.2 ≠ (fs i).eval p.2) ∧ (LabelTree.node q next).run p.1 p.2 = p.2
      have hsplit :
          ((validPairs fs obs).filter fun p => (LabelTree.node q next).run p.1 p.2 = p.2) ⊆
          Coll ∪ Fresh := by
        intro p hp
        simp only [Finset.mem_filter, Finset.mem_union, Coll, Fresh] at hp ⊢
        by_cases hc : ∃ i : Fin l, q.eval p.2 = (fs i).eval p.2
        · exact Or.inl ⟨hp.1, hc⟩
        · push Not at hc; exact Or.inr ⟨hp.1, hc, hp.2⟩
      -- Bound 1: `Coll.card ≤ l * (r - d)!`.
      have hColl_le : Coll.card ≤ Nat.factorial (r - d) * l := by
        -- Group by secret `x`: each colliding secret `x` contributes at most `(r - d)!` permutations.
        let BadX : Finset (ZMod r) :=
          Finset.univ.filter fun x =>
            (∀ i j : Fin l, (fs i).eval x = (fs j).eval x → fs i = fs j) ∧
            (∃ i : Fin l, q.eval x = (fs i).eval x)
        have hBadX_le : BadX.card ≤ l := by
          have hsubX : BadX ⊆ Finset.univ.biUnion fun i : Fin l =>
              Finset.univ.filter fun x : ZMod r => q.eval x = (fs i).eval x := by
            intro x hx
            simp only [BadX, Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_biUnion] at hx ⊢
            rcases hx.2 with ⟨i, hi⟩; exact ⟨i, hi⟩
          calc BadX.card
              ≤ (Finset.univ.biUnion fun i : Fin l =>
                  Finset.univ.filter fun x : ZMod r => q.eval x = (fs i).eval x).card :=
                Finset.card_le_card hsubX
            _ ≤ ∑ i : Fin l, (Finset.univ.filter fun x : ZMod r => q.eval x = (fs i).eval x).card :=
                Finset.card_biUnion_le
            _ ≤ ∑ _i : Fin l, 1 := Finset.sum_le_sum fun i _ => card_agree_le_one q (fs i) (hmem i).symm
            _ = l := by simp
        have hColl_sub : Coll ⊆ BadX.biUnion fun x =>
            (Finset.univ.filter fun σ : Equiv.Perm (ZMod r) =>
              ∀ i : Fin l, σ ((fs i).eval x) = obs i).image (fun σ => (σ, x)) := by
          intro p hp
          simp only [Coll, validPairs, BadX, Finset.mem_filter, Finset.mem_univ, true_and,
            Finset.mem_biUnion, Finset.mem_image] at hp ⊢
          exact ⟨p.2, ⟨hp.1.2, hp.2⟩, p.1, hp.1.1, rfl⟩
        calc Coll.card
            ≤ (BadX.biUnion fun x =>
                (Finset.univ.filter fun σ : Equiv.Perm (ZMod r) =>
                  ∀ i : Fin l, σ ((fs i).eval x) = obs i).image (fun σ => (σ, x))).card :=
              Finset.card_le_card hColl_sub
          _ ≤ ∑ x ∈ BadX, ((Finset.univ.filter fun σ : Equiv.Perm (ZMod r) =>
                ∀ i : Fin l, σ ((fs i).eval x) = obs i).image (fun σ => (σ, x))).card :=
              Finset.card_biUnion_le
          _ ≤ ∑ x ∈ BadX, (Finset.univ.filter fun σ : Equiv.Perm (ZMod r) =>
                ∀ i : Fin l, σ ((fs i).eval x) = obs i).card :=
              Finset.sum_le_sum fun _ _ => Finset.card_image_le
          _ = ∑ _x ∈ BadX, Nat.factorial (r - d) := by
              refine Finset.sum_congr rfl fun x hx => ?_
              have hnc : ∀ i j : Fin l, (fs i).eval x = (fs j).eval x → fs i = fs j :=
                (Finset.mem_filter.mp hx).2.1
              have hcx : ∀ i j : Fin l, (fs i).eval x = (fs j).eval x ↔ obs i = obs j :=
                fun i j => ⟨fun h => (hcons i j).mp (hnc i j h), fun h => by rw [(hcons i j).mpr h]⟩
              have h1 := card_perms_matching (fun i => (fs i).eval x) obs hcx
              simp only [ZMod.card] at h1
              rw [h1, card_image_eval_eq fs x hnc]
          _ = BadX.card * Nat.factorial (r - d) := by simp
          _ ≤ l * Nat.factorial (r - d) := Nat.mul_le_mul_right _ hBadX_le
          _ = Nat.factorial (r - d) * l := mul_comm _ _
      -- Bound 2: `Fresh.card ≤ (r - d)! * (1 + ∑ k < t, (l + 1 + k))`.
      let Unused : Finset (ZMod r) := Finset.univ \ (Finset.univ.image obs)
      have hobs_card : (Finset.univ.image obs).card = d := by
        -- `obs` and `fs` induce the same equivalence relation, hence same image cardinality.
        have hbij : (Finset.univ.image obs).card = (Finset.univ.image fs).card := by
          classical
          let g : ZMod r → AffineForm r := fun w =>
            if h : ∃ i : Fin l, obs i = w then fs (Classical.choose h) else ⟨0, 0⟩
          have hg : ∀ i : Fin l, g (obs i) = fs i := by
            intro i
            have hex : ∃ j : Fin l, obs j = obs i := ⟨i, rfl⟩
            simp only [g, hex, ↓reduceDIte]
            exact (hcons (Classical.choose hex) i).mpr (Classical.choose_spec hex)
          have hginj : Set.InjOn g (Finset.univ.image obs : Set (ZMod r)) := by
            intro a ha b hb hab
            simp only [Finset.mem_coe, Finset.mem_image, Finset.mem_univ, true_and] at ha hb
            rcases ha with ⟨i, rfl⟩; rcases hb with ⟨j, rfl⟩
            rw [hg i, hg j] at hab; exact (hcons i j).mp hab
          have hgimg : (Finset.univ.image obs).image g = Finset.univ.image fs := by
            ext f; simp only [Finset.mem_image, Finset.mem_univ, true_and]
            constructor
            · rintro ⟨w, ⟨i, rfl⟩, rfl⟩; exact ⟨i, (hg i).symm⟩
            · rintro ⟨i, rfl⟩; exact ⟨obs i, ⟨i, rfl⟩, hg i⟩
          rw [← hgimg, Finset.card_image_of_injOn hginj]
        exact hbij
      have hUnused_card : Unused.card = r - d := by
        rw [Finset.card_sdiff, Finset.inter_univ, Finset.card_univ, ZMod.card, hobs_card]
      have hFresh_sub : Fresh ⊆ Unused.biUnion fun w =>
          (validPairs fs' (Fin.snoc obs w)).filter fun p => (next w).run p.1 p.2 = p.2 := by
        intro p hp
        rw [Finset.mem_filter] at hp
        rcases hp with ⟨hvp, hneq, hwin⟩
        rw [validPairs, Finset.mem_filter] at hvp
        rcases hvp.2 with ⟨hobs, hnc⟩
        dsimp [LabelTree.run] at hwin
        rw [Finset.mem_biUnion]
        refine ⟨p.1 (q.eval p.2), ?_, ?_⟩
        · rw [Finset.mem_sdiff]
          refine ⟨Finset.mem_univ _, ?_⟩
          rw [Finset.mem_image]
          rintro ⟨i, _, hi⟩
          have heq : (fs i).eval p.2 = q.eval p.2 :=
            p.1.injective (by rw [hobs i, hi])
          exact hneq i heq.symm
        · rw [Finset.mem_filter]
          refine ⟨?_, hwin⟩
          rw [validPairs, Finset.mem_filter]
          refine ⟨Finset.mem_univ _, fun i => ?_, fun i j => ?_⟩
          · refine Fin.lastCases (by simp [fs']) (fun i' => by simp [fs', hobs i']) i
          · refine Fin.lastCases ?_ (fun i' => ?_) i <;> refine Fin.lastCases ?_ (fun j' => ?_) j <;> intro hij
            · simp [fs']
            · simp only [fs', Fin.snoc_last, Fin.snoc_castSucc] at hij
              exact False.elim (hneq j' hij)
            · simp only [fs', Fin.snoc_last, Fin.snoc_castSucc] at hij
              exact False.elim (hneq i' hij.symm)
            · simp only [fs', Fin.snoc_castSucc] at hij ⊢
              exact hnc i' j' hij
      have hFresh_le : Fresh.card ≤
          Nat.factorial (r - d) * (1 + ∑ k ∈ Finset.range t, (l + 1 + k)) := by
        by_cases hrd : d < r
        · have hfac_eq : (r - d) * Nat.factorial (r - (d + 1)) = Nat.factorial (r - d) := by
            have h1 : r - d = (r - (d + 1)) + 1 := by omega
            rw [h1, Nat.factorial_succ]
          calc Fresh.card
              ≤ (Unused.biUnion fun w =>
                  (validPairs fs' (Fin.snoc obs w)).filter fun p =>
                    (next w).run p.1 p.2 = p.2).card := Finset.card_le_card hFresh_sub
            _ ≤ ∑ w ∈ Unused, ((validPairs fs' (Fin.snoc obs w)).filter fun p =>
                  (next w).run p.1 p.2 = p.2).card := Finset.card_biUnion_le
            _ ≤ ∑ _w ∈ Unused,
                  Nat.factorial (r - (d + 1)) * (1 + ∑ k ∈ Finset.range t, (l + 1 + k)) := by
                refine Finset.sum_le_sum fun w hw => ?_
                have hwnmem : ∀ i : Fin l, obs i ≠ w := by
                  simp only [Unused, Finset.mem_sdiff, Finset.mem_univ, true_and,
                    Finset.mem_image, not_exists] at hw
                  exact fun i => hw i
                let obs_w : Fin (l + 1) → ZMod r := Fin.snoc obs w
                have hcons_w : ∀ i j : Fin (l + 1), fs' i = fs' j ↔ obs_w i = obs_w j := by
                  intro i j
                  refine Fin.lastCases ?_ (fun i' => ?_) i <;> refine Fin.lastCases ?_ (fun j' => ?_) j
                  · simp [fs', obs_w]
                  · simp only [fs', obs_w, Fin.snoc_last, Fin.snoc_castSucc]
                    exact ⟨fun h => False.elim (hmem j' h.symm), fun h => False.elim (hwnmem j' h.symm)⟩
                  · simp only [fs', obs_w, Fin.snoc_last, Fin.snoc_castSucc]
                    exact ⟨fun h => False.elim (hmem i' h), fun h => False.elim (hwnmem i' h)⟩
                  · simp only [fs', obs_w, Fin.snoc_castSucc]; exact hcons i' j'
                have hih := labelTree_valid_wins_le (next w) fs' obs_w hcons_w
                rwa [himg'] at hih
            _ = Unused.card * (Nat.factorial (r - (d + 1)) * (1 + ∑ k ∈ Finset.range t, (l + 1 + k))) := by simp
            _ = ((r - d) * Nat.factorial (r - (d + 1))) * (1 + ∑ k ∈ Finset.range t, (l + 1 + k)) := by
                rw [hUnused_card, mul_assoc]
            _ = Nat.factorial (r - d) * (1 + ∑ k ∈ Finset.range t, (l + 1 + k)) := by rw [hfac_eq]
        · have hU0 : Unused = ∅ := Finset.card_eq_zero.mp (by rw [hUnused_card]; omega)
          rw [hU0, Finset.biUnion_empty, Finset.subset_empty] at hFresh_sub
          rw [hFresh_sub, Finset.card_empty]; exact Nat.zero_le _
      calc ((validPairs fs obs).filter fun p => (LabelTree.node q next).run p.1 p.2 = p.2).card
          ≤ (Coll ∪ Fresh).card := Finset.card_le_card hsplit
        _ ≤ Coll.card + Fresh.card := Finset.card_union_le _ _
        _ ≤ Nat.factorial (r - d) * l +
            Nat.factorial (r - d) * (1 + ∑ k ∈ Finset.range t, (l + 1 + k)) :=
            Nat.add_le_add hColl_le hFresh_le
        _ = Nat.factorial (r - d) * (l + (1 + ∑ k ∈ Finset.range t, (l + 1 + k))) := by ring

/-- Exact identity: `2 + ∑ k < T, (2 + k) = Nat.choose (T + 2) 2 + 1`. -/
lemma sum_two_add_eq_choose (T : ℕ) :
    2 + ∑ k ∈ Finset.range T, (2 + k) = Nat.choose (T + 2) 2 + 1 := by
  induction T with
  | zero => simp
  | succ t ih =>
    rw [Finset.sum_range_succ]
    have hch : Nat.choose (t + 1 + 2) 2 = Nat.choose (t + 2) 2 + (t + 2) := by
      have h1 : t + 1 + 2 = (t + 2) + 1 := by omega
      rw [h1, Nat.choose_succ_succ, Nat.choose_one_right]; ring
    omega

/-- **Main Theorem (Memory-Independent Shoup Barrier for Adaptive Label-Reading GGM):**
    For prime `r`, any depth-`T` adaptive label-reading generic program `P : LabelProg r T`
    (with arbitrary memory `M` and full access to raw encoding labels `σ(g)`) wins on at most
    `r! * (Nat.choose (T + 2) 2 + 1)` of the `r! * r` pairs `(σ, x)`. -/
theorem labelProg_wins_le {r T : ℕ} [Fact r.Prime] (P : LabelProg r T) :
    (Finset.univ.filter fun p : Equiv.Perm (ZMod r) × ZMod r => P.run p.1 p.2 = p.2).card ≤
      Nat.factorial r * (Nat.choose (T + 2) 2 + 1) := by
  have : NeZero r := ⟨(Fact.out : r.Prime).ne_zero⟩
  have hr2 : 2 ≤ r := (Fact.out : r.Prime).two_le
  let fs0 : Fin 2 → AffineForm r := fun i => if i = 0 then ⟨1, 0⟩ else ⟨0, 1⟩
  have hfs0_ne : fs0 0 ≠ fs0 1 := by
    intro h
    have h0 := congr_arg AffineForm.a h
    simp [fs0] at h0
  have hfs0_card : (Finset.univ.image fs0).card = 2 := by
    have heq : Finset.univ.image fs0 = {fs0 0, fs0 1} := by
      ext f; simp only [Finset.mem_image, Finset.mem_univ, true_and, Finset.mem_insert,
        Finset.mem_singleton]
      constructor
      · rintro ⟨i, rfl⟩; fin_cases i <;> simp
      · rintro (rfl | rfl)
        · exact ⟨0, rfl⟩
        · exact ⟨1, rfl⟩
    rw [heq, Finset.card_pair hfs0_ne]
  -- Split into `x = 1` (`P = Q` initial collision) vs `x ≠ 1` (`σ 1 ≠ σ x`).
  let InitColl : Finset (Equiv.Perm (ZMod r) × ZMod r) :=
    Finset.univ.filter fun p => p.2 = 1
  let DistinctPairs : Finset (ZMod r × ZMod r) :=
    Finset.univ.filter fun w => w.1 ≠ w.2
  have hInit_card : InitColl.card = Nat.factorial r := by
    have hbij : InitColl.card = (Finset.univ : Finset (Equiv.Perm (ZMod r))).card := by
      refine Finset.card_bij (fun p _ => p.1) (fun _ _ => Finset.mem_univ _)
        (fun p1 hp1 p2 hp2 h1 => by
          simp only [InitColl, Finset.mem_filter, Finset.mem_univ, true_and] at hp1 hp2
          exact Prod.ext h1 (hp1.trans hp2.symm))
        (fun σ _ => ⟨(σ, 1), by simp [InitColl], rfl⟩)
    rw [hbij, Finset.card_univ, Fintype.card_perm, ZMod.card]
  have hDP_card : DistinctPairs.card = r * (r - 1) := by
    have hcomp : DistinctPairs = Finset.univ \ (Finset.univ.image fun z : ZMod r => (z, z)) := by
      ext ⟨a, b⟩; simp [DistinctPairs, eq_comm]
    rw [hcomp, Finset.card_sdiff, Finset.inter_univ, Finset.card_univ, Fintype.card_prod,
      ZMod.card, Finset.card_image_of_injective _ (fun a b h => (Prod.mk.inj h).1),
      Finset.card_univ, ZMod.card]
    cases r with
    | zero => omega
    | succ m => rw [Nat.mul_succ, Nat.add_sub_cancel]; simp
  have hsub :
      (Finset.univ.filter fun p : Equiv.Perm (ZMod r) × ZMod r => P.run p.1 p.2 = p.2) ⊆
      InitColl ∪ DistinctPairs.biUnion fun w =>
        (validPairs fs0 (fun i => if i = 0 then w.1 else w.2)).filter fun p =>
          (P.start w.1 w.2).run p.1 p.2 = p.2 := by
    intro p hp
    rw [Finset.mem_filter] at hp
    have hwin : (P.start (p.1 1) (p.1 p.2)).run p.1 p.2 = p.2 := hp.2
    rw [Finset.mem_union]
    by_cases hx1 : p.2 = 1
    · left; exact Finset.mem_filter.mpr ⟨Finset.mem_univ _, hx1⟩
    · right
      rw [Finset.mem_biUnion]
      refine ⟨(p.1 1, p.1 p.2), Finset.mem_filter.mpr ⟨Finset.mem_univ _, fun h => hx1 (p.1.injective h).symm⟩, ?_⟩
      rw [Finset.mem_filter]
      refine ⟨?_, hwin⟩
      rw [validPairs, Finset.mem_filter]
      refine ⟨Finset.mem_univ _, fun i => ?_, fun i j hij => ?_⟩
      · fin_cases i <;> simp [fs0, AffineForm.eval]
      · fin_cases i <;> fin_cases j <;> simp [fs0, AffineForm.eval] at hij ⊢
        · exact False.elim (hx1 hij.symm)
        · exact False.elim (hx1 hij)
  have hfac_eq : r * (r - 1) * Nat.factorial (r - 2) = Nat.factorial r := by
    obtain ⟨m, rfl⟩ : ∃ m, r = m + 2 := ⟨r - 2, by omega⟩
    simp only [Nat.add_sub_cancel, show m + 2 - 1 = m + 1 by omega]
    rw [Nat.factorial_succ, Nat.factorial_succ]; ring
  calc (Finset.univ.filter fun p : Equiv.Perm (ZMod r) × ZMod r => P.run p.1 p.2 = p.2).card
      ≤ (InitColl ∪ DistinctPairs.biUnion fun w =>
          (validPairs fs0 (fun i => if i = 0 then w.1 else w.2)).filter fun p =>
            (P.start w.1 w.2).run p.1 p.2 = p.2).card := Finset.card_le_card hsub
    _ ≤ InitColl.card + (DistinctPairs.biUnion fun w =>
          (validPairs fs0 (fun i => if i = 0 then w.1 else w.2)).filter fun p =>
            (P.start w.1 w.2).run p.1 p.2 = p.2).card := Finset.card_union_le _ _
    _ ≤ Nat.factorial r + ∑ w ∈ DistinctPairs,
          ((validPairs fs0 (fun i => if i = 0 then w.1 else w.2)).filter fun p =>
            (P.start w.1 w.2).run p.1 p.2 = p.2).card :=
        Nat.add_le_add (le_of_eq hInit_card) Finset.card_biUnion_le
    _ ≤ Nat.factorial r + ∑ _w ∈ DistinctPairs,
          Nat.factorial (r - 2) * (1 + ∑ k ∈ Finset.range T, (2 + k)) := by
        refine Nat.add_le_add_left (Finset.sum_le_sum fun w hw => ?_) _
        have hwne : w.1 ≠ w.2 := (Finset.mem_filter.mp hw).2
        have hcw : ∀ i j : Fin 2, fs0 i = fs0 j ↔
            (if i = 0 then w.1 else w.2) = (if j = 0 then w.1 else w.2) := by
          intro i j; fin_cases i <;> fin_cases j <;> simp [hfs0_ne, hfs0_ne.symm, hwne, hwne.symm]
        have h1 := labelTree_valid_wins_le (P.start w.1 w.2) fs0 (fun i => if i = 0 then w.1 else w.2) hcw
        rwa [hfs0_card] at h1
    _ = Nat.factorial r + r * (r - 1) * Nat.factorial (r - 2) * (1 + ∑ k ∈ Finset.range T, (2 + k)) := by
        simp [hDP_card, mul_assoc]
    _ = Nat.factorial r * (2 + ∑ k ∈ Finset.range T, (2 + k)) := by rw [hfac_eq]; ring
    _ = Nat.factorial r * (Nat.choose (T + 2) 2 + 1) := by rw [sum_two_add_eq_choose]

/-- Probability form of the memory-independent Shoup bound for all adaptive label-reading programs. -/
theorem labelProg_prob_le {r T : ℕ} [Fact r.Prime] (P : LabelProg r T) :
    ((Finset.univ.filter fun p : Equiv.Perm (ZMod r) × ZMod r => P.run p.1 p.2 = p.2).card : ℝ) /
      ((Nat.factorial r : ℝ) * (r : ℝ)) ≤
      ((Nat.choose (T + 2) 2 + 1 : ℕ) : ℝ) / (r : ℝ) := by
  have : NeZero r := ⟨(Fact.out : r.Prime).ne_zero⟩
  have hr_pos : (0 : ℝ) < (r : ℝ) := Nat.cast_pos.mpr (Fact.out : r.Prime).pos
  have hfac_pos : (0 : ℝ) < (Nat.factorial r : ℝ) := Nat.cast_pos.mpr (Nat.factorial_pos r)
  rw [div_le_div_iff₀ (mul_pos hfac_pos hr_pos) hr_pos]
  have hnat : ((Finset.univ.filter fun p : Equiv.Perm (ZMod r) × ZMod r => P.run p.1 p.2 = p.2).card : ℝ) ≤
      (Nat.factorial r : ℝ) * ((Nat.choose (T + 2) 2 + 1 : ℕ) : ℝ) := by
    exact_mod_cast labelProg_wins_le P
  nlinarith

/-! ## Section 2: Comparison-Only `T * M = Ω(ε r)` Barrier & Separation from Shoup -/

/-- The `S-01543` comparison-only finite-memory ceiling for `T` queries and `M` stored slots. -/
def compBound (T M : ℕ) : ℕ :=
  2 + ∑ k ∈ Finset.range T, min (2 + k) M

theorem compBound_le_MT_add_two (T M : ℕ) : compBound T M ≤ M * T + 2 := by
  unfold compBound
  have hsum : ∑ k ∈ Finset.range T, min (2 + k) M ≤ ∑ _k ∈ Finset.range T, M :=
    Finset.sum_le_sum fun _ _ => Nat.min_le_right _ _
  simp only [Finset.sum_const, Finset.card_range, smul_eq_mul] at hsum
  rw [mul_comm] at hsum
  omega

/-- Linear `T * M = Ω(ε r)` tradeoff forced by the comparison-only bound. -/
theorem comp_tradeoff {r T M : ℕ} {ε : ℝ}
    (h : ε * (r : ℝ) ≤ (compBound T M : ℝ)) :
    ε * (r : ℝ) - 2 ≤ (M : ℝ) * (T : ℝ) := by
  have h1 : (compBound T M : ℝ) ≤ (M : ℝ) * (T : ℝ) + 2 := by
    exact_mod_cast compBound_le_MT_add_two T M
  linarith

/-- Exact recovery of Shoup at unlimited memory (`M ≥ T + 2`). -/
theorem compBound_eq_shoup_of_large_M {T M : ℕ} (hM : T + 2 ≤ M) :
    compBound T M = Nat.choose (T + 2) 2 + 1 := by
  unfold compBound
  have hcongr : ∑ k ∈ Finset.range T, min (2 + k) M = ∑ k ∈ Finset.range T, (2 + k) :=
    Finset.sum_congr rfl fun k hk => min_eq_left (by have := Finset.mem_range.mp hk; omega)
  rw [hcongr, sum_two_add_eq_choose]

/-- Finite separation: for any `M ≥ 2` and `T ≥ 2 * M`, the memory-independent Shoup ceiling
    strictly exceeds the comparison-only ceiling `compBound T M`. -/
theorem shoup_strictly_exceeds_comp {T M : ℕ} (hM : 2 ≤ M) (hT : 2 * M ≤ T) :
    compBound T M < Nat.choose (T + 2) 2 + 1 := by
  have h1 := compBound_le_MT_add_two T M
  have hch : Nat.choose (T + 2) 2 = (T + 2) * (T + 1) / 2 := Nat.choose_two_right (T + 2)
  have h2 : 2 * (M * T + 2) < (T + 2) * (T + 1) := by nlinarith
  omega

/-- Asymptotic divergence: for fixed memory `M ≥ 2` and any ratio `C ≥ 1`, choosing
    `T ≥ 2 * C * M` makes `Nat.choose (T + 2) 2 ≥ C * (M * T)`. -/
theorem shoup_vs_comp_ratio_unbounded {C M T : ℕ} (hT : 2 * C * M ≤ T) :
    C * (M * T) ≤ Nat.choose (T + 2) 2 := by
  have hch : Nat.choose (T + 2) 2 = (T + 2) * (T + 1) / 2 := Nat.choose_two_right (T + 2)
  have hmul : 2 * (C * (M * T)) ≤ (T + 2) * (T + 1) := by nlinarith
  omega

end HashLabelGGM
