/-
  MultiTargetPreproc.lean — Unconditional Finite Multi-Target Preprocessing
  Lower Bounds in the Non-Adaptive Generic-Group Model (T-1026 / R16.3).
  Zero sorry, zero external presampling axioms, standard Lean axioms only.
-/

import Mathlib

open scoped BigOperators Classical
open Finset

namespace MultiTargetPreproc

abbrev PermR (r : ℕ) := Equiv.Perm (ZMod r)
abbrev Vec (r M : ℕ) := Fin M → ZMod r
abbrev QIdx (M T : ℕ) := Fin (T + M + 1)
abbrev Obs (r M T : ℕ) := QIdx M T → ZMod r

-- Part 1: Finite Combinatorial & Convexity Helpers

/-- Number of ordered pairs `(i, j)` in `Fin n × Fin n` with -/
theorem card_ordered_pairs (n : ℕ) :
    ((univ : Finset (Fin n × Fin n)).filter (fun p => p.1 < p.2)).card =
      Nat.choose n 2 := by
  have h1 : ((univ : Finset (Fin n × Fin n)).filter (fun p => p.1 < p.2)).card =
      ∑ j : Fin n, (univ.filter (fun i : Fin n => i < j)).card := by
    rw [card_eq_sum_card_fiberwise (f := Prod.snd) (t := univ) (fun _ _ => mem_univ _)]
    refine sum_congr rfl fun j _ => ?_
    refine card_bij (fun p _ => p.1) (fun p hp => ?_) (fun p1 hp1 p2 hp2 h => ?_)
      (fun i hi => ⟨(i, j), ?_, rfl⟩)
    · rcases mem_filter.mp hp with ⟨hp', rfl⟩
      exact mem_filter.mpr ⟨mem_univ _, (mem_filter.mp hp').2⟩
    · exact Prod.ext h ((mem_filter.mp hp1).2.trans (mem_filter.mp hp2).2.symm)
    · exact mem_filter.mpr ⟨mem_filter.mpr ⟨mem_univ _, (mem_filter.mp hi).2⟩, rfl⟩
  have h2 : ∀ j : Fin n, (univ.filter (fun i : Fin n => i < j)).card = j.val := by
    intro j
    have : (univ.filter (fun i : Fin n => i < j)) = Iio j := by ext i; simp
    rw [this, Fin.card_Iio]
  rw [h1]; simp_rw [h2]
  have h3 : ∑ j : Fin n, j.val = ∑ k ∈ range n, k := Fin.sum_univ_eq_sum_range (f := fun k => k) n
  rw [h3, sum_range_id, Nat.choose_two_right]

/-- Elementary factorial bound: `m! ≤ m^m`. -/
theorem factorial_le_pow (m : ℕ) : m.factorial ≤ m ^ m := by
  induction m with
  | zero => simp
  | succ k ih =>
    rw [Nat.factorial_succ, pow_succ']
    have hpow : k ^ k ≤ (k + 1) ^ k := Nat.pow_le_pow_left (Nat.le_succ k) k
    exact Nat.mul_le_mul_left (k + 1) (le_trans ih hpow)

private theorem chebyshev_pow_sum {α : Type*} (s : Finset α) (f : α → ℕ) (k : ℕ) :
    (∑ a ∈ s, f a) * (∑ a ∈ s, (f a) ^ k) ≤ s.card * ∑ a ∈ s, (f a) ^ (k + 1) := by
  suffices h : ((∑ a ∈ s, f a : ℕ) : ℤ) * ((∑ a ∈ s, (f a) ^ k : ℕ) : ℤ) ≤
      (s.card : ℤ) * ((∑ a ∈ s, (f a) ^ (k + 1) : ℕ) : ℤ) by exact_mod_cast h
  have hnn : 0 ≤ ∑ a ∈ s, ∑ b ∈ s, ((f a : ℤ) - (f b : ℤ)) * (((f a : ℤ) ^ k) - ((f b : ℤ) ^ k)) := by
    refine sum_nonneg fun a _ => sum_nonneg fun b _ => ?_
    rcases le_total (f a) (f b) with hab | hba
    · have hp : (f a : ℤ) ^ k ≤ (f b : ℤ) ^ k := by exact_mod_cast Nat.pow_le_pow_left hab k
      exact mul_nonneg_of_nonpos_of_nonpos (by omega) (sub_nonpos.mpr hp)
    · have hp : (f b : ℤ) ^ k ≤ (f a : ℤ) ^ k := by exact_mod_cast Nat.pow_le_pow_left hba k
      exact mul_nonneg (by omega) (sub_nonneg.mpr hp)
  have hexp : ∑ a ∈ s, ∑ b ∈ s, ((f a : ℤ) - (f b : ℤ)) * (((f a : ℤ) ^ k) - ((f b : ℤ) ^ k)) =
      2 * ((s.card : ℤ) * (∑ a ∈ s, (f a : ℤ) ^ (k + 1)) -
        (∑ a ∈ s, (f a : ℤ)) * (∑ a ∈ s, (f a : ℤ) ^ k)) := by
    have hterm : ∀ a b : α, ((f a : ℤ) - (f b : ℤ)) * (((f a : ℤ) ^ k) - ((f b : ℤ) ^ k)) =
        ((f a : ℤ) ^ (k + 1) + (f b : ℤ) ^ (k + 1)) -
        ((f a : ℤ) * (f b : ℤ) ^ k + (f b : ℤ) * (f a : ℤ) ^ k) := fun a b => by rw [pow_succ']; ring
    simp_rw [hterm, sum_sub_distrib, sum_add_distrib]
    have hA : ∑ a ∈ s, ∑ _b ∈ s, (f a : ℤ) ^ (k + 1) = (s.card : ℤ) * ∑ a ∈ s, (f a : ℤ) ^ (k + 1) := by
      simp [sum_const, nsmul_eq_mul, mul_sum, mul_comm]
    have hB : ∑ _a ∈ s, ∑ b ∈ s, (f b : ℤ) ^ (k + 1) = (s.card : ℤ) * ∑ b ∈ s, (f b : ℤ) ^ (k + 1) := by
      simp [sum_const, nsmul_eq_mul]
    have hC : ∑ a ∈ s, ∑ b ∈ s, (f a : ℤ) * (f b : ℤ) ^ k = (∑ a ∈ s, (f a : ℤ)) * (∑ b ∈ s, (f b : ℤ) ^ k) := by
      rw [sum_mul]; exact sum_congr rfl fun a _ => by rw [mul_sum]
    have hD : ∑ a ∈ s, ∑ b ∈ s, (f b : ℤ) * (f a : ℤ) ^ k = (∑ b ∈ s, (f b : ℤ)) * (∑ a ∈ s, (f a : ℤ) ^ k) := by
      rw [sum_comm, sum_mul]; exact sum_congr rfl fun b _ => by rw [mul_sum]
    rw [hA, hB, hC, hD]; ring
  rw [hexp] at hnn; push_cast; linarith

/-- Exact discrete Jensen / power-mean inequality in `ℕ`. -/
theorem sum_pow_le_card_mul_sum_pow {α : Type*} (s : Finset α) (f : α → ℕ) :
    ∀ k : ℕ, 1 ≤ k → (∑ x ∈ s, f x) ^ k ≤ s.card ^ (k - 1) * ∑ x ∈ s, (f x) ^ k
  | 0, h => by omega
  | 1, _ => by simp
  | m + 2, _ => by
    have ih := sum_pow_le_card_mul_sum_pow s f (m + 1) (by omega)
    have hcheb := chebyshev_pow_sum s f (m + 1)
    calc (∑ x ∈ s, f x) ^ (m + 2)
        = (∑ x ∈ s, f x) * (∑ x ∈ s, f x) ^ (m + 1) := by rw [pow_succ']
      _ ≤ (∑ x ∈ s, f x) * (s.card ^ m * ∑ x ∈ s, (f x) ^ (m + 1)) := Nat.mul_le_mul_left _ (by simpa using ih)
      _ = s.card ^ m * ((∑ x ∈ s, f x) * (∑ x ∈ s, (f x) ^ (m + 1))) := by ring
      _ ≤ s.card ^ m * (s.card * ∑ x ∈ s, (f x) ^ (m + 2)) := Nat.mul_le_mul_left _ hcheb
      _ = s.card ^ (m + 1) * ∑ x ∈ s, (f x) ^ (m + 2) := by rw [pow_succ]; ring

/-- Budget-allocation convexity for any per-target query all -/
theorem budget_allocation_convexity {M : ℕ} (T : Fin M → ℕ) :
    (∑ j : Fin M, (T j) ^ 2) ≤ (∑ j : Fin M, T j) ^ 2 ∧
      (∑ j : Fin M, T j) ^ 2 ≤ M * ∑ j : Fin M, (T j) ^ 2 := by
  constructor
  · have hterm : ∀ j : Fin M, (T j) ^ 2 ≤ T j * ∑ k : Fin M, T k := by
      intro j
      rw [sq]
      exact Nat.mul_le_mul_left _
        (single_le_sum (f := T) (fun _ _ => Nat.zero_le _) (mem_univ j))
    calc
      ∑ j : Fin M, (T j) ^ 2 ≤ ∑ j : Fin M, T j * ∑ k : Fin M, T k :=
        sum_le_sum (fun j _ => hterm j)
      _ = (∑ j : Fin M, T j) * (∑ k : Fin M, T k) := by rw [← sum_mul]
      _ = (∑ j : Fin M, T j) ^ 2 := by rw [sq]
  · have hcs := sum_pow_le_card_mul_sum_pow (univ : Finset (Fin M)) T 2 (by omega)
    simpa [card_univ, Fintype.card_fin] using hcs

theorem choose_joint_add_M_le_sq (M T : ℕ) :
    Nat.choose (T + M + 1) 2 + M ≤ (T + M + 1) ^ 2 := by
  have h1 : Nat.choose (T + M + 1) 2 = (T + M + 1) * (T + M) / 2 := by
    rw [Nat.choose_two_right]
    simp
  have h2 : 2 * ((T + M + 1) * (T + M) / 2) ≤ (T + M + 1) * (T + M) := Nat.mul_div_le _ 2
  have h3 : (T + M + 1) * (T + M) + 2 * M ≤ 2 * (T + M + 1) ^ 2 := by nlinarith
  omega

/-- Helper: counting tuples `x : Vec r M` with `x j0 = a` gi -/
theorem card_coord_eq {r M : ℕ} [NeZero r] (j0 : Fin M) (a : ZMod r) :
    (univ.filter (fun x : Vec r M => x j0 = a)).card = r ^ (M - 1) := by
  let e : {x : Vec r M // x j0 = a} ≃ ({j : Fin M // j ≠ j0} → ZMod r) :=
    { toFun := fun x j => x.1 j.1
      invFun := fun f => ⟨fun j => if h : j = j0 then a else f ⟨j, h⟩, by simp⟩
      left_inv := by
        rintro ⟨x, hx⟩
        apply Subtype.ext
        funext j
        by_cases h : j = j0
        · subst h; simpa using hx.symm
        · simp [h]
      right_inv := by
        intro f
        funext ⟨j, hj⟩
        simp [hj] }
  have h1 : (univ.filter (fun x : Vec r M => x j0 = a)).card =
      Fintype.card {x : Vec r M // x j0 = a} := by
    rw [Fintype.card_subtype]
  have hsub : Fintype.card {j : Fin M // j ≠ j0} = M - 1 := by
    have hcomp := Fintype.card_subtype_compl (fun j : Fin M => j = j0)
    have huniq : Fintype.card {j : Fin M // j = j0} = 1 := by
      letI : Unique {j : Fin M // j = j0} :=
        { default := ⟨j0, rfl⟩
          uniq := fun ⟨j, hj⟩ => Subtype.ext hj }
      exact Fintype.card_unique
    rw [Fintype.card_fin, huniq] at hcomp
    exact hcomp
  rw [h1, Fintype.card_congr e, Fintype.card_fun, ZMod.card, hsub]

-- Part 2: Model B — Unconditional Joint-Query `M`-Target Generic-Group Model

/-- An affine linear form `c0 + ∑ j, coeffs j * x j` on `(ZM -/
structure JointForm (r M : ℕ) where
  c0 : ZMod r
  coeffs : Vec r M
  deriving DecidableEq

/-- Evaluate a joint affine form at `x : Vec r M`. -/
def JointForm.eval {r M : ℕ} (f : JointForm r M) (x : Vec r M) : ZMod r :=
  f.c0 + ∑ j : Fin M, f.coeffs j * x j

/-- A non-adaptive (straight-line) joint-query generic-group -/
structure JointAlgo (r M T : ℕ) where
  forms : QIdx M T → JointForm r M
  guess : (Obs r M T) → (Vec r M)

/-- Actual encoding observation tuple seen by `JointAlgo` on -/
def obsJoint {r M T : ℕ} (A : JointAlgo r M T)
    (σ : PermR r) (x : Vec r M) : Obs r M T :=
  fun i => σ ((A.forms i).eval x)

/-- `A` solves at least one of the `M` targets on `(σ, x)`. -/
def winsAny {r M T : ℕ} (A : JointAlgo r M T)
    (σ : PermR r) (x : Vec r M) : Prop :=
  ∃ j : Fin M, (A.guess (obsJoint A σ x)) j = x j

/-- Number of `M`-target tuples `x ∈ (ZMod r)^M` on which `A -/
noncomputable def solvedAnyCount {r M T : ℕ} [NeZero r]
    (A : JointAlgo r M T) (σ : PermR r) : ℕ := by
  exact (univ.filter (fun x : Vec r M => winsAny A σ x)).card

/-- Total `(σ, x)` pairs on which `S`-bit joint-query pair ` -/
noncomputable def totalAnyWins {r S M T : ℕ} [NeZero r]
    (advice : PermR r → Fin (2 ^ S))
    (alg : Fin (2 ^ S) → JointAlgo r M T) : ℕ :=
  ∑ σ : PermR r, solvedAnyCount (alg (advice σ)) σ

/-- Exact probability of solving at least one of `M` targets -/
noncomputable def anySuccessProb {r S M T : ℕ} [NeZero r]
    (advice : PermR r → Fin (2 ^ S))
    (alg : Fin (2 ^ S) → JointAlgo r M T) : ℚ :=
  (totalAnyWins advice alg : ℚ) / ((r.factorial * r ^ M : ℕ) : ℚ)

/-- Hyperplane root count: a non-constant affine form on `(Z -/
theorem card_jointForm_eq_le {r M : ℕ} [Fact (Nat.Prime r)]
    (f : JointForm r M) (hnc : f.coeffs ≠ 0) (d : ZMod r) :
    (univ.filter (fun x : Vec r M => f.eval x = d)).card ≤ r ^ (M - 1) := by
  have hex : ∃ j0 : Fin M, f.coeffs j0 ≠ 0 := by
    by_contra hall
    push Not at hall
    exact hnc (funext hall)
  rcases hex with ⟨j0, hj0⟩
  let S := univ.filter (fun x : Vec r M => f.eval x = d)
  let proj : (Vec r M) → ({j : Fin M // j ≠ j0} → ZMod r) := fun x j => x j.1
  have hinj : Set.InjOn proj S := by
    intro x hx y hy hxy
    have hx' : f.eval x = d := (mem_filter.mp hx).2
    have hy' : f.eval y = d := (mem_filter.mp hy).2
    have hother : ∀ j : Fin M, j ≠ j0 → x j = y j := fun j hj => congrFun hxy ⟨j, hj⟩
    have hdiff : f.coeffs j0 * (x j0 - y j0) = 0 := by
      have h0 : f.eval x - f.eval y = 0 := by rw [hx', hy', sub_self]
      unfold JointForm.eval at h0
      have hsum :
          (∑ j : Fin M, f.coeffs j * x j) - (∑ j : Fin M, f.coeffs j * y j) =
          f.coeffs j0 * (x j0 - y j0) := by
        rw [← sum_sub_distrib]
        have hterm : ∀ j : Fin M,
            f.coeffs j * x j - f.coeffs j * y j =
              if j = j0 then f.coeffs j0 * (x j0 - y j0) else 0 := by
          intro j
          by_cases h : j = j0
          · subst h; simp [mul_sub]
          · simp [h, hother j h]
        simp_rw [hterm]
        simp
      calc
        f.coeffs j0 * (x j0 - y j0)
            = (∑ j : Fin M, f.coeffs j * x j) - (∑ j : Fin M, f.coeffs j * y j) := hsum.symm
        _ = (f.c0 + ∑ j : Fin M, f.coeffs j * x j) -
              (f.c0 + ∑ j : Fin M, f.coeffs j * y j) := by ring
        _ = 0 := h0
    have hxj0 : x j0 = y j0 := by
      rcases mul_eq_zero.mp hdiff with h1 | h2
      · exact absurd h1 hj0
      · exact sub_eq_zero.mp h2
    funext j
    by_cases h : j = j0
    · subst h; exact hxj0
    · exact hother j h
  have hsub : Fintype.card {j : Fin M // j ≠ j0} = M - 1 := by
    have hcomp := Fintype.card_subtype_compl (fun j : Fin M => j = j0)
    have huniq : Fintype.card {j : Fin M // j = j0} = 1 := by
      letI : Unique {j : Fin M // j = j0} :=
        { default := ⟨j0, rfl⟩
          uniq := fun ⟨j, hj⟩ => Subtype.ext hj }
      exact Fintype.card_unique
    rw [Fintype.card_fin, huniq] at hcomp
    exact hcomp
  calc
    S.card = (S.image proj).card := (card_image_of_injOn hinj).symm
    _ ≤ (univ : Finset ({j : Fin M // j ≠ j0} → ZMod r)).card :=
        card_le_card (subset_univ _)
    _ = r ^ (M - 1) := by
        rw [card_univ, Fintype.card_fun, ZMod.card, hsub]

/-- Two distinct joint affine forms coincide on at most `r^( -/
theorem card_jointForm_coincide_le {r M : ℕ} [Fact (Nat.Prime r)]
    (f g : JointForm r M) (hfg : f ≠ g) :
    (univ.filter (fun x : Vec r M => f.eval x = g.eval x)).card ≤ r ^ (M - 1) := by
  by_cases hc : f.coeffs = g.coeffs
  · have hc0 : f.c0 ≠ g.c0 := by
      intro h0
      exact hfg (by cases f; cases g; simp_all)
    have hemp : univ.filter (fun x : Vec r M => f.eval x = g.eval x) = ∅ := by
      rw [filter_eq_empty_iff]
      intro x _ heq
      unfold JointForm.eval at heq
      rw [hc] at heq
      exact hc0 (add_right_cancel heq)
    rw [hemp]
    simp
  · let df : JointForm r M := ⟨f.c0 - g.c0, fun j => f.coeffs j - g.coeffs j⟩
    have hdnc : df.coeffs ≠ 0 := by
      intro h0
      apply hc
      funext j
      exact sub_eq_zero.mp (congrFun h0 j)
    have hset :
        univ.filter (fun x : Vec r M => f.eval x = g.eval x) =
        univ.filter (fun x : Vec r M => df.eval x = 0) := by
      refine filter_congr fun x _ => ?_
      simp only [JointForm.eval, df]
      have hsub :
          (f.c0 - g.c0) + ∑ j : Fin M, (f.coeffs j - g.coeffs j) * x j =
          (f.c0 + ∑ j : Fin M, f.coeffs j * x j) - (g.c0 + ∑ j : Fin M, g.coeffs j * x j) := by
        simp_rw [sub_mul]; rw [sum_sub_distrib]; ring
      rw [hsub, sub_eq_zero]
    rw [hset]
    exact card_jointForm_eq_le df hdnc 0

/-- Joint-query bad set relative to a known domain `D`. -/
noncomputable def badSetJoint {r M T : ℕ} [NeZero r]
    (A : JointAlgo r M T) (D : Finset (ZMod r)) : Finset (Vec r M) := by
  exact univ.filter (fun x : Vec r M =>
    (∃ i : QIdx M T, (A.forms i).coeffs ≠ 0 ∧ (A.forms i).eval x ∈ D) ∨
    (∃ i j : QIdx M T, i < j ∧ A.forms i ≠ A.forms j ∧
      (A.forms i).eval x = (A.forms j).eval x))

/-- Exact cardinality bound on `badSetJoint A D`: `|badSetJo -/
theorem badSetJoint_card_le {r M T : ℕ} [Fact (Nat.Prime r)]
    (A : JointAlgo r M T) (D : Finset (ZMod r)) :
    (badSetJoint A D).card ≤
      ((T + M + 1) * D.card + Nat.choose (T + M + 1) 2) * r ^ (M - 1) := by
  let hitSet := (univ ×ˢ D).biUnion (fun p : QIdx M T × ZMod r =>
    if (A.forms p.1).coeffs ≠ 0 then
      univ.filter (fun x : Vec r M => (A.forms p.1).eval x = p.2)
    else ∅)
  let pairs := (univ : Finset (QIdx M T × QIdx M T)).filter (fun p => p.1 < p.2)
  let collSet := pairs.biUnion (fun p =>
    if A.forms p.1 ≠ A.forms p.2 then
      univ.filter (fun x : Vec r M => (A.forms p.1).eval x = (A.forms p.2).eval x)
    else ∅)
  have hsub : badSetJoint A D ⊆ hitSet ∪ collSet := by
    intro x hx
    have hx' := (mem_filter.mp hx).2
    rw [mem_union]
    rcases hx' with ⟨i, hnc, hmem⟩ | ⟨i, j, hij, hne, heq⟩
    · left
      refine mem_biUnion.mpr ⟨(i, (A.forms i).eval x),
        mem_product.mpr ⟨mem_univ _, hmem⟩, ?_⟩
      simp [hnc]
    · right
      refine mem_biUnion.mpr ⟨(i, j), mem_filter.mpr ⟨mem_univ _, hij⟩, ?_⟩
      simp [hne, heq]
  have hhit : hitSet.card ≤ ((T + M + 1) * D.card) * r ^ (M - 1) := by
    calc
      hitSet.card ≤ ∑ p ∈ (univ : Finset (QIdx M T)) ×ˢ D,
          (if (A.forms p.1).coeffs ≠ 0 then
            univ.filter (fun x : Vec r M => (A.forms p.1).eval x = p.2)
          else ∅).card := card_biUnion_le
      _ ≤ ∑ _p ∈ (univ : Finset (QIdx M T)) ×ˢ D, r ^ (M - 1) := by
          refine sum_le_sum ?_
          intro p _
          split_ifs with hnc
          · exact card_jointForm_eq_le (A.forms p.1) hnc p.2
          · simp
      _ = ((T + M + 1) * D.card) * r ^ (M - 1) := by
          simp [sum_const, smul_eq_mul, card_product]
  have hcoll : collSet.card ≤ Nat.choose (T + M + 1) 2 * r ^ (M - 1) := by
    calc
      collSet.card ≤ ∑ p ∈ pairs,
          (if A.forms p.1 ≠ A.forms p.2 then
            univ.filter (fun x : Vec r M => (A.forms p.1).eval x = (A.forms p.2).eval x)
          else ∅).card := card_biUnion_le
      _ ≤ ∑ _p ∈ pairs, r ^ (M - 1) := by
          refine sum_le_sum ?_
          intro p _
          split_ifs with hne
          · exact card_jointForm_coincide_le (A.forms p.1) (A.forms p.2) hne
          · simp
      _ = pairs.card * r ^ (M - 1) := by simp [sum_const, smul_eq_mul]
      _ = Nat.choose (T + M + 1) 2 * r ^ (M - 1) := by rw [card_ordered_pairs (T + M + 1)]
  calc
    (badSetJoint A D).card ≤ (hitSet ∪ collSet).card := card_le_card hsub
    _ ≤ hitSet.card + collSet.card := card_union_le _ _
    _ ≤ ((T + M + 1) * D.card) * r ^ (M - 1) + Nat.choose (T + M + 1) 2 * r ^ (M - 1) :=
        Nat.add_le_add hhit hcoll
    _ = ((T + M + 1) * D.card + Nat.choose (T + M + 1) 2) * r ^ (M - 1) := by ring

/-- Permutation-transport lemma: for any `x1, x2 ∉ badSetJoi -/
theorem exists_perm_fix_D_map_joint {r M T : ℕ} [Fact (Nat.Prime r)]
    (A : JointAlgo r M T) (D : Finset (ZMod r))
    {x1 x2 : Vec r M}
    (hx1 : x1 ∉ badSetJoint A D) (hx2 : x2 ∉ badSetJoint A D) :
    ∃ π : PermR r,
      (∀ z ∈ D, π z = z) ∧
      (∀ i : QIdx M T, π ((A.forms i).eval x2) = (A.forms i).eval x1) := by
  have hx1' : ¬ ((∃ i : QIdx M T, (A.forms i).coeffs ≠ 0 ∧ (A.forms i).eval x1 ∈ D) ∨
      (∃ i j : QIdx M T, i < j ∧ A.forms i ≠ A.forms j ∧
        (A.forms i).eval x1 = (A.forms j).eval x1)) := by
    intro h; exact hx1 (mem_filter.mpr ⟨mem_univ _, h⟩)
  have hx2' : ¬ ((∃ i : QIdx M T, (A.forms i).coeffs ≠ 0 ∧ (A.forms i).eval x2 ∈ D) ∨
      (∃ i j : QIdx M T, i < j ∧ A.forms i ≠ A.forms j ∧
        (A.forms i).eval x2 = (A.forms j).eval x2)) := by
    intro h; exact hx2 (mem_filter.mpr ⟨mem_univ _, h⟩)
  have hconst1 : ∀ i : QIdx M T, (A.forms i).eval x1 ∈ D →
      (A.forms i).eval x1 = (A.forms i).eval x2 := by
    intro i hi
    have hcoeff0 : (A.forms i).coeffs = 0 := by
      by_contra hne; exact hx1' (Or.inl ⟨i, hne, hi⟩)
    unfold JointForm.eval; simp [hcoeff0]
  have hconst2 : ∀ i : QIdx M T, (A.forms i).eval x2 ∈ D →
      (A.forms i).eval x2 = (A.forms i).eval x1 := by
    intro i hi
    have hcoeff0 : (A.forms i).coeffs = 0 := by
      by_contra hne; exact hx2' (Or.inl ⟨i, hne, hi⟩)
    unfold JointForm.eval; simp [hcoeff0]
  have h1_inj : ∀ i j : QIdx M T,
      (A.forms i).eval x1 = (A.forms j).eval x1 → A.forms i = A.forms j := by
    intro i j heq; by_contra hne
    rcases lt_trichotomy i j with hij | rfl | hji
    · exact hx1' (Or.inr ⟨i, j, hij, hne, heq⟩)
    · exact hne rfl
    · exact hx1' (Or.inr ⟨j, i, hji, Ne.symm hne, heq.symm⟩)
  have h2_inj : ∀ i j : QIdx M T,
      (A.forms i).eval x2 = (A.forms j).eval x2 → A.forms i = A.forms j := by
    intro i j heq; by_contra hne
    rcases lt_trichotomy i j with hij | rfl | hji
    · exact hx2' (Or.inr ⟨i, j, hij, hne, heq⟩)
    · exact hne rfl
    · exact hx2' (Or.inr ⟨j, i, hji, Ne.symm hne, heq.symm⟩)
  let S2 : Finset (ZMod r) := D ∪ univ.image (fun i : QIdx M T => (A.forms i).eval x2)
  let S1 : Finset (ZMod r) := D ∪ univ.image (fun i : QIdx M T => (A.forms i).eval x1)
  let fFun : {z // z ∈ S2} → {z // z ∈ S1} := fun ⟨z, hz⟩ =>
    if hzD : z ∈ D then ⟨z, mem_union_left _ hzD⟩
    else
      have hex : ∃ i : QIdx M T, (A.forms i).eval x2 = z := by
        have hmem : z ∈ univ.image (fun i : QIdx M T => (A.forms i).eval x2) :=
          (mem_union.mp hz).resolve_left hzD
        rcases mem_image.mp hmem with ⟨i, _, hi⟩
        exact ⟨i, hi⟩
      ⟨(A.forms (Classical.choose hex)).eval x1,
        mem_union_right _ (mem_image.mpr ⟨_, mem_univ _, rfl⟩)⟩
  let gFun : {z // z ∈ S1} → {z // z ∈ S2} := fun ⟨z, hz⟩ =>
    if hzD : z ∈ D then ⟨z, mem_union_left _ hzD⟩
    else
      have hex : ∃ i : QIdx M T, (A.forms i).eval x1 = z := by
        have hmem : z ∈ univ.image (fun i : QIdx M T => (A.forms i).eval x1) :=
          (mem_union.mp hz).resolve_left hzD
        rcases mem_image.mp hmem with ⟨i, _, hi⟩
        exact ⟨i, hi⟩
      ⟨(A.forms (Classical.choose hex)).eval x2,
        mem_union_right _ (mem_image.mpr ⟨_, mem_univ _, rfl⟩)⟩
  have hf_eval : ∀ i : QIdx M T,
      (fFun ⟨(A.forms i).eval x2,
        mem_union_right _ (mem_image.mpr ⟨i, mem_univ _, rfl⟩)⟩).val =
      (A.forms i).eval x1 := by
    intro i; dsimp only [fFun]; split_ifs with hD
    · exact hconst2 i hD
    · set j := Classical.choose
        (show ∃ j : QIdx M T, (A.forms j).eval x2 = (A.forms i).eval x2 from ⟨i, rfl⟩)
      have hj : (A.forms j).eval x2 = (A.forms i).eval x2 :=
        Classical.choose_spec
          (show ∃ j : QIdx M T, (A.forms j).eval x2 = (A.forms i).eval x2 from ⟨i, rfl⟩)
      have hform : A.forms j = A.forms i := h2_inj j i hj
      show (A.forms j).eval x1 = (A.forms i).eval x1; rw [hform]
  have hg_eval : ∀ i : QIdx M T,
      (gFun ⟨(A.forms i).eval x1,
        mem_union_right _ (mem_image.mpr ⟨i, mem_univ _, rfl⟩)⟩).val =
      (A.forms i).eval x2 := by
    intro i; dsimp only [gFun]; split_ifs with hD
    · exact hconst1 i hD
    · set j := Classical.choose
        (show ∃ j : QIdx M T, (A.forms j).eval x1 = (A.forms i).eval x1 from ⟨i, rfl⟩)
      have hj : (A.forms j).eval x1 = (A.forms i).eval x1 :=
        Classical.choose_spec
          (show ∃ j : QIdx M T, (A.forms j).eval x1 = (A.forms i).eval x1 from ⟨i, rfl⟩)
      have hform : A.forms j = A.forms i := h1_inj j i hj
      show (A.forms j).eval x2 = (A.forms i).eval x2; rw [hform]
  have hleft : Function.LeftInverse gFun fFun := by
    rintro ⟨z, hz⟩; apply Subtype.ext; by_cases hzD : z ∈ D
    · simp [fFun, gFun, hzD]
    · have hmem : z ∈ univ.image (fun i : QIdx M T => (A.forms i).eval x2) :=
        (mem_union.mp hz).resolve_left hzD
      rcases mem_image.mp hmem with ⟨i, _, rfl⟩
      have h1 : fFun ⟨(A.forms i).eval x2, hz⟩ =
          ⟨(A.forms i).eval x1,
            mem_union_right _ (mem_image.mpr ⟨i, mem_univ _, rfl⟩)⟩ :=
        Subtype.ext (hf_eval i)
      rw [h1]; exact hg_eval i
  have hright : Function.RightInverse gFun fFun := by
    rintro ⟨z, hz⟩; apply Subtype.ext; by_cases hzD : z ∈ D
    · simp [fFun, gFun, hzD]
    · have hmem : z ∈ univ.image (fun i : QIdx M T => (A.forms i).eval x1) :=
        (mem_union.mp hz).resolve_left hzD
      rcases mem_image.mp hmem with ⟨i, _, rfl⟩
      have h1 : gFun ⟨(A.forms i).eval x1, hz⟩ =
          ⟨(A.forms i).eval x2,
            mem_union_right _ (mem_image.mpr ⟨i, mem_univ _, rfl⟩)⟩ :=
        Subtype.ext (hg_eval i)
      rw [h1]; exact hf_eval i
  let eSub : {z // z ∈ S2} ≃ {z // z ∈ S1} := ⟨fFun, gFun, hleft, hright⟩
  have hcard_eq : S2.card = S1.card := by
    have := Fintype.card_congr eSub; simpa [Fintype.card_coe] using this
  have hcomp_card :
      Fintype.card {z : ZMod r // z ∉ S2} = Fintype.card {z : ZMod r // z ∉ S1} := by
    rw [Fintype.card_subtype_compl, Fintype.card_subtype_compl,
      Fintype.card_coe, Fintype.card_coe, hcard_eq]
  let eComp : {z : ZMod r // z ∉ S2} ≃ {z : ZMod r // z ∉ S1} := Fintype.equivOfCardEq hcomp_card
  let π : PermR r :=
    (Equiv.sumCompl (fun z : ZMod r => z ∈ S2)).symm.trans
      ((Equiv.sumCongr eSub eComp).trans (Equiv.sumCompl (fun z : ZMod r => z ∈ S1)))
  refine ⟨π, ?_, ?_⟩
  · intro z hzD
    have hzS2 : z ∈ S2 := mem_union_left _ hzD
    change ((Equiv.sumCompl (fun z : ZMod r => z ∈ S1))
      ((Equiv.sumCongr eSub eComp) ((Equiv.sumCompl (fun z : ZMod r => z ∈ S2)).symm z))) = z
    rw [Equiv.sumCompl_symm_apply_of_pos hzS2]; simp [eSub, fFun, hzD]
  · intro i
    have hzS2 : (A.forms i).eval x2 ∈ S2 :=
      mem_union_right _ (mem_image.mpr ⟨i, mem_univ _, rfl⟩)
    change ((Equiv.sumCompl (fun z : ZMod r => z ∈ S1))
      ((Equiv.sumCongr eSub eComp)
        ((Equiv.sumCompl (fun z : ZMod r => z ∈ S2)).symm ((A.forms i).eval x2)))) =
      (A.forms i).eval x1
    rw [Equiv.sumCompl_symm_apply_of_pos hzS2]; simpa [eSub] using hf_eval i

/-- On any fiber `F` of permutations agreeing on `D`, good ` -/
theorem fiber_good_wins_joint_le {r M T : ℕ} [Fact (Nat.Prime r)]
    (A : JointAlgo r M T) (D : Finset (ZMod r)) (v : ZMod r → ZMod r) :
    let F := (univ : Finset (PermR r)).filter
      (fun σ => ∀ z ∈ D, σ z = v z)
    ∑ σ ∈ F, (univ.filter (fun x : Vec r M =>
        x ∉ badSetJoint A D ∧ winsAny A σ x)).card ≤
      F.card * (M * r ^ (M - 1)) := by
  intro F
  let G := univ.filter (fun x : Vec r M => x ∉ badSetJoint A D)
  by_cases hG : G.Nonempty
  · rcases hG with ⟨x0, hx0G⟩
    have hx0 : x0 ∉ badSetJoint A D := (mem_filter.mp hx0G).2
    have hcount_eq : ∀ x ∈ G, ∀ y : Obs r M T,
        (F.filter (fun σ => obsJoint A σ x = y)).card =
        (F.filter (fun σ => obsJoint A σ x0 = y)).card := by
      intro x hxG y
      have hx : x ∉ badSetJoint A D := (mem_filter.mp hxG).2
      rcases exists_perm_fix_D_map_joint A D hx hx0 with ⟨π, hfixD, hmap⟩
      refine card_bij (fun σ _ => σ * π) ?_ ?_ ?_
      · intro σ hσ
        rcases mem_filter.mp hσ with ⟨hσF, hobs⟩
        have hσD : ∀ z ∈ D, σ z = v z := (mem_filter.mp hσF).2
        refine mem_filter.mpr ⟨mem_filter.mpr ⟨mem_univ _, ?_⟩, ?_⟩
        · intro z hzD; change σ (π z) = v z; rw [hfixD z hzD, hσD z hzD]
        · funext i; change σ (π ((A.forms i).eval x0)) = y i; rw [hmap i]; exact congrFun hobs i
      · intro σ1 _ σ2 _ h; exact mul_right_cancel h
      · intro τ hτ
        rcases mem_filter.mp hτ with ⟨hτF, hobsτ⟩
        have hτD : ∀ z ∈ D, τ z = v z := (mem_filter.mp hτF).2
        refine ⟨τ * π⁻¹, ?_, by simp⟩
        refine mem_filter.mpr ⟨mem_filter.mpr ⟨mem_univ _, ?_⟩, ?_⟩
        · intro z hzD
          change τ (π⁻¹ z) = v z
          have hinv : π⁻¹ z = z := by calc π⁻¹ z = π⁻¹ (π z) := by rw [hfixD z hzD]
                                           _ = z := by simp
          rw [hinv, hτD z hzD]
        · funext i
          change τ (π⁻¹ ((A.forms i).eval x)) = y i
          have hinv : π⁻¹ ((A.forms i).eval x) = (A.forms i).eval x0 := by
            calc π⁻¹ ((A.forms i).eval x) = π⁻¹ (π ((A.forms i).eval x0)) := by rw [hmap i]
              _ = (A.forms i).eval x0 := by simp
          rw [hinv]; exact congrFun hobsτ i
    have hsum1 :
        ∑ σ ∈ F, (univ.filter (fun x : Vec r M =>
          x ∉ badSetJoint A D ∧ winsAny A σ x)).card =
        ∑ x ∈ G, (F.filter (fun σ => winsAny A σ x)).card := by
      have hL :
          ∑ σ ∈ F, (univ.filter (fun x : Vec r M =>
            x ∉ badSetJoint A D ∧ winsAny A σ x)).card =
          ∑ σ ∈ F, ∑ x ∈ G, if winsAny A σ x then 1 else 0 := by
        refine sum_congr rfl ?_
        intro σ _; rw [← card_filter]; congr 1; ext x; simp [G, mem_filter]
      rw [hL, sum_comm]
      refine sum_congr rfl ?_; intro x _; rw [← card_filter]
    have hsum2 :
        ∑ x ∈ G, (F.filter (fun σ => winsAny A σ x)).card =
        ∑ y : Obs r M T,
          ∑ x ∈ G, if (∃ j : Fin M, (A.guess y) j = x j) then
            (F.filter (fun σ => obsJoint A σ x = y)).card else 0 := by
      rw [sum_comm]
      refine sum_congr rfl ?_
      intro x _
      have hfib :
          (F.filter (fun σ => winsAny A σ x)).card =
          ∑ y : Obs r M T,
            ((F.filter (fun σ => winsAny A σ x)).filter (fun σ => obsJoint A σ x = y)).card := by
        simpa using card_eq_sum_card_fiberwise
          (f := fun σ => obsJoint A σ x) (s := F.filter (fun σ => winsAny A σ x))
          (t := univ) (fun _ _ => mem_univ _)
      rw [hfib]
      refine sum_congr rfl ?_
      intro y _
      by_cases hgy : ∃ j : Fin M, (A.guess y) j = x j
      · simp only [hgy, ↓reduceIte]
        congr 1; rw [filter_filter]
        refine filter_congr ?_
        intro σ _; simp only [winsAny]
        exact ⟨fun h => h.2, fun h => ⟨by rwa [h], h⟩⟩
      · simp only [hgy, ↓reduceIte]
        refine card_eq_zero.mpr ?_
        rw [filter_eq_empty_iff]
        intro σ hσ hobs
        have hw : ∃ j : Fin M, (A.guess (obsJoint A σ x)) j = x j := (mem_filter.mp hσ).2
        rw [hobs] at hw; exact hgy hw
    have hhit_card : ∀ g : Vec r M,
        (G.filter (fun x : Vec r M => ∃ j : Fin M, g j = x j)).card ≤ M * r ^ (M - 1) := by
      intro g
      have hsub :
          G.filter (fun x : Vec r M => ∃ j : Fin M, g j = x j) ⊆
          (univ : Finset (Fin M)).biUnion
            (fun j => univ.filter (fun x : Vec r M => x j = g j)) := by
        intro x hx
        rcases (mem_filter.mp hx).2 with ⟨j, hj⟩
        exact mem_biUnion.mpr ⟨j, mem_univ _,
          mem_filter.mpr ⟨mem_univ _, hj.symm⟩⟩
      calc
        (G.filter (fun x : Vec r M => ∃ j : Fin M, g j = x j)).card
            ≤ ((univ : Finset (Fin M)).biUnion
                (fun j => univ.filter (fun x : Vec r M => x j = g j))).card :=
              card_le_card hsub
        _ ≤ ∑ j : Fin M, (univ.filter (fun x : Vec r M => x j = g j)).card :=
              card_biUnion_le
        _ = ∑ _j : Fin M, r ^ (M - 1) :=
              sum_congr rfl (fun j _ => card_coord_eq j (g j))
        _ = M * r ^ (M - 1) := by simp [sum_const, smul_eq_mul]
    rw [hsum1, hsum2]
    calc
      ∑ y : Obs r M T,
          ∑ x ∈ G, (if (∃ j : Fin M, (A.guess y) j = x j) then
            (F.filter (fun σ => obsJoint A σ x = y)).card else 0)
          = ∑ y : Obs r M T,
              ∑ x ∈ G, (if (∃ j : Fin M, (A.guess y) j = x j) then
                (F.filter (fun σ => obsJoint A σ x0 = y)).card else 0) := by
            refine sum_congr rfl ?_; intro y _
            refine sum_congr rfl ?_; intro x hxG
            split_ifs with h
            · exact hcount_eq x hxG y
            · rfl
      _ = ∑ y : Obs r M T,
            (G.filter (fun x => ∃ j : Fin M, (A.guess y) j = x j)).card *
              (F.filter (fun σ => obsJoint A σ x0 = y)).card := by
            refine sum_congr rfl ?_; intro y _
            rw [← sum_filter, sum_const, smul_eq_mul]
      _ ≤ ∑ y : Obs r M T,
            (M * r ^ (M - 1)) * (F.filter (fun σ => obsJoint A σ x0 = y)).card :=
            sum_le_sum (fun y _ => Nat.mul_le_mul_right _ (hhit_card (A.guess y)))
      _ = (M * r ^ (M - 1)) *
            ∑ y : Obs r M T, (F.filter (fun σ => obsJoint A σ x0 = y)).card := by
            rw [← mul_sum]
      _ = F.card * (M * r ^ (M - 1)) := by
            have hf := (card_eq_sum_card_fiberwise
              (f := fun σ => obsJoint A σ x0) (s := F) (t := univ)
              (fun _ _ => mem_univ _)).symm
            rw [hf, mul_comm]
  · have hGe : G = ∅ := not_nonempty_iff_eq_empty.mp hG
    have hz : ∀ σ ∈ F,
        (univ.filter (fun x : Vec r M =>
          x ∉ badSetJoint A D ∧ winsAny A σ x)).card = 0 := by
      intro σ _; refine card_eq_zero.mpr ?_
      rw [filter_eq_empty_iff]; intro x _ h
      have hxG : x ∈ G := mem_filter.mpr ⟨mem_univ _, h.1⟩
      rw [hGe] at hxG; exact notMem_empty x hxG
    rw [sum_eq_zero hz]; exact Nat.zero_le _

/-- Full fiber bound for `JointAlgo`. -/
theorem fiber_all_wins_joint_le {r M T : ℕ} [Fact (Nat.Prime r)]
    (A : JointAlgo r M T) (D : Finset (ZMod r)) (v : ZMod r → ZMod r) :
    let F := (univ : Finset (PermR r)).filter
      (fun σ => ∀ z ∈ D, σ z = v z)
    ∑ σ ∈ F, solvedAnyCount A σ ≤
      F.card * (((T + M + 1) * D.card + Nat.choose (T + M + 1) 2 + M) * r ^ (M - 1)) := by
  intro F
  have hsplit : ∀ σ ∈ F,
      solvedAnyCount A σ ≤
        (badSetJoint A D).card +
        (univ.filter (fun x : Vec r M =>
          x ∉ badSetJoint A D ∧ winsAny A σ x)).card := by
    intro σ _; unfold solvedAnyCount
    have hsub :
        univ.filter (fun x : Vec r M => winsAny A σ x) ⊆
        badSetJoint A D ∪ univ.filter (fun x : Vec r M =>
          x ∉ badSetJoint A D ∧ winsAny A σ x) := by
      intro x hx
      have hw : winsAny A σ x := (mem_filter.mp hx).2
      rw [mem_union]
      by_cases hb : x ∈ badSetJoint A D
      · exact Or.inl hb
      · exact Or.inr (mem_filter.mpr ⟨mem_univ _, hb, hw⟩)
    exact le_trans (card_le_card hsub) (card_union_le _ _)
  calc
    ∑ σ ∈ F, solvedAnyCount A σ
        ≤ ∑ σ ∈ F, ((badSetJoint A D).card +
            (univ.filter (fun x : Vec r M =>
              x ∉ badSetJoint A D ∧ winsAny A σ x)).card) :=
          sum_le_sum hsplit
    _ = F.card * (badSetJoint A D).card +
          ∑ σ ∈ F, (univ.filter (fun x : Vec r M =>
            x ∉ badSetJoint A D ∧ winsAny A σ x)).card := by
          rw [sum_add_distrib, sum_const, smul_eq_mul]
    _ ≤ F.card * (((T + M + 1) * D.card + Nat.choose (T + M + 1) 2) * r ^ (M - 1)) +
          F.card * (M * r ^ (M - 1)) :=
          Nat.add_le_add (Nat.mul_le_mul_left _ (badSetJoint_card_le A D))
            (fiber_good_wins_joint_le A D v)
    _ = F.card * (((T + M + 1) * D.card + Nat.choose (T + M + 1) 2 + M) * r ^ (M - 1)) := by ring

/-- Restrict a permutation `σ` to `D`. -/
def restrictTo {r : ℕ} (D : Finset (ZMod r)) (σ : PermR r) : ZMod r → ZMod r :=
  fun z => if z ∈ D then σ z else 0

/-- Exact `k`-instance moment `∑ σ, (solvedAnyCount A σ)^k` -/
noncomputable def multiWinsJoint {r M T : ℕ} [NeZero r] (A : JointAlgo r M T) (k : ℕ) : ℕ :=
  ∑ σ : PermR r, (solvedAnyCount A σ) ^ k

/-- Queried domain across `k` prior `M`-target runs of `Join -/
def queriedDomainJoint {r M T k : ℕ}
    (A : JointAlgo r M T) (x_prev : Fin k → (Vec r M)) : Finset (ZMod r) :=
  (univ ×ˢ univ).image
    (fun p : Fin k × QIdx M T => (A.forms p.2).eval (x_prev p.1))

theorem queriedDomainJoint_card_le {r M T k : ℕ}
    (A : JointAlgo r M T) (x_prev : Fin k → (Vec r M)) :
    (queriedDomainJoint A x_prev).card ≤ k * (T + M + 1) := by
  unfold queriedDomainJoint
  calc
    ((univ ×ˢ univ).image
        (fun p : Fin k × QIdx M T => (A.forms p.2).eval (x_prev p.1))).card
        ≤ (univ ×ˢ univ : Finset (Fin k × QIdx M T)).card :=
          card_image_le
    _ = k * (T + M + 1) := by simp

/-- Inductive step for the `k`-instance product bound on `Jo -/
theorem multiWinsJoint_succ_le {r M T : ℕ} [Fact (Nat.Prime r)]
    (A : JointAlgo r M T) (k : ℕ) :
    multiWinsJoint A (k + 1) ≤
      multiWinsJoint A k * ((k + 1) * (T + M + 1) ^ 2 * r ^ (M - 1)) := by
  have hpow : ∀ σ : PermR r,
      (solvedAnyCount A σ) ^ k =
        (univ.filter (fun x : Fin k → (Vec r M) =>
          ∀ u : Fin k, winsAny A σ (x u))).card := by
    intro σ; unfold solvedAnyCount
    have hcard :
        (univ.filter (fun x : Fin k → (Vec r M) =>
          ∀ u : Fin k, winsAny A σ (x u))).card =
        (Fintype.piFinset (fun _ : Fin k =>
          univ.filter (fun x : Vec r M => winsAny A σ x))).card := by
      congr 1; ext x; simp [Fintype.mem_piFinset]
    rw [hcard, Fintype.card_piFinset]; simp
  have hK :
      multiWinsJoint A k =
        ∑ x : Fin k → (Vec r M),
          (univ.filter (fun σ : PermR r =>
            ∀ u : Fin k, winsAny A σ (x u))).card := by
    unfold multiWinsJoint; simp_rw [hpow]
    have h1 :
        ∑ σ : PermR r,
          (univ.filter (fun x : Fin k → (Vec r M) =>
            ∀ u : Fin k, winsAny A σ (x u))).card =
        ∑ σ : PermR r,
          ∑ x : Fin k → (Vec r M), if (∀ u, winsAny A σ (x u)) then 1 else 0 :=
      sum_congr rfl (fun σ _ => by rw [← card_filter])
    rw [h1, sum_comm]
    exact sum_congr rfl (fun x _ => by rw [← card_filter])
  have hK1 :
      multiWinsJoint A (k + 1) =
        ∑ x : Fin k → (Vec r M),
          ∑ σ ∈ univ.filter (fun σ : PermR r =>
            ∀ u : Fin k, winsAny A σ (x u)), solvedAnyCount A σ := by
    unfold multiWinsJoint
    have h1 :
        ∑ σ : PermR r, (solvedAnyCount A σ) ^ (k + 1) =
        ∑ σ : PermR r,
          ∑ x : Fin k → (Vec r M),
            if (∀ u, winsAny A σ (x u)) then solvedAnyCount A σ else 0 := by
      refine sum_congr rfl ?_; intro σ _
      rw [pow_succ, hpow σ, ← sum_filter]; simp [sum_const, smul_eq_mul]
    rw [h1, sum_comm]
    exact sum_congr rfl (fun x _ => by rw [sum_filter])
  rw [hK1, hK, sum_mul]
  refine sum_le_sum ?_
  intro x_prev _
  let D := queriedDomainJoint A x_prev
  let Wx := univ.filter (fun σ : PermR r => ∀ u : Fin k, winsAny A σ (x_prev u))
  have hpart :
      ∑ σ ∈ Wx, solvedAnyCount A σ =
      ∑ v ∈ Wx.image (restrictTo D),
        ∑ σ ∈ Wx.filter (fun σ => restrictTo D σ = v), solvedAnyCount A σ :=
    (sum_fiberwise_of_maps_to (fun _ h => mem_image_of_mem _ h) _).symm
  have hcard_part :
      Wx.card =
      ∑ v ∈ Wx.image (restrictTo D),
        (Wx.filter (fun σ => restrictTo D σ = v)).card :=
    card_eq_sum_card_fiberwise (fun _ h => mem_image_of_mem _ h)
  have hfull : ∀ v ∈ Wx.image (restrictTo D),
      Wx.filter (fun σ => restrictTo D σ = v) =
      (univ : Finset (PermR r)).filter (fun σ => ∀ z ∈ D, σ z = v z) := by
    intro v hv
    rcases mem_image.mp hv with ⟨σ0, hσ0W, rfl⟩
    have hσ0win : ∀ u : Fin k, winsAny A σ0 (x_prev u) := (mem_filter.mp hσ0W).2
    ext σ; simp only [mem_filter, mem_univ, true_and, Wx]
    have hiff : restrictTo D σ = restrictTo D σ0 ↔ ∀ z ∈ D, σ z = restrictTo D σ0 z := by
      constructor
      · intro h z hz; simpa [restrictTo, hz] using congrFun h z
      · intro h; funext z; by_cases hz : z ∈ D
        · simpa [restrictTo, hz] using h z hz
        · simp [restrictTo, hz]
    constructor
    · rintro ⟨_, hreq⟩; exact hiff.mp hreq
    · intro hag
      refine ⟨?_, hiff.mpr hag⟩
      intro u
      have hobseq : obsJoint A σ (x_prev u) = obsJoint A σ0 (x_prev u) := by
        funext i
        have hmemD : (A.forms i).eval (x_prev u) ∈ D := by
          unfold D queriedDomainJoint
          exact mem_image.mpr
            ⟨(u, i), mem_product.mpr ⟨mem_univ _, mem_univ _⟩, rfl⟩
        simpa [obsJoint, restrictTo, hmemD] using hag _ hmemD
      unfold winsAny; rw [hobseq]; exact hσ0win u
  have hbad_bound :
      ((T + M + 1) * D.card + Nat.choose (T + M + 1) 2 + M) * r ^ (M - 1) ≤
        (k + 1) * (T + M + 1) ^ 2 * r ^ (M - 1) := by
    have hD : (T + M + 1) * D.card ≤ k * (T + M + 1) ^ 2 := by
      calc (T + M + 1) * D.card ≤ (T + M + 1) * (k * (T + M + 1)) :=
            Nat.mul_le_mul_left _ (queriedDomainJoint_card_le A x_prev)
        _ = k * (T + M + 1) ^ 2 := by ring
    have hc := choose_joint_add_M_le_sq M T
    have hsum : (T + M + 1) * D.card + Nat.choose (T + M + 1) 2 + M ≤ (k + 1) * (T + M + 1) ^ 2 := by
      calc (T + M + 1) * D.card + Nat.choose (T + M + 1) 2 + M
            = (T + M + 1) * D.card + (Nat.choose (T + M + 1) 2 + M) := by omega
        _ ≤ k * (T + M + 1) ^ 2 + (T + M + 1) ^ 2 := Nat.add_le_add hD hc
        _ = (k + 1) * (T + M + 1) ^ 2 := by ring
    exact Nat.mul_le_mul_right _ hsum
  rw [hpart, hcard_part, sum_mul]
  refine sum_le_sum ?_
  intro v hv
  rw [hfull v hv]
  exact le_trans (fiber_all_wins_joint_le A D v) (Nat.mul_le_mul_left _ hbad_bound)

/-- Unconditional `k`-instance product bound for `JointAlgo` -/
theorem multi_instance_joint_bound {r M T : ℕ} [Fact (Nat.Prime r)]
    (A : JointAlgo r M T) (k : ℕ) :
    multiWinsJoint A k ≤
      r.factorial * k.factorial * (T + M + 1) ^ (2 * k) * (r ^ (M - 1)) ^ k := by
  induction k with
  | zero => unfold multiWinsJoint; simp [Fintype.card_perm, ZMod.card]
  | succ m ih =>
    calc
      multiWinsJoint A (m + 1)
          ≤ multiWinsJoint A m * ((m + 1) * (T + M + 1) ^ 2 * r ^ (M - 1)) :=
            multiWinsJoint_succ_le A m
      _ ≤ (r.factorial * m.factorial * (T + M + 1) ^ (2 * m) * (r ^ (M - 1)) ^ m) *
            ((m + 1) * (T + M + 1) ^ 2 * r ^ (M - 1)) := Nat.mul_le_mul_right _ ih
      _ = r.factorial * ((m + 1) * m.factorial) *
            ((T + M + 1) ^ (2 * m) * (T + M + 1) ^ 2) *
            ((r ^ (M - 1)) ^ m * r ^ (M - 1)) := by ring
      _ = r.factorial * (m + 1).factorial *
            (T + M + 1) ^ (2 * (m + 1)) * (r ^ (M - 1)) ^ (m + 1) := by
          have hexp : 2 * m + 2 = 2 * (m + 1) := by omega
          rw [← Nat.factorial_succ m, ← pow_add, hexp, ← pow_succ]

private theorem anySuccessProb_le_of_nat {r S M T K : ℕ} [Fact (Nat.Prime r)]
    (hM : 1 ≤ M) (advice : PermR r → Fin (2 ^ S)) (alg : Fin (2 ^ S) → JointAlgo r M T)
    (hnat : totalAnyWins advice alg ≤ r.factorial * (K * r ^ (M - 1))) :
    anySuccessProb advice alg ≤ (K : ℚ) / (r : ℚ) := by
  have hrpos : 0 < r := (Fact.out : Nat.Prime r).pos
  have hden : (0 : ℚ) < ((r.factorial * r ^ M : ℕ) : ℚ) :=
    Nat.cast_pos.mpr (Nat.mul_pos (Nat.factorial_pos r) (pow_pos hrpos M))
  have hpowM : r ^ (M - 1) * r = r ^ M := by cases M with | zero => omega | succ m => simp [pow_succ]
  unfold anySuccessProb
  rw [div_le_div_iff₀ hden (Nat.cast_pos.mpr hrpos)]
  have hq : (totalAnyWins advice alg : ℚ) ≤ ((r.factorial * (K * r ^ (M - 1)) : ℕ) : ℚ) := by
    exact_mod_cast hnat
  have hpowq : (r : ℚ) ^ (M - 1) * (r : ℚ) = (r : ℚ) ^ M := by exact_mod_cast hpowM
  have hrq : (0 : ℚ) < (r : ℚ) := Nat.cast_pos.mpr hrpos
  push_cast at hq ⊢
  calc (totalAnyWins advice alg : ℚ) * (r : ℚ)
      ≤ ((r.factorial : ℚ) * ((K : ℚ) * (r : ℚ) ^ (M - 1))) * (r : ℚ) :=
        mul_le_mul_of_nonneg_right hq (le_of_lt hrq)
    _ = (K : ℚ) * ((r.factorial : ℚ) * ((r : ℚ) ^ (M - 1) * (r : ℚ))) := by ring
    _ = (K : ℚ) * ((r.factorial : ℚ) * (r : ℚ) ^ M) := by rw [hpowq]

/-- Exact `S = 0` joint-query multi-target collision bound ( -/
theorem joint_S0_any_target_bound {r M T : ℕ} [Fact (Nat.Prime r)] (hM : 1 ≤ M)
    (advice : PermR r → Fin (2 ^ 0)) (alg : Fin (2 ^ 0) → JointAlgo r M T) :
    anySuccessProb advice alg ≤ ((Nat.choose (T + M + 1) 2 + M : ℕ) : ℚ) / (r : ℚ) := by
  have hfib := fiber_all_wins_joint_le (alg ⟨0, by decide⟩) ∅ (fun _ => 0)
  dsimp only at hfib
  have huniv : (univ : Finset (PermR r)).filter (fun σ => ∀ z ∈ (∅ : Finset (ZMod r)), σ z = 0) = univ := by
    ext σ; simp
  rw [huniv, card_univ, Fintype.card_perm, ZMod.card] at hfib
  have htw : totalAnyWins advice alg = ∑ σ : PermR r, solvedAnyCount (alg ⟨0, by decide⟩) σ := by
    unfold totalAnyWins
    refine sum_congr rfl fun σ _ => ?_
    have h0 : advice σ = ⟨0, by decide⟩ := by ext; have := (advice σ).isLt; simp at this; omega
    rw [h0]
  exact anySuccessProb_le_of_nat hM advice alg (by rw [htw]; simpa using hfib)

/-- Core `k`-moment integer inequality for joint-query `S`-b -/
theorem totalAnyWins_pow_le {r S M T : ℕ} [Fact (Nat.Prime r)]
    (advice : PermR r → Fin (2 ^ S)) (alg : Fin (2 ^ S) → JointAlgo r M T)
    (k : ℕ) (hk : 1 ≤ k) :
    (totalAnyWins advice alg) ^ k ≤
      (r.factorial) ^ k * 2 ^ S * k.factorial * (T + M + 1) ^ (2 * k) * (r ^ (M - 1)) ^ k := by
  have hjensen := sum_pow_le_card_mul_sum_pow (univ : Finset (PermR r))
    (fun σ => solvedAnyCount (alg (advice σ)) σ) k hk
  rw [card_univ, Fintype.card_perm, ZMod.card] at hjensen
  have hunion :
      ∑ σ : PermR r, (solvedAnyCount (alg (advice σ)) σ) ^ k ≤ ∑ α : Fin (2 ^ S), multiWinsJoint (alg α) k := by
    calc ∑ σ : PermR r, (solvedAnyCount (alg (advice σ)) σ) ^ k
        ≤ ∑ σ : PermR r, ∑ α : Fin (2 ^ S), (solvedAnyCount (alg α) σ) ^ k :=
          sum_le_sum fun σ _ => single_le_sum (f := fun α => (solvedAnyCount (alg α) σ) ^ k)
            (fun _ _ => Nat.zero_le _) (mem_univ (advice σ))
      _ = ∑ α : Fin (2 ^ S), multiWinsJoint (alg α) k := by rw [sum_comm]; rfl
  have hsum_bd :
      ∑ α : Fin (2 ^ S), multiWinsJoint (alg α) k ≤
        2 ^ S * (r.factorial * k.factorial * (T + M + 1) ^ (2 * k) * (r ^ (M - 1)) ^ k) := by
    calc ∑ α : Fin (2 ^ S), multiWinsJoint (alg α) k
        ≤ ∑ _α : Fin (2 ^ S),
            (r.factorial * k.factorial * (T + M + 1) ^ (2 * k) * (r ^ (M - 1)) ^ k) :=
          sum_le_sum fun α _ => multi_instance_joint_bound (alg α) k
      _ = _ := by simp [sum_const, smul_eq_mul]
  have hpowf : (r.factorial) ^ (k - 1) * r.factorial = (r.factorial) ^ k := by
    cases k with | zero => omega | succ m => simp [pow_succ]
  calc (totalAnyWins advice alg) ^ k
      ≤ (r.factorial) ^ (k - 1) * (2 ^ S * (r.factorial * k.factorial *
          (T + M + 1) ^ (2 * k) * (r ^ (M - 1)) ^ k)) :=
        le_trans hjensen (Nat.mul_le_mul_left _ (le_trans hunion hsum_bd))
    _ = ((r.factorial) ^ (k - 1) * r.factorial) *
          2 ^ S * k.factorial * (T + M + 1) ^ (2 * k) * (r ^ (M - 1)) ^ k := by ring
    _ = _ := by rw [hpowf]

/-- Unconditional joint-query `M`-target tradeoff (`S ≥ 1`, -/
theorem joint_any_target_tradeoff {r S M T : ℕ} [Fact (Nat.Prime r)]
    (hS : 1 ≤ S) (hM : 1 ≤ M)
    (advice : PermR r → Fin (2 ^ S)) (alg : Fin (2 ^ S) → JointAlgo r M T) :
    anySuccessProb advice alg ≤ ((2 * S * (T + M + 1) ^ 2 : ℕ) : ℚ) / (r : ℚ) ∧
      (1 / 2 : ℚ) * anySuccessProb advice alg * (r : ℚ) ≤ ((S * (T + M + 1) ^ 2 : ℕ) : ℚ) := by
  have h1 := totalAnyWins_pow_le advice alg S hS
  have hfac := factorial_le_pow S
  have hpow : (totalAnyWins advice alg) ^ S ≤
      (r.factorial * (2 * S * (T + M + 1) ^ 2 * r ^ (M - 1))) ^ S := by
    calc (totalAnyWins advice alg) ^ S
        ≤ (r.factorial) ^ S * 2 ^ S * S.factorial * (T + M + 1) ^ (2 * S) * (r ^ (M - 1)) ^ S := h1
      _ ≤ (r.factorial) ^ S * 2 ^ S * S ^ S * (T + M + 1) ^ (2 * S) * (r ^ (M - 1)) ^ S := by gcongr
      _ = _ := by rw [mul_pow, mul_pow, mul_pow, mul_pow, pow_mul]; ring
  have hprob := anySuccessProb_le_of_nat hM advice alg ((Nat.pow_le_pow_iff_left (by omega : S ≠ 0)).mp hpow)
  refine ⟨hprob, ?_⟩
  have hmul := (le_div_iff₀ (Nat.cast_pos.mpr (Fact.out : Nat.Prime r).pos)).mp hprob
  push_cast at hmul ⊢; linarith

/-- Unconditional joint-query bound valid for ALL `S : ℕ` (` -/
theorem joint_any_target_all_S {r S M T : ℕ} [Fact (Nat.Prime r)] (hM : 1 ≤ M)
    (advice : PermR r → Fin (2 ^ S)) (alg : Fin (2 ^ S) → JointAlgo r M T) :
    anySuccessProb advice alg ≤ ((2 * (S + 1) * (T + M + 1) ^ 2 : ℕ) : ℚ) / (r : ℚ) := by
  have h1 := totalAnyWins_pow_le advice alg (S + 1) (by omega)
  have hfac := factorial_le_pow (S + 1)
  have h2pow : 2 ^ S ≤ 2 ^ (S + 1) := Nat.pow_le_pow_right (by omega) (Nat.le_succ S)
  have hpow : (totalAnyWins advice alg) ^ (S + 1) ≤
      (r.factorial * (2 * (S + 1) * (T + M + 1) ^ 2 * r ^ (M - 1))) ^ (S + 1) := by
    calc (totalAnyWins advice alg) ^ (S + 1)
        ≤ (r.factorial) ^ (S + 1) * 2 ^ S * (S + 1).factorial *
            (T + M + 1) ^ (2 * (S + 1)) * (r ^ (M - 1)) ^ (S + 1) := h1
      _ ≤ (r.factorial) ^ (S + 1) * 2 ^ (S + 1) * (S + 1) ^ (S + 1) *
            (T + M + 1) ^ (2 * (S + 1)) * (r ^ (M - 1)) ^ (S + 1) := by gcongr
      _ = _ := by rw [mul_pow, mul_pow, mul_pow, mul_pow, pow_mul]; ring
  exact anySuccessProb_le_of_nat hM advice alg ((Nat.pow_le_pow_iff_left (Nat.succ_ne_zero S)).mp hpow)

-- Part 3: Exact `M = 1` Specialization Recovering R16.1 (`T-1024`) and Shoup (`S = 0`)

/-- Single-target non-adaptive algorithm is literally `Joint -/
abbrev SingleAlgo (r T : ℕ) := JointAlgo r 1 T

/-- Single-target win predicate on scalar `x : ZMod r`. -/
def winsSingle {r T : ℕ} (A : SingleAlgo r T) (σ : PermR r) (x : ZMod r) : Prop :=
  winsAny A σ (fun _ => x)

/-- Exact single-target success probability (`= anySuccessPr -/
noncomputable def singleSuccessProb {r S T : ℕ} [NeZero r]
    (advice : PermR r → Fin (2 ^ S))
    (alg : Fin (2 ^ S) → SingleAlgo r T) : ℚ :=
  anySuccessProb advice alg

/-- Exact `M = 1` recovery of R16.1 (`S ≥ 1`): `(1/2) * eps -/
theorem r16_1_single_target_recovery {r S T : ℕ} [Fact (Nat.Prime r)]
    (hS : 1 ≤ S)
    (advice : PermR r → Fin (2 ^ S))
    (alg : Fin (2 ^ S) → SingleAlgo r T) :
    singleSuccessProb advice alg ≤ ((2 * S * (T + 2) ^ 2 : ℕ) : ℚ) / (r : ℚ) ∧
      (1 / 2 : ℚ) * singleSuccessProb advice alg * (r : ℚ) ≤ ((S * (T + 2) ^ 2 : ℕ) : ℚ) := by
  simpa [singleSuccessProb, Nat.add_assoc] using
    joint_any_target_tradeoff (M := 1) hS (by omega) advice alg

/-- Exact `M = 1, S = 0` recovery of Shoup's bound: `eps ≤ ( -/
theorem r8_single_target_shoup_recovery {r T : ℕ} [Fact (Nat.Prime r)]
    (advice : PermR r → Fin (2 ^ 0))
    (alg : Fin (2 ^ 0) → SingleAlgo r T) :
    singleSuccessProb advice alg ≤ ((Nat.choose (T + 2) 2 + 1 : ℕ) : ℚ) / (r : ℚ) := by
  simpa [singleSuccessProb, Nat.add_assoc] using
    joint_S0_any_target_bound (M := 1) (by omega) advice alg

/-- Constant-success (`eps ≥ 1/2`, `S ≥ 1`) exact natural-nu -/
theorem single_target_constant_success {r S T : ℕ} [Fact (Nat.Prime r)]
    (hS : 1 ≤ S)
    (advice : PermR r → Fin (2 ^ S))
    (alg : Fin (2 ^ S) → SingleAlgo r T)
    (heps : (1 / 2 : ℚ) ≤ singleSuccessProb advice alg) :
    r ≤ 4 * S * (T + 2) ^ 2 := by
  have hrnn : (0 : ℚ) ≤ (r : ℚ) := Nat.cast_nonneg r
  have ht := (r16_1_single_target_recovery hS advice alg).2
  have h1 : (1 / 4 : ℚ) * (r : ℚ) ≤ (1 / 2 : ℚ) * singleSuccessProb advice alg * (r : ℚ) := by
    nlinarith
  have hq : (r : ℚ) ≤ ((4 * S * (T + 2) ^ 2 : ℕ) : ℚ) := by
    push_cast at ht ⊢; linarith
  exact_mod_cast hq

-- Part 4: Model A — Per-Target Budget Allocation with Shared `S`-Bit Advice

/-- Helper: summing `f (x j0)` over `x : Vec r M` equals `r^ -/
theorem sum_pi_eval_coord {r M : ℕ} [NeZero r] (j0 : Fin M) (f : ZMod r → ℕ) :
    ∑ x : Vec r M, f (x j0) = r ^ (M - 1) * ∑ a : ZMod r, f a := by
  have hfib :
      ∑ x : Vec r M, f (x j0) =
      ∑ a : ZMod r, ∑ x ∈ univ.filter (fun x : Vec r M => x j0 = a), f (x j0) :=
    (sum_fiberwise_of_maps_to (g := fun x : Vec r M => x j0)
      (fun _ _ => mem_univ _) _).symm
  rw [hfib, mul_sum]
  refine sum_congr rfl ?_
  intro a _
  have hcongr :
      ∑ x ∈ univ.filter (fun x : Vec r M => x j0 = a), f (x j0) =
      ∑ _x ∈ univ.filter (fun x : Vec r M => x j0 = a), f a :=
    sum_congr rfl (fun x hx => by rw [(mem_filter.mp hx).2])
  rw [hcongr, sum_const, smul_eq_mul, card_coord_eq j0 a]

/-- Helper: scalar `winsSingle` count equals `solvedAnyCount -/
theorem card_winsSingle_eq_solvedAnyCount {r T : ℕ} [NeZero r]
    (A : SingleAlgo r T) (σ : PermR r) :
    letI := Classical.decPred (fun a : ZMod r => winsSingle A σ a)
    (univ.filter (fun a : ZMod r => winsSingle A σ a)).card = solvedAnyCount A σ := by
  unfold solvedAnyCount
  refine card_bij (fun a _ => fun _ : Fin 1 => a) ?_ ?_ ?_
  · intro a ha
    exact mem_filter.mpr ⟨mem_univ _, (mem_filter.mp ha).2⟩
  · intro a1 _ a2 _ h
    exact congrFun h ⟨0, by decide⟩
  · intro x hx
    refine ⟨x ⟨0, by decide⟩, ?_, ?_⟩
    · have hEq : (fun _ : Fin 1 => x ⟨0, by decide⟩) = x := by
        funext i; have hi : i = ⟨0, by decide⟩ := Fin.eq_zero i; rw [hi]
      refine mem_filter.mpr ⟨mem_univ _, ?_⟩
      unfold winsSingle; rw [hEq]; exact (mem_filter.mp hx).2
    · funext i; have hi : i = ⟨0, by decide⟩ := Fin.eq_zero i; rw [hi]

/-- Number of targets solved on `(σ, x)` under shared `S`-bi -/
noncomputable def solvedTargetsCount {r S M : ℕ} {T : Fin M → ℕ}
    (advice : PermR r → Fin (2 ^ S))
    (alg : Fin (2 ^ S) → (j : Fin M) → SingleAlgo r (T j))
    (σ : PermR r) (x : Vec r M) : ℕ := by
  exact (univ.filter (fun j : Fin M => winsSingle (alg (advice σ) j) σ (x j))).card

/-- Total target-solves summed over `(σ, x) ∈ S_r × (ZMod r) -/
noncomputable def totalMultiTargetWins {r S M : ℕ} [NeZero r] {T : Fin M → ℕ}
    (advice : PermR r → Fin (2 ^ S))
    (alg : Fin (2 ^ S) → (j : Fin M) → SingleAlgo r (T j)) : ℕ :=
  ∑ σ : PermR r, ∑ x : Vec r M, solvedTargetsCount advice alg σ x

/-- Exact expected number of solved targets `E[K]` in Model A. -/
noncomputable def expectedSolved {r S M : ℕ} [NeZero r] {T : Fin M → ℕ}
    (advice : PermR r → Fin (2 ^ S))
    (alg : Fin (2 ^ S) → (j : Fin M) → SingleAlgo r (T j)) : ℚ :=
  (totalMultiTargetWins advice alg : ℚ) / ((r.factorial * r ^ M : ℕ) : ℚ)

/-- Exact integer linearity identity for Model A. -/
theorem totalMultiTargetWins_eq {r S M : ℕ} [NeZero r] {T : Fin M → ℕ}
    (advice : PermR r → Fin (2 ^ S))
    (alg : Fin (2 ^ S) → (j : Fin M) → SingleAlgo r (T j)) :
    totalMultiTargetWins advice alg =
      r ^ (M - 1) * ∑ j : Fin M, totalAnyWins advice (fun α => alg α j) := by
  unfold totalMultiTargetWins solvedTargetsCount
  have hstep1 : ∀ σ : PermR r,
      ∑ x : Vec r M,
        (univ.filter (fun j : Fin M => winsSingle (alg (advice σ) j) σ (x j))).card =
      r ^ (M - 1) * ∑ j : Fin M, solvedAnyCount (alg (advice σ) j) σ := by
    intro σ
    have h1 :
        ∑ x : Vec r M,
          (univ.filter (fun j : Fin M => winsSingle (alg (advice σ) j) σ (x j))).card =
        ∑ x : Vec r M,
          ∑ j : Fin M, if winsSingle (alg (advice σ) j) σ (x j) then 1 else 0 :=
      sum_congr rfl (fun x _ => by rw [← card_filter])
    rw [h1, sum_comm, mul_sum]
    refine sum_congr rfl ?_
    intro j _
    rw [sum_pi_eval_coord j (fun a => if winsSingle (alg (advice σ) j) σ a then 1 else 0)]
    congr 1
    rw [← card_filter]
    exact card_winsSingle_eq_solvedAnyCount (alg (advice σ) j) σ
  simp_rw [hstep1]
  rw [← mul_sum, sum_comm]
  rfl

/-- Exact linearity of expected solved targets: `E[K] = ∑ j, -/
theorem expectedSolved_eq_sum_singleSuccessProb {r S M : ℕ} [Fact (Nat.Prime r)] {T : Fin M → ℕ}
    (advice : PermR r → Fin (2 ^ S))
    (alg : Fin (2 ^ S) → (j : Fin M) → SingleAlgo r (T j)) :
    expectedSolved advice alg = ∑ j : Fin M, singleSuccessProb advice (fun α => alg α j) := by
  cases M with
  | zero => unfold expectedSolved totalMultiTargetWins solvedTargetsCount; simp
  | succ m =>
    have hrpos : (0 : ℚ) < (r : ℚ) := Nat.cast_pos.mpr (Fact.out : Nat.Prime r).pos
    have hfpos : (0 : ℚ) < (r.factorial : ℚ) := Nat.cast_pos.mpr (Nat.factorial_pos r)
    have hrmpos : (0 : ℚ) < (r : ℚ) ^ m := pow_pos hrpos m
    unfold expectedSolved singleSuccessProb anySuccessProb
    rw [totalMultiTargetWins_eq, ← sum_div]
    have hpow : r ^ (m + 1) = r ^ m * r := by rw [pow_succ]
    simp only [Nat.add_sub_cancel, hpow, pow_one]
    push_cast
    field_simp [ne_of_gt hrpos, ne_of_gt hfpos, ne_of_gt hrmpos]

/-- Unconditional Model A unequal-budget bound (`S ≥ 1`): `E -/
theorem multi_target_expected_unequal_bound {r S M : ℕ} [Fact (Nat.Prime r)] {T : Fin M → ℕ}
    (hS : 1 ≤ S)
    (advice : PermR r → Fin (2 ^ S))
    (alg : Fin (2 ^ S) → (j : Fin M) → SingleAlgo r (T j)) :
    expectedSolved advice alg ≤
      ((2 * S * ∑ j : Fin M, (T j + 2) ^ 2 : ℕ) : ℚ) / (r : ℚ) := by
  rw [expectedSolved_eq_sum_singleSuccessProb]
  calc
    ∑ j : Fin M, singleSuccessProb advice (fun α => alg α j)
        ≤ ∑ j : Fin M, ((2 * S * (T j + 2) ^ 2 : ℕ) : ℚ) / (r : ℚ) :=
          sum_le_sum (fun j _ => (r16_1_single_target_recovery hS advice (fun α => alg α j)).1)
    _ = ((2 * S * ∑ j : Fin M, (T j + 2) ^ 2 : ℕ) : ℚ) / (r : ℚ) := by
          rw [← sum_div, mul_sum]; push_cast; rfl

/-- Unconditional Model A unequal-budget bound for ALL `S : -/
theorem multi_target_expected_unequal_all_S {r S M : ℕ} [Fact (Nat.Prime r)] {T : Fin M → ℕ}
    (advice : PermR r → Fin (2 ^ S))
    (alg : Fin (2 ^ S) → (j : Fin M) → SingleAlgo r (T j)) :
    expectedSolved advice alg ≤
      ((2 * (S + 1) * ∑ j : Fin M, (T j + 2) ^ 2 : ℕ) : ℚ) / (r : ℚ) := by
  rw [expectedSolved_eq_sum_singleSuccessProb]
  calc
    ∑ j : Fin M, singleSuccessProb advice (fun α => alg α j)
        ≤ ∑ j : Fin M, ((2 * (S + 1) * (T j + 2) ^ 2 : ℕ) : ℚ) / (r : ℚ) :=
          sum_le_sum (fun j _ => by
            simpa [singleSuccessProb, Nat.add_assoc] using
              joint_any_target_all_S (M := 1) (by omega) advice (fun α => alg α j))
    _ = ((2 * (S + 1) * ∑ j : Fin M, (T j + 2) ^ 2 : ℕ) : ℚ) / (r : ℚ) := by
          rw [← sum_div, mul_sum]; push_cast; rfl

/-- Exact `S = 0` Model A zero-advice bound: `E[K] ≤ (∑ j, ( -/
theorem multi_target_expected_zero_advice {r M : ℕ} [Fact (Nat.Prime r)] {T : Fin M → ℕ}
    (advice : PermR r → Fin (2 ^ 0))
    (alg : Fin (2 ^ 0) → (j : Fin M) → SingleAlgo r (T j)) :
    expectedSolved advice alg ≤
      ((∑ j : Fin M, (Nat.choose (T j + 2) 2 + 1) : ℕ) : ℚ) / (r : ℚ) := by
  rw [expectedSolved_eq_sum_singleSuccessProb]
  calc
    ∑ j : Fin M, singleSuccessProb advice (fun α => alg α j)
        ≤ ∑ j : Fin M, ((Nat.choose (T j + 2) 2 + 1 : ℕ) : ℚ) / (r : ℚ) :=
          sum_le_sum (fun j _ => r8_single_target_shoup_recovery advice (fun α => alg α j))
    _ = ((∑ j : Fin M, (Nat.choose (T j + 2) 2 + 1) : ℕ) : ℚ) / (r : ℚ) := by
          rw [← sum_div]; push_cast; rfl

/-- Equal per-target budget (`T_j = T_per`, `T_tot = M * T_p -/
theorem multi_target_equal_budget_tradeoff {r S M T_per : ℕ} [Fact (Nat.Prime r)]
    (hS : 1 ≤ S)
    (advice : PermR r → Fin (2 ^ S))
    (alg : Fin (2 ^ S) → (j : Fin M) → SingleAlgo r T_per) :
    (1 / 2 : ℚ) * expectedSolved advice alg * (r : ℚ) ≤
        ((M * S * (T_per + 2) ^ 2 : ℕ) : ℚ) ∧
      (1 / 2 : ℚ) * (M : ℚ) * expectedSolved advice alg * (r : ℚ) ≤
        ((S * (M * T_per + 2 * M) ^ 2 : ℕ) : ℚ) := by
  have hrpos : (0 : ℚ) < (r : ℚ) := Nat.cast_pos.mpr (Fact.out : Nat.Prime r).pos
  have hb := multi_target_expected_unequal_bound (T := fun _ : Fin M => T_per) hS advice alg
  have hsum : (∑ _j : Fin M, (T_per + 2) ^ 2) = M * (T_per + 2) ^ 2 := by
    simp [sum_const, smul_eq_mul]
  rw [hsum] at hb
  have hmul : expectedSolved advice alg * (r : ℚ) ≤ ((2 * S * (M * (T_per + 2) ^ 2) : ℕ) : ℚ) :=
    (le_div_iff₀ hrpos).mp hb
  have h1 : (1 / 2 : ℚ) * expectedSolved advice alg * (r : ℚ) ≤
      ((M * S * (T_per + 2) ^ 2 : ℕ) : ℚ) := by
    push_cast at hmul ⊢; linarith
  refine ⟨h1, ?_⟩
  have h2 := mul_le_mul_of_nonneg_left h1 (Nat.cast_nonneg M)
  have hring : (M : ℚ) * ((M * S * (T_per + 2) ^ 2 : ℕ) : ℚ) =
      ((S * (M * T_per + 2 * M) ^ 2 : ℕ) : ℚ) := by push_cast; ring
  linarith

/-- Exact `M = 1` specialization of Model A recovers R16.1 i -/
theorem multi_target_M1_recovers_R16_1 {r S T : ℕ} [Fact (Nat.Prime r)]
    (hS : 1 ≤ S)
    (advice : PermR r → Fin (2 ^ S))
    (alg : Fin (2 ^ S) → (j : Fin 1) → SingleAlgo r T) :
    expectedSolved advice alg = singleSuccessProb advice (fun α => alg α ⟨0, by decide⟩) ∧
      (1 / 2 : ℚ) * expectedSolved advice alg * (r : ℚ) ≤ ((S * (T + 2) ^ 2 : ℕ) : ℚ) := by
  have heq : expectedSolved advice alg = singleSuccessProb advice (fun α => alg α ⟨0, by decide⟩) := by
    rw [expectedSolved_eq_sum_singleSuccessProb]; simp
  refine ⟨heq, ?_⟩
  rw [heq]
  exact (r16_1_single_target_recovery hS advice (fun α => alg α ⟨0, by decide⟩)).2

/-- Simultaneous all-`M`-targets success probability (same p -/
noncomputable def allSolvedProb {r S T : ℕ} [NeZero r] (M : ℕ)
    (advice : PermR r → Fin (2 ^ S))
    (alg : Fin (2 ^ S) → SingleAlgo r T) : ℚ :=
  ((∑ σ : PermR r, (solvedAnyCount (alg (advice σ)) σ) ^ M : ℕ) : ℚ) /
    ((r.factorial * r ^ M : ℕ) : ℚ)

private theorem allSolvedProb_le_of_nat {r S T M K : ℕ} [Fact (Nat.Prime r)]
    (advice : PermR r → Fin (2 ^ S)) (alg : Fin (2 ^ S) → SingleAlgo r T)
    (hnat : ∑ σ : PermR r, (solvedAnyCount (alg (advice σ)) σ) ^ M ≤ r.factorial * K) :
    allSolvedProb M advice alg ≤ (K : ℚ) / ((r ^ M : ℕ) : ℚ) := by
  have hrpos : 0 < r ^ M := pow_pos (Fact.out : Nat.Prime r).pos M
  have hden : (0 : ℚ) < ((r.factorial * r ^ M : ℕ) : ℚ) :=
    Nat.cast_pos.mpr (Nat.mul_pos (Nat.factorial_pos r) hrpos)
  unfold allSolvedProb
  rw [div_le_div_iff₀ hden (Nat.cast_pos.mpr hrpos)]
  have hq : ((∑ σ : PermR r, (solvedAnyCount (alg (advice σ)) σ) ^ M : ℕ) : ℚ) ≤
      ((r.factorial * K : ℕ) : ℚ) := by exact_mod_cast hnat
  have hrq : (0 : ℚ) < (r : ℚ) ^ M := by exact_mod_cast hrpos
  push_cast at hq ⊢; nlinarith

/-- Unconditional simultaneous all-`M`-targets bound (`S = 0 -/
theorem allSolved_zero_advice {r T M : ℕ} [Fact (Nat.Prime r)]
    (advice : PermR r → Fin (2 ^ 0)) (alg : Fin (2 ^ 0) → SingleAlgo r T) :
    allSolvedProb M advice alg ≤ ((M.factorial * (T + 2) ^ (2 * M) : ℕ) : ℚ) / ((r ^ M : ℕ) : ℚ) := by
  have hsum : ∑ σ : PermR r, (solvedAnyCount (alg (advice σ)) σ) ^ M = multiWinsJoint (alg ⟨0, by decide⟩) M := by
    unfold multiWinsJoint
    refine sum_congr rfl fun σ _ => ?_
    have h0 : advice σ = ⟨0, by decide⟩ := by ext; have := (advice σ).isLt; simp at this; omega
    rw [h0]
  exact allSolvedProb_le_of_nat advice alg (by
    rw [hsum, ← mul_assoc]; simpa [Nat.add_assoc] using multi_instance_joint_bound (alg ⟨0, by decide⟩) M)

/-- Unconditional simultaneous all-`M`-targets bound (`S ≥ 1 -/
theorem allSolved_advice_bound {r S T M : ℕ} [Fact (Nat.Prime r)] (hS : 1 ≤ S)
    (advice : PermR r → Fin (2 ^ S)) (alg : Fin (2 ^ S) → SingleAlgo r T) :
    allSolvedProb M advice alg ≤ ((2 * (S * M) ^ M * (T + 2) ^ (2 * M) : ℕ) : ℚ) / ((r ^ M : ℕ) : ℚ) := by
  let A_sum := ∑ σ : PermR r, (solvedAnyCount (alg (advice σ)) σ) ^ M
  have hjensen := sum_pow_le_card_mul_sum_pow (univ : Finset (PermR r))
    (fun σ => (solvedAnyCount (alg (advice σ)) σ) ^ M) S hS
  rw [card_univ, Fintype.card_perm, ZMod.card] at hjensen
  have hunion : ∑ σ : PermR r, ((solvedAnyCount (alg (advice σ)) σ) ^ M) ^ S ≤
      ∑ α : Fin (2 ^ S), multiWinsJoint (alg α) (M * S) := by
    calc ∑ σ : PermR r, ((solvedAnyCount (alg (advice σ)) σ) ^ M) ^ S
        = ∑ σ : PermR r, (solvedAnyCount (alg (advice σ)) σ) ^ (M * S) := by simp_rw [← pow_mul]
      _ ≤ ∑ σ : PermR r, ∑ α : Fin (2 ^ S), (solvedAnyCount (alg α) σ) ^ (M * S) :=
          sum_le_sum fun σ _ => single_le_sum (f := fun α => (solvedAnyCount (alg α) σ) ^ (M * S))
            (fun _ _ => Nat.zero_le _) (mem_univ (advice σ))
      _ = ∑ α : Fin (2 ^ S), multiWinsJoint (alg α) (M * S) := by rw [sum_comm]; rfl
  have hsum_bd : ∑ α : Fin (2 ^ S), multiWinsJoint (alg α) (M * S) ≤
      2 ^ S * (r.factorial * (M * S).factorial * (T + 2) ^ (2 * (M * S))) := by
    calc ∑ α : Fin (2 ^ S), multiWinsJoint (alg α) (M * S)
        ≤ ∑ _α : Fin (2 ^ S), (r.factorial * (M * S).factorial * (T + 2) ^ (2 * (M * S))) :=
          sum_le_sum fun α _ => by simpa [Nat.add_assoc] using multi_instance_joint_bound (alg α) (M * S)
      _ = _ := by simp [sum_const, smul_eq_mul]
  have hpowf : (r.factorial) ^ (S - 1) * r.factorial = (r.factorial) ^ S := by
    cases S with | zero => omega | succ k => simp [pow_succ]
  have hfac := factorial_le_pow (M * S)
  have hpow : A_sum ^ S ≤ (r.factorial * (2 * (S * M) ^ M * (T + 2) ^ (2 * M))) ^ S := by
    calc A_sum ^ S
        ≤ (r.factorial) ^ (S - 1) *
            (2 ^ S * (r.factorial * (M * S).factorial * (T + 2) ^ (2 * (M * S)))) :=
          le_trans hjensen (Nat.mul_le_mul_left _ (le_trans hunion hsum_bd))
      _ = ((r.factorial) ^ (S - 1) * r.factorial) *
            2 ^ S * (M * S).factorial * (T + 2) ^ (2 * (M * S)) := by ring
      _ = (r.factorial) ^ S * 2 ^ S * (M * S).factorial * (T + 2) ^ (2 * (M * S)) := by rw [hpowf]
      _ ≤ (r.factorial) ^ S * 2 ^ S * (M * S) ^ (M * S) * (T + 2) ^ (2 * (M * S)) := by gcongr
      _ = (r.factorial) ^ S * 2 ^ S * ((S * M) ^ M) ^ S * ((T + 2) ^ (2 * M)) ^ S := by
          have hm1 : (M * S) ^ (M * S) = ((S * M) ^ M) ^ S := by rw [← pow_mul, mul_comm M S]
          have hm2 : (T + 2) ^ (2 * (M * S)) = ((T + 2) ^ (2 * M)) ^ S := by rw [← mul_assoc, pow_mul]
          rw [hm1, hm2]
      _ = _ := by rw [mul_pow, mul_pow, mul_pow]; ring
  exact allSolvedProb_le_of_nat advice alg ((Nat.pow_le_pow_iff_left (by omega : S ≠ 0)).mp hpow)

end MultiTargetPreproc
