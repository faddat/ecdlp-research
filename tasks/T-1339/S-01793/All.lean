import Mathlib

open Finset

namespace TwoPartyGGM

/-! ### Affine-form collision counting over a prime field -/

section Affine

variable {r : ℕ} [hr : Fact r.Prime]

instance : NeZero r := ⟨hr.out.ne_zero⟩

/-- Value of the affine form `(a, b)` at the secret `n`: `a + b * n`. -/
def ev (f : ZMod r × ZMod r) (n : ZMod r) : ZMod r := f.1 + f.2 * n

/-- Two different affine forms agree on at most one secret. -/
theorem agree_card_le_one (f g : ZMod r × ZMod r) (hne : f ≠ g) :
    (Finset.univ.filter (fun n : ZMod r => ev f n = ev g n)).card ≤ 1 := by
  rw [Finset.card_le_one]
  intro n1 h1 n2 h2
  rw [Finset.mem_filter] at h1 h2
  have e1 := h1.2
  have e2 := h2.2
  unfold ev at e1 e2
  by_cases hb : f.2 = g.2
  · exfalso
    apply hne
    have ha : f.1 = g.1 := by
      rw [hb] at e1
      exact add_right_cancel e1
    exact Prod.ext ha hb
  · have hb' : f.2 - g.2 ≠ 0 := sub_ne_zero.mpr hb
    have : (f.2 - g.2) * n1 = (f.2 - g.2) * n2 := by
      linear_combination e1 - e2
    exact mul_left_cancel₀ hb' this

open scoped Classical in
/-- Secrets at which two forms of an index set `M` with `i < j` coincide. -/
def collOn (M : Finset ℕ) (f : ℕ → ZMod r × ZMod r) : Finset (ZMod r) :=
  Finset.univ.filter fun n => ∃ i ∈ M, ∃ j ∈ M, i < j ∧ ev (f i) n = ev (f j) n

/-- `C(m+1, 2) = C(m, 2) + m`: the marginal capacity of one more form in a memory of size `m`. -/
theorem choose_two_succ (m : ℕ) : (m + 1).choose 2 = m.choose 2 + m := by
  rw [Nat.choose_succ_succ, Nat.choose_one_right]
  ring

/-- Pairwise-distinct forms on an index set collide on at most `C(|M|, 2)` secrets. -/
theorem collOn_card_le (M : Finset ℕ) (f : ℕ → ZMod r × ZMod r)
    (hd : ∀ i ∈ M, ∀ j ∈ M, i < j → f i ≠ f j) :
    (collOn M f).card ≤ M.card.choose 2 := by
  classical
  induction M using Finset.induction_on_max with
  | empty =>
    have : collOn (∅ : Finset ℕ) f = ∅ := by
      ext n; simp [collOn]
    rw [this]; simp
  | insert a s hlt ih =>
    have hnot : a ∉ s := fun h => lt_irrefl _ (hlt a h)
    have hd' : ∀ i ∈ s, ∀ j ∈ s, i < j → f i ≠ f j :=
      fun i hi j hj hij => hd i (Finset.mem_insert_of_mem hi) j (Finset.mem_insert_of_mem hj) hij
    have hsub : collOn (insert a s) f ⊆ collOn s f ∪
        s.biUnion (fun x => Finset.univ.filter fun n : ZMod r => ev (f x) n = ev (f a) n) := by
      intro n hn
      unfold collOn at hn ⊢
      rw [Finset.mem_filter] at hn
      obtain ⟨_, i, hi, j, hj, hij, he⟩ := hn
      rw [Finset.mem_insert] at hi hj
      rw [Finset.mem_union]
      rcases hj with rfl | hj
      · rcases hi with rfl | hi
        · exact absurd hij (lt_irrefl _)
        · right
          rw [Finset.mem_biUnion]
          exact ⟨i, hi, by rw [Finset.mem_filter]; exact ⟨Finset.mem_univ _, he⟩⟩
      · rcases hi with rfl | hi
        · exact absurd (hij.trans (hlt j hj)) (lt_irrefl _)
        · left
          rw [Finset.mem_filter]
          exact ⟨Finset.mem_univ _, i, hi, j, hj, hij, he⟩
    have hcard : (s.biUnion (fun x => Finset.univ.filter fun n : ZMod r => ev (f x) n = ev (f a) n)).card ≤ s.card := by
      calc _ ≤ ∑ x ∈ s, (Finset.univ.filter fun n : ZMod r => ev (f x) n = ev (f a) n).card :=
            Finset.card_biUnion_le
        _ ≤ ∑ _x ∈ s, 1 := Finset.sum_le_sum fun x hx =>
            agree_card_le_one _ _ (hd x (Finset.mem_insert_of_mem hx) a (Finset.mem_insert_self a s) (hlt x hx))
        _ = s.card := by simp
    rw [Finset.card_insert_of_notMem hnot, choose_two_succ]
    calc (collOn (insert a s) f).card
        ≤ (collOn s f ∪ s.biUnion (fun x => Finset.univ.filter fun n : ZMod r => ev (f x) n = ev (f a) n)).card :=
          Finset.card_le_card hsub
      _ ≤ (collOn s f).card + (s.biUnion (fun x => Finset.univ.filter fun n : ZMod r => ev (f x) n = ev (f a) n)).card :=
          Finset.card_union_le _ _
      _ ≤ s.card.choose 2 + s.card := Nat.add_le_add (ih hd') hcard

end Affine


/-! ### The two-party comparison-only generic-group model -/

section Model

variable {r : ℕ} [hr : Fact r.Prime]

/-- The four kinds of actions: a local query of Alice / Bob, or a transmission of one label-word. -/
inductive Kind
  | qA | qB | sendAB | sendBA
  deriving DecidableEq

/-- One action: the kind, the (affine) form produced by a local query, or the source index of a sent word. -/
structure Act (r : ℕ) where
  kind : Kind
  form : ZMod r × ZMod r
  src : ℕ

/-- Budgets: `TA`, `TB` local queries, `C` transmitted label-words (in either direction). -/
structure Budget where
  TA : ℕ
  TB : ℕ
  C : ℕ

/-- Joint state: the forms of all labels created so far (index = creation order), the two local memories
(sets of label indices), and the budget counters. Forms `0` and `1` are `P` (value `1`) and `Q` (value `n`),
known to both parties. -/
structure St (r : ℕ) where
  forms : ℕ → ZMod r × ZMod r
  len : ℕ
  memA : Finset ℕ
  memB : Finset ℕ
  usedA : ℕ
  usedB : ℕ
  sentAB : ℕ
  sentBA : ℕ

def initSt (r : ℕ) : St r :=
  { forms := fun i => if i = 0 then (1, 0) else (0, 1), len := 2, memA := {0, 1}, memB := {0, 1},
    usedA := 0, usedB := 0, sentAB := 0, sentBA := 0 }

/-- Deterministic effect of an action on the state (independent of the secret); actions exceeding a budget
or sending a label that is not in the sender's memory are no-ops. -/
def stepSt (bud : Budget) (s : St r) (a : Act r) : St r :=
  match a.kind with
  | Kind.qA =>
    if s.usedA < bud.TA then
      { s with forms := Function.update s.forms s.len a.form, len := s.len + 1,
               memA := insert s.len s.memA, usedA := s.usedA + 1 }
    else s
  | Kind.qB =>
    if s.usedB < bud.TB then
      { s with forms := Function.update s.forms s.len a.form, len := s.len + 1,
               memB := insert s.len s.memB, usedB := s.usedB + 1 }
    else s
  | Kind.sendAB =>
    if a.src ∈ s.memA ∧ s.sentAB + s.sentBA < bud.C then
      { s with memB := insert a.src s.memB, sentAB := s.sentAB + 1 }
    else s
  | Kind.sendBA =>
    if a.src ∈ s.memB ∧ s.sentAB + s.sentBA < bud.C then
      { s with memA := insert a.src s.memA, sentBA := s.sentBA + 1 }
    else s

/-- The comparison result revealed by an action: the indices of the *receiving* memory whose label equals
the new (or received) label. Nothing else is revealed: labels that never share a memory are never compared. -/
def reveal (bud : Budget) (n : ZMod r) (s : St r) (a : Act r) : Finset ℕ :=
  match a.kind with
  | Kind.qA =>
    if s.usedA < bud.TA then s.memA.filter (fun j => ev (s.forms j) n = ev a.form n) else ∅
  | Kind.qB =>
    if s.usedB < bud.TB then s.memB.filter (fun j => ev (s.forms j) n = ev a.form n) else ∅
  | Kind.sendAB =>
    if a.src ∈ s.memA ∧ s.sentAB + s.sentBA < bud.C then
      s.memB.filter (fun j => j ≠ a.src ∧ ev (s.forms j) n = ev (s.forms a.src) n)
    else ∅
  | Kind.sendBA =>
    if a.src ∈ s.memB ∧ s.sentAB + s.sentBA < bud.C then
      s.memA.filter (fun j => j ≠ a.src ∧ ev (s.forms j) n = ev (s.forms a.src) n)
    else ∅

/-- A deterministic adaptive protocol: the next action and the final guess are arbitrary functions of the
history of all revealed comparison sets (so side information about local transcripts is free; only label-words
are charged to `C`). -/
structure Strat (r : ℕ) where
  act : List (Finset ℕ) → Act r
  guess : List (Finset ℕ) → ZMod r

/-- Execution against the secret `n`; history is stored most recent first. -/
def run (bud : Budget) (S : Strat r) (n : ZMod r) : ℕ → St r × List (Finset ℕ)
  | 0 => (initSt r, [])
  | t + 1 =>
    let p := run bud S n t
    (stepSt bud p.1 (S.act p.2), reveal bud n p.1 (S.act p.2) :: p.2)

/-- Reference execution: all comparisons are negative. -/
def refRun (bud : Budget) (S : Strat r) : ℕ → St r × List (Finset ℕ)
  | 0 => (initSt r, [])
  | t + 1 =>
    let p := refRun bud S t
    (stepSt bud p.1 (S.act p.2), ∅ :: p.2)

/-- Well-formedness / budget invariant. -/
def Wf (bud : Budget) (s : St r) : Prop :=
  (∀ i ∈ s.memA, i < s.len) ∧ (∀ i ∈ s.memB, i < s.len) ∧
  s.usedA ≤ bud.TA ∧ s.usedB ≤ bud.TB ∧ s.sentAB + s.sentBA ≤ bud.C ∧
  s.memA.card ≤ 2 + s.usedA + s.sentBA ∧ s.memB.card ≤ 2 + s.usedB + s.sentAB

theorem wf_init (bud : Budget) : Wf bud (initSt r) := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;> simp [initSt]

theorem wf_step (bud : Budget) (s : St r) (a : Act r) (h : Wf bud s) : Wf bud (stepSt bud s a) := by
  obtain ⟨hA, hB, hUA, hUB, hC, cA, cB⟩ := h
  unfold stepSt
  rcases hk : a.kind with _ | _ | _ | _ <;> simp only [hk]
  · split_ifs with hc
    · refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
      · intro i hi
        rw [Finset.mem_insert] at hi
        rcases hi with rfl | hi
        · simp
        · exact Nat.lt_succ_of_lt (hA i hi)
      · intro i hi; exact Nat.lt_succ_of_lt (hB i hi)
      · simp; omega
      · simpa using hUB
      · simpa using hC
      · calc (insert s.len s.memA).card ≤ s.memA.card + 1 := Finset.card_insert_le _ _
          _ ≤ _ := by simp; omega
      · simpa using cB
    · exact ⟨hA, hB, hUA, hUB, hC, cA, cB⟩
  · split_ifs with hc
    · refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
      · intro i hi; exact Nat.lt_succ_of_lt (hA i hi)
      · intro i hi
        rw [Finset.mem_insert] at hi
        rcases hi with rfl | hi
        · simp
        · exact Nat.lt_succ_of_lt (hB i hi)
      · simpa using hUA
      · simp; omega
      · simpa using hC
      · simpa using cA
      · calc (insert s.len s.memB).card ≤ s.memB.card + 1 := Finset.card_insert_le _ _
          _ ≤ _ := by simp; omega
    · exact ⟨hA, hB, hUA, hUB, hC, cA, cB⟩
  · split_ifs with hc
    · refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
      · simpa using hA
      · intro i hi
        rw [Finset.mem_insert] at hi
        rcases hi with rfl | hi
        · exact hA _ hc.1
        · exact hB i hi
      · simpa using hUA
      · simpa using hUB
      · simp; omega
      · simpa using cA
      · calc (insert a.src s.memB).card ≤ s.memB.card + 1 := Finset.card_insert_le _ _
          _ ≤ _ := by simp; omega
    · exact ⟨hA, hB, hUA, hUB, hC, cA, cB⟩
  · split_ifs with hc
    · refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
      · intro i hi
        rw [Finset.mem_insert] at hi
        rcases hi with rfl | hi
        · exact hB _ hc.1
        · exact hA i hi
      · simpa using hB
      · simpa using hUA
      · simpa using hUB
      · simp; omega
      · calc (insert a.src s.memA).card ≤ s.memA.card + 1 := Finset.card_insert_le _ _
          _ ≤ _ := by simp; omega
      · simpa using cB
    · exact ⟨hA, hB, hUA, hUB, hC, cA, cB⟩

end Model


/-! ### Monotonicity, stability and the reference execution -/

section Ref

variable {r : ℕ} [hr : Fact r.Prime]

theorem stepSt_forms_stable (bud : Budget) (s : St r) (a : Act r) (i : ℕ) (hi : i < s.len) :
    (stepSt bud s a).forms i = s.forms i := by
  unfold stepSt
  rcases hk : a.kind with _ | _ | _ | _ <;> simp only [hk] <;> split_ifs <;>
    simp [Function.update_of_ne (Nat.ne_of_lt hi)]

theorem stepSt_len_mono (bud : Budget) (s : St r) (a : Act r) : s.len ≤ (stepSt bud s a).len := by
  unfold stepSt
  rcases hk : a.kind with _ | _ | _ | _ <;> simp only [hk] <;> split_ifs <;> simp

theorem stepSt_memA_mono (bud : Budget) (s : St r) (a : Act r) : s.memA ⊆ (stepSt bud s a).memA := by
  unfold stepSt
  rcases hk : a.kind with _ | _ | _ | _ <;> simp only [hk] <;> split_ifs <;>
    simp [Finset.subset_insert]

theorem stepSt_memB_mono (bud : Budget) (s : St r) (a : Act r) : s.memB ⊆ (stepSt bud s a).memB := by
  unfold stepSt
  rcases hk : a.kind with _ | _ | _ | _ <;> simp only [hk] <;> split_ifs <;>
    simp [Finset.subset_insert]

theorem refRun_hist (bud : Budget) (S : Strat r) (t : ℕ) :
    (refRun bud S t).2 = List.replicate t ∅ := by
  induction t with
  | zero => rfl
  | succ t ih => simp only [refRun, ih, List.replicate_succ]

theorem refRun_wf (bud : Budget) (S : Strat r) (t : ℕ) : Wf bud (refRun bud S t).1 := by
  induction t with
  | zero => exact wf_init bud
  | succ t ih => exact wf_step bud _ _ ih

theorem run_wf (bud : Budget) (S : Strat r) (n : ZMod r) (t : ℕ) : Wf bud (run bud S n t).1 := by
  induction t with
  | zero => exact wf_init bud
  | succ t ih => exact wf_step bud _ _ ih

theorem refRun_len_mono (bud : Budget) (S : Strat r) {t u : ℕ} (h : t ≤ u) :
    (refRun bud S t).1.len ≤ (refRun bud S u).1.len := by
  induction u, h using Nat.le_induction with
  | base => exact le_rfl
  | succ u _ ih => exact ih.trans (stepSt_len_mono bud _ _)

theorem refRun_stable (bud : Budget) (S : Strat r) {t u : ℕ} (h : t ≤ u) :
    ∀ i < (refRun bud S t).1.len, (refRun bud S u).1.forms i = (refRun bud S t).1.forms i := by
  induction u, h using Nat.le_induction with
  | base => intro i _; rfl
  | succ u hu ih =>
    intro i hi
    have h1 : i < (refRun bud S u).1.len := lt_of_lt_of_le hi (refRun_len_mono bud S hu)
    exact (stepSt_forms_stable bud _ _ i h1).trans (ih i hi)

theorem refRun_memA_mono (bud : Budget) (S : Strat r) {t u : ℕ} (h : t ≤ u) :
    (refRun bud S t).1.memA ⊆ (refRun bud S u).1.memA := by
  induction u, h using Nat.le_induction with
  | base => exact Finset.Subset.refl _
  | succ u _ ih => exact ih.trans (stepSt_memA_mono bud _ _)

theorem refRun_memB_mono (bud : Budget) (S : Strat r) {t u : ℕ} (h : t ≤ u) :
    (refRun bud S t).1.memB ⊆ (refRun bud S u).1.memB := by
  induction u, h using Nat.le_induction with
  | base => exact Finset.Subset.refl _
  | succ u _ ih => exact ih.trans (stepSt_memB_mono bud _ _)

/-- Secrets at which two labels that share a memory in the reference run coincide. -/
noncomputable def coll (bud : Budget) (S : Strat r) (N : ℕ) : Finset (ZMod r) :=
  collOn (refRun bud S N).1.memA (refRun bud S N).1.forms ∪ collOn (refRun bud S N).1.memB (refRun bud S N).1.forms

theorem not_coll (bud : Budget) (S : Strat r) (N : ℕ) (n : ZMod r) (hn : n ∉ coll bud S N) :
    (∀ i ∈ (refRun bud S N).1.memA, ∀ j ∈ (refRun bud S N).1.memA, i < j →
        ev ((refRun bud S N).1.forms i) n ≠ ev ((refRun bud S N).1.forms j) n) ∧
    (∀ i ∈ (refRun bud S N).1.memB, ∀ j ∈ (refRun bud S N).1.memB, i < j →
        ev ((refRun bud S N).1.forms i) n ≠ ev ((refRun bud S N).1.forms j) n) := by
  classical
  unfold coll collOn at hn
  rw [Finset.mem_union, not_or] at hn
  constructor
  · intro i hi j hj hij he
    apply hn.1
    rw [Finset.mem_filter]
    exact ⟨Finset.mem_univ _, i, hi, j, hj, hij, he⟩
  · intro i hi j hj hij he
    apply hn.2
    rw [Finset.mem_filter]
    exact ⟨Finset.mem_univ _, i, hi, j, hj, hij, he⟩

/-- Outside the collision set every comparison of the reference execution is negative. -/
theorem reveal_ref_empty (bud : Budget) (S : Strat r) (N : ℕ) (n : ZMod r) (hn : n ∉ coll bud S N)
    (t : ℕ) (ht : t < N) :
    reveal bud n (refRun bud S t).1 (S.act (refRun bud S t).2) = ∅ := by
  classical
  obtain ⟨nA, nB⟩ := not_coll bud S N n hn
  have hwf := refRun_wf bud S t
  have htN : t ≤ N := ht.le
  have ht1 : t + 1 ≤ N := ht
  set s := (refRun bud S t).1 with hs
  set a := S.act (refRun bud S t).2 with ha
  have hstep : (refRun bud S (t + 1)).1 = stepSt bud s a := rfl
  -- stability of the forms of `s` inside the final state
  have hstab : ∀ i < s.len, (refRun bud S N).1.forms i = s.forms i := fun i hi => refRun_stable bud S htN i hi
  unfold reveal
  rcases hk : a.kind with _ | _ | _ | _ <;> simp only [hk]
  · -- qA
    split_ifs with hc
    · ext j
      simp only [Finset.mem_filter, Finset.notMem_empty, iff_false, not_and]
      intro hj he
      have hjl : j < s.len := hwf.1 j hj
      have hnew : s.len ∈ (refRun bud S (t + 1)).1.memA := by
        rw [hstep]; simp [stepSt, hk, hc]
      have hnewF : s.len ∈ (refRun bud S N).1.memA := refRun_memA_mono bud S ht1 hnew
      have hjF : j ∈ (refRun bud S N).1.memA := refRun_memA_mono bud S htN hj
      have hf1 : (refRun bud S N).1.forms s.len = a.form := by
        have h1 : s.len < (refRun bud S (t + 1)).1.len := by rw [hstep]; simp [stepSt, hk, hc]
        rw [refRun_stable bud S ht1 s.len h1, hstep]; simp [stepSt, hk, hc]
      exact nA j hjF s.len hnewF hjl (by rw [hstab j hjl, hf1]; exact he) |>.elim
    · rfl
  · -- qB
    split_ifs with hc
    · ext j
      simp only [Finset.mem_filter, Finset.notMem_empty, iff_false, not_and]
      intro hj he
      have hjl : j < s.len := hwf.2.1 j hj
      have hnew : s.len ∈ (refRun bud S (t + 1)).1.memB := by
        rw [hstep]; simp [stepSt, hk, hc]
      have hnewF : s.len ∈ (refRun bud S N).1.memB := refRun_memB_mono bud S ht1 hnew
      have hjF : j ∈ (refRun bud S N).1.memB := refRun_memB_mono bud S htN hj
      have hf1 : (refRun bud S N).1.forms s.len = a.form := by
        have h1 : s.len < (refRun bud S (t + 1)).1.len := by rw [hstep]; simp [stepSt, hk, hc]
        rw [refRun_stable bud S ht1 s.len h1, hstep]; simp [stepSt, hk, hc]
      exact nB j hjF s.len hnewF hjl (by rw [hstab j hjl, hf1]; exact he) |>.elim
    · rfl
  · -- sendAB : Alice's label `a.src` is copied into Bob's memory
    split_ifs with hc
    · ext j
      simp only [Finset.mem_filter, Finset.notMem_empty, iff_false, not_and]
      intro hj hne he
      have hjl : j < s.len := hwf.2.1 j hj
      have hsl : a.src < s.len := hwf.1 a.src hc.1
      have hnew : a.src ∈ (refRun bud S (t + 1)).1.memB := by
        rw [hstep]; simp [stepSt, hk, hc]
      have hnewF : a.src ∈ (refRun bud S N).1.memB := refRun_memB_mono bud S ht1 hnew
      have hjF : j ∈ (refRun bud S N).1.memB := refRun_memB_mono bud S htN hj
      rcases lt_or_gt_of_ne hne with hlt | hgt
      · exact nB j hjF a.src hnewF hlt (by rw [hstab j hjl, hstab a.src hsl]; exact he)
      · exact nB a.src hnewF j hjF hgt (by rw [hstab j hjl, hstab a.src hsl]; exact he.symm)
    · rfl
  · -- sendBA
    split_ifs with hc
    · ext j
      simp only [Finset.mem_filter, Finset.notMem_empty, iff_false, not_and]
      intro hj hne he
      have hjl : j < s.len := hwf.1 j hj
      have hsl : a.src < s.len := hwf.2.1 a.src hc.1
      have hnew : a.src ∈ (refRun bud S (t + 1)).1.memA := by
        rw [hstep]; simp [stepSt, hk, hc]
      have hnewF : a.src ∈ (refRun bud S N).1.memA := refRun_memA_mono bud S ht1 hnew
      have hjF : j ∈ (refRun bud S N).1.memA := refRun_memA_mono bud S htN hj
      rcases lt_or_gt_of_ne hne with hlt | hgt
      · exact nA j hjF a.src hnewF hlt (by rw [hstab j hjl, hstab a.src hsl]; exact he)
      · exact nA a.src hnewF j hjF hgt (by rw [hstab j hjl, hstab a.src hsl]; exact he.symm)
    · rfl

/-- Outside the collision set the real execution coincides with the reference execution. -/
theorem run_eq_ref (bud : Budget) (S : Strat r) (N : ℕ) (n : ZMod r) (hn : n ∉ coll bud S N) :
    ∀ t ≤ N, run bud S n t = refRun bud S t := by
  intro t
  induction t with
  | zero => intro _; rfl
  | succ t ih =>
    intro ht
    have h1 := ih (Nat.le_of_succ_le ht)
    have h2 := reveal_ref_empty bud S N n hn t ht
    simp only [run, refRun, h1]
    rw [h2]

/-- Solved secrets are the collision set plus one fixed guess. -/
theorem solved_subset (bud : Budget) (S : Strat r) (N : ℕ) :
    (Finset.univ.filter fun n : ZMod r => S.guess (run bud S n N).2 = n) ⊆
      coll bud S N ∪ {S.guess (List.replicate N ∅)} := by
  intro n hn
  rw [Finset.mem_filter] at hn
  by_cases hc : n ∈ coll bud S N
  · exact Finset.mem_union_left _ hc
  · apply Finset.mem_union_right
    have := run_eq_ref bud S N n hc N le_rfl
    rw [this, refRun_hist] at hn
    rw [Finset.mem_singleton]
    exact hn.2.symm

end Ref


/-! ### Explicit bounds `K(T_A, T_B, C)`, isolation at `C = 0`, ε-tradeoff, capacity per word -/

section Bounds

variable {r : ℕ} [hr : Fact r.Prime]

/-- `2 C(m,2) + m = m²`. -/
theorem two_mul_choose_two (m : ℕ) : 2 * m.choose 2 + m = m * m := by
  induction m with
  | zero => simp
  | succ m ih => rw [choose_two_succ]; nlinarith

theorem two_mul_choose_two_le (m : ℕ) : 2 * m.choose 2 ≤ m * m := by
  have := two_mul_choose_two m; omega

/-- Exact capacity identity: `C` more words into a memory of size `α` add `C α + C(C,2)` comparable pairs. -/
theorem capacity_gain (α C : ℕ) : (α + C).choose 2 = α.choose 2 + C * α + C.choose 2 := by
  induction C with
  | zero => simp
  | succ C ih =>
    rw [← add_assoc, choose_two_succ, choose_two_succ C, ih]
    ring

/-- Reference-run nonredundancy: labels sharing a memory are pairwise distinct forms. -/
def RefDistinct (bud : Budget) (S : Strat r) (N : ℕ) : Prop :=
  (∀ i ∈ (refRun bud S N).1.memA, ∀ j ∈ (refRun bud S N).1.memA, i < j →
      (refRun bud S N).1.forms i ≠ (refRun bud S N).1.forms j) ∧
  (∀ i ∈ (refRun bud S N).1.memB, ∀ j ∈ (refRun bud S N).1.memB, i < j →
      (refRun bud S N).1.forms i ≠ (refRun bud S N).1.forms j)

/-- **Master bound.** The number of recovered secrets is at most one fixed guess plus the number of
comparable pairs `C(|M_A|, 2) + C(|M_B|, 2)` of the two final reference memories. -/
theorem solved_card_le_memories (bud : Budget) (S : Strat r) (N : ℕ) (hd : RefDistinct bud S N) :
    (Finset.univ.filter fun n : ZMod r => S.guess (run bud S n N).2 = n).card ≤
      1 + (refRun bud S N).1.memA.card.choose 2 + (refRun bud S N).1.memB.card.choose 2 := by
  have h1 := Finset.card_le_card (solved_subset bud S N)
  have h2 := Finset.card_union_le (coll bud S N) {S.guess (List.replicate N ∅)}
  have h3 : (coll bud S N).card ≤ (collOn (refRun bud S N).1.memA (refRun bud S N).1.forms).card +
      (collOn (refRun bud S N).1.memB (refRun bud S N).1.forms).card := Finset.card_union_le _ _
  have h4 := collOn_card_le _ _ hd.1
  have h5 := collOn_card_le _ _ hd.2
  simp only [Finset.card_singleton] at h2
  omega

theorem memA_card_le (bud : Budget) (S : Strat r) (N : ℕ) :
    (refRun bud S N).1.memA.card ≤ 2 + bud.TA + bud.C := by
  obtain ⟨_, _, h1, _, h3, h6, _⟩ := refRun_wf bud S N
  omega

theorem memB_card_le (bud : Budget) (S : Strat r) (N : ℕ) :
    (refRun bud S N).1.memB.card ≤ 2 + bud.TB + bud.C := by
  obtain ⟨_, _, _, h2, h3, _, h7⟩ := refRun_wf bud S N
  omega

theorem mem_card_sum_le (bud : Budget) (S : Strat r) (N : ℕ) :
    (refRun bud S N).1.memA.card + (refRun bud S N).1.memB.card ≤ 4 + bud.TA + bud.TB + bud.C := by
  obtain ⟨_, _, h1, h2, h3, h6, h7⟩ := refRun_wf bud S N
  omega

/-- Crude explicit bound: both memories may receive all `C` words. -/
def Kcrude (TA TB C : ℕ) : ℕ := 1 + (TA + 2 + C).choose 2 + (TB + 2 + C).choose 2

/-- Isolated local collision counting (the value at `C = 0`). -/
def Kiso (TA TB : ℕ) : ℕ := 1 + (TA + 2).choose 2 + (TB + 2).choose 2

theorem solved_card_le_crude (bud : Budget) (S : Strat r) (N : ℕ) (hd : RefDistinct bud S N) :
    (Finset.univ.filter fun n : ZMod r => S.guess (run bud S n N).2 = n).card ≤
      Kcrude bud.TA bud.TB bud.C := by
  have h := solved_card_le_memories bud S N hd
  have hA := Nat.choose_le_choose 2 (memA_card_le bud S N)
  have hB := Nat.choose_le_choose 2 (memB_card_le bud S N)
  unfold Kcrude
  have e1 : 2 + bud.TA + bud.C = bud.TA + 2 + bud.C := by ring
  have e2 : 2 + bud.TB + bud.C = bud.TB + 2 + bud.C := by ring
  rw [e1] at hA; rw [e2] at hB
  omega

/-- With no communication the bound is exactly the isolated local collision count. -/
theorem solved_card_le_isolated (bud : Budget) (S : Strat r) (N : ℕ) (hd : RefDistinct bud S N)
    (hC : bud.C = 0) :
    (Finset.univ.filter fun n : ZMod r => S.guess (run bud S n N).2 = n).card ≤ Kiso bud.TA bud.TB := by
  have h := solved_card_le_crude bud S N hd
  unfold Kcrude at h; unfold Kiso
  rw [hC] at h
  simpa using h

/-- Convexity: `C f(u) ≤ (C - u) f(0) + u f(C)` for `f(x) = C(α + x, 2)`. -/
theorem conv_choose (α u w : ℕ) :
    (u + w) * (α + u).choose 2 ≤ w * α.choose 2 + u * (α + (u + w)).choose 2 := by
  have e1 := two_mul_choose_two (α + u)
  have e2 := two_mul_choose_two α
  have e3 := two_mul_choose_two (α + (u + w))
  have h1 : (2 : ℤ) * ((α + u).choose 2 : ℕ) = ((α : ℤ) + u) ^ 2 - ((α : ℤ) + u) := by
    have : ((2 * (α + u).choose 2 + (α + u) : ℕ) : ℤ) = (((α + u) * (α + u) : ℕ) : ℤ) := by rw [e1]
    push_cast at this; nlinarith
  have h2 : (2 : ℤ) * (α.choose 2 : ℕ) = (α : ℤ) ^ 2 - (α : ℤ) := by
    have : ((2 * α.choose 2 + α : ℕ) : ℤ) = ((α * α : ℕ) : ℤ) := by rw [e2]
    push_cast at this; nlinarith
  have h3 : (2 : ℤ) * ((α + (u + w)).choose 2 : ℕ) = ((α : ℤ) + u + w) ^ 2 - ((α : ℤ) + u + w) := by
    have : ((2 * (α + (u + w)).choose 2 + (α + (u + w)) : ℕ) : ℤ) = (((α + (u + w)) * (α + (u + w)) : ℕ) : ℤ) := by rw [e3]
    push_cast at this; nlinarith
  have key : (2 : ℤ) * (((u + w) * (α + u).choose 2 : ℕ) : ℤ) ≤ 2 * ((w * α.choose 2 + u * (α + (u + w)).choose 2 : ℕ) : ℤ) := by
    push_cast
    have l1 : (2 : ℤ) * (((u : ℤ) + w) * ((α + u).choose 2 : ℕ)) = ((u : ℤ) + w) * (2 * ((α + u).choose 2 : ℕ)) := by ring
    have l2 : (2 : ℤ) * ((w : ℤ) * (α.choose 2 : ℕ) + u * ((α + (u + w)).choose 2 : ℕ)) =
        (w : ℤ) * (2 * (α.choose 2 : ℕ)) + u * (2 * ((α + (u + w)).choose 2 : ℕ)) := by ring
    rw [l1, l2, h1, h2, h3]
    have hu : (0 : ℤ) ≤ u := Nat.cast_nonneg u
    have hw : (0 : ℤ) ≤ w := Nat.cast_nonneg w
    nlinarith [mul_nonneg (mul_nonneg hu hw) (add_nonneg hu hw)]
  have := Int.le_of_mul_le_mul_left (by simpa using key) (by norm_num : (0 : ℤ) < 2)
  exact_mod_cast this

/-- Sharp split bound: for `x ≤ α + u`, `y ≤ β + v`, `u + v ≤ C` the pair count is at most the better vertex. -/
theorem pair_le_vertex (α β C x y u v : ℕ) (hx : x ≤ α + u) (hy : y ≤ β + v) (huv : u + v ≤ C) :
    x.choose 2 + y.choose 2 ≤
      max ((α + C).choose 2 + β.choose 2) (α.choose 2 + (β + C).choose 2) := by
  obtain ⟨w, hw⟩ : ∃ w, C = u + w := ⟨C - u, by omega⟩
  have hvw : v ≤ w := by omega
  have hA := Nat.choose_le_choose 2 hx
  have hB := Nat.choose_le_choose 2 (hy.trans (Nat.add_le_add_left hvw β))
  have c1 := conv_choose α u w
  have c2 := conv_choose β w u
  rw [add_comm w u] at c2
  subst hw
  set E1 := (α + (u + w)).choose 2 + β.choose 2 with hE1
  set E2 := α.choose 2 + (β + (u + w)).choose 2 with hE2
  have m1 : E1 ≤ max E1 E2 := le_max_left _ _
  have m2 : E2 ≤ max E1 E2 := le_max_right _ _
  have hP : (u + w) * ((α + u).choose 2 + (β + w).choose 2) ≤ (u + w) * max E1 E2 := by
    calc (u + w) * ((α + u).choose 2 + (β + w).choose 2)
        = (u + w) * (α + u).choose 2 + (u + w) * (β + w).choose 2 := by ring
      _ ≤ (w * α.choose 2 + u * (α + (u + w)).choose 2) + (u * β.choose 2 + w * (β + (u + w)).choose 2) :=
          Nat.add_le_add c1 c2
      _ = u * E1 + w * E2 := by rw [hE1, hE2]; ring
      _ ≤ u * max E1 E2 + w * max E1 E2 := Nat.add_le_add (Nat.mul_le_mul_left _ m1) (Nat.mul_le_mul_left _ m2)
      _ = (u + w) * max E1 E2 := by ring
  by_cases hz : u + w = 0
  · have hu : u = 0 := by omega
    have hw0 : w = 0 := by omega
    subst hu; subst hw0
    simp only [add_zero] at hA hB ⊢
    exact (Nat.add_le_add hA hB).trans (le_max_left _ _)
  · have := Nat.le_of_mul_le_mul_left hP (Nat.pos_of_ne_zero hz)
    exact (Nat.add_le_add hA hB).trans this

/-- Sharp explicit bound `K(T_A, T_B, C)`: all `C` words go to one party (the better one). -/
def Ksharp (TA TB C : ℕ) : ℕ :=
  1 + max ((TA + 2 + C).choose 2 + (TB + 2).choose 2) ((TA + 2).choose 2 + (TB + 2 + C).choose 2)

theorem solved_card_le_sharp (bud : Budget) (S : Strat r) (N : ℕ) (hd : RefDistinct bud S N) :
    (Finset.univ.filter fun n : ZMod r => S.guess (run bud S n N).2 = n).card ≤
      Ksharp bud.TA bud.TB bud.C := by
  have h := solved_card_le_memories bud S N hd
  obtain ⟨_, _, h1, h2, h3, h6, h7⟩ := refRun_wf bud S N
  have := pair_le_vertex (bud.TA + 2) (bud.TB + 2) bud.C (refRun bud S N).1.memA.card
    (refRun bud S N).1.memB.card (refRun bud S N).1.sentBA (refRun bud S N).1.sentAB (by omega) (by omega) (by omega)
  unfold Ksharp
  omega

theorem sharp_le_crude (TA TB C : ℕ) : Ksharp TA TB C ≤ Kcrude TA TB C := by
  unfold Ksharp Kcrude
  have a1 := Nat.choose_le_choose 2 (show TB + 2 ≤ TB + 2 + C by omega)
  have a2 := Nat.choose_le_choose 2 (show TA + 2 ≤ TA + 2 + C by omega)
  have : max ((TA + 2 + C).choose 2 + (TB + 2).choose 2) ((TA + 2).choose 2 + (TB + 2 + C).choose 2) ≤
      (TA + 2 + C).choose 2 + (TB + 2 + C).choose 2 := max_le (by omega) (by omega)
  omega

theorem sharp_zero (TA TB : ℕ) : Ksharp TA TB 0 = Kiso TA TB := by
  unfold Ksharp Kiso; simp only [add_zero, max_self]; omega

/-- Value of the cross-party capacity: with `C` words the bound exceeds the isolated one by at most
`C (max(T_A, T_B) + 2) + C(C, 2)`, i.e. by the sum of the receiving memory sizes at the moments of reception. -/
theorem sharp_le_iso_add (TA TB C : ℕ) :
    Ksharp TA TB C ≤ Kiso TA TB + C * (max TA TB + 2) + C.choose 2 := by
  unfold Ksharp Kiso
  have g1 := capacity_gain (TA + 2) C
  have g2 := capacity_gain (TB + 2) C
  have hA : C * (TA + 2) ≤ C * (max TA TB + 2) := Nat.mul_le_mul_left _ (by have := le_max_left TA TB; omega)
  have hB : C * (TB + 2) ≤ C * (max TA TB + 2) := Nat.mul_le_mul_left _ (by have := le_max_right TA TB; omega)
  have : max ((TA + 2 + C).choose 2 + (TB + 2).choose 2) ((TA + 2).choose 2 + (TB + 2 + C).choose 2) ≤
      (TA + 2).choose 2 + (TB + 2).choose 2 + C * (max TA TB + 2) + C.choose 2 :=
    max_le (by rw [g1]; omega) (by rw [g2]; omega)
  omega

/-- **Isolation (`C = 0`)**: with no communication the two memories never share a private label, so no
comparison between an Alice-created and a Bob-created label is ever revealed (in any execution). -/
theorem isolation (bud : Budget) (S : Strat r) (n : ZMod r) (hC : bud.C = 0) (t : ℕ) :
    ∀ i ∈ (run bud S n t).1.memA, i ∈ (run bud S n t).1.memB → i < 2 := by
  induction t with
  | zero => intro i hi _; simp [run, initSt] at hi; omega
  | succ t ih =>
    have hwf := run_wf bud S n t
    simp only [run]
    set s := (run bud S n t).1
    set a := S.act (run bud S n t).2
    unfold stepSt
    rcases hk : a.kind with _ | _ | _ | _ <;> simp only [hk]
    · split_ifs with hc
      · intro i hiA hiB
        simp only [Finset.mem_insert] at hiA
        rcases hiA with rfl | hiA
        · exact absurd (hwf.2.1 _ hiB) (lt_irrefl _)
        · exact ih i hiA hiB
      · exact ih
    · split_ifs with hc
      · intro i hiA hiB
        simp only [Finset.mem_insert] at hiB
        rcases hiB with rfl | hiB
        · exact absurd (hwf.1 _ hiA) (lt_irrefl _)
        · exact ih i hiA hiB
      · exact ih
    · split_ifs with hc
      · exfalso; have := hc.2; omega
      · exact ih
    · split_ifs with hc
      · exfalso; have := hc.2; omega
      · exact ih

/-- A comparison is only ever revealed against the receiving party's own memory. -/
theorem reveal_subset_recv (bud : Budget) (n : ZMod r) (s : St r) (a : Act r) :
    ((a.kind = Kind.qA ∨ a.kind = Kind.sendBA) → reveal bud n s a ⊆ s.memA) ∧
    ((a.kind = Kind.qB ∨ a.kind = Kind.sendAB) → reveal bud n s a ⊆ s.memB) := by
  unfold reveal
  rcases hk : a.kind with _ | _ | _ | _ <;> simp only [hk]
  · refine ⟨fun _ => ?_, fun h => by simp at h⟩
    split_ifs
    · exact Finset.filter_subset _ _
    · exact Finset.empty_subset _
  · refine ⟨fun h => by simp at h, fun _ => ?_⟩
    split_ifs
    · exact Finset.filter_subset _ _
    · exact Finset.empty_subset _
  · refine ⟨fun h => by simp at h, fun _ => ?_⟩
    split_ifs
    · exact Finset.filter_subset _ _
    · exact Finset.empty_subset _
  · refine ⟨fun _ => ?_, fun h => by simp at h⟩
    split_ifs
    · exact Finset.filter_subset _ _
    · exact Finset.empty_subset _

/-- Success probability bound as a real number. -/
theorem prob_le_sharp (bud : Budget) (S : Strat r) (N : ℕ) (hd : RefDistinct bud S N) :
    (((Finset.univ.filter fun n : ZMod r => S.guess (run bud S n N).2 = n).card : ℕ) : ℝ) / (r : ℝ) ≤
      (Ksharp bud.TA bud.TB bud.C : ℝ) / (r : ℝ) := by
  have hr_pos : (0 : ℝ) < (r : ℝ) := Nat.cast_pos.mpr hr.out.pos
  rw [div_le_div_iff_of_pos_right hr_pos]
  exact_mod_cast solved_card_le_sharp bud S N hd

/-- **ε-fraction tradeoff.** To recover at least `ε r` secrets the total resource `T_A + T_B + C + 4` must satisfy
`2 (ε r - 1) ≤ (T_A + T_B + C + 4)²`: a communicated word is worth at most one local query. -/
theorem eps_tradeoff (bud : Budget) (S : Strat r) (N : ℕ) (hd : RefDistinct bud S N) (ε : ℝ)
    (hε : ε * (r : ℝ) ≤ ((Finset.univ.filter fun n : ZMod r => S.guess (run bud S n N).2 = n).card : ℝ)) :
    2 * (ε * (r : ℝ) - 1) ≤ ((bud.TA + bud.TB + bud.C + 4 : ℕ) : ℝ) ^ 2 := by
  have h := solved_card_le_sharp bud S N hd
  have h1 : 2 * ((Ksharp bud.TA bud.TB bud.C : ℕ) - 1) ≤ (bud.TA + bud.TB + bud.C + 4) ^ 2 := by
    have hK1 : Ksharp bud.TA bud.TB bud.C - 1 = max ((bud.TA + 2 + bud.C).choose 2 + (bud.TB + 2).choose 2)
        ((bud.TA + 2).choose 2 + (bud.TB + 2 + bud.C).choose 2) := by unfold Ksharp; omega
    rw [hK1]
    have e1 := two_mul_choose_two_le (bud.TA + 2 + bud.C)
    have e2 := two_mul_choose_two_le (bud.TB + 2)
    have e3 := two_mul_choose_two_le (bud.TA + 2)
    have e4 := two_mul_choose_two_le (bud.TB + 2 + bud.C)
    have p1 : (bud.TA + 2 + bud.C) * (bud.TA + 2 + bud.C) + (bud.TB + 2) * (bud.TB + 2) ≤ (bud.TA + bud.TB + bud.C + 4) ^ 2 := by
      nlinarith [Nat.zero_le ((bud.TA + 2 + bud.C) * (bud.TB + 2))]
    have p2 : (bud.TA + 2) * (bud.TA + 2) + (bud.TB + 2 + bud.C) * (bud.TB + 2 + bud.C) ≤ (bud.TA + bud.TB + bud.C + 4) ^ 2 := by
      nlinarith [Nat.zero_le ((bud.TA + 2) * (bud.TB + 2 + bud.C))]
    rcases max_choice ((bud.TA + 2 + bud.C).choose 2 + (bud.TB + 2).choose 2)
      ((bud.TA + 2).choose 2 + (bud.TB + 2 + bud.C).choose 2) with hm | hm <;> rw [hm] <;> omega
  have h2 : (ε * (r : ℝ)) ≤ (Ksharp bud.TA bud.TB bud.C : ℝ) := hε.trans (by exact_mod_cast h)
  have h3 : (2 : ℝ) * ((Ksharp bud.TA bud.TB bud.C : ℝ) - 1) ≤ ((bud.TA + bud.TB + bud.C + 4 : ℕ) : ℝ) ^ 2 := by
    have hK : 1 ≤ Ksharp bud.TA bud.TB bud.C := by unfold Ksharp; omega
    have := h1
    have hc : ((2 * (Ksharp bud.TA bud.TB bud.C - 1) : ℕ) : ℝ) ≤ (((bud.TA + bud.TB + bud.C + 4) ^ 2 : ℕ) : ℝ) := by
      exact_mod_cast h1
    push_cast [Nat.cast_sub hK] at hc
    push_cast
    linarith
  linarith

end Bounds


/-! ### A concrete nontrivial protocol (baby steps at Alice, giant steps at Bob) and small-`r` sanity checks -/

section Concrete

/-- Alice makes the baby-step queries `(i, 0)`, `i = 2 .. T_A + 1` (labels `i·P`), then transmits those `T_A`
label-words to Bob; Bob queries the giants `(-j (T_A+1), 1)`, `j = 1 .. T_B` (labels `n - j (T_A+1)`).
A comparison hit of giant `j` with baby `k` reveals `n = k + j (T_A + 1)`. Non-adaptive in its actions. -/
def protoAct (r TA TB : ℕ) (h : List (Finset ℕ)) : Act r :=
  if h.length < TA then ⟨Kind.qA, (((h.length + 2 : ℕ) : ZMod r), 0), 0⟩
  else if h.length < 2 * TA then ⟨Kind.sendAB, (0, 0), h.length - TA + 2⟩
  else ⟨Kind.qB, (-(((h.length - 2 * TA + 1) * (TA + 1) : ℕ) : ZMod r), 1), 0⟩

/-- Score of Bob's `j`-th giant: `0` if it found no baby step, else `1 + (largest baby index hit)`. -/
def protoScore (TA : ℕ) (h : List (Finset ℕ)) (j : ℕ) : ℕ :=
  (((h.reverse.getD (2 * TA + j) ∅).filter (fun k => k ≠ 1 ∧ k ≤ TA + 1)).sup (fun k => k + 1))

/-- Guess: decode the first giant that hit (index `0` means the label `P`, i.e. the baby step `1`); else `0`. -/
def protoGuess (r TA TB : ℕ) (h : List (Finset ℕ)) : ZMod r :=
  match (List.range TB).find? (fun j => 0 < protoScore TA h j) with
  | none => 0
  | some j => (((if protoScore TA h j = 1 then 1 else protoScore TA h j - 1) + (j + 1) * (TA + 1) : ℕ) : ZMod r)

def proto (r TA TB : ℕ) : Strat r := ⟨protoAct r TA TB, protoGuess r TA TB⟩

/-- Number of secrets recovered after `N` steps. -/
def solvedCount {r : ℕ} [Fact r.Prime] (bud : Budget) (S : Strat r) (N : ℕ) : ℕ :=
  (Finset.univ.filter fun n : ZMod r => S.guess (run bud S n N).2 = n).card

local instance fact7 : Fact (Nat.Prime 7) := ⟨by norm_num⟩
local instance fact11 : Fact (Nat.Prime 11) := ⟨by norm_num⟩
local instance fact31 : Fact (Nat.Prime 31) := ⟨by norm_num⟩

/-- `r = 11`, `T_A = T_B = 2`: with `C = T_A = 2` words the protocol recovers `1 + T_B (T_A+1) = 7` secrets. -/
theorem sanity_r11_comm : solvedCount (r := 11) ⟨2, 2, 2⟩ (proto 11 2 2) 6 = 7 := by decide +kernel
/-- Same protocol with `C = 0`: the cross-party comparisons never happen; only `3` secrets are recovered. -/
theorem sanity_r11_iso : solvedCount (r := 11) ⟨2, 2, 0⟩ (proto 11 2 2) 6 = 3 := by decide +kernel
theorem sanity_r7_comm : solvedCount (r := 7) ⟨1, 2, 1⟩ (proto 7 1 2) 4 = 5 := by decide +kernel
theorem sanity_r7_iso : solvedCount (r := 7) ⟨1, 2, 0⟩ (proto 7 1 2) 4 = 3 := by decide +kernel
/-- `r = 31`, `T_A = 3`, `T_B = 4`: `C = 3` words give `1 + 4·4 = 17` secrets, `C = 0` gives `5`. -/
theorem sanity_r31_comm : solvedCount (r := 31) ⟨3, 4, 3⟩ (proto 31 3 4) 10 = 17 := by decide +kernel
theorem sanity_r31_iso : solvedCount (r := 31) ⟨3, 4, 0⟩ (proto 31 3 4) 10 = 5 := by decide +kernel

/-- The three-word-per-capacity counts of the explicit bounds on these instances. -/
theorem sanity_bounds : Kiso 3 4 = 26 ∧ Ksharp 3 4 0 = 26 ∧ Ksharp 3 4 3 = 47 ∧ Kcrude 3 4 3 = 65 := by
  decide

/-- With `C = 0` the protocol's `5` solved secrets respect `K_iso(3,4) = 26`; with `C = 3` the `17` respect `K_sharp = 47`. -/
theorem sanity_consistent : 5 ≤ Kiso 3 4 ∧ 17 ≤ Ksharp 3 4 3 := by decide

end Concrete

end TwoPartyGGM
