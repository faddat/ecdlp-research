import Mathlib.Data.ZMod.Basic
import Mathlib.Data.Finset.Card
import Mathlib.Data.Nat.Choose.Basic
import Mathlib.Data.Nat.Choose.Sum
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Tactic

/-!
# External-Memory (Block-I/O) Generic-Group Lower Bound for Prime-Order ECDLP

This file formalizes a genuine two-level external-memory (fast memory + disk blocks)
comparison-only (equality-only) generic-group model for the Elliptic Curve Discrete
Logarithm Problem in a prime-order cyclic group `G ≅ ZMod r`.

## Exact Model
- Group order `r` is prime (`Fact (Nat.Prime r)`). The unknown secret is `x : ZMod r`,
  representing the challenge `Q = [x]P`.
- A group label is represented algebraically by its linear form `f = (a, b) : Form r`,
  evaluating to `eval f x = a + b * x` in `ZMod r`. The initial public elements are
  `P = (1, 0)` and `Q = (0, 1)`, so `initFast r = {(1, 0), (0, 1)}`.
- **Two-level memory hierarchy**:
  - `fast : Finset (Form r)` holds the labels currently resident in fast memory,
    constrained by `fast.card ≤ S` (fast-memory capacity of `S` words).
  - `disk : Finset (Finset (Form r))` holds blocks written to external storage,
    each block `blk ∈ disk` constrained by `blk.card ≤ B` (block size of `B` words).
  - External storage capacity is unlimited; data movement is charged per block transfer.
- **Transitions** (`ExtStrat r S B T I fast disk`):
  1. `done guess`: terminate and output scalar `guess : ZMod r` (0 queries, 0 I/Os).
  2. `query f fast'`: produce a new linear form `f` (strictly generalizing binary group
     addition/subtraction on `fast`; see `UsesOnlyFastGroupOps`), compare `f` against all
     resident labels in `fast`, and retain `fast' ⊆ insert f fast` with `fast'.card ≤ S`
     (costs 1 group query, 0 I/Os).
  3. `store blk fast'`: write a block `blk ⊆ fast` (`blk.card ≤ B`) to `disk` and retain
     `fast' ⊆ fast` (costs 0 queries, 1 block I/O).
  4. `load blk fast'`: read a block `blk ∈ disk` into fast memory, compare `blk` against
     all resident labels in `fast`, and retain `fast' ⊆ fast ∪ blk` with `fast'.card ≤ S`
     (costs 0 queries, 1 block I/O).

## Scope and Restrictions
- **Deterministic & Randomized**: Proven first for deterministic adaptive comparison-only
  strategies against uniform `x ∈ ZMod r`, then extended via finite convex averaging
  (Yao's principle) to arbitrary finite randomized strategies.
- **Equality-only restriction**: Labels are opaque; the machine can only test equality of
  labels simultaneously resident in `fast` (no total ordering `<`, no hashing or bit-slicing
  of point encodings). Real-world cache-blocked DP Pollard rho or external-memory sorting
  can exploit concrete bitstring encodings to beat `Ω(ε r / (B S))` I/Os; inside the
  equality-only GGM, `T * S + (I - 1) * B * S ≥ ε * r - 2` is unconditional and tight.
-/

open scoped Classical

namespace BlockIOGGM

/-- Linear form `(a, b)` representing group element `[a + b * x] P`. -/
abbrev Form (r : ℕ) := ZMod r × ZMod r

/-- Evaluate linear form `(a, b)` at secret `x`. -/
def eval {r : ℕ} (f : Form r) (x : ZMod r) : ZMod r :=
  f.1 + f.2 * x

/-- Base point `P = [1]P` and challenge point `Q = [x]P`. -/
def formP (r : ℕ) : Form r := (1, 0)
def formQ (r : ℕ) : Form r := (0, 1)

/-- Initial fast-memory contents `{P, Q}` for ECDLP. -/
def initFast (r : ℕ) : Finset (Form r) := {formP r, formQ r}

lemma formP_ne_formQ (r : ℕ) [Fact (Nat.Prime r)] : formP r ≠ formQ r := by
  intro h
  have h1 : (1 : ZMod r) = 0 := congrArg Prod.fst h
  exact one_ne_zero h1

lemma card_initFast (r : ℕ) [Fact (Nat.Prime r)] : (initFast r).card = 2 := by
  rw [initFast, Finset.card_pair (formP_ne_formQ r)]

/-- Secrets `x` where two distinct forms `f ≠ g` collide. -/
def eqSet {r : ℕ} [NeZero r] (f g : Form r) : Finset (ZMod r) :=
  if f = g then ∅ else Finset.univ.filter (fun x => eval f x = eval g x)

/-- Two distinct linear forms over `ZMod r` (`r` prime) agree on at most one secret. -/
theorem card_eqSet_le_one {r : ℕ} [Fact (Nat.Prime r)] (f g : Form r) :
    (eqSet f g).card ≤ 1 := by
  unfold eqSet
  split_ifs with hfg
  · simp
  · rw [Finset.card_le_one]
    intro x hx y hy
    simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hx hy
    have hdiff : (f.2 - g.2) * (x - y) = 0 := by
      unfold eval at hx hy
      linear_combination hx - hy
    rcases mul_eq_zero.mp hdiff with hb | hxy
    · exfalso
      have hb' : f.2 = g.2 := sub_eq_zero.mp hb
      have ha' : f.1 = g.1 := by
        unfold eval at hx
        rw [hb'] at hx
        exact add_right_cancel hx
      exact hfg (Prod.ext ha' hb')
    · exact sub_eq_zero.mp hxy

/-- Secrets causing a nontrivial collision between a form in `A` and a form in `C`. -/
def crossColl {r : ℕ} [NeZero r] (A C : Finset (Form r)) : Finset (ZMod r) :=
  Finset.univ.filter (fun x => ∃ u ∈ A, ∃ v ∈ C, u ≠ v ∧ eval u x = eval v x)

lemma mem_crossColl {r : ℕ} [NeZero r] {A C : Finset (Form r)} {x : ZMod r} :
    x ∈ crossColl A C ↔ ∃ u ∈ A, ∃ v ∈ C, u ≠ v ∧ eval u x = eval v x := by
  simp [crossColl]

lemma crossColl_comm {r : ℕ} [NeZero r] (A C : Finset (Form r)) :
    crossColl A C = crossColl C A := by
  ext x
  simp only [mem_crossColl]
  constructor
  · rintro ⟨u, hu, v, hv, hne, heq⟩
    exact ⟨v, hv, u, hu, hne.symm, heq.symm⟩
  · rintro ⟨u, hu, v, hv, hne, heq⟩
    exact ⟨v, hv, u, hu, hne.symm, heq.symm⟩

lemma crossColl_mono {r : ℕ} [NeZero r] {A₁ A₂ C₁ C₂ : Finset (Form r)}
    (hA : A₁ ⊆ A₂) (hC : C₁ ⊆ C₂) :
    crossColl A₁ C₁ ⊆ crossColl A₂ C₂ := by
  intro x hx
  rcases mem_crossColl.mp hx with ⟨u, hu, v, hv, hne, heq⟩
  exact mem_crossColl.mpr ⟨u, hA hu, v, hC hv, hne, heq⟩

/-- Comparing one form `f` against `C` catches at most `C.card` secrets. -/
theorem card_crossColl_singleton_le {r : ℕ} [Fact (Nat.Prime r)]
    (f : Form r) (C : Finset (Form r)) :
    (crossColl {f} C).card ≤ C.card := by
  have hsub : crossColl {f} C ⊆ C.biUnion (fun g => eqSet f g) := by
    intro x hx
    rcases mem_crossColl.mp hx with ⟨u, hu, v, hv, hne, heq⟩
    rw [Finset.mem_singleton] at hu
    subst hu
    refine Finset.mem_biUnion.mpr ⟨v, hv, ?_⟩
    simp [eqSet, hne, heq]
  calc
    (crossColl {f} C).card ≤ (C.biUnion (fun g => eqSet f g)).card := Finset.card_le_card hsub
    _ ≤ ∑ g ∈ C, (eqSet f g).card := Finset.card_biUnion_le
    _ ≤ ∑ _g ∈ C, 1 := Finset.sum_le_sum (fun g _ => card_eqSet_le_one f g)
    _ = C.card := by simp

/-- Comparing block `A` against resident set `C` catches at most `A.card * C.card` secrets. -/
theorem card_crossColl_le {r : ℕ} [Fact (Nat.Prime r)]
    (A C : Finset (Form r)) :
    (crossColl A C).card ≤ A.card * C.card := by
  have hsub : crossColl A C ⊆ A.biUnion (fun f => crossColl {f} C) := by
    intro x hx
    rcases mem_crossColl.mp hx with ⟨u, hu, v, hv, hne, heq⟩
    exact Finset.mem_biUnion.mpr ⟨u, hu, mem_crossColl.mpr ⟨u, Finset.mem_singleton_self u, v, hv, hne, heq⟩⟩
  calc
    (crossColl A C).card ≤ (A.biUnion (fun f => crossColl {f} C)).card := Finset.card_le_card hsub
    _ ≤ ∑ f ∈ A, (crossColl {f} C).card := Finset.card_biUnion_le
    _ ≤ ∑ _f ∈ A, C.card := Finset.sum_le_sum (fun f _ => card_crossColl_singleton_le f C)
    _ = A.card * C.card := by simp

/-- Pairwise collisions inside `U` catch at most `U.card.choose 2` secrets (Shoup counting). -/
theorem card_crossColl_self_le {r : ℕ} [Fact (Nat.Prime r)] (U : Finset (Form r)) :
    (crossColl U U).card ≤ U.card.choose 2 := by
  induction U using Finset.induction_on with
  | empty =>
    simp [crossColl]
  | insert a s ha ih =>
    have hsub : crossColl (insert a s) (insert a s) ⊆ crossColl {a} s ∪ crossColl s s := by
      intro x hx
      rcases mem_crossColl.mp hx with ⟨u, hu, v, hv, hne, heq⟩
      rw [Finset.mem_union]
      rcases Finset.mem_insert.mp hu with rfl | hus
      · rcases Finset.mem_insert.mp hv with rfl | hvs
        · exact (hne rfl).elim
        · exact Or.inl (mem_crossColl.mpr ⟨u, Finset.mem_singleton_self u, v, hvs, hne, heq⟩)
      · rcases Finset.mem_insert.mp hv with rfl | hvs
        · exact Or.inl (mem_crossColl.mpr ⟨v, Finset.mem_singleton_self v, u, hus, hne.symm, heq.symm⟩)
        · exact Or.inr (mem_crossColl.mpr ⟨u, hus, v, hvs, hne, heq⟩)
    calc
      (crossColl (insert a s) (insert a s)).card
          ≤ (crossColl {a} s ∪ crossColl s s).card := Finset.card_le_card hsub
      _ ≤ (crossColl {a} s).card + (crossColl s s).card := Finset.card_union_le _ _
      _ ≤ s.card + s.card.choose 2 := Nat.add_le_add (card_crossColl_singleton_le a s) ih
      _ = (s.card + 1).choose 2 := by
          rw [Nat.choose_succ_succ s.card 1, Nat.choose_one_right]
      _ = (insert a s).card.choose 2 := by rw [Finset.card_insert_of_notMem ha]

/-- Initial ECDLP collision `{P = Q}` catches only `x = 1`. -/
theorem card_crossColl_initFast_le (r : ℕ) [Fact (Nat.Prime r)] :
    (crossColl (initFast r) (initFast r)).card ≤ 1 := by
  have h := card_crossColl_self_le (initFast r)
  rw [card_initFast r] at h
  simpa using h

/-- Two-level external-memory adaptive comparison-only generic-group strategy.
    `S`: fast-memory word capacity.
    `B`: disk block size in words.
    `T`: remaining group-query budget.
    `I`: remaining block-I/O transfer budget (reads + writes).
    `fast`: labels currently in fast memory.
    `disk`: blocks currently stored on disk. -/
inductive ExtStrat (r S B : ℕ) :
    ℕ → ℕ → Finset (Form r) → Finset (Finset (Form r)) → Type where
  | done {T I : ℕ} {fast : Finset (Form r)} {disk : Finset (Finset (Form r))}
      (guess : ZMod r) :
      ExtStrat r S B T I fast disk
  | query {T I : ℕ} {fast : Finset (Form r)} {disk : Finset (Finset (Form r))}
      (f : Form r)
      (fast' : Finset (Form r))
      (hsub : fast' ⊆ insert f fast)
      (hcard : fast'.card ≤ S)
      (next : ExtStrat r S B T I fast' disk) :
      ExtStrat r S B (T + 1) I fast disk
  | store {T I : ℕ} {fast : Finset (Form r)} {disk : Finset (Finset (Form r))}
      (blk : Finset (Form r))
      (hblk_sub : blk ⊆ fast)
      (hblk_card : blk.card ≤ B)
      (fast' : Finset (Form r))
      (hfast_sub : fast' ⊆ fast)
      (next : ExtStrat r S B T I fast' (insert blk disk)) :
      ExtStrat r S B T (I + 1) fast disk
  | load {T I : ℕ} {fast : Finset (Form r)} {disk : Finset (Finset (Form r))}
      (blk : Finset (Form r))
      (hblk_mem : blk ∈ disk)
      (fast' : Finset (Form r))
      (hfast_sub : fast' ⊆ fast ∪ blk)
      (hfast_card : fast'.card ≤ S)
      (next : ExtStrat r S B T I fast' disk) :
      ExtStrat r S B T (I + 1) fast disk

/-- Predicate characterizing strategies whose queries use only binary group
    addition/subtraction on fast-memory residents (plus identity `(0, 0)`). -/
def UsesOnlyFastGroupOps {r S B : ℕ} :
    ∀ {T I : ℕ} {fast : Finset (Form r)} {disk : Finset (Finset (Form r))},
      ExtStrat r S B T I fast disk → Prop
  | _, _, _, _, .done _ => True
  | _, _, fast, _, .query f _ _ _ next =>
      (f = (0, 0) ∨ ∃ u ∈ fast, ∃ v ∈ fast,
        f = (u.1 + v.1, u.2 + v.2) ∨ f = (u.1 - v.1, u.2 - v.2)) ∧
      UsesOnlyFastGroupOps next
  | _, _, _, _, .store _ _ _ _ _ next => UsesOnlyFastGroupOps next
  | _, _, _, _, .load _ _ _ _ _ next => UsesOnlyFastGroupOps next

/-- Number of block loads (disk-to-RAM reads) executed along the strategy. -/
def numLoads {r S B : ℕ} :
    ∀ {T I : ℕ} {fast : Finset (Form r)} {disk : Finset (Finset (Form r))},
      ExtStrat r S B T I fast disk → ℕ
  | _, _, _, _, .done _ => 0
  | _, _, _, _, .query _ _ _ _ next => numLoads next
  | _, _, _, _, .store _ _ _ _ _ next => numLoads next
  | _, _, _, _, .load _ _ _ _ _ next => numLoads next + 1

/-- Number of block stores (RAM-to-disk writes) executed along the strategy. -/
def numStores {r S B : ℕ} :
    ∀ {T I : ℕ} {fast : Finset (Form r)} {disk : Finset (Finset (Form r))},
      ExtStrat r S B T I fast disk → ℕ
  | _, _, _, _, .done _ => 0
  | _, _, _, _, .query _ _ _ _ next => numStores next
  | _, _, _, _, .store _ _ _ _ _ next => numStores next + 1
  | _, _, _, _, .load _ _ _ _ _ next => numStores next

theorem numLoads_add_numStores_le {r S B T I : ℕ}
    {fast : Finset (Form r)} {disk : Finset (Finset (Form r))}
    (strat : ExtStrat r S B T I fast disk) :
    numLoads strat + numStores strat ≤ I := by
  induction strat with
  | done _ => simp [numLoads, numStores]
  | query _ _ _ _ _ ih => exact ih
  | store _ _ _ _ _ _ ih =>
    simp only [numLoads, numStores]
    omega
  | load _ _ _ _ _ _ ih =>
    simp only [numLoads, numStores]
    omega

/-- Starting from an empty disk (`disk = ∅`), at least one `store` is required before
    any `load` can occur, so `numLoads strat ≤ I - 1`. -/
theorem numLoads_le_pred_empty_disk {r S B T I : ℕ}
    {fast : Finset (Form r)} (strat : ExtStrat r S B T I fast ∅) :
    numLoads strat ≤ I - 1 := by
  generalize hdisk : (∅ : Finset (Finset (Form r))) = disk at strat
  induction strat with
  | done _ => simp [numLoads]
  | query _ _ _ _ _ ih => exact ih hdisk
  | store _ _ _ _ _ next _ =>
    simp only [numLoads, Nat.add_sub_cancel]
    have h := numLoads_add_numStores_le next
    omega
  | load blk hblk_mem _ _ _ _ _ =>
    subst hdisk
    exact (Finset.notMem_empty blk hblk_mem).elim

/-- Full operational semantics: `execSuccess strat x` holds iff `x` triggers ANY
    nontrivial collision among resident elements at any step (initial `fast`,
    `insert f fast` on `query`, `fast ∪ blk` on `load`), or equals the final `guess`. -/
def execSuccess {r S B : ℕ} [NeZero r] :
    ∀ {T I : ℕ} {fast : Finset (Form r)} {disk : Finset (Finset (Form r))},
      ExtStrat r S B T I fast disk → ZMod r → Prop
  | _, _, fast, _, .done guess, x =>
      x ∈ crossColl fast fast ∨ x = guess
  | _, _, fast, _, .query f _ _ _ next, x =>
      x ∈ crossColl (insert f fast) (insert f fast) ∨ execSuccess next x
  | _, _, fast, _, .store _ _ _ _ _ next, x =>
      x ∈ crossColl fast fast ∨ execSuccess next x
  | _, _, fast, _, .load blk _ _ _ _ next, x =>
      x ∈ crossColl (fast ∪ blk) (fast ∪ blk) ∨ execSuccess next x

/-- Incremental collision-plus-guess set charged per event. -/
def caughtBy {r S B : ℕ} [NeZero r] :
    ∀ {T I : ℕ} {fast : Finset (Form r)} {disk : Finset (Finset (Form r))},
      ExtStrat r S B T I fast disk → Finset (ZMod r)
  | _, _, _, _, .done guess => {guess}
  | _, _, fast, _, .query f _ _ _ next => crossColl {f} fast ∪ caughtBy next
  | _, _, _, _, .store _ _ _ _ _ next => caughtBy next
  | _, _, fast, _, .load blk _ _ _ _ next => crossColl blk fast ∪ caughtBy next

/-- Full set of secrets solved by `strat` starting from `(fast, disk)`. -/
def solvedSet {r S B T I : ℕ} [NeZero r] {fast : Finset (Form r)} {disk : Finset (Finset (Form r))}
    (strat : ExtStrat r S B T I fast disk) : Finset (ZMod r) :=
  crossColl fast fast ∪ caughtBy strat

/-- Equivalence between full operational state-collision detection `execSuccess`
    and the incremental event-charged set `solvedSet` (assuming disk blocks have
    no uncharged internal collisions, which holds automatically for `disk = ∅`). -/
theorem execSuccess_iff_mem_solvedSet {r S B T I : ℕ} [NeZero r]
    {fast : Finset (Form r)} {disk : Finset (Finset (Form r))}
    (strat : ExtStrat r S B T I fast disk) (x : ZMod r)
    (hdisk : ∀ b ∈ disk, x ∉ crossColl b b) :
    execSuccess strat x ↔ x ∈ solvedSet strat := by
  induction strat with
  | @done _ _ fast₀ _ guess =>
    simp [execSuccess, solvedSet, caughtBy, or_comm]
  | @query _ _ fast₀ _ f fast' hsub _ next ih =>
    have hins : x ∈ crossColl (insert f fast₀) (insert f fast₀) ↔
        x ∈ crossColl fast₀ fast₀ ∨ x ∈ crossColl {f} fast₀ := by
      simp only [mem_crossColl]
      constructor
      · rintro ⟨u, hu, v, hv, hne, heq⟩
        rcases Finset.mem_insert.mp hu with rfl | huf
        · rcases Finset.mem_insert.mp hv with rfl | hvf
          · exact (hne rfl).elim
          · exact Or.inr ⟨u, Finset.mem_singleton_self u, v, hvf, hne, heq⟩
        · rcases Finset.mem_insert.mp hv with rfl | hvf
          · exact Or.inr ⟨v, Finset.mem_singleton_self v, u, huf, hne.symm, heq.symm⟩
          · exact Or.inl ⟨u, huf, v, hvf, hne, heq⟩
      · rintro (⟨u, hu, v, hv, hne, heq⟩ | ⟨u, hu, v, hv, hne, heq⟩)
        · exact ⟨u, Finset.mem_insert_of_mem hu, v, Finset.mem_insert_of_mem hv, hne, heq⟩
        · rw [Finset.mem_singleton] at hu
          subst hu
          exact ⟨u, Finset.mem_insert_self u _, v, Finset.mem_insert_of_mem hv, hne, heq⟩
    have hfast' : x ∈ crossColl fast' fast' → x ∈ crossColl (insert f fast₀) (insert f fast₀) :=
      fun hx => crossColl_mono hsub hsub hx
    rw [execSuccess, ih hdisk, solvedSet, solvedSet, caughtBy]
    simp only [Finset.mem_union]
    constructor
    · rintro (h | (h | h))
      · rcases hins.mp h with hf | hsf
        · exact Or.inl hf
        · exact Or.inr (Or.inl hsf)
      · rcases hins.mp (hfast' h) with hf | hsf
        · exact Or.inl hf
        · exact Or.inr (Or.inl hsf)
      · exact Or.inr (Or.inr h)
    · rintro (hf | (hsf | hn))
      · exact Or.inl (hins.mpr (Or.inl hf))
      · exact Or.inl (hins.mpr (Or.inr hsf))
      · exact Or.inr (Or.inr hn)
  | @store _ _ fast₀ disk₀ blk hblk_sub _ fast' hfast_sub next ih =>
    have hfast' : x ∈ crossColl fast' fast' → x ∈ crossColl fast₀ fast₀ :=
      fun hx => crossColl_mono hfast_sub hfast_sub hx
    have hblk' : x ∈ crossColl blk blk → x ∈ crossColl fast₀ fast₀ :=
      fun hx => crossColl_mono hblk_sub hblk_sub hx
    by_cases hxf : x ∈ crossColl fast₀ fast₀
    · simp only [execSuccess, solvedSet, Finset.mem_union]
      exact ⟨fun _ => Or.inl hxf, fun _ => Or.inl hxf⟩
    · have hdisk' : ∀ b ∈ insert blk disk₀, x ∉ crossColl b b := by
        intro b hb
        rcases Finset.mem_insert.mp hb with rfl | hbd
        · exact fun hx => hxf (hblk' hx)
        · exact hdisk b hbd
      rw [execSuccess, ih hdisk', solvedSet, solvedSet, caughtBy]
      simp only [Finset.mem_union]
      constructor
      · rintro (h | (h | h))
        · exact Or.inl h
        · exact Or.inl (hfast' h)
        · exact Or.inr h
      · rintro (h | h)
        · exact Or.inl h
        · exact Or.inr (Or.inr h)
  | @load _ _ fast₀ _ blk hblk_mem fast' hfast_sub _ next ih =>
    have hblk_clean : x ∉ crossColl blk blk := hdisk blk hblk_mem
    have hunion : x ∈ crossColl (fast₀ ∪ blk) (fast₀ ∪ blk) ↔
        x ∈ crossColl fast₀ fast₀ ∨ x ∈ crossColl blk fast₀ := by
      simp only [mem_crossColl]
      constructor
      · rintro ⟨u, hu, v, hv, hne, heq⟩
        rcases Finset.mem_union.mp hu with huf | hub
        · rcases Finset.mem_union.mp hv with hvf | hvb
          · exact Or.inl ⟨u, huf, v, hvf, hne, heq⟩
          · exact Or.inr ⟨v, hvb, u, huf, hne.symm, heq.symm⟩
        · rcases Finset.mem_union.mp hv with hvf | hvb
          · exact Or.inr ⟨u, hub, v, hvf, hne, heq⟩
          · exact (hblk_clean (mem_crossColl.mpr ⟨u, hub, v, hvb, hne, heq⟩)).elim
      · rintro (⟨u, hu, v, hv, hne, heq⟩ | ⟨u, hu, v, hv, hne, heq⟩)
        · exact ⟨u, Finset.mem_union_left blk hu, v, Finset.mem_union_left blk hv, hne, heq⟩
        · exact ⟨u, Finset.mem_union_right fast₀ hu, v, Finset.mem_union_left blk hv, hne, heq⟩
    have hfast' : x ∈ crossColl fast' fast' → x ∈ crossColl (fast₀ ∪ blk) (fast₀ ∪ blk) :=
      fun hx => crossColl_mono hfast_sub hfast_sub hx
    rw [execSuccess, ih hdisk, solvedSet, solvedSet, caughtBy]
    simp only [Finset.mem_union]
    constructor
    · rintro (h | (h | h))
      · rcases hunion.mp h with hf | hbf
        · exact Or.inl hf
        · exact Or.inr (Or.inl hbf)
      · rcases hunion.mp (hfast' h) with hf | hbf
        · exact Or.inl hf
        · exact Or.inr (Or.inl hbf)
      · exact Or.inr (Or.inr h)
    · rintro (hf | (hbf | hn))
      · exact Or.inl (hunion.mpr (Or.inl hf))
      · exact Or.inl (hunion.mpr (Or.inr hbf))
      · exact Or.inr (Or.inr hn)

/-- Operational soundness from an empty initial disk (`disk = ∅`):
    `execSuccess strat x ↔ x ∈ solvedSet strat`. -/
theorem execSuccess_iff_mem_solvedSet_empty {r S B T I : ℕ} [NeZero r]
    {fast : Finset (Form r)} (strat : ExtStrat r S B T I fast ∅) (x : ZMod r) :
    execSuccess strat x ↔ x ∈ solvedSet strat :=
  execSuccess_iff_mem_solvedSet strat x (fun _ h => (Finset.notMem_empty _ h).elim)

/-- Core external-memory counting lemma: every `query` catches `≤ S` secrets,
    every `store` catches `0`, and every `load` catches `≤ B * S` secrets. -/
theorem card_caughtBy_le_blockIO {r S B T I : ℕ} [Fact (Nat.Prime r)]
    {fast : Finset (Form r)} {disk : Finset (Finset (Form r))}
    (strat : ExtStrat r S B T I fast disk)
    (hfast : fast.card ≤ S)
    (hdisk : ∀ blk ∈ disk, blk.card ≤ B) :
    (caughtBy strat).card ≤ 1 + T * S + numLoads strat * (B * S) := by
  induction strat with
  | done guess =>
    simp [caughtBy, numLoads]
  | @query T₀ _ fast₀ _ f fast' _ hcard next ih =>
    simp only [caughtBy, numLoads]
    have h1 : (crossColl {f} fast₀).card ≤ S :=
      le_trans (card_crossColl_singleton_le f fast₀) hfast
    have h2 := ih hcard hdisk
    calc
      (crossColl {f} fast₀ ∪ caughtBy next).card
          ≤ (crossColl {f} fast₀).card + (caughtBy next).card := Finset.card_union_le _ _
      _ ≤ S + (1 + T₀ * S + numLoads next * (B * S)) := Nat.add_le_add h1 h2
      _ = 1 + (T₀ + 1) * S + numLoads next * (B * S) := by ring
  | @store _ _ _ disk₀ blk _ hblk_card fast' hfast_sub next ih =>
    simp only [caughtBy, numLoads]
    have hfast' : fast'.card ≤ S := le_trans (Finset.card_le_card hfast_sub) hfast
    have hdisk' : ∀ b ∈ insert blk disk₀, b.card ≤ B := by
      intro b hb
      rcases Finset.mem_insert.mp hb with rfl | hbd
      · exact hblk_card
      · exact hdisk b hbd
    exact ih hfast' hdisk'
  | @load T₀ _ fast₀ _ blk hblk_mem fast' _ hfast_card next ih =>
    simp only [caughtBy, numLoads]
    have hblk : blk.card ≤ B := hdisk blk hblk_mem
    have h1 : (crossColl blk fast₀).card ≤ B * S :=
      le_trans (card_crossColl_le blk fast₀) (Nat.mul_le_mul hblk hfast)
    have h2 := ih hfast_card hdisk
    calc
      (crossColl blk fast₀ ∪ caughtBy next).card
          ≤ (crossColl blk fast₀).card + (caughtBy next).card := Finset.card_union_le _ _
      _ ≤ B * S + (1 + T₀ * S + numLoads next * (B * S)) := Nat.add_le_add h1 h2
      _ = 1 + T₀ * S + (numLoads next + 1) * (B * S) := by ring

/-- Main Block-I/O Upper Bound (sharp empty-disk form with `I - 1` effective loads):
    For any external-memory ECDLP strategy starting from `initFast r = {P, Q}`
    and empty disk `∅` with `2 ≤ S`, at most `2 + T * S + (I - 1) * B * S` secrets
    out of `r` can be solved. -/
theorem card_solvedSet_le_blockIO_sharp {r S B T I : ℕ} [Fact (Nat.Prime r)]
    (hS : 2 ≤ S) (strat : ExtStrat r S B T I (initFast r) ∅) :
    (solvedSet strat).card ≤ 2 + T * S + (I - 1) * (B * S) := by
  have hfast : (initFast r).card ≤ S := by rw [card_initFast r]; exact hS
  have hdisk : ∀ blk ∈ (∅ : Finset (Finset (Form r))), blk.card ≤ B :=
    fun _ h => (Finset.notMem_empty _ h).elim
  have h1 := card_crossColl_initFast_le r
  have h2 := card_caughtBy_le_blockIO strat hfast hdisk
  have hloads : numLoads strat ≤ I - 1 := numLoads_le_pred_empty_disk strat
  have hmul : numLoads strat * (B * S) ≤ (I - 1) * (B * S) :=
    Nat.mul_le_mul_right (B * S) hloads
  calc
    (solvedSet strat).card
        ≤ (crossColl (initFast r) (initFast r)).card + (caughtBy strat).card :=
          Finset.card_union_le _ _
    _ ≤ 1 + (1 + T * S + numLoads strat * (B * S)) := Nat.add_le_add h1 h2
    _ ≤ 1 + (1 + T * S + (I - 1) * (B * S)) := by omega
    _ = 2 + T * S + (I - 1) * (B * S) := by omega

/-- Relaxed Block-I/O Upper Bound (`I - 1 ≤ I`):
    `(solvedSet strat).card ≤ 2 + T * S + I * B * S`. -/
theorem card_solvedSet_le_blockIO {r S B T I : ℕ} [Fact (Nat.Prime r)]
    (hS : 2 ≤ S) (strat : ExtStrat r S B T I (initFast r) ∅) :
    (solvedSet strat).card ≤ 2 + T * S + I * (B * S) := by
  have h := card_solvedSet_le_blockIO_sharp hS strat
  have hle : (I - 1) * (B * S) ≤ I * (B * S) := Nat.mul_le_mul_right (B * S) (Nat.sub_le I 1)
  omega

/-- All new forms introduced by `query` steps along `strat`. -/
def queryForms {r S B : ℕ} :
    ∀ {T I : ℕ} {fast : Finset (Form r)} {disk : Finset (Finset (Form r))},
      ExtStrat r S B T I fast disk → Finset (Form r)
  | _, _, _, _, .done _ => ∅
  | _, _, _, _, .query f _ _ _ next => insert f (queryForms next)
  | _, _, _, _, .store _ _ _ _ _ next => queryForms next
  | _, _, _, _, .load _ _ _ _ _ next => queryForms next

/-- Final scalar guess emitted at the leaf of `strat`. -/
def leafGuess {r S B : ℕ} :
    ∀ {T I : ℕ} {fast : Finset (Form r)} {disk : Finset (Finset (Form r))},
      ExtStrat r S B T I fast disk → ZMod r
  | _, _, _, _, .done guess => guess
  | _, _, _, _, .query _ _ _ _ next => leafGuess next
  | _, _, _, _, .store _ _ _ _ _ next => leafGuess next
  | _, _, _, _, .load _ _ _ _ _ next => leafGuess next

lemma card_queryForms_le {r S B T I : ℕ}
    {fast : Finset (Form r)} {disk : Finset (Finset (Form r))}
    (strat : ExtStrat r S B T I fast disk) :
    (queryForms strat).card ≤ T := by
  induction strat with
  | done _ => simp [queryForms]
  | query f _ _ _ _ ih =>
    simp only [queryForms]
    exact le_trans (Finset.card_insert_le f _) (Nat.succ_le_succ ih)
  | store _ _ _ _ _ _ ih => exact ih
  | load _ _ _ _ _ _ ih => exact ih

/-- Every secret caught by `strat` is either `leafGuess strat` or a pairwise collision
    within `known ∪ queryForms strat`. -/
lemma caughtBy_subset_known_union {r S B T I : ℕ} [NeZero r]
    {fast : Finset (Form r)} {disk : Finset (Finset (Form r))}
    (strat : ExtStrat r S B T I fast disk)
    (known : Finset (Form r))
    (hfast : fast ⊆ known)
    (hdisk : ∀ blk ∈ disk, blk ⊆ known) :
    caughtBy strat ⊆ {leafGuess strat} ∪ crossColl (known ∪ queryForms strat) (known ∪ queryForms strat) := by
  induction strat generalizing known with
  | done guess =>
    intro x hx
    exact Finset.mem_union_left _ hx
  | @query _ _ fast₀ _ f fast' hsub hcard next ih =>
    intro x hx
    simp only [caughtBy, Finset.mem_union] at hx
    have hU : known ∪ queryForms (ExtStrat.query f fast' hsub hcard next) =
        insert f known ∪ queryForms next := by
      simp only [queryForms]
      ext z
      simp only [Finset.mem_union, Finset.mem_insert]
      tauto
    rw [leafGuess, hU]
    rcases hx with hcoll | hnext
    · refine Finset.mem_union_right _ ?_
      have hf : {f} ⊆ insert f known ∪ queryForms next := by
        intro z hz
        rw [Finset.mem_singleton] at hz
        subst hz
        exact Finset.mem_union_left _ (Finset.mem_insert_self z known)
      have hfk : fast₀ ⊆ insert f known ∪ queryForms next := fun z hz =>
        Finset.mem_union_left _ (Finset.mem_insert_of_mem (hfast hz))
      exact crossColl_mono hf hfk hcoll
    · have hfast' : fast' ⊆ insert f known := fun z hz => by
        rcases Finset.mem_insert.mp (hsub hz) with rfl | hzf
        · exact Finset.mem_insert_self z known
        · exact Finset.mem_insert_of_mem (hfast hzf)
      have hdisk' : ∀ blk ∈ _, blk ⊆ insert f known := fun blk hblk z hz =>
        Finset.mem_insert_of_mem (hdisk blk hblk hz)
      exact ih (insert f known) hfast' hdisk' hnext
  | @store _ _ _ disk₀ blk hblk_sub _ fast' hfast_sub next ih =>
    have hfast' : fast' ⊆ known := Finset.Subset.trans hfast_sub hfast
    have hdisk' : ∀ b ∈ insert blk disk₀, b ⊆ known := by
      intro b hb
      rcases Finset.mem_insert.mp hb with rfl | hbd
      · exact Finset.Subset.trans hblk_sub hfast
      · exact hdisk b hbd
    exact ih known hfast' hdisk'
  | @load _ _ fast₀ _ blk hblk_mem fast' hfast_sub _ next ih =>
    intro x hx
    simp only [caughtBy, Finset.mem_union] at hx
    rcases hx with hcoll | hnext
    · refine Finset.mem_union_right _ ?_
      have hb : blk ⊆ known ∪ queryForms next := fun z hz =>
        Finset.mem_union_left _ (hdisk blk hblk_mem hz)
      have hf : fast₀ ⊆ known ∪ queryForms next := fun z hz =>
        Finset.mem_union_left _ (hfast hz)
      exact crossColl_mono hb hf hcoll
    · have hfast' : fast' ⊆ known := fun z hz => by
        rcases Finset.mem_union.mp (hfast_sub hz) with hzf | hzb
        · exact hfast hzf
        · exact hdisk blk hblk_mem hzb
      exact ih known hfast' hdisk hnext

/-- Query-Only (Shoup) Upper Bound on the same two-level external-memory model
    (holds regardless of `S`, `B`, `I`): `(solvedSet strat).card ≤ 1 + (T + 2).choose 2`. -/
theorem card_solvedSet_le_shoup {r S B T I : ℕ} [Fact (Nat.Prime r)]
    (strat : ExtStrat r S B T I (initFast r) ∅) :
    (solvedSet strat).card ≤ 1 + (T + 2).choose 2 := by
  set U := initFast r ∪ queryForms strat
  have hsub : solvedSet strat ⊆ {leafGuess strat} ∪ crossColl U U := by
    intro x hx
    simp only [solvedSet, Finset.mem_union] at hx
    rcases hx with hinit | hcaught
    · refine Finset.mem_union_right _ ?_
      exact crossColl_mono Finset.subset_union_left Finset.subset_union_left hinit
    · exact caughtBy_subset_known_union strat (initFast r) (Finset.Subset.refl _)
        (fun _ h => (Finset.notMem_empty _ h).elim) hcaught
  have hUcard : U.card ≤ T + 2 := by
    calc
      U.card ≤ (initFast r).card + (queryForms strat).card := Finset.card_union_le _ _
      _ = 2 + (queryForms strat).card := by rw [card_initFast r]
      _ ≤ 2 + T := Nat.add_le_add_left (card_queryForms_le strat) 2
      _ = T + 2 := by omega
  calc
    (solvedSet strat).card
        ≤ ({leafGuess strat} ∪ crossColl U U).card := Finset.card_le_card hsub
    _ ≤ ({leafGuess strat} : Finset (ZMod r)).card + (crossColl U U).card := Finset.card_union_le _ _
    _ = 1 + (crossColl U U).card := by simp
    _ ≤ 1 + U.card.choose 2 := Nat.add_le_add_left (card_crossColl_self_le U) 1
    _ ≤ 1 + (T + 2).choose 2 := Nat.add_le_add_left (Nat.choose_le_choose 2 hUcard) 1

/-- Combined Upper Bound: `K ≤ min (1 + (T + 2).choose 2) (2 + T * S + (I - 1) * B * S)`. -/
theorem card_solvedSet_le_combined {r S B T I : ℕ} [Fact (Nat.Prime r)]
    (hS : 2 ≤ S) (strat : ExtStrat r S B T I (initFast r) ∅) :
    (solvedSet strat).card ≤ min (1 + (T + 2).choose 2) (2 + T * S + (I - 1) * (B * S)) :=
  le_min (card_solvedSet_le_shoup strat) (card_solvedSet_le_blockIO_sharp hS strat)

/-! ## Explicit Lower Bounds on `T`, `I`, and the `I`-vs-`S` Tradeoff -/

lemma two_mul_choose_two (n : ℕ) : 2 * n.choose 2 = n * (n - 1) := by
  induction n with
  | zero => simp
  | succ k ih =>
    rw [Nat.choose_succ_succ k 1, Nat.choose_one_right, Nat.mul_add]
    rw [ih]
    cases k with
    | zero => simp
    | succ m =>
      simp only [Nat.add_sub_cancel]
      ring

/-- Explicit quadratic lower bound on group queries `T` for solving an `ε` fraction of `r` secrets:
    `2 * (ε * r - 1) ≤ (T + 2) * (T + 1)`, independent of `S`, `B`, `I`. -/
theorem query_lower_bound_eps {r S B T I : ℕ} [Fact (Nat.Prime r)]
    {ε : ℝ} (strat : ExtStrat r S B T I (initFast r) ∅)
    (heps : ε * (r : ℝ) ≤ ((solvedSet strat).card : ℝ)) :
    2 * (ε * (r : ℝ) - 1) ≤ ((T : ℝ) + 2) * ((T : ℝ) + 1) := by
  have hshoup : ((solvedSet strat).card : ℝ) ≤ 1 + ((T + 2).choose 2 : ℝ) := by
    exact_mod_cast card_solvedSet_le_shoup strat
  have hch : (2 : ℝ) * ((T + 2).choose 2 : ℝ) = ((T : ℝ) + 2) * ((T : ℝ) + 1) := by
    have hnat : 2 * (T + 2).choose 2 = (T + 2) * (T + 1) := by
      have h := two_mul_choose_two (T + 2)
      have hsub : T + 2 - 1 = T + 1 := by omega
      rwa [hsub] at h
    have hcast : ((2 * (T + 2).choose 2 : ℕ) : ℝ) = (((T + 2) * (T + 1) : ℕ) : ℝ) := by
      exact_mod_cast hnat
    push_cast at hcast
    exact hcast
  linarith

/-- Explicit square-root lower bound on `T`:
    `Real.sqrt (2 * (ε * r - 1)) - 2 ≤ T`. -/
theorem query_sqrt_lower_bound_eps {r S B T I : ℕ} [Fact (Nat.Prime r)]
    {ε : ℝ} (strat : ExtStrat r S B T I (initFast r) ∅)
    (heps : ε * (r : ℝ) ≤ ((solvedSet strat).card : ℝ)) :
    Real.sqrt (2 * (ε * (r : ℝ) - 1)) - 2 ≤ (T : ℝ) := by
  have hq := query_lower_bound_eps strat heps
  have hsq : 2 * (ε * (r : ℝ) - 1) ≤ ((T : ℝ) + 2) ^ 2 := by
    have hT0 : (0 : ℝ) ≤ (T : ℝ) := Nat.cast_nonneg T
    nlinarith
  have hsqrt : Real.sqrt (2 * (ε * (r : ℝ) - 1)) ≤ (T : ℝ) + 2 := by
    calc
      Real.sqrt (2 * (ε * (r : ℝ) - 1)) ≤ Real.sqrt (((T : ℝ) + 2) ^ 2) :=
        Real.sqrt_le_sqrt hsq
      _ = (T : ℝ) + 2 := Real.sqrt_sq (by positivity)
  linarith

/-- Explicit in-memory (`I ≤ 1`, zero disk loads possible) query-memory lower bound:
    `(ε * r - 2) / S ≤ T`. -/
theorem in_memory_query_lower_bound_eps {r S B T I : ℕ} [Fact (Nat.Prime r)]
    {ε : ℝ} (hS : 2 ≤ S) (hI : I ≤ 1)
    (strat : ExtStrat r S B T I (initFast r) ∅)
    (heps : ε * (r : ℝ) ≤ ((solvedSet strat).card : ℝ)) :
    (ε * (r : ℝ) - 2) / (S : ℝ) ≤ (T : ℝ) := by
  have hIO := card_solvedSet_le_blockIO_sharp hS strat
  have hI0 : I - 1 = 0 := by omega
  rw [hI0] at hIO
  simp only [Nat.zero_mul, Nat.add_zero] at hIO
  have hIO_real : ((solvedSet strat).card : ℝ) ≤ 2 + (T : ℝ) * (S : ℝ) := by
    exact_mod_cast hIO
  have hSpos : (0 : ℝ) < (S : ℝ) := by exact_mod_cast (show 0 < S by omega)
  rw [div_le_iff₀ hSpos]
  linarith

/-- Explicit block-I/O lower bound (sharp `I - 1` form):
    `(ε * r - 2 - T * S) / (B * S) ≤ (I - 1 : ℕ)` (and hence `≤ I`). -/
theorem io_lower_bound_eps {r S B T I : ℕ} [Fact (Nat.Prime r)]
    {ε : ℝ} (hS : 2 ≤ S) (hB : 0 < B)
    (strat : ExtStrat r S B T I (initFast r) ∅)
    (heps : ε * (r : ℝ) ≤ ((solvedSet strat).card : ℝ)) :
    (ε * (r : ℝ) - 2 - (T : ℝ) * (S : ℝ)) / ((B : ℝ) * (S : ℝ)) ≤ (I : ℝ) := by
  have hIO : ((solvedSet strat).card : ℝ) ≤ 2 + (T : ℝ) * (S : ℝ) + (I : ℝ) * ((B : ℝ) * (S : ℝ)) := by
    exact_mod_cast card_solvedSet_le_blockIO hS strat
  have hBSpos : (0 : ℝ) < (B : ℝ) * (S : ℝ) := by
    have hBpos : (0 : ℝ) < (B : ℝ) := by exact_mod_cast hB
    have hSpos : (0 : ℝ) < (S : ℝ) := by exact_mod_cast (show 0 < S by omega)
    positivity
  rw [div_le_iff₀ hBSpos]
  linarith

/-- Explicit I/O-versus-S tradeoff in the query-limited regime:
    whenever `T * S ≤ (ε / 2) * r` (e.g. `T = O(√r)` and `S ≪ √r`),
    block transfers must satisfy `I ≥ (ε * r - 4) / (2 * B * S)`. -/
theorem io_vs_memory_tradeoff {r S B T I : ℕ} [Fact (Nat.Prime r)]
    {ε : ℝ} (hS : 2 ≤ S) (hB : 0 < B)
    (strat : ExtStrat r S B T I (initFast r) ∅)
    (heps : ε * (r : ℝ) ≤ ((solvedSet strat).card : ℝ))
    (hTS : (T : ℝ) * (S : ℝ) ≤ (ε / 2) * (r : ℝ)) :
    (ε * (r : ℝ) - 4) / (2 * (B : ℝ) * (S : ℝ)) ≤ (I : ℝ) := by
  have h1 := io_lower_bound_eps hS hB strat heps
  have hBSpos : (0 : ℝ) < (B : ℝ) * (S : ℝ) := by
    have hBpos : (0 : ℝ) < (B : ℝ) := by exact_mod_cast hB
    have hSpos : (0 : ℝ) < (S : ℝ) := by exact_mod_cast (show 0 < S by omega)
    positivity
  have h2 : (ε * (r : ℝ) - 4) / (2 * (B : ℝ) * (S : ℝ)) ≤
      (ε * (r : ℝ) - 2 - (T : ℝ) * (S : ℝ)) / ((B : ℝ) * (S : ℝ)) := by
    rw [div_le_div_iff₀ (by positivity) hBSpos]
    nlinarith
  exact le_trans h2 h1

/-! ## Randomized External-Memory Strategies (Yao Averaging Extension) -/

/-- Expected success probability of a finite randomized external-memory strategy
    over coin space `Ω` with probability weights `w : Ω → ℝ`. -/
noncomputable def randSuccessProb {r S B T I : ℕ} [NeZero r] {Ω : Type*} [Fintype Ω]
    (w : Ω → ℝ) (strats : Ω → ExtStrat r S B T I (initFast r) ∅) : ℝ :=
  ∑ ω : Ω, w ω * (((solvedSet (strats ω)).card : ℝ) / (r : ℝ))

/-- Randomized Block-I/O Upper Bound (convex averaging over finite coins `Ω`). -/
theorem randSuccessProb_le_blockIO {r S B T I : ℕ} [Fact (Nat.Prime r)]
    {Ω : Type*} [Fintype Ω]
    (w : Ω → ℝ) (hw_nonneg : ∀ ω, 0 ≤ w ω) (hw_sum : ∑ ω : Ω, w ω = 1)
    (hS : 2 ≤ S) (strats : Ω → ExtStrat r S B T I (initFast r) ∅) :
    randSuccessProb w strats ≤
      (2 + (T : ℝ) * (S : ℝ) + ((I - 1 : ℕ) : ℝ) * ((B : ℝ) * (S : ℝ))) / (r : ℝ) := by
  unfold randSuccessProb
  have hrpos : (0 : ℝ) ≤ (r : ℝ) := Nat.cast_nonneg r
  calc
    ∑ ω : Ω, w ω * (((solvedSet (strats ω)).card : ℝ) / (r : ℝ))
        ≤ ∑ ω : Ω, w ω * ((2 + (T : ℝ) * (S : ℝ) + ((I - 1 : ℕ) : ℝ) * ((B : ℝ) * (S : ℝ))) / (r : ℝ)) := by
          refine Finset.sum_le_sum (fun ω _ => ?_)
          refine mul_le_mul_of_nonneg_left ?_ (hw_nonneg ω)
          refine div_le_div_of_nonneg_right ?_ hrpos
          exact_mod_cast card_solvedSet_le_blockIO_sharp hS (strats ω)
    _ = (∑ ω : Ω, w ω) * ((2 + (T : ℝ) * (S : ℝ) + ((I - 1 : ℕ) : ℝ) * ((B : ℝ) * (S : ℝ))) / (r : ℝ)) := by
          rw [← Finset.sum_mul]
    _ = (2 + (T : ℝ) * (S : ℝ) + ((I - 1 : ℕ) : ℝ) * ((B : ℝ) * (S : ℝ))) / (r : ℝ) := by
          rw [hw_sum, one_mul]

/-- Randomized Query-Only (Shoup) Upper Bound. -/
theorem randSuccessProb_le_shoup {r S B T I : ℕ} [Fact (Nat.Prime r)]
    {Ω : Type*} [Fintype Ω]
    (w : Ω → ℝ) (hw_nonneg : ∀ ω, 0 ≤ w ω) (hw_sum : ∑ ω : Ω, w ω = 1)
    (strats : Ω → ExtStrat r S B T I (initFast r) ∅) :
    randSuccessProb w strats ≤ (1 + ((T + 2).choose 2 : ℝ)) / (r : ℝ) := by
  unfold randSuccessProb
  have hrpos : (0 : ℝ) ≤ (r : ℝ) := Nat.cast_nonneg r
  calc
    ∑ ω : Ω, w ω * (((solvedSet (strats ω)).card : ℝ) / (r : ℝ))
        ≤ ∑ ω : Ω, w ω * ((1 + ((T + 2).choose 2 : ℝ)) / (r : ℝ)) := by
          refine Finset.sum_le_sum (fun ω _ => ?_)
          refine mul_le_mul_of_nonneg_left ?_ (hw_nonneg ω)
          refine div_le_div_of_nonneg_right ?_ hrpos
          exact_mod_cast card_solvedSet_le_shoup (strats ω)
    _ = (∑ ω : Ω, w ω) * ((1 + ((T + 2).choose 2 : ℝ)) / (r : ℝ)) := by
          rw [← Finset.sum_mul]
    _ = (1 + ((T + 2).choose 2 : ℝ)) / (r : ℝ) := by
          rw [hw_sum, one_mul]

/-- Randomized I/O-versus-S tradeoff: any finite randomized strategy achieving
    success probability `≥ ε` with `T * S ≤ (ε / 2) * r` requires
    `I ≥ (ε * r - 4) / (2 * B * S)`. -/
theorem rand_io_vs_memory_tradeoff {r S B T I : ℕ} [Fact (Nat.Prime r)]
    {Ω : Type*} [Fintype Ω] {ε : ℝ}
    (w : Ω → ℝ) (hw_nonneg : ∀ ω, 0 ≤ w ω) (hw_sum : ∑ ω : Ω, w ω = 1)
    (hS : 2 ≤ S) (hB : 0 < B)
    (strats : Ω → ExtStrat r S B T I (initFast r) ∅)
    (heps : ε ≤ randSuccessProb w strats)
    (hTS : (T : ℝ) * (S : ℝ) ≤ (ε / 2) * (r : ℝ)) :
    (ε * (r : ℝ) - 4) / (2 * (B : ℝ) * (S : ℝ)) ≤ (I : ℝ) := by
  have h1 := le_trans heps (randSuccessProb_le_blockIO w hw_nonneg hw_sum hS strats)
  have hrpos : (0 : ℝ) < (r : ℝ) := by
    exact_mod_cast (Fact.out : Nat.Prime r).pos
  have h2 : ε * (r : ℝ) ≤ 2 + (T : ℝ) * (S : ℝ) + ((I - 1 : ℕ) : ℝ) * ((B : ℝ) * (S : ℝ)) :=
    (le_div_iff₀ hrpos).mp h1
  have hIpred : ((I - 1 : ℕ) : ℝ) ≤ (I : ℝ) := by exact_mod_cast Nat.sub_le I 1
  have hBSpos : (0 : ℝ) < (B : ℝ) * (S : ℝ) := by
    have hBpos : (0 : ℝ) < (B : ℝ) := by exact_mod_cast hB
    have hSpos : (0 : ℝ) < (S : ℝ) := by exact_mod_cast (show 0 < S by omega)
    positivity
  have h3 : ((I - 1 : ℕ) : ℝ) * ((B : ℝ) * (S : ℝ)) ≤ (I : ℝ) * ((B : ℝ) * (S : ℝ)) :=
    mul_le_mul_of_nonneg_right hIpred (le_of_lt hBSpos)
  rw [div_le_iff₀ (by positivity)]
  nlinarith

/-! ## Concrete Nontrivial Two-Level Strategies & Small-`r` Sanity Checks -/

instance : Fact (Nat.Prime 5) := ⟨by decide⟩
instance : Fact (Nat.Prime 7) := ⟨by decide⟩
instance : Fact (Nat.Prime 11) := ⟨by decide⟩
instance : Fact (Nat.Prime 13) := ⟨by decide⟩

/-- Concrete nontrivial two-level external-memory strategy for `r = 7, S = 2, B = 1, T = 2, I = 2`:
    1. `store` `{Q}` to disk (I/O #1).
    2. `query` `2P = P + P` (detects `x = 2`), evicting `Q` so `fast = {P, 2P}` (size `2 = S`).
    3. `query` `3P = P + 2P`, evicting `P` so `fast = {2P, 3P}` (size `2 = S`).
    4. `load` `{Q}` back from disk (I/O #2) and compare against `{2P, 3P}` (detects `x = 3`!).
    5. `done 4` (leaf guess `x = 4`).
    Solves `{1, 2, 3, 4}` (4 of 7 secrets) using only binary group additions in fast memory! -/
def concreteExtStrat7 : ExtStrat 7 2 1 2 2 (initFast 7) ∅ :=
  ExtStrat.store
    {formQ 7}
    (by intro z hz; rw [Finset.mem_singleton] at hz; subst hz; simp [initFast])
    (by simp)
    (initFast 7)
    (Finset.Subset.refl _)
    (ExtStrat.query
      (2, 0)
      {formP 7, (2, 0)}
      (by intro z hz; simp [initFast] at hz ⊢; tauto)
      (by exact Finset.card_le_two)
      (ExtStrat.query
        (3, 0)
        {(2, 0), (3, 0)}
        (by intro z hz; simp at hz ⊢; tauto)
        (by exact Finset.card_le_two)
        (ExtStrat.load
          {formQ 7}
          (by simp)
          {(3, 0), formQ 7}
          (by intro z hz; simp at hz ⊢; tauto)
          (by exact Finset.card_le_two)
          (ExtStrat.done 4))))

/-- Our concrete `r = 7` external-memory strategy uses ONLY binary group additions on `fast`. -/
theorem concreteExtStrat7_usesOnlyFastGroupOps :
    UsesOnlyFastGroupOps concreteExtStrat7 := by
  refine ⟨Or.inr ⟨formP 7, ?_, formP 7, ?_, Or.inl ?_⟩,
    Or.inr ⟨formP 7, ?_, (2, 0), ?_, Or.inl ?_⟩, trivial⟩
  · simp [initFast]
  · simp [initFast]
  · decide
  · simp
  · simp
  · decide

theorem concreteExtStrat7_counts :
    numStores concreteExtStrat7 = 1 ∧ numLoads concreteExtStrat7 = 1 := by
  decide

/-- The `r = 7` strategy succeeds on `x = 1` (init), `x = 2` (query), `x = 3` (disk load!),
    and `x = 4` (leaf guess). -/
theorem concreteExtStrat7_solves_four :
    (1 : ZMod 7) ∈ solvedSet concreteExtStrat7 ∧
    (2 : ZMod 7) ∈ solvedSet concreteExtStrat7 ∧
    (3 : ZMod 7) ∈ solvedSet concreteExtStrat7 ∧
    (4 : ZMod 7) ∈ solvedSet concreteExtStrat7 := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · refine Finset.mem_union_left _ (mem_crossColl.mpr ⟨formP 7, ?_, formQ 7, ?_, ?_, ?_⟩)
    · simp [initFast]
    · simp [initFast]
    · exact formP_ne_formQ 7
    · decide
  · refine Finset.mem_union_right _ ?_
    simp only [concreteExtStrat7, caughtBy, Finset.mem_union]
    left
    refine mem_crossColl.mpr ⟨(2, 0), Finset.mem_singleton_self _, formQ 7, ?_, ?_, ?_⟩
    · simp [initFast]
    · decide
    · decide
  · refine Finset.mem_union_right _ ?_
    simp only [concreteExtStrat7, caughtBy, Finset.mem_union]
    right; right; left
    refine mem_crossColl.mpr ⟨formQ 7, Finset.mem_singleton_self _, (3, 0), ?_, ?_, ?_⟩
    · simp
    · decide
    · decide
  · refine Finset.mem_union_right _ ?_
    simp only [concreteExtStrat7, caughtBy, Finset.mem_union]
    right; right; right
    simp

/-- Small-`r` sanity check on `concreteExtStrat7`:
    `4 ≤ (solvedSet concreteExtStrat7).card ≤ min (1 + C(4,2)) (2 + 2*2 + 1*1*2) = 7`. -/
theorem concreteExtStrat7_card_bounds :
    4 ≤ (solvedSet concreteExtStrat7).card ∧ (solvedSet concreteExtStrat7).card ≤ 7 := by
  constructor
  · have h4 := concreteExtStrat7_solves_four
    have hsub : ({1, 2, 3, 4} : Finset (ZMod 7)) ⊆ solvedSet concreteExtStrat7 := by
      intro x hx
      simp only [Finset.mem_insert, Finset.mem_singleton] at hx
      rcases hx with rfl | rfl | rfl | rfl
      · exact h4.1
      · exact h4.2.1
      · exact h4.2.2.1
      · exact h4.2.2.2
    have hcard : ({1, 2, 3, 4} : Finset (ZMod 7)).card = 4 := by decide
    calc
      4 = ({1, 2, 3, 4} : Finset (ZMod 7)).card := hcard.symm
      _ ≤ (solvedSet concreteExtStrat7).card := Finset.card_le_card hsub
  · have hcomb := card_solvedSet_le_combined (show 2 ≤ 2 by omega) concreteExtStrat7
    exact le_trans hcomb (by decide)

/-- Small-`r` sanity bound for `r = 5`, `S = 2, B = 1, T = 1, I = 0`:
    any strategy solves at most `min (1 + C(3,2)) (2 + 1*2 + 0) = 4` of 5 secrets. -/
theorem sanity_r5_T1_I0 (strat : ExtStrat 5 2 1 1 0 (initFast 5) ∅) :
    (solvedSet strat).card ≤ 4 := by
  exact le_trans (card_solvedSet_le_combined (show 2 ≤ 2 by omega) strat) (by decide)

/-- Small-`r` sanity bound for `r = 11`, `S = 2, B = 2, T = 2, I = 1`:
    with `I = 1` from empty disk, zero loads are possible, so BlockIO gives `6 < 7 = Shoup`! -/
theorem sanity_r11_T2_I1 (strat : ExtStrat 11 2 2 2 1 (initFast 11) ∅) :
    (solvedSet strat).card ≤ 6 := by
  exact le_trans (card_solvedSet_le_combined (show 2 ≤ 2 by omega) strat) (by decide)

/-- Small-`r` sanity bound for `r = 13`, `S = 2, B = 1, T = 3, I = 2`:
    BlockIO gives `2 + 3*2 + 1*1*2 = 10 < 11 = 1 + C(5,2)` (strictly beats Shoup!). -/
theorem sanity_r13_T3_I2 (strat : ExtStrat 13 2 1 3 2 (initFast 13) ∅) :
    (solvedSet strat).card ≤ 10 := by
  exact le_trans (card_solvedSet_le_combined (show 2 ≤ 2 by omega) strat) (by decide)

end BlockIOGGM
