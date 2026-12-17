import Mathlib

open Polynomial

namespace DegreeBound

noncomputable section

open scoped Classical

variable {K : Type*} [Field K]

/-- One step of a generic algorithm with a multiplication oracle. The labels are numbered from `0`
(label `0` is the constant polynomial `1`, the public generator, label `1` is `X`, the target). A step
combines existing labels: a group sum, a public scalar multiple, or one oracle product (CDH or pairing). -/
inductive Op (K : Type*)
  | add (i j : ℕ)
  | smul (c : K) (i : ℕ)
  | mul (i j : ℕ)

/-- An out-of-range index is read as the generator `1`. -/
def Op.apply (o : Op K) (L : List K[X]) : K[X] :=
  match o with
  | .add i j => L.getD i 1 + L.getD j 1
  | .smul c i => C c * L.getD i 1
  | .mul i j => L.getD i 1 * L.getD j 1

def Op.isMul : Op K → Bool
  | .mul _ _ => true
  | _ => false

/-- A deterministic adaptive algorithm. After each created label it sees the report of which earlier
labels coincide with the new one; the next step and the final guess depend on the reports so far. -/
structure Algo (K : Type*) where
  next : List (List Bool) → Op K
  guess : List (List Bool) → K

/-- Report in the generic run: two labels coincide iff they are the same polynomial. -/
def repGeneric (L : List K[X]) (p : K[X]) : List Bool := L.map (fun q => decide (q = p))

/-- Report at the hidden secret `n`: two labels coincide iff their values at `n` are equal. -/
def repAt (n : K) (L : List K[X]) (p : K[X]) : List Bool :=
  L.map (fun q => decide (q.eval n = p.eval n))

/-- Execution of the algorithm for `s` steps with a given reporting rule: the list of labels created so
far and the list of reports received. -/
def run (A : Algo K) (rep : List K[X] → K[X] → List Bool) : ℕ → List K[X] × List (List Bool)
  | 0 => ([1, X], [])
  | s + 1 =>
    ((run A rep s).1 ++ [(A.next (run A rep s).2).apply (run A rep s).1],
     (run A rep s).2 ++ [rep (run A rep s).1 ((A.next (run A rep s).2).apply (run A rep s).1)])

theorem run_length (A : Algo K) (rep : List K[X] → K[X] → List Bool) (s : ℕ) :
    (run A rep s).1.length = s + 2 := by
  induction s with
  | zero => simp [run]
  | succ s ih => simp [run, ih]

theorem run_prefix (A : Algo K) (rep : List K[X] → K[X] → List Bool) {s t : ℕ} (h : s ≤ t) :
    (run A rep s).1 <+: (run A rep t).1 := by
  induction t, h using Nat.le_induction with
  | base => exact List.prefix_refl _
  | succ t _ ih => exact ih.trans (by simp [run])

/-- Number of oracle products among the first `s` steps of the generic run. -/
def mulCount (A : Algo K) (s : ℕ) : ℕ :=
  ((List.range s).filter (fun j => (A.next (run A repGeneric j).2).isMul)).length

theorem getD_mem_or (L : List K[X]) (i : ℕ) : L.getD i 1 ∈ L ∨ L.getD i 1 = 1 := by
  by_cases h : i < L.length
  · left
    rw [List.getD_eq_getElem _ _ h]
    exact List.getElem_mem h
  · right
    exact List.getD_eq_default _ _ (not_lt.mp h)

/-- Degree growth: sums and scalar multiples keep the degree bound, one oracle product at most doubles it,
so after `k` oracle products every label has degree at most `2^k`. -/
theorem degree_growth (A : Algo K) (s : ℕ) :
    ∀ q ∈ (run A repGeneric s).1, q.natDegree ≤ 2 ^ mulCount A s := by
  induction s with
  | zero =>
    intro q hq
    simp only [run, List.mem_cons, List.not_mem_nil, or_false] at hq
    rcases hq with rfl | rfl <;> simp [mulCount]
  | succ s ih =>
    intro q hq
    have hmc : mulCount A (s + 1) =
        mulCount A s + (if (A.next (run A repGeneric s).2).isMul then 1 else 0) := by
      simp only [mulCount, List.range_succ, List.filter_append]
      by_cases h : (A.next (run A repGeneric s).2).isMul <;> simp [h]
    have hmono : 2 ^ mulCount A s ≤ 2 ^ mulCount A (s + 1) := by
      apply Nat.pow_le_pow_right (by norm_num)
      rw [hmc]; omega
    simp only [run, List.mem_append, List.mem_singleton] at hq
    rcases hq with hq | rfl
    · exact (ih q hq).trans hmono
    · have hget : ∀ i, (((run A repGeneric s).1).getD i 1).natDegree ≤ 2 ^ mulCount A s := by
        intro i
        rcases getD_mem_or (run A repGeneric s).1 i with h | h
        · exact ih _ h
        · rw [h]; simp
      cases hop : A.next (run A repGeneric s).2 with
      | add i j =>
        simp only [Op.apply]
        refine (natDegree_add_le _ _).trans (max_le ?_ ?_)
        · exact (hget i).trans hmono
        · exact (hget j).trans hmono
      | smul c i =>
        simp only [Op.apply]
        exact (natDegree_C_mul_le _ _).trans ((hget i).trans hmono)
      | mul i j =>
        simp only [Op.apply]
        have h1 := natDegree_mul_le (p := ((run A repGeneric s).1).getD i 1)
          (q := ((run A repGeneric s).1).getD j 1)
        have hm : mulCount A (s + 1) = mulCount A s + 1 := by
          rw [hmc]; simp [hop, Op.isMul]
        calc _ ≤ _ := h1
          _ ≤ 2 ^ mulCount A s + 2 ^ mulCount A s := add_le_add (hget i) (hget j)
          _ = 2 ^ mulCount A (s + 1) := by rw [hm, pow_succ]; ring

/-- A secret is good if no two distinct labels of the generic run take the same value at it. -/
def Good (A : Algo K) (t : ℕ) (n : K) : Prop :=
  ∀ q ∈ (run A repGeneric t).1, ∀ p ∈ (run A repGeneric t).1, q.eval n = p.eval n → q = p

theorem run_eq_of_good (A : Algo K) (t : ℕ) (n : K) (hg : Good A t n) :
    ∀ s ≤ t, run A (repAt n) s = run A repGeneric s := by
  intro s
  induction s with
  | zero => intro _; rfl
  | succ s ih =>
    intro hs
    have ih' := ih (Nat.le_of_succ_le hs)
    have hsub : ∀ q ∈ (run A repGeneric (s + 1)).1, q ∈ (run A repGeneric t).1 :=
      fun q hq => (run_prefix A repGeneric hs).subset hq
    have hrep : repAt n (run A repGeneric s).1
        ((A.next (run A repGeneric s).2).apply (run A repGeneric s).1) =
        repGeneric (run A repGeneric s).1
        ((A.next (run A repGeneric s).2).apply (run A repGeneric s).1) := by
      unfold repAt repGeneric
      apply List.map_congr_left
      intro q hq
      have hq' : q ∈ (run A repGeneric t).1 := by
        apply hsub q
        simp only [run]
        exact List.mem_append_left _ hq
      have hp' : (A.next (run A repGeneric s).2).apply (run A repGeneric s).1 ∈
          (run A repGeneric t).1 := by
        apply hsub
        simp only [run]
        exact List.mem_append_right _ (List.mem_singleton_self _)
      rw [decide_eq_decide]
      exact ⟨fun h => hg q hq' _ hp' h, fun h => by rw [h]⟩
    simp only [run, ih', hrep]

/-- Secrets at which two distinct labels of the generic run coincide. -/
def bad (A : Algo K) (t : ℕ) : Finset K :=
  (Finset.range (t + 2)).biUnion fun j => (Finset.range j).biUnion fun i =>
    ((((run A repGeneric t).1.getD i 0) - ((run A repGeneric t).1.getD j 0)).roots.toFinset)

theorem not_good_mem_bad (A : Algo K) (t : ℕ) (n : K) (h : ¬ Good A t n) : n ∈ bad A t := by
  unfold Good at h
  push_neg at h
  obtain ⟨q, hq, p, hp, hev, hne⟩ := h
  have hlen := run_length A repGeneric t
  have key : ∀ x ∈ (run A repGeneric t).1, ∃ i, i < t + 2 ∧ (run A repGeneric t).1.getD i 0 = x := by
    intro x hx
    obtain ⟨i, hi, rfl⟩ := List.mem_iff_getElem.mp hx
    refine ⟨i, by omega, ?_⟩
    rw [List.getD_eq_getElem _ _ hi]
  obtain ⟨i, hi, rfl⟩ := key q hq
  obtain ⟨j, hj, rfl⟩ := key p hp
  have hij : i ≠ j := fun h => hne (by rw [h])
  unfold bad
  simp only [Finset.mem_biUnion, Finset.mem_range, Multiset.mem_toFinset]
  rcases lt_or_gt_of_ne hij with hlt | hgt
  · refine ⟨j, hj, i, hlt, ?_⟩
    rw [mem_roots (sub_ne_zero.mpr hne)]
    simp only [IsRoot.def, eval_sub, hev, sub_self]
  · refine ⟨i, hi, j, hgt, ?_⟩
    rw [mem_roots (sub_ne_zero.mpr (Ne.symm hne))]
    simp only [IsRoot.def, eval_sub, hev, sub_self]

theorem bad_card_le (A : Algo K) (t d : ℕ)
    (hd : ∀ q ∈ (run A repGeneric t).1, q.natDegree ≤ d) :
    (bad A t).card ≤ d * Nat.choose (t + 2) 2 := by
  have hlen := run_length A repGeneric t
  have hmem : ∀ i, i < t + 2 → (run A repGeneric t).1.getD i 0 ∈ (run A repGeneric t).1 := by
    intro i hi
    rw [List.getD_eq_getElem _ _ (by omega)]
    exact List.getElem_mem _
  have hpair : ∀ j, j < t + 2 → ∀ i, i < j →
      ((((run A repGeneric t).1.getD i 0) - ((run A repGeneric t).1.getD j 0)).roots.toFinset).card ≤ d := by
    intro j hj i hij
    refine (Multiset.toFinset_card_le _).trans ((card_roots' _).trans ?_)
    refine (natDegree_sub_le _ _).trans (max_le ?_ ?_)
    · exact hd _ (hmem i (by omega))
    · exact hd _ (hmem j hj)
  unfold bad
  calc _ ≤ ∑ j ∈ Finset.range (t + 2), ((Finset.range j).biUnion fun i =>
        ((((run A repGeneric t).1.getD i 0) - ((run A repGeneric t).1.getD j 0)).roots.toFinset)).card :=
        Finset.card_biUnion_le
    _ ≤ ∑ j ∈ Finset.range (t + 2), j * d := by
        apply Finset.sum_le_sum
        intro j hj
        rw [Finset.mem_range] at hj
        refine Finset.card_biUnion_le.trans ?_
        calc _ ≤ ∑ i ∈ Finset.range j, d :=
              Finset.sum_le_sum fun i hi => hpair j hj i (Finset.mem_range.mp hi)
          _ = j * d := by simp
    _ = d * Nat.choose (t + 2) 2 := by
        rw [← Finset.sum_mul, Finset.sum_range_id, Nat.choose_two_right, mul_comm]

/-- Number of secrets of `S` that the algorithm `A` (after `t` steps) names correctly. -/
def solved (A : Algo K) (t : ℕ) (S : Finset K) : Finset K :=
  S.filter fun n => A.guess (run A (repAt n) t).2 = n

/-- Main theorem. If every label of the generic run has degree at most `d`, a deterministic adaptive
algorithm with `t` steps (including oracle products) names at most `d * C(t+2, 2) + 1` secrets of any
known set `S` correctly. -/
theorem success_le (A : Algo K) (t d : ℕ) (S : Finset K)
    (hd : ∀ q ∈ (run A repGeneric t).1, q.natDegree ≤ d) :
    (solved A t S).card ≤ d * Nat.choose (t + 2) 2 + 1 := by
  set g := A.guess (run A repGeneric t).2 with hgdef
  have hsub : solved A t S ⊆ bad A t ∪ {g} := by
    intro n hn
    unfold solved at hn
    rw [Finset.mem_filter] at hn
    by_cases hg : Good A t n
    · have := run_eq_of_good A t n hg t le_rfl
      rw [this] at hn
      exact Finset.mem_union_right _ (Finset.mem_singleton.mpr hn.2.symm)
    · exact Finset.mem_union_left _ (not_good_mem_bad A t n hg)
  calc (solved A t S).card ≤ (bad A t ∪ {g}).card := Finset.card_le_card hsub
    _ ≤ (bad A t).card + 1 := by
        refine (Finset.card_union_le _ _).trans ?_
        simp
    _ ≤ d * Nat.choose (t + 2) 2 + 1 := by
        have := bad_card_le A t d hd
        omega

/-- The case of no oracle products (group operations only, every label of degree at most one) is the
counting bound of the generic group model: at most `C(t+2,2) + 1` secrets. -/
theorem success_le_generic (A : Algo K) (t : ℕ) (S : Finset K)
    (h : mulCount A t = 0) :
    (solved A t S).card ≤ Nat.choose (t + 2) 2 + 1 := by
  have := success_le A t 1 S (fun q hq => by
    have := degree_growth A t q hq
    simpa [h] using this)
  simpa using this

/-- With `k` oracle products, labels have degree at most `2^k`, so success is at most
`2^k * C(t+2, 2) + 1`. -/
theorem success_le_oracle (A : Algo K) (t : ℕ) (S : Finset K) :
    (solved A t S).card ≤ 2 ^ mulCount A t * Nat.choose (t + 2) 2 + 1 :=
  success_le A t (2 ^ mulCount A t) S (degree_growth A t)

/-- Full recovery of every secret in `S` forces `|S| <= 2^k * C(t+2,2) + 1`, where `k` is the number of
oracle products used on the generic run. -/
theorem full_recovery_budget (A : Algo K) (t : ℕ) (S : Finset K)
    (h : ∀ n ∈ S, A.guess (run A (repAt n) t).2 = n) :
    S.card ≤ 2 ^ mulCount A t * Nat.choose (t + 2) 2 + 1 := by
  have hs : solved A t S = S := by
    unfold solved
    exact Finset.filter_true_of_mem h
  have := success_le_oracle A t S
  rwa [hs] at this

/-- Oracle-call lower bound as arithmetic: if `r` secrets are all recovered with `t` steps and `k`
oracle products then `r <= 2^k * C(t+2,2) + 1`, i.e. `k >= log2((r-1)/C(t+2,2))`. -/
theorem calls_lower_bound (r t k : ℕ) (h : r ≤ 2 ^ k * Nat.choose (t + 2) 2 + 1) :
    (r - 1) ≤ 2 ^ k * Nat.choose (t + 2) 2 := by omega

/-- Strict-majority corollary: if A solves more than half of the known secrets in `S` after `t`
steps, then at least `|S|/2` of them are accounted for by the degree bound. `mulCount A t` counts
products on the generic transcript, as in `success_le_oracle`; it is not by itself a bound on the
actual-execution query count without an additional relation between the two transcripts. -/
theorem majority_success_budget (A : Algo K) (t : ℕ) (S : Finset K)
    (h : S.card < 2 * (solved A t S).card) :
    S.card / 2 ≤ 2 ^ mulCount A t * Nat.choose (t + 2) 2 := by
  have hle := success_le_oracle A t S
  omega

/-- With T = t+2 total labels the strict-majority budget reads
`|S|/2 <= 2^k * C(T,2)` for k = mulCount A t on the generic transcript. -/
theorem majority_success_budget_labels (A : Algo K) (t : ℕ) (S : Finset K)
    (h : S.card < 2 * (solved A t S).card) :
    S.card / 2 ≤ 2 ^ mulCount A t * Nat.choose (t + 2) 2 :=
  majority_success_budget A t S h

/-- Arithmetic consequence of the strict-majority budget, in the same numerical direction as
`calls_lower_bound`: any hypothetical k with `r < 2 * (2^k * C(t+2,2) + 1)` must satisfy
`r/2 <= 2^k * C(t+2,2)`. -/
theorem majority_calls_lower_bound (r t k : ℕ)
    (h : r < 2 * (2 ^ k * Nat.choose (t + 2) 2 + 1)) :
    r / 2 ≤ 2 ^ k * Nat.choose (t + 2) 2 := by
  omega

/-- Numeric instance 1: 1009 secrets, 5 steps (C(7,2) = 21): at least 6 oracle products. -/
theorem instance_r1009_t5 : ∀ k : ℕ, 1009 ≤ 2 ^ k * Nat.choose (5 + 2) 2 + 1 → 6 ≤ k := by
  intro k h
  by_contra hk
  push_neg at hk
  interval_cases k <;> simp [Nat.choose] at h

/-- Numeric instance 2: 2^20 secrets, 62 steps (C(64,2) = 2016): at least 10 oracle products. -/
theorem instance_r2e20_t62 : ∀ k : ℕ, 2 ^ 20 ≤ 2 ^ k * Nat.choose (62 + 2) 2 + 1 → 10 ≤ k := by
  intro k h
  by_contra hk
  push_neg at hk
  interval_cases k <;> simp [Nat.choose_two_right] at h

/-- Numeric instance 3: with no oracle product and 62 steps at most 2017 of 2^20 secrets are solved,
a proportion below 0.2 percent. -/
theorem instance_generic_2e20 : Nat.choose (62 + 2) 2 + 1 = 2017 ∧ 2017 * 100 < 2 ^ 20 * 1 / 5 := by
  constructor
  · simp [Nat.choose_two_right]
  · norm_num

end

end DegreeBound
