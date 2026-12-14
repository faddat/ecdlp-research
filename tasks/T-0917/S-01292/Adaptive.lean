import Mathlib

/-!
# Adaptive deterministic generic algorithms solve at most C(t,2)+1 secrets

Model. Secret `n : K` (a field).  Query `k` is a linear form `f_k = (a,b)`, its value on the secret is
`a + b*n`.  After query `k` the algorithm learns the *coincidence pattern* of the new value against
the earlier values (a Boolean list of length `k`).  The next form is a function of the history of
patterns, and the final output is a function of the final history.  Duplicate forms are allowed.
-/

namespace AdaptiveGeneric

/-- A deterministic adaptive strategy: next form as a function of the pattern history,
and a final guess as a function of the final pattern history. -/
structure Strategy (K : Type*) where
  next : List (List Bool) → K × K
  out : List (List Bool) → K

variable {K : Type*} [Field K] [DecidableEq K]

namespace Strategy

variable (A : Strategy K)

/-- Value of the `j`-th form (formed from the first `j` patterns of the history `h`) on secret `n`. -/
def formAt (h : List (List Bool)) (j : ℕ) : K × K := A.next (h.take j)

def valAt (h : List (List Bool)) (j : ℕ) (n : K) : K :=
  (A.formAt h j).1 + (A.formAt h j).2 * n

/-- The coincidence pattern of the new query (index `h.length`) against all earlier queries. -/
def pat (h : List (List Bool)) (n : K) : List Bool :=
  (List.range h.length).map (fun j =>
    decide (A.valAt h j n = (A.next h).1 + (A.next h).2 * n))

def step (h : List (List Bool)) (n : K) : List (List Bool) := h ++ [A.pat h n]

/-- Run `m` more queries from history `h` on secret `n`. -/
def iter : ℕ → K → List (List Bool) → List (List Bool)
  | 0, _, h => h
  | m + 1, n, h => iter m n (A.step h n)

/-- Final history of a `t`-query run. -/
def run (t : ℕ) (n : K) : List (List Bool) := A.iter t n []

lemma length_pat (h : List (List Bool)) (n : K) : (A.pat h n).length = h.length := by
  simp [pat]

lemma length_step (h : List (List Bool)) (n : K) : (A.step h n).length = h.length + 1 := by
  simp [step]

end Strategy

/-- Two distinct forms coincide at at most one secret. -/
lemma coincide_card_le_one (f g : K × K) (hfg : f ≠ g) (S : Finset K) :
    (S.filter (fun n => f.1 + f.2 * n = g.1 + g.2 * n)).card ≤ 1 := by
  rw [Finset.card_le_one]
  intro n hn n' hn'
  simp only [Finset.mem_filter] at hn hn'
  by_cases hb : f.2 = g.2
  · exfalso
    apply hfg
    have ha : f.1 = g.1 := by
      have := hn.2
      rw [hb] at this
      exact add_right_cancel this
    exact Prod.ext ha hb
  · have hne : f.2 - g.2 ≠ 0 := sub_ne_zero.mpr hb
    have h1 : (f.2 - g.2) * n = (f.2 - g.2) * n' := by
      have e1 := hn.2
      have e2 := hn'.2
      linear_combination e1 - e2
    exact mul_left_cancel₀ hne h1

namespace Strategy

variable (A : Strategy K)

/-- The exceptional secrets at a node: those whose pattern differs from the generic one. -/
def exc (h : List (List Bool)) (S : Finset K) : Finset K :=
  S.filter (fun n => ∃ j < h.length, A.formAt h j ≠ A.next h ∧
    A.valAt h j n = (A.next h).1 + (A.next h).2 * n)

lemma card_exc_le (h : List (List Bool)) (S : Finset K) : (A.exc h S).card ≤ h.length := by
  classical
  have hsub : A.exc h S ⊆ (Finset.range h.length).biUnion (fun j =>
      S.filter (fun n => A.formAt h j ≠ A.next h ∧
        A.valAt h j n = (A.next h).1 + (A.next h).2 * n)) := by
    intro n hn
    simp only [exc, Finset.mem_filter] at hn
    obtain ⟨hnS, j, hj, hne, heq⟩ := hn
    simp only [Finset.mem_biUnion, Finset.mem_range, Finset.mem_filter]
    exact ⟨j, hj, hnS, hne, heq⟩
  refine (Finset.card_le_card hsub).trans ?_
  refine Finset.card_biUnion_le.trans ?_
  calc ∑ j ∈ Finset.range h.length, (S.filter (fun n => A.formAt h j ≠ A.next h ∧
          A.valAt h j n = (A.next h).1 + (A.next h).2 * n)).card
      ≤ ∑ j ∈ Finset.range h.length, 1 := by
        apply Finset.sum_le_sum
        intro j _
        by_cases hne : A.formAt h j = A.next h
        · have : (S.filter (fun n => A.formAt h j ≠ A.next h ∧
              A.valAt h j n = (A.next h).1 + (A.next h).2 * n)) = ∅ := by
            apply Finset.filter_eq_empty_iff.mpr
            intro n _ hn
            exact hn.1 hne
          rw [this]; simp
        · have : (S.filter (fun n => A.formAt h j ≠ A.next h ∧
              A.valAt h j n = (A.next h).1 + (A.next h).2 * n)) =
              S.filter (fun n => (A.formAt h j).1 + (A.formAt h j).2 * n =
                (A.next h).1 + (A.next h).2 * n) := by
            apply Finset.filter_congr
            intro n _
            simp [valAt, hne]
          rw [this]
          exact coincide_card_le_one (A.formAt h j) (A.next h) hne S
    _ = h.length := by simp

/-- Off the exceptional set, the pattern is constant: it only records which earlier forms are
literally identical to the new form. -/
lemma pat_eq_generic (h : List (List Bool)) (S : Finset K) {n : K} (hn : n ∈ S) (hn' : n ∉ A.exc h S) :
    A.pat h n = (List.range h.length).map (fun j => decide (A.formAt h j = A.next h)) := by
  unfold pat
  apply List.map_congr_left
  intro j hj
  have hjlt : j < h.length := List.mem_range.mp hj
  have hnot : ¬ (A.formAt h j ≠ A.next h ∧ A.valAt h j n = (A.next h).1 + (A.next h).2 * n) := by
    intro hc
    apply hn'
    simp only [exc, Finset.mem_filter]
    exact ⟨hn, j, hjlt, hc⟩
  by_cases hf : A.formAt h j = A.next h
  · have : A.valAt h j n = (A.next h).1 + (A.next h).2 * n := by
      simp [valAt, hf]
    simp [this, hf]
  · have hv : ¬ A.valAt h j n = (A.next h).1 + (A.next h).2 * n := fun hv => hnot ⟨hf, hv⟩
    simp [hv, hf]

/-- Key counting lemma: from any history `h`, after `m` more queries the secrets in `S` produce at
most `1 + ∑_{i<m} (|h| + i)` distinct final histories. -/
theorem card_image_iter_le (m : ℕ) :
    ∀ (h : List (List Bool)) (S : Finset K),
      (S.image (fun n => A.iter m n h)).card ≤ 1 + ∑ i ∈ Finset.range m, (h.length + i) := by
  classical
  induction m with
  | zero =>
    intro h S
    simp only [iter, Finset.range_zero, Finset.sum_empty, add_zero]
    have : S.image (fun _ : K => h) ⊆ {h} := by
      intro x hx
      simp only [Finset.mem_image] at hx
      obtain ⟨_, _, rfl⟩ := hx
      simp
    exact (Finset.card_le_card this).trans (by simp)
  | succ m ih =>
    intro h S
    set E := A.exc h S with hE
    set h' : List (List Bool) :=
      h ++ [(List.range h.length).map (fun j => decide (A.formAt h j = A.next h))] with hh'
    have hmain : ((S \ E).image (fun n => A.iter (m + 1) n h)).card ≤
        1 + ∑ i ∈ Finset.range m, (h.length + 1 + i) := by
      have heq : (S \ E).image (fun n => A.iter (m + 1) n h) =
          (S \ E).image (fun n => A.iter m n h') := by
        apply Finset.image_congr
        intro n hn
        have hnS : n ∈ S := (Finset.mem_sdiff.mp hn).1
        have hnE : n ∉ E := (Finset.mem_sdiff.mp hn).2
        have : A.step h n = h' := by
          simp only [step, hh']
          rw [A.pat_eq_generic h S hnS hnE]
        simp only [iter]
        rw [this]
      rw [heq]
      have := ih h' (S \ E)
      have hlen : h'.length = h.length + 1 := by simp [hh']
      rw [hlen] at this
      exact this
    have hexc : (E.image (fun n => A.iter (m + 1) n h)).card ≤ h.length :=
      Finset.card_image_le.trans (A.card_exc_le h S)
    have hsub : S.image (fun n => A.iter (m + 1) n h) ⊆
        (S \ E).image (fun n => A.iter (m + 1) n h) ∪ E.image (fun n => A.iter (m + 1) n h) := by
      intro x hx
      simp only [Finset.mem_image, Finset.mem_union, Finset.mem_sdiff] at hx ⊢
      obtain ⟨n, hn, rfl⟩ := hx
      by_cases hnE : n ∈ E
      · exact Or.inr ⟨n, hnE, rfl⟩
      · exact Or.inl ⟨n, ⟨hn, hnE⟩, rfl⟩
    calc (S.image (fun n => A.iter (m + 1) n h)).card
        ≤ ((S \ E).image (fun n => A.iter (m + 1) n h) ∪
            E.image (fun n => A.iter (m + 1) n h)).card := Finset.card_le_card hsub
      _ ≤ ((S \ E).image (fun n => A.iter (m + 1) n h)).card +
            (E.image (fun n => A.iter (m + 1) n h)).card := Finset.card_union_le _ _
      _ ≤ (1 + ∑ i ∈ Finset.range m, (h.length + 1 + i)) + h.length := Nat.add_le_add hmain hexc
      _ = 1 + ∑ i ∈ Finset.range (m + 1), (h.length + i) := by
        rw [Finset.sum_range_succ' (fun i => h.length + i) m]
        have : ∑ i ∈ Finset.range m, (h.length + (i + 1)) =
            ∑ i ∈ Finset.range m, (h.length + 1 + i) := by
          apply Finset.sum_congr rfl; intro i _; ring
        rw [this]; ring

/-- Number of distinct final histories of a `t`-query run is at most `C(t,2)+1`. -/
theorem card_histories_le [Fintype K] (t : ℕ) :
    (Finset.univ.image (fun n : K => A.run t n)).card ≤ Nat.choose t 2 + 1 := by
  have h := A.card_image_iter_le t [] (Finset.univ : Finset K)
  have hs : ∑ i ∈ Finset.range t, (([] : List (List Bool)).length + i) = Nat.choose t 2 := by
    simp only [List.length_nil, zero_add]
    rw [Finset.sum_range_id, Nat.choose_two_right]
  rw [hs] at h
  simp only [run]
  omega

/-- **Main theorem.** An adaptive deterministic algorithm with `t` queries recovers the secret for at
most `C(t,2)+1` values of `n`. -/
theorem solved_card_le [Fintype K] (t : ℕ) :
    (Finset.univ.filter (fun n : K => A.out (A.run t n) = n)).card ≤ Nat.choose t 2 + 1 := by
  classical
  refine le_trans ?_ (A.card_histories_le t)
  apply Finset.card_le_card_of_injOn (fun n => A.run t n)
  · intro n hn
    simp only [Finset.coe_filter, Finset.mem_univ, true_and, Set.mem_setOf_eq] at hn
    simp only [Finset.coe_image, Finset.coe_univ, Set.image_univ, Set.mem_range]
    exact ⟨n, rfl⟩
  · intro n hn n' hn' hnn
    simp only [Finset.coe_filter, Finset.mem_univ, true_and, Set.mem_setOf_eq] at hn hn'
    have hnn' : A.run t n = A.run t n' := hnn
    have : A.out (A.run t n) = A.out (A.run t n') := by rw [hnn']
    rw [hn, hn'] at this
    exact this

/-- Success probability under a uniform secret is at most `(C(t,2)+1)/|K|`. -/
theorem success_prob_le [Fintype K] (t : ℕ) :
    ((Finset.univ.filter (fun n : K => A.out (A.run t n) = n)).card : ℚ) / (Fintype.card K : ℚ)
      ≤ ((Nat.choose t 2 + 1 : ℕ) : ℚ) / (Fintype.card K : ℚ) := by
  apply div_le_div_of_nonneg_right
  · exact_mod_cast A.solved_card_le t
  · positivity

end Strategy

open Strategy

/-- Non-adaptive special case: a fixed list of forms is an adaptive strategy ignoring history. -/
def nonAdaptive (F : ℕ → K × K) (g : List (List Bool) → K) : Strategy K where
  next := fun h => F h.length
  out := g

theorem nonAdaptive_solved_le [Fintype K] (F : ℕ → K × K) (g : List (List Bool) → K) (t : ℕ) :
    (Finset.univ.filter (fun n : K =>
      (nonAdaptive F g).out ((nonAdaptive F g).run t n) = n)).card ≤ Nat.choose t 2 + 1 :=
  (nonAdaptive F g).solved_card_le t

end AdaptiveGeneric
