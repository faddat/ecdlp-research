import Mathlib

/-!
# Generic lower bound `(C(t,2)+1)/|Σ|` for an arbitrary known secret set `Σ`

Model. The secret `n` lies in a known finite set `Σ ⊆ K`, `K` a field (in the instances `ZMod r`, `r` prime).
Query `k` is a linear form `f_k = (a,b) ∈ K × K` whose value on the secret is `a + b*n` (a group element
`[a]P + [b]Q`). After query `k` the algorithm learns only the *coincidence pattern* of the new value against
all earlier values (a Boolean list). The next form is an arbitrary function of the history of patterns
(adaptive, deterministic) and the final output is a function of the final history.

Results (all proved below):
* `solvedOn_card_le`: for any finite `S`, at most `C(t,2)+1` secrets of `S` are recovered after `t` queries.
* `success_prob_le_on`: uniform success probability at most `(C(t,2)+1)/|S|`.
* `two_mul_card_le_sq`, `two_mul_card_le_succ_sq`: solving all of `S` forces `2|S| ≤ t^2+2`, hence
  `t + 1 ≥ sqrt(2|S|)` for `t ≥ 1`.
* Corollaries for the interval `{0,...,w-1}` (`|S| = w`, `w ≤ r`) and for the weight set `Σ(m,h)` of integers
  below `2^m` of Hamming weight `h` (`|S| = C(m,h)`, `2^m ≤ r`).
* Kernel-checked instances `inst_interval_7`, `inst_interval_11`, `inst_weight_13`, `inst_weight_17`.

Model features NOT covered: randomised algorithms (the usual averaging argument over coins is not formalised
here), non-uniform priors on `Σ` (the statements count solved secrets, so a non-uniform prior is bounded only
through that count), observations richer than coincidence patterns (encodings, pairings, x-coordinates,
index calculus), queries that are not `a + b*n` forms, and groups where equalities of group elements are not
equivalent to equalities of the linear forms (the instances use a prime-order cyclic group `Z/r`).
-/

namespace StructuredSecret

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



/-! ## Arbitrary finite secret sets -/

namespace Strategy

variable {K : Type*} [Field K] [DecidableEq K] (A : Strategy K)

/-- Secrets of `S` that are recovered after `t` queries. -/
def solvedOn (S : Finset K) (t : ℕ) : Finset K := S.filter (fun n => A.out (A.run t n) = n)

/-- **Structured-secret counting bound.** For an arbitrary finite set `S` of candidate secrets, an adaptive
deterministic generic algorithm with `t` queries recovers at most `C(t,2)+1` of them. -/
theorem solvedOn_card_le (S : Finset K) (t : ℕ) :
    (A.solvedOn S t).card ≤ Nat.choose t 2 + 1 := by
  classical
  have h := A.card_image_iter_le t [] S
  have hs : ∑ i ∈ Finset.range t, (([] : List (List Bool)).length + i) = Nat.choose t 2 := by
    simp only [List.length_nil, zero_add]
    rw [Finset.sum_range_id, Nat.choose_two_right]
  rw [hs] at h
  have h' : (S.image (fun n => A.iter t n [])).card ≤ Nat.choose t 2 + 1 := by omega
  refine le_trans ?_ h'
  apply Finset.card_le_card_of_injOn (fun n => A.run t n)
  · intro n hn
    simp only [solvedOn, Finset.coe_filter, Set.mem_setOf_eq] at hn
    simp only [Finset.coe_image, Set.mem_image, Finset.mem_coe]
    exact ⟨n, hn.1, rfl⟩
  · intro n hn n' hn' hnn
    simp only [solvedOn, Finset.coe_filter, Set.mem_setOf_eq] at hn hn'
    have hnn' : A.run t n = A.run t n' := hnn
    have : A.out (A.run t n) = A.out (A.run t n') := by rw [hnn']
    rw [hn.2, hn'.2] at this
    exact this

/-- Success probability for a uniform secret in a nonempty finite set `S` is at most `(C(t,2)+1)/|S|`. -/
theorem success_prob_le_on (S : Finset K) (t : ℕ) :
    ((A.solvedOn S t).card : ℚ) / (S.card : ℚ) ≤ ((Nat.choose t 2 + 1 : ℕ) : ℚ) / (S.card : ℚ) := by
  apply div_le_div_of_nonneg_right
  · exact_mod_cast A.solvedOn_card_le S t
  · positivity

/-- If the algorithm recovers every secret of `S`, then `|S| ≤ C(t,2)+1`. -/
theorem card_le_of_solves_all (S : Finset K) (t : ℕ) (hall : ∀ n ∈ S, A.out (A.run t n) = n) :
    S.card ≤ Nat.choose t 2 + 1 := by
  have h := A.solvedOn_card_le S t
  have : A.solvedOn S t = S := by
    apply Finset.filter_true_of_mem
    exact hall
  rw [this] at h
  exact h

/-- Query lower bound: solving all of `S` forces `2|S| ≤ t^2 + 2`. -/
theorem two_mul_card_le_sq (S : Finset K) (t : ℕ) (hall : ∀ n ∈ S, A.out (A.run t n) = n) :
    2 * S.card ≤ t ^ 2 + 2 := by
  have h := A.card_le_of_solves_all S t hall
  have h2 : 2 * Nat.choose t 2 = t * (t - 1) := by
    rw [Nat.choose_two_right]
    exact Nat.mul_div_cancel' (even_iff_two_dvd.mp (Nat.even_mul_pred_self t))
  have h3 : t * (t - 1) ≤ t ^ 2 := by
    rw [sq]; exact Nat.mul_le_mul_left t (Nat.sub_le t 1)
  omega

/-- Query lower bound in the form `t + 1 ≥ sqrt(2|S|)`, valid for `t ≥ 1`. -/
theorem two_mul_card_le_succ_sq (S : Finset K) (t : ℕ) (ht : 1 ≤ t) (hall : ∀ n ∈ S, A.out (A.run t n) = n) :
    2 * S.card ≤ (t + 1) ^ 2 := by
  have := A.two_mul_card_le_sq S t hall
  nlinarith

end Strategy

/-! ## Intervals and Hamming-weight sets inside `ZMod r` -/

section Corollaries

variable {r : ℕ} [Fact (Nat.Prime r)]

/-- The interval `{0,...,w-1}` embedded in `ZMod r`. -/
def intervalSet (r w : ℕ) : Finset (ZMod r) := (Finset.range w).image (fun k : ℕ => (k : ZMod r))

theorem card_intervalSet (w : ℕ) (hw : w ≤ r) : (intervalSet r w).card = w := by
  unfold intervalSet
  rw [Finset.card_image_of_injOn, Finset.card_range]
  intro a ha b hb hab
  simp only [Finset.coe_range, Set.mem_Iio] at ha hb
  have := (ZMod.natCast_eq_natCast_iff' a b r).mp hab
  rwa [Nat.mod_eq_of_lt (lt_of_lt_of_le ha hw), Nat.mod_eq_of_lt (lt_of_lt_of_le hb hw)] at this

/-- Interval corollary: success probability at most `(C(t,2)+1)/w`. -/
theorem interval_success_le (A : Strategy (ZMod r)) (w t : ℕ) (hw : w ≤ r) :
    ((A.solvedOn (intervalSet r w) t).card : ℚ) / (w : ℚ) ≤ ((Nat.choose t 2 + 1 : ℕ) : ℚ) / (w : ℚ) := by
  have := A.success_prob_le_on (intervalSet r w) t
  rwa [card_intervalSet w hw] at this

/-- Interval query bound: solving every secret in an interval of width `w` needs `2w ≤ t^2 + 2`. -/
theorem interval_query_lower_bound (A : Strategy (ZMod r)) (w t : ℕ) (hw : w ≤ r)
    (hall : ∀ n ∈ intervalSet r w, A.out (A.run t n) = n) : 2 * w ≤ t ^ 2 + 2 := by
  have := A.two_mul_card_le_sq (intervalSet r w) t hall
  rwa [card_intervalSet w hw] at this

/-- Integers below `2^m` of Hamming weight `h`, as sums of distinct powers of two, embedded in `ZMod r`. -/
def weightSet (r m h : ℕ) : Finset (ZMod r) :=
  (Finset.powersetCard h (Finset.range m)).image (fun s => ((∑ i ∈ s, 2 ^ i : ℕ) : ZMod r))

theorem card_weightSet (m h : ℕ) (hr : 2 ^ m ≤ r) : (weightSet r m h).card = Nat.choose m h := by
  unfold weightSet
  rw [Finset.card_image_of_injOn, Finset.card_powersetCard, Finset.card_range]
  intro s hs s' hs' hss'
  simp only [Finset.mem_coe, Finset.mem_powersetCard] at hs hs'
  have hlt : ∀ u : Finset ℕ, u ⊆ Finset.range m → (∑ i ∈ u, 2 ^ i) < r := by
    intro u hu
    refine lt_of_lt_of_le (Nat.geomSum_lt (le_refl 2) ?_) hr
    intro k hk
    exact Finset.mem_range.mp (hu hk)
  have h1 := (ZMod.natCast_eq_natCast_iff' _ _ r).mp hss'
  rw [Nat.mod_eq_of_lt (hlt s hs.1), Nat.mod_eq_of_lt (hlt s' hs'.1)] at h1
  exact Finset.equivBitIndices.symm.injective h1

/-- Hamming-weight corollary: success probability at most `(C(t,2)+1)/C(m,h)`. -/
theorem weight_success_le (A : Strategy (ZMod r)) (m h t : ℕ) (hr : 2 ^ m ≤ r) :
    ((A.solvedOn (weightSet r m h) t).card : ℚ) / (Nat.choose m h : ℚ) ≤
      ((Nat.choose t 2 + 1 : ℕ) : ℚ) / (Nat.choose m h : ℚ) := by
  have := A.success_prob_le_on (weightSet r m h) t
  rwa [card_weightSet m h hr] at this

/-- Hamming-weight query bound: solving every weight-`h` secret of `m` bits needs `2 C(m,h) ≤ t^2 + 2`. -/
theorem weight_query_lower_bound (A : Strategy (ZMod r)) (m h t : ℕ) (hr : 2 ^ m ≤ r)
    (hall : ∀ n ∈ weightSet r m h, A.out (A.run t n) = n) : 2 * Nat.choose m h ≤ t ^ 2 + 2 := by
  have := A.two_mul_card_le_sq (weightSet r m h) t hall
  rwa [card_weightSet m h hr] at this

end Corollaries

/-! ## Concrete kernel-checked instances -/

section Instances

instance fact_prime_7 : Fact (Nat.Prime 7) := ⟨by norm_num⟩
instance fact_prime_11 : Fact (Nat.Prime 11) := ⟨by norm_num⟩
instance fact_prime_13 : Fact (Nat.Prime 13) := ⟨by norm_num⟩
instance fact_prime_17 : Fact (Nat.Prime 17) := ⟨by norm_num⟩

/-- r = 7, interval {0,1,2,3}: the set is as stated and no 2-query adaptive strategy solves all four secrets. -/
theorem inst_interval_7 :
    intervalSet 7 4 = {0, 1, 2, 3} ∧ (intervalSet 7 4).card = 4 ∧
      ∀ A : Strategy (ZMod 7), ¬ (∀ n ∈ intervalSet 7 4, A.out (A.run 2 n) = n) := by
  refine ⟨by decide, card_intervalSet 4 (by norm_num), ?_⟩
  intro A hall
  have := interval_query_lower_bound A 4 2 (by norm_num) hall
  norm_num at this

/-- r = 11, interval of width 7: every 3-query adaptive strategy solves at most 4 of the 7 secrets (success at most 4/7). -/
theorem inst_interval_11 :
    (intervalSet 11 7).card = 7 ∧
      ∀ A : Strategy (ZMod 11), (A.solvedOn (intervalSet 11 7) 3).card ≤ 4 := by
  refine ⟨card_intervalSet 7 (by norm_num), ?_⟩
  intro A
  have := A.solvedOn_card_le (intervalSet 11 7) 3
  norm_num [Nat.choose] at this
  exact this

/-- r = 13, weight-1 secrets of 3 bits {1,2,4}: C(3,1) = 3 and no 2-query adaptive strategy solves all three. -/
theorem inst_weight_13 :
    weightSet 13 3 1 = {1, 2, 4} ∧ (weightSet 13 3 1).card = Nat.choose 3 1 ∧
      ∀ A : Strategy (ZMod 13), ¬ (∀ n ∈ weightSet 13 3 1, A.out (A.run 2 n) = n) := by
  refine ⟨by decide, card_weightSet 3 1 (by norm_num), ?_⟩
  intro A hall
  have h1 := A.card_le_of_solves_all (weightSet 13 3 1) 2 hall
  rw [card_weightSet 3 1 (by norm_num)] at h1
  norm_num [Nat.choose] at h1

/-- r = 17, weight-2 secrets of 4 bits {3,5,6,9,10,12}: C(4,2) = 6 and every 3-query adaptive strategy solves at most 4 of them. -/
theorem inst_weight_17 :
    weightSet 17 4 2 = {3, 5, 6, 9, 10, 12} ∧ (weightSet 17 4 2).card = 6 ∧
      ∀ A : Strategy (ZMod 17), (A.solvedOn (weightSet 17 4 2) 3).card ≤ 4 := by
  refine ⟨by decide, ?_, ?_⟩
  · rw [card_weightSet 4 2 (by norm_num)]; rfl
  · intro A
    have := A.solvedOn_card_le (weightSet 17 4 2) 3
    norm_num [Nat.choose] at this
    exact this

end Instances

end StructuredSecret
