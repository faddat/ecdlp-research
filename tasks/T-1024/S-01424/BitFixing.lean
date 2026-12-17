import Mathlib

/-!
# T-1024 (R16.1): finite bit-fixing bound for generic DLP, Shoup corollary, and the
# conditional presampling tradeoff

SCOPE (everything below is kernel-checked; nothing is assumed except where a hypothesis
named `hPres` appears explicitly in a theorem statement):

* Model (nonadaptive affine-query, "bit-fixing" generic group of prime order r).
  The group is Z/r, the secret is n, a query is a pair (a,b) asking for the label of the
  element a*n+b. Labels of the elements of a set F are known to the algorithm in advance
  (|F| = P); all other labels are fresh random labels. A transcript records, for every
  query, the known element it hits (if any), and which queries received equal labels.
  Restricted variant: queries are nonadaptive (fixed by the algorithm before the
  online phase); the S = 0 and P = 0 case is the nonadaptive Shoup bound.
* Proved: for every plan of T queries and every guess function, at most
  T*P + C(T,2) + 1 secrets n are recovered (`solved_card_le`), hence success probability
  at most (T*P + C(T,2) + 1)/r (`success_le`).
* Corollary with P = 0 (no advice, zero-advice Shoup bound): (C(T,2)+1)/r (`shoup_corollary`).
* Conditional step: if a presampling statement of Coretti-Dodis-Guo-Steinberger type is
  GIVEN as the hypothesis `hPres` (for every gamma > 0 there is P <= c (S+L) T / gamma with
  eps <= bf(P) + gamma, where bf(P) is the best P-fixed-points success), then
  4 c (S+L) T^2 >= eps (eps r - T^2 - 2) (`tradeoff_of_presampling`); for eps = 1/2 either
  T^2 + 2 > r/4 or (S+L) T^2 >= r/(32 c) (`tradeoff_half`). With T^2 + 2 <= eps r / 2 this
  reads (S+L) T^2 >= eps^2 r / (8 c). The presampling statement itself is NOT proved here.

NOT formalized: the random-encoding probability space, the presampling lemma, adaptive
queries, randomized advice, multi-target instances, and the Corrigan-Gibbs--Kogan
compression argument that improves eps^2 to eps.
-/

open Finset

namespace BitFixing

variable {r : ℕ} [Fact r.Prime]

/-- Value of the element queried by a form `(a,b)` at secret `n`. -/
def val (f : ZMod r × ZMod r) (n : ZMod r) : ZMod r := f.1 * n + f.2

/-- Query `f` hits a known element at secret `n` (and the form depends on `n`). -/
def Hit (F : Finset (ZMod r)) (f : ZMod r × ZMod r) (n : ZMod r) : Prop :=
  f.1 ≠ 0 ∧ val f n ∈ F

/-- Two distinct forms collide at `n`. -/
def Coll (f g : ZMod r × ZMod r) (n : ZMod r) : Prop := f ≠ g ∧ val f n = val g n

/-- Bad secrets for a plan: some query hits a known element or two distinct queries collide. -/
def Bad {T : ℕ} (F : Finset (ZMod r)) (plan : Fin T → ZMod r × ZMod r) (n : ZMod r) : Prop :=
  (∃ i, Hit F (plan i) n) ∨ ∃ i j, i < j ∧ Coll (plan i) (plan j) n

open Classical in
/-- The transcript visible to the algorithm. -/
noncomputable def view {T : ℕ} (F : Finset (ZMod r)) (plan : Fin T → ZMod r × ZMod r)
    (n : ZMod r) : (Fin T → Option (ZMod r)) × (Fin T → Fin T → Prop) :=
  (fun i => if val (plan i) n ∈ F then some (val (plan i) n) else none,
   fun i j => val (plan i) n = val (plan j) n)

theorem coll_symm (f g : ZMod r × ZMod r) (n : ZMod r) : Coll f g n → Coll g f n :=
  fun ⟨h1, h2⟩ => ⟨fun h => h1 h.symm, h2.symm⟩

/-- Off the bad set, the transcript does not depend on the secret. -/
theorem view_const {T : ℕ} (F : Finset (ZMod r)) (plan : Fin T → ZMod r × ZMod r)
    (n n' : ZMod r) (h : ¬ Bad F plan n) (h' : ¬ Bad F plan n') :
    view F plan n = view F plan n' := by
  classical
  unfold Bad at h h'
  push_neg at h h'
  obtain ⟨h1, h2⟩ := h
  obtain ⟨h1', h2'⟩ := h'
  have key : ∀ i, (val (plan i) n ∈ F ↔ val (plan i) n' ∈ F) ∧
      (val (plan i) n ∈ F → val (plan i) n = val (plan i) n') := by
    intro i
    by_cases ha : (plan i).1 = 0
    · have e : ∀ m, val (plan i) m = (plan i).2 := by
        intro m; simp [val, ha]
      simp [e]
    · have a1 := h1 i
      have a2 := h1' i
      unfold Hit at a1 a2
      push_neg at a1 a2
      refine ⟨⟨fun hh => absurd hh (a1 ha |> fun x => x), fun hh => absurd hh (a2 ha)⟩, fun hh => absurd hh (a1 ha)⟩
  refine Prod.ext ?_ ?_
  · funext i
    obtain ⟨k1, k2⟩ := key i
    simp only [view]
    by_cases hi : val (plan i) n ∈ F
    · have hi' := k1.1 hi
      simp [hi, hi', k2 hi]
    · have hi' : val (plan i) n' ∉ F := fun x => hi (k1.2 x)
      simp [hi, hi']
  · funext i j
    simp only [view]
    apply propext
    have sym : ∀ (i j : Fin T) (m : ZMod r), (∀ i j, i < j → ¬ Coll (plan i) (plan j) m) →
        (plan i = plan j ∨ val (plan i) m ≠ val (plan j) m) := by
      intro i j m hm
      by_cases hij : plan i = plan j
      · exact Or.inl hij
      · right
        intro he
        rcases lt_trichotomy i j with hl | hl | hl
        · exact hm i j hl ⟨hij, he⟩
        · exact hij (by rw [hl])
        · exact hm j i hl ⟨fun x => hij x.symm, he.symm⟩
    have s1 := sym i j n h2
    have s2 := sym i j n' h2'
    constructor
    · intro he
      rcases s2 with h | h
      · rw [h]
      · exfalso
        rcases s1 with h1 | h1
        · exact h (by rw [h1])
        · exact h1 he
    · intro he
      rcases s1 with h | h
      · rw [h]
      · exfalso
        rcases s2 with h1 | h1
        · exact h (by rw [h1])
        · exact h1 he


open Classical in
/-- A fixed form that depends on `n` hits the known set `F` for at most `|F|` secrets. -/
theorem hit_card (F : Finset (ZMod r)) (f : ZMod r × ZMod r) :
    (Finset.univ.filter (fun n => Hit F f n)).card ≤ F.card := by
  by_cases ha : f.1 = 0
  · have : Finset.univ.filter (fun n => Hit F f n) = ∅ := by
      ext n; simp [Hit, ha]
    simp [this]
  · apply Finset.card_le_card_of_injOn (fun n => val f n)
    · intro n hn
      simp only [Finset.coe_filter, Finset.mem_univ, true_and, Set.mem_setOf_eq] at hn
      exact hn.2
    · intro n _ m _ h
      simp only [val] at h
      exact mul_left_cancel₀ ha (add_right_cancel h)

open Classical in
/-- Two distinct forms collide for at most one secret. -/
theorem coll_card (f g : ZMod r × ZMod r) :
    (Finset.univ.filter (fun n => Coll f g n)).card ≤ 1 := by
  rw [Finset.card_le_one]
  intro a ha b hb
  have ha' := (Finset.mem_filter.mp ha).2
  have hb' := (Finset.mem_filter.mp hb).2
  obtain ⟨hfg, ha⟩ := ha'
  obtain ⟨_, hb⟩ := hb'
  unfold val at ha hb
  by_cases h1 : f.1 = g.1
  · exfalso
    apply hfg
    have : f.2 = g.2 := by rw [h1] at ha; exact add_left_cancel ha
    exact Prod.ext h1 this
  · have : (f.1 - g.1) * (a - b) = 0 := by linear_combination ha - hb
    have h2 := (mul_eq_zero.mp this).resolve_left (sub_ne_zero.mpr h1)
    exact sub_eq_zero.mp h2

open Classical in
/-- The bad set has at most `T*P + C(T,2)` elements. -/
theorem bad_card {T : ℕ} (F : Finset (ZMod r)) (plan : Fin T → ZMod r × ZMod r) :
    (Finset.univ.filter (fun n => Bad F plan n)).card ≤ T * F.card + T * (T - 1) / 2 := by
  have hsub : Finset.univ.filter (fun n => Bad F plan n) ⊆
      (Finset.univ.biUnion fun i : Fin T => Finset.univ.filter (fun n => Hit F (plan i) n)) ∪
      (Finset.univ.biUnion fun j : Fin T => (Finset.Iio j).biUnion
         fun i => Finset.univ.filter (fun n => Coll (plan i) (plan j) n)) := by
    intro n hn
    have hn' := (Finset.mem_filter.mp hn).2
    unfold Bad at hn'
    simp only [Finset.mem_union, Finset.mem_biUnion, Finset.mem_univ, true_and,
      Finset.mem_filter, Finset.mem_Iio]
    rcases hn' with ⟨i, hi⟩ | ⟨i, j, hij, hc⟩
    · exact Or.inl ⟨i, hi⟩
    · exact Or.inr ⟨j, i, hij, hc⟩
  refine (Finset.card_le_card hsub).trans ((Finset.card_union_le _ _).trans (Nat.add_le_add ?_ ?_))
  · refine Finset.card_biUnion_le.trans ?_
    calc ∑ i : Fin T, (Finset.univ.filter (fun n => Hit F (plan i) n)).card
        ≤ ∑ _i : Fin T, F.card := Finset.sum_le_sum (fun i _ => hit_card F (plan i))
      _ = T * F.card := by simp
  · refine Finset.card_biUnion_le.trans ?_
    calc ∑ j : Fin T, ((Finset.Iio j).biUnion
            fun i => Finset.univ.filter (fun n => Coll (plan i) (plan j) n)).card
        ≤ ∑ j : Fin T, (j : ℕ) := by
          apply Finset.sum_le_sum
          intro j _
          refine Finset.card_biUnion_le.trans ?_
          calc ∑ i ∈ Finset.Iio j, (Finset.univ.filter (fun n => Coll (plan i) (plan j) n)).card
              ≤ ∑ _i ∈ Finset.Iio j, 1 := Finset.sum_le_sum (fun i _ => coll_card _ _)
            _ = j := by simp
      _ = ∑ j ∈ Finset.range T, j := Fin.sum_univ_eq_sum_range (fun i => i) T
      _ = T * (T - 1) / 2 := Finset.sum_range_id T

open Classical in
/-- Main counting bound: any guess function recovers at most `T*P + C(T,2) + 1` secrets. -/
theorem solved_card_le {T : ℕ} (F : Finset (ZMod r)) (plan : Fin T → ZMod r × ZMod r)
    (guess : ((Fin T → Option (ZMod r)) × (Fin T → Fin T → Prop)) → ZMod r) :
    (Finset.univ.filter (fun n => guess (view F plan n) = n)).card
      ≤ T * F.card + T * (T - 1) / 2 + 1 := by
  have h1 : Finset.univ.filter (fun n => guess (view F plan n) = n) ⊆
      Finset.univ.filter (fun n => Bad F plan n) ∪
      (Finset.univ.filter (fun n => guess (view F plan n) = n ∧ ¬ Bad F plan n)) := by
    intro n hn
    simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hn
    simp only [Finset.mem_union, Finset.mem_filter, Finset.mem_univ, true_and]
    by_cases hb : Bad F plan n
    · exact Or.inl hb
    · exact Or.inr ⟨hn, hb⟩
  have h2 : (Finset.univ.filter (fun n => guess (view F plan n) = n ∧ ¬ Bad F plan n)).card ≤ 1 := by
    rw [Finset.card_le_one]
    intro a ha b hb
    simp only [Finset.mem_filter, Finset.mem_univ, true_and] at ha hb
    have hv := view_const F plan a b ha.2 hb.2
    rw [← ha.1, ← hb.1, hv]
  calc _ ≤ _ := Finset.card_le_card h1
    _ ≤ _ := Finset.card_union_le _ _
    _ ≤ (T * F.card + T * (T - 1) / 2) + 1 := Nat.add_le_add (bad_card F plan) h2

open Classical in
/-- Success probability over a uniform secret in `Z/r`. -/
theorem success_le {T : ℕ} (F : Finset (ZMod r)) (plan : Fin T → ZMod r × ZMod r)
    (guess : ((Fin T → Option (ZMod r)) × (Fin T → Fin T → Prop)) → ZMod r) :
    ((Finset.univ.filter (fun n => guess (view F plan n) = n)).card : ℝ) / r
      ≤ ((T : ℝ) * F.card + (T : ℝ) ^ 2 / 2 + 1) / r := by
  have hr : (0 : ℝ) < r := by exact_mod_cast (Fact.out : r.Prime).pos
  have h := solved_card_le F plan guess
  have hT : ((T * (T - 1) / 2 : ℕ) : ℝ) ≤ (T : ℝ) ^ 2 / 2 := by
    have h1 : ((T * (T - 1) / 2 : ℕ) : ℝ) ≤ ((T * (T - 1) : ℕ) : ℝ) / 2 := Nat.cast_div_le
    have h2 : ((T * (T - 1) : ℕ) : ℝ) ≤ (T : ℝ) ^ 2 := by
      have : T * (T - 1) ≤ T ^ 2 := by
        calc T * (T - 1) ≤ T * T := Nat.mul_le_mul_left _ (Nat.sub_le _ _)
          _ = T ^ 2 := by ring
      exact_mod_cast this
    linarith
  apply div_le_div_of_nonneg_right _ hr.le
  have h' : ((Finset.univ.filter (fun n => guess (view F plan n) = n)).card : ℝ)
      ≤ ((T * F.card + T * (T - 1) / 2 + 1 : ℕ) : ℝ) := by exact_mod_cast h
  push_cast at h'
  linarith

open Classical in
/-- Zero-advice (Shoup-type) corollary: with no known labels the success probability is at
most `(T^2/2 + 1)/r` for every nonadaptive plan and guess function. -/
theorem shoup_corollary {T : ℕ} (plan : Fin T → ZMod r × ZMod r)
    (guess : ((Fin T → Option (ZMod r)) × (Fin T → Fin T → Prop)) → ZMod r) :
    ((Finset.univ.filter (fun n => guess (view (∅ : Finset (ZMod r)) plan n) = n)).card : ℝ) / r
      ≤ ((T : ℝ) ^ 2 / 2 + 1) / r := by
  have h := success_le (∅ : Finset (ZMod r)) plan guess
  simpa using h

/-- CONDITIONAL tradeoff. `bf P` is the best success probability of a nonadaptive plan that
knows the labels of `P` elements (bounded by `success_le`, hypothesis `hbf`).
`hPres` is the presampling statement of Coretti-Dodis-Guo-Steinberger type, taken as a
hypothesis and NOT proved here: for every `γ > 0` there is `P <= c (S+L) T / γ` with
`eps <= bf P + γ`, where `S` is the advice length in bits and `L` the log term.
Conclusion: `4 c (S+L) T^2 >= eps (eps r - T^2 - 2)`. -/
theorem tradeoff_of_presampling (r T S L : ℕ) (c eps : ℝ) (bf : ℕ → ℝ)
    (hr : 0 < r) (hc : 0 < c) (heps : 0 < eps)
    (hbf : ∀ P : ℕ, bf P ≤ ((T : ℝ) * P + (T : ℝ) ^ 2 / 2 + 1) / r)
    (hPres : ∀ γ : ℝ, 0 < γ → ∃ P : ℕ, (P : ℝ) ≤ c * ((S : ℝ) + L) * T / γ ∧ eps ≤ bf P + γ) :
    eps * (eps * r - (T : ℝ) ^ 2 - 2) ≤ 4 * c * (((S : ℝ) + L) * (T : ℝ) ^ 2) := by
  have hr' : (0 : ℝ) < r := by exact_mod_cast hr
  obtain ⟨P, hP, h⟩ := hPres (eps / 2) (by positivity)
  have hb := hbf P
  have h1 : eps / 2 ≤ ((T : ℝ) * P + (T : ℝ) ^ 2 / 2 + 1) / r := by linarith
  have h2 : eps / 2 * r ≤ (T : ℝ) * P + (T : ℝ) ^ 2 / 2 + 1 := (le_div_iff₀ hr').mp h1
  have hP' : (P : ℝ) ≤ 2 * c * ((S : ℝ) + L) * T / eps := by
    have : c * ((S : ℝ) + L) * T / (eps / 2) = 2 * c * ((S : ℝ) + L) * T / eps := by
      field_simp
    linarith
  have hT0 : (0 : ℝ) ≤ T := Nat.cast_nonneg T
  have h3 : (T : ℝ) * P ≤ (T : ℝ) * (2 * c * ((S : ℝ) + L) * T / eps) :=
    mul_le_mul_of_nonneg_left hP' hT0
  have h4 : eps * ((T : ℝ) * (2 * c * ((S : ℝ) + L) * T / eps)) = 2 * c * (((S : ℝ) + L) * (T : ℝ) ^ 2) := by
    field_simp
  have h5 : eps * (eps / 2 * r) ≤ eps * ((T : ℝ) * P + (T : ℝ) ^ 2 / 2 + 1) :=
    mul_le_mul_of_nonneg_left h2 heps.le
  have h6 : eps * ((T : ℝ) * P) ≤ 2 * c * (((S : ℝ) + L) * (T : ℝ) ^ 2) := by
    calc eps * ((T : ℝ) * P) ≤ eps * ((T : ℝ) * (2 * c * ((S : ℝ) + L) * T / eps)) :=
          mul_le_mul_of_nonneg_left h3 heps.le
      _ = _ := h4
  nlinarith [h5, h6]

/-- Constant-success specialization (`eps = 1/2`): either the online budget is already of
order `sqrt r` or the advice-query product satisfies `(S+L) T^2 >= r/(32 c)` up to the
additive terms made explicit. -/
theorem tradeoff_half (r T S L : ℕ) (c : ℝ) (bf : ℕ → ℝ)
    (hr : 0 < r) (hc : 0 < c)
    (hbf : ∀ P : ℕ, bf P ≤ ((T : ℝ) * P + (T : ℝ) ^ 2 / 2 + 1) / r)
    (hPres : ∀ γ : ℝ, 0 < γ → ∃ P : ℕ, (P : ℝ) ≤ c * ((S : ℝ) + L) * T / γ ∧ (1 / 2 : ℝ) ≤ bf P + γ) :
    (r : ℝ) / 4 < (T : ℝ) ^ 2 + 2 ∨ (r : ℝ) / (32 * c) ≤ ((S : ℝ) + L) * (T : ℝ) ^ 2 := by
  have h := tradeoff_of_presampling r T S L c (1 / 2) bf hr hc (by norm_num) hbf hPres
  by_cases hcase : (r : ℝ) / 4 < (T : ℝ) ^ 2 + 2
  · exact Or.inl hcase
  · right
    push Not at hcase
    have hr' : (0 : ℝ) < r := by exact_mod_cast hr
    have h7 : (r : ℝ) / 4 ≤ (1 / 2 : ℝ) * (r : ℝ) - (T : ℝ) ^ 2 - 2 := by linarith
    have hQ : 0 ≤ ((S : ℝ) + L) * (T : ℝ) ^ 2 := by positivity
    rw [div_le_iff₀ (by positivity)]
    nlinarith [h, h7]

end BitFixing
