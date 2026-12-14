import Mathlib.Data.ZMod.Basic
import Mathlib.Data.Nat.Choose.Basic
import Mathlib.Data.Finset.Lattice.Fold
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Order.Field.Basic
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-!
# T-0918 (R9.2): Randomised Algorithms and the Averaging Step

We model a randomised algorithm with finite coin space `ι` as a finite probability
distribution `d : FiniteDist ι K` over a family of deterministic algorithms indexed by `ι`
(random coins fixed in advance).

Over any linearly ordered field `K` (`[Field K] [LinearOrder K] [IsStrictOrderedRing K]`,
such as `ℚ` or `ℝ`), we prove:
1. `weighted_mean_le_bound`: if every deterministic algorithm has value `≤ B`,
   then the weighted average is `≤ B`.
2. `weighted_mean_le_max`: the weighted average is at most the maximum
   `Finset.univ.sup' Finset.univ_nonempty f` over the finite family.
3. `exists_det_ge_weighted_mean`: (Yao averaging) there exists a fixed coin choice `i₀ : ι`
   whose success probability is at least the randomised average.
4. `jointSuccessProb_eq_randSuccessProb`: (finite Fubini) averaging the per-secret
   coin-success probability over a uniform secret `n : ZMod r` equals the coin-weighted
   average of each deterministic algorithm's success probability over `n : ZMod r`.
5. `randSuccessProb_le_adaptive_bound` and `jointSuccessProb_le_adaptive_bound`:
   assuming the adaptive deterministic bound `∀ i, detSolved win i ≤ Nat.choose t 2 + 1`
   as an explicit hypothesis, the randomised success probability over coins and a uniform
   secret is at most `(Nat.choose t 2 + 1 : K) / (r : K)`.

Scope caveat: This formalises the coin-fixing reduction over equality-pattern deterministic
algorithms; random labelling of group elements (Shoup's generic-group model with random
bit-string encodings) is a distinct model not covered here.
-/

open scoped BigOperators

namespace RandomisedAveraging

/-- A finite probability distribution over a nonempty finite index type `ι` with weights in `K`. -/
structure FiniteDist (ι : Type*) [Fintype ι] [Nonempty ι] (K : Type*)
    [Field K] [LinearOrder K] [IsStrictOrderedRing K] where
  w : ι → K
  nonneg : ∀ i : ι, 0 ≤ w i
  sum_one : ∑ i : ι, w i = 1

/-- The uniform distribution on a nonempty finite coin space `ι`. -/
noncomputable def uniformDist (ι : Type*) [Fintype ι] [Nonempty ι] (K : Type*)
    [Field K] [LinearOrder K] [IsStrictOrderedRing K] : FiniteDist ι K where
  w := fun _ => (1 : K) / (Fintype.card ι : K)
  nonneg := by
    intro _
    positivity
  sum_one := by
    rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
    have hcard : (Fintype.card ι : K) ≠ 0 :=
      Nat.cast_ne_zero.mpr Fintype.card_ne_zero
    field_simp [hcard]

/-- Weighted mean of a function `f : ι → K` under `d : FiniteDist ι K`. -/
def weightedMean {ι : Type*} [Fintype ι] [Nonempty ι] {K : Type*}
    [Field K] [LinearOrder K] [IsStrictOrderedRing K]
    (d : FiniteDist ι K) (f : ι → K) : K :=
  ∑ i : ι, d.w i * f i

/-- Maximum of `f : ι → K` over a nonempty finite type `ι`. -/
def finiteMax {ι : Type*} [Fintype ι] [Nonempty ι] {K : Type*}
    [Field K] [LinearOrder K] [IsStrictOrderedRing K]
    (f : ι → K) : K :=
  Finset.univ.sup' Finset.univ_nonempty f

/-- Minimum of `f : ι → K` over a nonempty finite type `ι`. -/
def finiteMin {ι : Type*} [Fintype ι] [Nonempty ι] {K : Type*}
    [Field K] [LinearOrder K] [IsStrictOrderedRing K]
    (f : ι → K) : K :=
  Finset.univ.inf' Finset.univ_nonempty f

theorem le_finiteMax {ι : Type*} [Fintype ι] [Nonempty ι] {K : Type*}
    [Field K] [LinearOrder K] [IsStrictOrderedRing K]
    (f : ι → K) (i : ι) : f i ≤ finiteMax f :=
  Finset.le_sup' f (Finset.mem_univ i)

theorem finiteMin_le {ι : Type*} [Fintype ι] [Nonempty ι] {K : Type*}
    [Field K] [LinearOrder K] [IsStrictOrderedRing K]
    (f : ι → K) (i : ι) : finiteMin f ≤ f i :=
  Finset.inf'_le f (Finset.mem_univ i)

/-- If every `f i ≤ B`, then the weighted mean is `≤ B`. -/
theorem weighted_mean_le_bound {ι : Type*} [Fintype ι] [Nonempty ι] {K : Type*}
    [Field K] [LinearOrder K] [IsStrictOrderedRing K]
    (d : FiniteDist ι K) (f : ι → K) (B : K)
    (hB : ∀ i : ι, f i ≤ B) :
    weightedMean d f ≤ B := by
  unfold weightedMean
  calc
    ∑ i : ι, d.w i * f i ≤ ∑ i : ι, d.w i * B := by
      apply Finset.sum_le_sum
      intro i _
      exact mul_le_mul_of_nonneg_left (hB i) (d.nonneg i)
    _ = (∑ i : ι, d.w i) * B := by rw [Finset.sum_mul]
    _ = B := by rw [d.sum_one, one_mul]

/-- If every `B ≤ f i`, then `B ≤ weightedMean d f`. -/
theorem bound_le_weighted_mean {ι : Type*} [Fintype ι] [Nonempty ι] {K : Type*}
    [Field K] [LinearOrder K] [IsStrictOrderedRing K]
    (d : FiniteDist ι K) (f : ι → K) (B : K)
    (hB : ∀ i : ι, B ≤ f i) :
    B ≤ weightedMean d f := by
  unfold weightedMean
  calc
    B = (∑ i : ι, d.w i) * B := by rw [d.sum_one, one_mul]
    _ = ∑ i : ι, d.w i * B := by rw [Finset.sum_mul]
    _ ≤ ∑ i : ι, d.w i * f i := by
      apply Finset.sum_le_sum
      intro i _
      exact mul_le_mul_of_nonneg_left (hB i) (d.nonneg i)

/-- Core averaging lemma: the weighted mean over a finite family is at most its maximum. -/
theorem weighted_mean_le_max {ι : Type*} [Fintype ι] [Nonempty ι] {K : Type*}
    [Field K] [LinearOrder K] [IsStrictOrderedRing K]
    (d : FiniteDist ι K) (f : ι → K) :
    weightedMean d f ≤ finiteMax f :=
  weighted_mean_le_bound d f (finiteMax f) (le_finiteMax f)

/-- Lower counterpart: the minimum of a finite family is at most its weighted mean. -/
theorem min_le_weighted_mean {ι : Type*} [Fintype ι] [Nonempty ι] {K : Type*}
    [Field K] [LinearOrder K] [IsStrictOrderedRing K]
    (d : FiniteDist ι K) (f : ι → K) :
    finiteMin f ≤ weightedMean d f :=
  bound_le_weighted_mean d f (finiteMin f) (finiteMin_le f)

/-- Yao's averaging principle: there exists a fixed coin choice `i₀` achieving at least the mean. -/
theorem exists_det_ge_weighted_mean {ι : Type*} [Fintype ι] [Nonempty ι] {K : Type*}
    [Field K] [LinearOrder K] [IsStrictOrderedRing K]
    (d : FiniteDist ι K) (f : ι → K) :
    ∃ i₀ : ι, weightedMean d f ≤ f i₀ := by
  obtain ⟨i₀, _, hi₀⟩ := Finset.exists_max_image Finset.univ f Finset.univ_nonempty
  exact ⟨i₀, weighted_mean_le_bound d f (f i₀) (fun i => hi₀ i (Finset.mem_univ i))⟩

/-- Specialization to the uniform distribution over finite coins `ι`. -/
theorem uniform_mean_le_max {ι : Type*} [Fintype ι] [Nonempty ι] {K : Type*}
    [Field K] [LinearOrder K] [IsStrictOrderedRing K]
    (f : ι → K) :
    (∑ i : ι, f i) / (Fintype.card ι : K) ≤ finiteMax f := by
  have h := weighted_mean_le_max (uniformDist ι K) f
  unfold weightedMean uniformDist at h
  simp only [one_div] at h
  have hrew : (∑ i : ι, (Fintype.card ι : K)⁻¹ * f i) = (∑ i : ι, f i) / (Fintype.card ι : K) := by
    rw [← Finset.mul_sum, inv_mul_eq_div]
  rwa [hrew] at h

/-! ### Joint model over random coins `i : ι` and uniform secret `n : ZMod r` -/

/-- Number of secrets `n : ZMod r` solved by deterministic algorithm `i`. -/
def detSolved {ι : Type*} {r : ℕ} [NeZero r] (win : ι → ZMod r → Bool) (i : ι) : ℕ :=
  (Finset.univ.filter (fun n : ZMod r => win i n = true)).card

/-- Success probability of deterministic algorithm `i` against a uniform secret in `ZMod r`. -/
def detProb {ι : Type*} {r : ℕ} [NeZero r] (K : Type*)
    [Field K] [LinearOrder K] [IsStrictOrderedRing K]
    (win : ι → ZMod r → Bool) (i : ι) : K :=
  (detSolved win i : K) / (r : K)

/-- For a fixed secret `n : ZMod r`, probability over coins `d` that the algorithm solves `n`. -/
def secretProb {ι : Type*} [Fintype ι] [Nonempty ι] {r : ℕ} [NeZero r]
    {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
    (d : FiniteDist ι K) (win : ι → ZMod r → Bool) (n : ZMod r) : K :=
  ∑ i : ι, if win i n = true then d.w i else 0

/-- Randomised success probability defined as the coin-weighted average of `detProb`. -/
def randSuccessProb {ι : Type*} [Fintype ι] [Nonempty ι] {r : ℕ} [NeZero r]
    {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
    (d : FiniteDist ι K) (win : ι → ZMod r → Bool) : K :=
  weightedMean d (detProb K win)

/-- Joint success probability defined as the average over uniform `n : ZMod r` of `secretProb`. -/
def jointSuccessProb {ι : Type*} [Fintype ι] [Nonempty ι] {r : ℕ} [NeZero r]
    {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
    (d : FiniteDist ι K) (win : ι → ZMod r → Bool) : K :=
  (∑ n : ZMod r, secretProb d win n) / (r : K)

/-- Finite Fubini theorem: averaging over secrets then coins equals averaging over coins then secrets. -/
theorem jointSuccessProb_eq_randSuccessProb {ι : Type*} [Fintype ι] [Nonempty ι]
    {r : ℕ} [NeZero r] {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
    (d : FiniteDist ι K) (win : ι → ZMod r → Bool) :
    jointSuccessProb d win = randSuccessProb d win := by
  unfold jointSuccessProb secretProb randSuccessProb weightedMean detProb detSolved
  rw [Finset.sum_comm, div_eq_mul_inv, Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro i _
  have hsum : (∑ n : ZMod r, if win i n = true then d.w i else 0) =
      ((Finset.univ.filter (fun n : ZMod r => win i n = true)).card : K) * d.w i := by
    rw [← Finset.sum_filter, Finset.sum_const, nsmul_eq_mul]
  rw [hsum, div_eq_mul_inv]
  ring

/-- The joint success probability over coins and uniform secret is at most the deterministic max. -/
theorem jointSuccessProb_le_max_detProb {ι : Type*} [Fintype ι] [Nonempty ι]
    {r : ℕ} [NeZero r] {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
    (d : FiniteDist ι K) (win : ι → ZMod r → Bool) :
    jointSuccessProb d win ≤ finiteMax (detProb K win) := by
  rw [jointSuccessProb_eq_randSuccessProb]
  exact weighted_mean_le_max d (detProb K win)

/-- Worst-case secret success probability is at most the deterministic maximum over coins. -/
theorem worst_case_secretProb_le_max_detProb {ι : Type*} [Fintype ι] [Nonempty ι]
    {r : ℕ} [NeZero r] {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
    (d : FiniteDist ι K) (win : ι → ZMod r → Bool) :
    finiteMin (secretProb d win) ≤ finiteMax (detProb K win) := by
  have hmin : finiteMin (secretProb d win) ≤ jointSuccessProb d win := by
    unfold jointSuccessProb
    have hr : (0 : K) < (r : K) := Nat.cast_pos.mpr (NeZero.pos r)
    rw [le_div_iff₀ hr]
    calc
      finiteMin (secretProb d win) * (r : K)
          = ∑ _n : ZMod r, finiteMin (secretProb d win) := by
              rw [Finset.sum_const, Finset.card_univ, ZMod.card, nsmul_eq_mul, mul_comm]
      _ ≤ ∑ n : ZMod r, secretProb d win n := by
              apply Finset.sum_le_sum
              intro n _
              exact finiteMin_le (secretProb d win) n
  exact le_trans hmin (jointSuccessProb_le_max_detProb d win)

/-! ### Conditional Corollary under the Adaptive Deterministic Bound -/

/--
Main conditional corollary (count hypothesis form):
If every deterministic adaptive algorithm in the support solves at most `Nat.choose t 2 + 1`
secrets in `ZMod r`, then the randomised algorithm succeeds with probability at most
`(Nat.choose t 2 + 1) / r` over the random coins and a uniform secret `n : ZMod r`.
-/
theorem randSuccessProb_le_adaptive_bound {ι : Type*} [Fintype ι] [Nonempty ι]
    {r t : ℕ} [NeZero r] {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
    (d : FiniteDist ι K) (win : ι → ZMod r → Bool)
    (h_adapt : ∀ i : ι, detSolved win i ≤ Nat.choose t 2 + 1) :
    randSuccessProb d win ≤ ((Nat.choose t 2 + 1 : ℕ) : K) / (r : K) := by
  apply weighted_mean_le_bound
  intro i
  unfold detProb
  have hr : (0 : K) ≤ (r : K) := Nat.cast_nonneg r
  apply div_le_div_of_nonneg_right _ hr
  exact_mod_cast h_adapt i

/-- Equivalent statement directly for `jointSuccessProb` (uniform secret then coins). -/
theorem jointSuccessProb_le_adaptive_bound {ι : Type*} [Fintype ι] [Nonempty ι]
    {r t : ℕ} [NeZero r] {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
    (d : FiniteDist ι K) (win : ι → ZMod r → Bool)
    (h_adapt : ∀ i : ι, detSolved win i ≤ Nat.choose t 2 + 1) :
    jointSuccessProb d win ≤ ((Nat.choose t 2 + 1 : ℕ) : K) / (r : K) := by
  rw [jointSuccessProb_eq_randSuccessProb]
  exact randSuccessProb_le_adaptive_bound d win h_adapt

/-- Equivalent statement when the adaptive bound is supplied in probability form. -/
theorem jointSuccessProb_le_adaptive_prob_bound {ι : Type*} [Fintype ι] [Nonempty ι]
    {r t : ℕ} [NeZero r] {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
    (d : FiniteDist ι K) (win : ι → ZMod r → Bool)
    (h_adapt : ∀ i : ι, detProb K win i ≤ ((Nat.choose t 2 + 1 : ℕ) : K) / (r : K)) :
    jointSuccessProb d win ≤ ((Nat.choose t 2 + 1 : ℕ) : K) / (r : K) := by
  rw [jointSuccessProb_eq_randSuccessProb]
  exact weighted_mean_le_bound d (detProb K win) _ h_adapt

/-- Algebraic rewrite displaying `Nat.choose t 2 = t * (t - 1) / 2`. -/
theorem jointSuccessProb_le_adaptive_bound_explicit {ι : Type*} [Fintype ι] [Nonempty ι]
    {r t : ℕ} [NeZero r] {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
    (d : FiniteDist ι K) (win : ι → ZMod r → Bool)
    (h_adapt : ∀ i : ι, detSolved win i ≤ Nat.choose t 2 + 1) :
    jointSuccessProb d win ≤ ((t * (t - 1) / 2 + 1 : ℕ) : K) / (r : K) := by
  have h := jointSuccessProb_le_adaptive_bound d win h_adapt
  rwa [Nat.choose_two_right] at h

/-- Multiplicative form avoiding division: `jointSuccessProb * r ≤ C(t, 2) + 1`. -/
theorem jointSuccessProb_mul_r_le_adaptive_bound {ι : Type*} [Fintype ι] [Nonempty ι]
    {r t : ℕ} [NeZero r] {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
    (d : FiniteDist ι K) (win : ι → ZMod r → Bool)
    (h_adapt : ∀ i : ι, detSolved win i ≤ Nat.choose t 2 + 1) :
    jointSuccessProb d win * (r : K) ≤ ((Nat.choose t 2 + 1 : ℕ) : K) := by
  have hr : (0 : K) < (r : K) := Nat.cast_pos.mpr (NeZero.pos r)
  exact (le_div_iff₀ hr).mp (jointSuccessProb_le_adaptive_bound d win h_adapt)

end RandomisedAveraging
