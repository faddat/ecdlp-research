import Mathlib.Data.ZMod.Basic
import Mathlib.Data.Finset.Card
import Mathlib.Data.Nat.Choose.Basic
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Tactic

/-!
# T-1373 (`T-0001:R33.1`): Finite Noisy Equality-Oracle Generic-Group Lower Bounds

This standalone Lean 4 + Mathlib file formalizes the comparison-only generic-group ECDLP game
over a prime-order cyclic group `G ≅ ZMod r` (`Fact (Nat.Prime r)`) under **two** explicit
noise models on binary pairwise equality answers `eval f x = eval g x`:

1. **Independent Stochastic Noise (`BSC(ε)`, `0 ≤ ε ≤ 1/2`):**
   Every binary equality query along a depth-`N` adaptive binary decision tree `NoisyTree r N`
   independently flips its true answer with probability `ε`. We prove:
   - `expectedSolved_le`: `∑ x, winProb ε t x ≤ 1 + N * (1 - 2 * ε)`.
   - `shoup_noisy_expectedSolved_le` (for `N = (T + 2).choose 2`, matching `T` group queries from `{P, Q}`):
     `expectedSolved ε t ≤ 1 + (T + 2).choose 2 * (1 - 2 * ε)`.
   - Exact truthful recovery at `ε = 0` (`expectedSolved_zero_shoup`: `≤ 1 + (T + 2).choose 2`)
     and pure-noise collapse at `ε = 1/2` (`expectedSolved_half`: `≤ 1`, `avgSucc ≤ 1/r`).
   - Exact tightness at `N = 1` (`expectedSolved_testPQ`: `= 2 * (1 - ε) = 1 + 1 * (1 - 2 * ε)`).
   - Explicit query lower bound `noisy_query_sqrt_lower_bound`:
     `Real.sqrt (2 * (α * r - 1) / (1 - 2 * ε)) - 2 ≤ T`.
   - Finite randomized extension via Yao convex averaging (`randAvgSucc_le`).

2. **Worst-Case Adversarial `f`-Lies Model:**
   An adversary may flip up to `f` binary equality answers arbitrarily to defeat the solver.
   We formalize exact adversarial survivability `advWins t f x` and prove via all-NO spine
   double-counting (`advSolved_card_bound`):
   `(f + 1) * ((advSolved t f).card - 1) ≤ N` (hence `K ≤ 1 + N / (f + 1)`), recovering
   `K ≤ N + 1` at `f = 0` and `K ≤ 1` when `f ≥ N`.

No `o(sqrt r)` claim is made.
-/

open scoped Classical

namespace NoisyGGM

/-- Linear form `(a, b)` representing group element `[a + b * x] P`. -/
abbrev Form (r : ℕ) := ZMod r × ZMod r

/-- Evaluate linear form `(a, b)` at secret `x`. -/
def eval {r : ℕ} (f : Form r) (x : ZMod r) : ZMod r :=
  f.1 + f.2 * x

/-- Public base point `P = (1, 0)` and challenge point `Q = (0, 1)`. -/
def formP (r : ℕ) : Form r := (1, 0)
def formQ (r : ℕ) : Form r := (0, 1)

lemma formP_ne_formQ (r : ℕ) [Fact (Nat.Prime r)] : formP r ≠ formQ r := by
  intro h
  have h1 : (1 : ZMod r) = 0 := congrArg Prod.fst h
  exact one_ne_zero h1

/-- Set of secrets `x` where two forms `f, g` evaluate to the same group element. -/
def eqSet {r : ℕ} [NeZero r] (f g : Form r) : Finset (ZMod r) :=
  Finset.univ.filter (fun x => eval f x = eval g x)

/-- Two distinct linear forms over prime-order `ZMod r` agree on at most one secret. -/
theorem card_eqSet_le_one {r : ℕ} [Fact (Nat.Prime r)] {f g : Form r} (hne : f ≠ g) :
    (eqSet f g).card ≤ 1 := by
  rw [eqSet, Finset.card_le_one]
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
    exact hne (Prod.ext ha' hb')
  · exact sub_eq_zero.mp hxy

/-- Depth-`N` adaptive binary decision tree for comparison-only noisy equality queries.
    Each internal node tests whether two distinct linear forms `f ≠ g` collide (`eval f x = eval g x`)
    and branches on the noisy binary answer (`yes` / `no`). -/
inductive NoisyTree (r : ℕ) : ℕ → Type where
  | done (guess : ZMod r) : NoisyTree r 0
  | node {N : ℕ} (f g : Form r) (hne : f ≠ g)
      (yes no : NoisyTree r N) : NoisyTree r (N + 1)

/-! ## Part 1: Independent Stochastic Flip Noise (`BSC(ε)`, `0 ≤ ε ≤ 1/2`) -/

/-- Exact probability that `t` outputs `x` when the true secret is `x` and every binary
    equality answer is independently flipped with probability `ε`. -/
noncomputable def winProb {r : ℕ} (ε : ℝ) :
    ∀ {N : ℕ}, NoisyTree r N → ZMod r → ℝ
  | _, .done guess, x => if guess = x then 1 else 0
  | _, .node f g _ yes no, x =>
      if eval f x = eval g x then
        (1 - ε) * winProb ε yes x + ε * winProb ε no x
      else
        ε * winProb ε yes x + (1 - ε) * winProb ε no x

/-- Expected number of secrets solved: `∑ x : ZMod r, winProb ε t x`. -/
noncomputable def expectedSolved {r N : ℕ} [NeZero r] (ε : ℝ) (t : NoisyTree r N) : ℝ :=
  ∑ x : ZMod r, winProb ε t x

/-- Average success probability over uniform secret `x ∈ ZMod r`. -/
noncomputable def avgSucc {r N : ℕ} [NeZero r] (ε : ℝ) (t : NoisyTree r N) : ℝ :=
  expectedSolved ε t / (r : ℝ)

theorem winProb_nonneg {r N : ℕ} {ε : ℝ} (h0 : 0 ≤ ε) (h1 : ε ≤ 1)
    (t : NoisyTree r N) (x : ZMod r) : 0 ≤ winProb ε t x := by
  induction t with
  | done guess =>
    unfold winProb
    split_ifs <;> linarith
  | node f g _ yes no ihy ihn =>
    unfold winProb
    have h1e : 0 ≤ 1 - ε := by linarith
    have hy := ihy
    have hn := ihn
    split_ifs <;> nlinarith

theorem winProb_le_one {r N : ℕ} {ε : ℝ} (h0 : 0 ≤ ε) (h1 : ε ≤ 1)
    (t : NoisyTree r N) (x : ZMod r) : winProb ε t x ≤ 1 := by
  induction t with
  | done guess =>
    unfold winProb
    split_ifs <;> linarith
  | node f g _ yes no ihy ihn =>
    unfold winProb
    have h1e : 0 ≤ 1 - ε := by linarith
    have hy := ihy
    have hn := ihn
    split_ifs <;> nlinarith

/-- Core exact noisy binary-tree upper bound:
    for prime `r` and `0 ≤ ε ≤ 1/2`, any depth-`N` adaptive noisy equality tree solves
    at most `1 + N * (1 - 2 * ε)` secrets in expectation. -/
theorem expectedSolved_le {r N : ℕ} [Fact (Nat.Prime r)] {ε : ℝ}
    (h0 : 0 ≤ ε) (hhalf : ε ≤ 1 / 2) (t : NoisyTree r N) :
    expectedSolved ε t ≤ 1 + (N : ℝ) * (1 - 2 * ε) := by
  have h1 : ε ≤ 1 := by linarith
  have h1e : 0 ≤ 1 - ε := by linarith
  have h12e : 0 ≤ 1 - 2 * ε := by linarith
  induction t with
  | done guess =>
    unfold expectedSolved winProb
    simp
  | @node M f g hne yes no ihy ihn =>
    unfold expectedSolved
    -- Decompose each summand into the noise baseline plus the collision-root bonus
    have hdecomp : ∀ x : ZMod r,
        winProb ε (NoisyTree.node f g hne yes no) x =
          (ε * winProb ε yes x + (1 - ε) * winProb ε no x) +
          (if eval f x = eval g x then (1 - 2 * ε) * (winProb ε yes x - winProb ε no x) else 0) := by
      intro x
      by_cases h : eval f x = eval g x
      · simp only [winProb, h, ↓reduceIte]
        ring
      · simp only [winProb, h, ↓reduceIte]
        ring
    simp_rw [hdecomp, Finset.sum_add_distrib, ← Finset.mul_sum]
    have hbase : ε * expectedSolved ε yes + (1 - ε) * expectedSolved ε no ≤
        1 + (M : ℝ) * (1 - 2 * ε) := by
      nlinarith
    have hbonus : (∑ x : ZMod r,
        if eval f x = eval g x then (1 - 2 * ε) * (winProb ε yes x - winProb ε no x) else 0) ≤
        1 - 2 * ε := by
      have hle1 : ∀ x : ZMod r,
          (if eval f x = eval g x then (1 - 2 * ε) * (winProb ε yes x - winProb ε no x) else 0) ≤
          (if eval f x = eval g x then 1 - 2 * ε else 0) := by
        intro x
        split_ifs
        · have hy1 : winProb ε yes x ≤ 1 := winProb_le_one h0 h1 yes x
          have hn0 : 0 ≤ winProb ε no x := winProb_nonneg h0 h1 no x
          nlinarith
        · exact le_refl 0
      have hsum_le := Finset.sum_le_sum (fun x (_ : x ∈ Finset.univ) => hle1 x)
      have hcard_eq : (∑ x : ZMod r, if eval f x = eval g x then (1 - 2 * ε) else 0) =
          ((eqSet f g).card : ℝ) * (1 - 2 * ε) := by
        rw [← Finset.sum_filter, Finset.sum_const, nsmul_eq_mul, eqSet]
      have hcard_le : ((eqSet f g).card : ℝ) ≤ 1 := by
        exact_mod_cast card_eqSet_le_one hne
      calc
        (∑ x : ZMod r, if eval f x = eval g x then (1 - 2 * ε) * (winProb ε yes x - winProb ε no x) else 0)
            ≤ ∑ x : ZMod r, if eval f x = eval g x then (1 - 2 * ε) else 0 := hsum_le
        _ = ((eqSet f g).card : ℝ) * (1 - 2 * ε) := hcard_eq
        _ ≤ 1 * (1 - 2 * ε) := mul_le_mul_of_nonneg_right hcard_le h12e
        _ = 1 - 2 * ε := one_mul _
    unfold expectedSolved at hbase
    push_cast
    linarith

/-- Average success probability upper bound for depth-`N` noisy equality trees. -/
theorem avgSucc_le {r N : ℕ} [Fact (Nat.Prime r)] {ε : ℝ}
    (h0 : 0 ≤ ε) (hhalf : ε ≤ 1 / 2) (t : NoisyTree r N) :
    avgSucc ε t ≤ (1 + (N : ℝ) * (1 - 2 * ε)) / (r : ℝ) := by
  unfold avgSucc
  have hrpos : (0 : ℝ) ≤ (r : ℝ) := Nat.cast_nonneg r
  exact div_le_div_of_nonneg_right (expectedSolved_le h0 hhalf t) hrpos

/-- Depth-`T` generic-group specialization (`N = (T + 2).choose 2` pairwise checks from `T` group
    queries starting from `{P, Q}`):
    `expectedSolved ε t ≤ (1 + C(T + 2, 2)) - 2 * ε * C(T + 2, 2)`. -/
theorem shoup_noisy_expectedSolved_le {r T : ℕ} [Fact (Nat.Prime r)] {ε : ℝ}
    (h0 : 0 ≤ ε) (hhalf : ε ≤ 1 / 2) (t : NoisyTree r ((T + 2).choose 2)) :
    expectedSolved ε t ≤ 1 + ((T + 2).choose 2 : ℝ) * (1 - 2 * ε) :=
  expectedSolved_le h0 hhalf t

/-- Truthful (`ε = 0`) specialization: exact recovery of Shoup's bound `1 + C(T + 2, 2)`. -/
theorem expectedSolved_zero_shoup {r T : ℕ} [Fact (Nat.Prime r)]
    (t : NoisyTree r ((T + 2).choose 2)) :
    expectedSolved 0 t ≤ 1 + ((T + 2).choose 2 : ℝ) := by
  have h := shoup_noisy_expectedSolved_le (show (0 : ℝ) ≤ 0 by norm_num) (show (0 : ℝ) ≤ 1 / 2 by norm_num) t
  linarith

/-- Pure-noise (`ε = 1/2`) collapse: at most 1 secret solved in expectation (`avgSucc ≤ 1 / r`). -/
theorem expectedSolved_half {r N : ℕ} [Fact (Nat.Prime r)] (t : NoisyTree r N) :
    expectedSolved (1 / 2) t ≤ 1 := by
  have h := expectedSolved_le (show (0 : ℝ) ≤ 1 / 2 by norm_num) (le_refl (1 / 2 : ℝ)) t
  linarith

theorem avgSucc_half {r N : ℕ} [Fact (Nat.Prime r)] (t : NoisyTree r N) :
    avgSucc (1 / 2) t ≤ 1 / (r : ℝ) := by
  unfold avgSucc
  have hrpos : (0 : ℝ) ≤ (r : ℝ) := Nat.cast_nonneg r
  exact div_le_div_of_nonneg_right (expectedSolved_half t) hrpos

lemma two_mul_choose_two (n : ℕ) : 2 * n.choose 2 = n * (n - 1) := by
  induction n with
  | zero => simp
  | succ k ih =>
    rw [Nat.choose_succ_succ k 1, Nat.choose_one_right, Nat.mul_add, ih]
    cases k with
    | zero => simp
    | succ m =>
      simp only [Nat.add_sub_cancel]
      ring

/-- Explicit quadratic query lower bound under independent noise `0 ≤ ε < 1/2`:
    achieving success probability `≥ α` requires `2 * (α * r - 1) ≤ (1 - 2 * ε) * (T + 2) * (T + 1)`. -/
theorem noisy_query_lower_bound {r T : ℕ} [Fact (Nat.Prime r)] {ε α : ℝ}
    (h0 : 0 ≤ ε) (hhalf : ε ≤ 1 / 2)
    (t : NoisyTree r ((T + 2).choose 2))
    (hα : α ≤ avgSucc ε t) :
    2 * (α * (r : ℝ) - 1) ≤ (1 - 2 * ε) * ((T : ℝ) + 2) * ((T : ℝ) + 1) := by
  have hrpos : (0 : ℝ) < (r : ℝ) := by exact_mod_cast (Fact.out : Nat.Prime r).pos
  have havg := le_trans hα (avgSucc_le h0 hhalf t)
  have hmul : α * (r : ℝ) ≤ 1 + ((T + 2).choose 2 : ℝ) * (1 - 2 * ε) :=
    (le_div_iff₀ hrpos).mp havg
  have hch : (2 : ℝ) * ((T + 2).choose 2 : ℝ) = ((T : ℝ) + 2) * ((T : ℝ) + 1) := by
    have hnat : 2 * (T + 2).choose 2 = (T + 2) * (T + 1) := by
      have h := two_mul_choose_two (T + 2)
      have hsub : T + 2 - 1 = T + 1 := by omega
      rwa [hsub] at h
    have hcast : ((2 * (T + 2).choose 2 : ℕ) : ℝ) = (((T + 2) * (T + 1) : ℕ) : ℝ) := by
      exact_mod_cast hnat
    push_cast at hcast
    exact hcast
  nlinarith

/-- Explicit square-root query lower bound with the `1 / sqrt(1 - 2*ε)` noise inflation factor:
    `Real.sqrt (2 * (α * r - 1) / (1 - 2 * ε)) - 2 ≤ T`. -/
theorem noisy_query_sqrt_lower_bound {r T : ℕ} [Fact (Nat.Prime r)] {ε α : ℝ}
    (h0 : 0 ≤ ε) (hlt : ε < 1 / 2)
    (t : NoisyTree r ((T + 2).choose 2))
    (hα : α ≤ avgSucc ε t) :
    Real.sqrt (2 * (α * (r : ℝ) - 1) / (1 - 2 * ε)) - 2 ≤ (T : ℝ) := by
  have hq := noisy_query_lower_bound h0 (le_of_lt hlt) t hα
  have h12e : 0 < 1 - 2 * ε := by linarith
  have hT0 : (0 : ℝ) ≤ (T : ℝ) := Nat.cast_nonneg T
  have hsq : 2 * (α * (r : ℝ) - 1) / (1 - 2 * ε) ≤ ((T : ℝ) + 2) ^ 2 := by
    rw [div_le_iff₀ h12e]
    nlinarith
  have hsqrt : Real.sqrt (2 * (α * (r : ℝ) - 1) / (1 - 2 * ε)) ≤ (T : ℝ) + 2 := by
    calc
      Real.sqrt (2 * (α * (r : ℝ) - 1) / (1 - 2 * ε)) ≤ Real.sqrt (((T : ℝ) + 2) ^ 2) :=
        Real.sqrt_le_sqrt hsq
      _ = (T : ℝ) + 2 := Real.sqrt_sq (by positivity)
  linarith

/-! ## Randomized Strategies Extension (Yao Convex Averaging) -/

/-- Expected average success probability of a finite randomized mixture of noisy equality trees
    over coin space `Ω` with weights `w : Ω → ℝ`. -/
noncomputable def randAvgSucc {r N : ℕ} [NeZero r] {Ω : Type*} [Fintype Ω]
    (ε : ℝ) (w : Ω → ℝ) (trees : Ω → NoisyTree r N) : ℝ :=
  ∑ ω : Ω, w ω * avgSucc ε (trees ω)

theorem randAvgSucc_le {r N : ℕ} [Fact (Nat.Prime r)] {Ω : Type*} [Fintype Ω] {ε : ℝ}
    (h0 : 0 ≤ ε) (hhalf : ε ≤ 1 / 2)
    (w : Ω → ℝ) (hw_nonneg : ∀ ω, 0 ≤ w ω) (hw_sum : ∑ ω : Ω, w ω = 1)
    (trees : Ω → NoisyTree r N) :
    randAvgSucc ε w trees ≤ (1 + (N : ℝ) * (1 - 2 * ε)) / (r : ℝ) := by
  unfold randAvgSucc
  calc
    ∑ ω : Ω, w ω * avgSucc ε (trees ω)
        ≤ ∑ ω : Ω, w ω * ((1 + (N : ℝ) * (1 - 2 * ε)) / (r : ℝ)) := by
          refine Finset.sum_le_sum (fun ω _ => ?_)
          exact mul_le_mul_of_nonneg_left (avgSucc_le h0 hhalf (trees ω)) (hw_nonneg ω)
    _ = (∑ ω : Ω, w ω) * ((1 + (N : ℝ) * (1 - 2 * ε)) / (r : ℝ)) := by rw [← Finset.sum_mul]
    _ = (1 + (N : ℝ) * (1 - 2 * ε)) / (r : ℝ) := by rw [hw_sum, one_mul]

/-! ## Part 2: Worst-Case Adversarial `f`-Lies Model -/

/-- Exact worst-case survivability under an adversary who may flip up to `f` binary answers:
    `advWins t f x` holds iff `t` outputs `x` under EVERY adversarial flip pattern using `≤ f` lies. -/
def advWins {r : ℕ} : ∀ {N : ℕ}, NoisyTree r N → ℕ → ZMod r → Prop
  | _, .done guess, _, x => guess = x
  | _, .node f g _ yes no, lies, x =>
      if eval f x = eval g x then
        advWins yes lies x ∧ (lies > 0 → advWins no (lies - 1) x)
      else
        advWins no lies x ∧ (lies > 0 → advWins yes (lies - 1) x)

/-- Leaf guess reached when the oracle answers `NO` to every query. -/
def allNoGuess {r : ℕ} : ∀ {N : ℕ}, NoisyTree r N → ZMod r
  | _, .done guess => guess
  | _, .node _ _ _ _ no => allNoGuess no

/-- Number of queries along the all-`NO` spine where secret `x` actually triggers a collision. -/
def allNoHits {r : ℕ} : ∀ {N : ℕ}, NoisyTree r N → ZMod r → ℕ
  | _, .done _, _ => 0
  | _, .node f g _ _ no, x =>
      (if eval f x = eval g x then 1 else 0) + allNoHits no x

/-- Key adversarial spine lemma: if `x` survives `f` adversarial lies, then either `x` is the
    all-`NO` leaf guess or `x` must collide on at least `f + 1` queries along the all-`NO` spine
    (otherwise the adversary flips all of `x`'s `YES` queries to `NO` and forces `allNoGuess t`). -/
theorem advWins_imp_hits_gt {r N : ℕ} (t : NoisyTree r N) (f : ℕ) (x : ZMod r)
    (hw : advWins t f x) (hne : x ≠ allNoGuess t) :
    f + 1 ≤ allNoHits t x := by
  induction t generalizing f with
  | done guess =>
    simp only [advWins, allNoGuess] at hw hne
    exact (hne hw.symm).elim
  | node u v _ yes no _ ihn =>
    simp only [allNoGuess] at hne
    simp only [advWins] at hw
    simp only [allNoHits]
    by_cases heq : eval u x = eval v x
    · simp only [heq, ↓reduceIte] at hw ⊢
      cases f with
      | zero => omega
      | succ f' =>
        have hno : advWins no f' x := hw.2 (Nat.succ_pos f')
        have ih := ihn f' hno hne
        omega
    · simp only [heq, ↓reduceIte, zero_add] at hw ⊢
      exact ihn f hw.1 hne

/-- Sum of `allNoHits t x` across all secrets `x : ZMod r` is at most the tree depth `N`. -/
theorem sum_allNoHits_le {r N : ℕ} [Fact (Nat.Prime r)] (t : NoisyTree r N) :
    ∑ x : ZMod r, allNoHits t x ≤ N := by
  induction t with
  | done _ =>
    simp [allNoHits]
  | @node M u v hne _ no _ ihn =>
    simp only [allNoHits, Finset.sum_add_distrib]
    have hstep : (∑ x : ZMod r, if eval u x = eval v x then 1 else 0) ≤ 1 := by
      have hcard : (∑ x : ZMod r, if eval u x = eval v x then 1 else 0) = (eqSet u v).card := by
        rw [← Finset.sum_filter, Finset.sum_const, smul_eq_mul, mul_one, eqSet]
      rw [hcard]
      exact card_eqSet_le_one hne
    omega

/-- Set of secrets guaranteed to be solved against any `f`-lie adversary. -/
noncomputable def advSolved {r N : ℕ} [NeZero r] (t : NoisyTree r N) (f : ℕ) : Finset (ZMod r) :=
  Finset.univ.filter (fun x => advWins t f x)

/-- Exact Adversarial `f`-Lies Upper Bound:
    `(f + 1) * ((advSolved t f).card - 1) ≤ N` (so `K_adv ≤ 1 + N / (f + 1)`).
    Specializes to `K ≤ N + 1` at `f = 0` and `K ≤ 1` whenever `f ≥ N`. -/
theorem advSolved_card_bound {r N : ℕ} [Fact (Nat.Prime r)] (t : NoisyTree r N) (f : ℕ) :
    (f + 1) * ((advSolved t f).card - 1) ≤ N := by
  have hcard_le : (advSolved t f).card - 1 ≤ ((advSolved t f).erase (allNoGuess t)).card := by
    by_cases hm : allNoGuess t ∈ advSolved t f
    · rw [Finset.card_erase_of_mem hm]
    · rw [Finset.erase_eq_of_notMem hm]
      omega
  set S := (advSolved t f).erase (allNoGuess t)
  have hsum_S : (f + 1) * S.card ≤ ∑ x ∈ S, allNoHits t x := by
    calc
      (f + 1) * S.card = ∑ _x ∈ S, (f + 1) := by rw [Finset.sum_const, smul_eq_mul, mul_comm]
      _ ≤ ∑ x ∈ S, allNoHits t x := by
        refine Finset.sum_le_sum (fun x hx => ?_)
        have hne : x ≠ allNoGuess t := (Finset.mem_erase.mp hx).1
        have hw : advWins t f x := (Finset.mem_filter.mp (Finset.mem_erase.mp hx).2).2
        exact advWins_imp_hits_gt t f x hw hne
  have hsub : ∑ x ∈ S, allNoHits t x ≤ ∑ x : ZMod r, allNoHits t x :=
    Finset.sum_le_univ_sum_of_nonneg (fun _ => Nat.zero_le _)
  calc
    (f + 1) * ((advSolved t f).card - 1) ≤ (f + 1) * S.card := Nat.mul_le_mul_left (f + 1) hcard_le
    _ ≤ ∑ x ∈ S, allNoHits t x := hsum_S
    _ ≤ ∑ x : ZMod r, allNoHits t x := hsub
    _ ≤ N := sum_allNoHits_le t

theorem advSolved_le_div {r N : ℕ} [Fact (Nat.Prime r)] (t : NoisyTree r N) (f : ℕ) :
    (advSolved t f).card ≤ 1 + N / (f + 1) := by
  have h := advSolved_card_bound t f
  have hpos : 0 < f + 1 := Nat.succ_pos f
  have hdiv : (advSolved t f).card - 1 ≤ N / (f + 1) :=
    (Nat.le_div_iff_mul_le hpos).mpr (by rw [mul_comm]; exact h)
  omega

/-! ## Part 3: Concrete Optimal `N = 1` Strategy (Tightness) & Small-`r` Sanity Bounds -/

/-- Concrete 1-query strategy testing `P = Q` (`eval (1,0) x = eval (0,1) x ↔ x = 1`):
    outputs `1` on `YES` and `0` on `NO`. -/
def testPQ (r : ℕ) [Fact (Nat.Prime r)] : NoisyTree r 1 :=
  NoisyTree.node (formP r) (formQ r) (formP_ne_formQ r)
    (NoisyTree.done 1) (NoisyTree.done 0)

/-- Exact tightness at `N = 1` for EVERY prime `r` and EVERY `ε ∈ ℝ`:
    `expectedSolved ε (testPQ r) = 2 * (1 - ε) = 1 + 1 * (1 - 2 * ε)`! -/
theorem expectedSolved_testPQ (r : ℕ) [Fact (Nat.Prime r)] (ε : ℝ) :
    expectedSolved ε (testPQ r) = 2 * (1 - ε) := by
  have h10 : (1 : ZMod r) ≠ 0 := one_ne_zero
  have hev : ∀ x : ZMod r, eval (formP r) x = eval (formQ r) x ↔ x = 1 := by
    intro x
    simp [eval, formP, formQ, eq_comm]
  have hpt : ∀ x : ZMod r,
      winProb ε (testPQ r) x =
      (if x = 1 then 1 - ε else 0) + (if x = 0 then 1 - ε else 0) := by
    intro x
    unfold testPQ winProb
    by_cases hx1 : x = 1
    · have he : eval (formP r) x = eval (formQ r) x := (hev x).mpr hx1
      subst hx1
      simp [winProb, he, h10.symm]
    · have hne : eval (formP r) x ≠ eval (formQ r) x := fun h => hx1 ((hev x).mp h)
      by_cases hx0 : x = 0
      · subst hx0
        simp [winProb, hne, h10]
      · have h1x : (1 : ZMod r) ≠ x := fun h => hx1 h.symm
        have h0x : (0 : ZMod r) ≠ x := fun h => hx0 h.symm
        simp [winProb, hne, hx1, hx0, h1x, h0x]
  unfold expectedSolved
  simp_rw [hpt]
  rw [Finset.sum_add_distrib]
  simp
  ring

instance : Fact (Nat.Prime 7) := ⟨by decide⟩
instance : Fact (Nat.Prime 11) := ⟨by decide⟩
instance : Fact (Nat.Prime 13) := ⟨by decide⟩
instance : Fact (Nat.Prime 19) := ⟨by decide⟩

/-- Small-`r` sanity check (`r = 7, T = 1` i.e. `N = 3, ε = 1/4`):
    `avgSucc (1/4) t ≤ (1 + 3*(1/2)) / 7 = 5 / 14` (compare exact R33.2 DP: `9/28 = 4.5/14`). -/
theorem sanity_r7_T1_eps_quarter (t : NoisyTree 7 ((1 + 2).choose 2)) :
    avgSucc (1 / 4) t ≤ 5 / 14 := by
  have h := avgSucc_le (show (0 : ℝ) ≤ 1 / 4 by norm_num) (show (1 / 4 : ℝ) ≤ 1 / 2 by norm_num) t
  have hc : ((1 + 2).choose 2 : ℝ) = 3 := by norm_num [Nat.choose]
  rw [hc] at h
  linarith

/-- Small-`r` sanity check (`r = 19, T = 4` i.e. `N = 15, ε = 1/4`):
    `avgSucc (1/4) t ≤ (1 + 15*(1/2)) / 19 = 17 / 38` (compare exact R33.2 DP: `6.329/19 < 8.5/19`). -/
theorem sanity_r19_T4_eps_quarter (t : NoisyTree 19 ((4 + 2).choose 2)) :
    avgSucc (1 / 4) t ≤ 17 / 38 := by
  have h := avgSucc_le (show (0 : ℝ) ≤ 1 / 4 by norm_num) (show (1 / 4 : ℝ) ≤ 1 / 2 by norm_num) t
  have hc : ((4 + 2).choose 2 : ℝ) = 15 := by norm_num [Nat.choose]
  rw [hc] at h
  linarith

/-- Small-`r` adversarial sanity check (`r = 13, T = 3` i.e. `N = 10, f = 1` lie):
    at most `1 + 10 / 2 = 6` secrets guaranteed (vs 11 truthful). -/
theorem sanity_r13_T3_adv_1lie (t : NoisyTree 13 ((3 + 2).choose 2)) :
    (advSolved t 1).card ≤ 6 := by
  exact le_trans (advSolved_le_div t 1) (by decide)

end NoisyGGM
