import Mathlib.Data.ZMod.Basic
import Mathlib.Data.Finset.Card
import Mathlib.Data.Nat.Choose.Basic
import Mathlib.Data.Nat.Factorial.Basic
import Mathlib.Data.Fintype.Perm
import Mathlib.Data.Rat.Defs
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic

namespace CGKPreproc

open scoped BigOperators

/-!
# T-1024 (R16.1): Unconditional Finite Corrigan-Gibbs--Kogan Preprocessing Lower Bound

Self-contained Lean 4 formalization of the finite non-adaptive generic-group
preprocessing model over `ZMod r` (prime `r`):
- Random bijective encoding `σ : Equiv.Perm (ZMod r)` (uniform over all `r!` encodings).
- Deterministic `S`-bit preprocessing advice `advice : Equiv.Perm (ZMod r) → Fin (2 ^ S)`.
- Online non-adaptive `T`-query generic algorithm `alg α : Algo r T`, issuing `T + 2`
  affine linear forms `forms : Fin (T + 2) → AffineForm (ZMod r)` (with `forms 0 = 1`,
  `forms 1 = X`, and `T` online affine combinations) and observing the **actual encoding
  labels** `(fun i => σ ((forms i).eval x))` before outputting a guess `guess obs : ZMod r`.

Proved unconditionally from first principles (zero `sorry`, zero external presampling
hypotheses, standard axioms only):
1. `multi_instance_bound`: For any fixed zero-advice `A : Algo r T` and any `M : ℕ`,
   `|W(A, M)| ≤ r! * M! * (T + 2)^(2*M)`.
2. `single_instance_shoup`: Exact `M = 1` bound `|W(A, 1)| ≤ r! * (C(T + 2, 2) + 1)`.
3. `shoup_zero_advice_corollary`: At `S = 0`, `successProb ≤ (C(T + 2, 2) + 1) / r`.
4. `cgk_main_bound` & `cgk_tradeoff`: For `S ≥ 1`,
   `successProb ≤ (2 * S * (T + 2)^2) / r`, equivalently `S * (T + 2)^2 ≥ (1/2) * ε * r`.
5. `cgk_all_S_bound`: For all `S : ℕ`,
   `successProb ≤ (2 * (S + 1) * (T + 2)^2) / r`.
6. `constant_success_tradeoff`: If `successProb ≥ 1/2` and `S ≥ 1`, then
   `4 * S * (T + 2)^2 ≥ r`.
-/

/-- A univariate affine linear form `a + b * x` over `K`. -/
structure AffineForm (K : Type*) where
  const : K
  slope : K
  deriving DecidableEq

/-- Evaluation of an affine form at a secret `x : K`. -/
def AffineForm.eval {K : Type*} [Ring K] (f : AffineForm K) (x : K) : K :=
  f.const + f.slope * x

/-- A non-adaptive `T`-query online generic-group algorithm over `ZMod r`:
label 0 is constant `1` (generator `P`), label 1 is `X` (target `Q = [x]P`),
labels `2 .. T+1` are `T` affine queries, and `guess` sees the actual encoding tuple `σ(L_i(x))`. -/
structure Algo (r T : ℕ) where
  forms : Fin (T + 2) → AffineForm (ZMod r)
  form0_eq : forms 0 = ⟨1, 0⟩
  form1_eq : forms 1 = ⟨0, 1⟩
  guess : (Fin (T + 2) → ZMod r) → ZMod r

/-- Observed encoding tuple of `A` on encoding `σ` and secret `x`. -/
def obs {r T : ℕ} (A : Algo r T) (σ : Equiv.Perm (ZMod r)) (x : ZMod r) :
    Fin (T + 2) → ZMod r :=
  fun i => σ ((A.forms i).eval x)

/-- Winning predicate for algorithm `A` on encoding `σ` and secret `x`. -/
def wins {r T : ℕ} (A : Algo r T) (σ : Equiv.Perm (ZMod r)) (x : ZMod r) : Prop :=
  A.guess (obs A σ x) = x

instance {r T : ℕ} [NeZero r] (A : Algo r T) (σ : Equiv.Perm (ZMod r)) (x : ZMod r) :
    Decidable (wins A σ x) := by
  unfold wins
  infer_instance

/-- Number of secrets solved by `A` on a fixed encoding `σ`. -/
def solvedCount {r T : ℕ} [NeZero r] (A : Algo r T) (σ : Equiv.Perm (ZMod r)) : ℕ :=
  (Finset.univ.filter (fun x : ZMod r => wins A σ x)).card

/-- Total winning `(σ, x)` pairs for an `S`-bit preprocessing pair `(advice, alg)`. -/
def totalWins {r S T : ℕ} [NeZero r]
    (advice : Equiv.Perm (ZMod r) → Fin (2 ^ S))
    (alg : Fin (2 ^ S) → Algo r T) : ℕ :=
  ∑ σ : Equiv.Perm (ZMod r), solvedCount (alg (advice σ)) σ

/-- Exact uniform-`(σ, x)` success probability over `ℚ`. -/
def successProb {r S T : ℕ} [NeZero r]
    (advice : Equiv.Perm (ZMod r) → Fin (2 ^ S))
    (alg : Fin (2 ^ S) → Algo r T) : ℚ :=
  (totalWins advice alg : ℚ) / ((Nat.factorial r * r : ℕ) : ℚ)

/-!
## Part 1: Elementary Affine-Form, Pair-Counting, and Power-Mean Lemmas
-/

/-- Two distinct affine forms over a field agree on at most one point. -/
theorem affine_agree_card_le_one {K : Type*} [Field K] [Fintype K] [DecidableEq K]
    (f g : AffineForm K) (hfg : f ≠ g) :
    (Finset.univ.filter (fun x : K => f.eval x = g.eval x)).card ≤ 1 := by
  refine Finset.card_le_one.mpr ?_
  intro x hx y hy
  have hx' : f.const + f.slope * x = g.const + g.slope * x := (Finset.mem_filter.mp hx).2
  have hy' : f.const + f.slope * y = g.const + g.slope * y := (Finset.mem_filter.mp hy).2
  by_cases hs : f.slope = g.slope
  · exfalso
    have hx'' : f.const + g.slope * x = g.const + g.slope * x := by
      calc
        f.const + g.slope * x = f.const + f.slope * x := by rw [hs]
        _ = g.const + g.slope * x := hx'
    have hc : f.const = g.const := add_right_cancel hx''
    exact hfg (by cases f; cases g; simp only [AffineForm.mk.injEq]; exact ⟨hc, hs⟩)
  · have hdiff : (f.slope - g.slope) * (x - y) = 0 := by
      calc
        (f.slope - g.slope) * (x - y)
            = (f.const + f.slope * x - (g.const + g.slope * x)) -
              (f.const + f.slope * y - (g.const + g.slope * y)) := by ring
        _ = 0 := by rw [hx', hy']; ring
    exact sub_eq_zero.mp ((mul_eq_zero.mp hdiff).resolve_left (sub_ne_zero.mpr hs))

/-- A non-constant affine form hits any fixed target value `c` at most once. -/
theorem affine_hit_const_card_le_one {K : Type*} [Field K] [Fintype K] [DecidableEq K]
    (f : AffineForm K) (hnc : f.slope ≠ 0) (c : K) :
    (Finset.univ.filter (fun x : K => f.eval x = c)).card ≤ 1 := by
  refine Finset.card_le_one.mpr ?_
  intro x hx y hy
  have hx' : f.const + f.slope * x = c := (Finset.mem_filter.mp hx).2
  have hy' : f.const + f.slope * y = c := (Finset.mem_filter.mp hy).2
  have hdiff : f.slope * (x - y) = 0 := by
    calc
      f.slope * (x - y) = (f.const + f.slope * x) - (f.const + f.slope * y) := by ring
      _ = c - c := by rw [hx', hy']
      _ = 0 := sub_self c
  exact sub_eq_zero.mp ((mul_eq_zero.mp hdiff).resolve_left hnc)

/-- Number of strictly ordered pairs `(i, j)` in `Fin n` equals `n.choose 2`. -/
theorem card_strict_pairs (n : ℕ) :
    ((Finset.univ ×ˢ Finset.univ).filter (fun p : Fin n × Fin n => p.1 < p.2)).card =
      Nat.choose n 2 := by
  induction n with
  | zero => simp
  | succ k ih =>
    let S := (Finset.univ ×ˢ Finset.univ).filter (fun p : Fin (k + 1) × Fin (k + 1) => p.1 < p.2)
    let S1 := (Finset.univ ×ˢ Finset.univ).filter
      (fun p : Fin (k + 1) × Fin (k + 1) => p.1 < p.2 ∧ p.2.val < k)
    let S2 := (Finset.univ ×ˢ Finset.univ).filter
      (fun p : Fin (k + 1) × Fin (k + 1) => p.1 < p.2 ∧ p.2.val = k)
    have hsplit : S = S1 ∪ S2 := by
      ext ⟨a, b⟩
      simp only [S, S1, S2, Finset.mem_union, Finset.mem_filter, Finset.mem_product,
        Finset.mem_univ, true_and]
      have hb : b.val < k ∨ b.val = k := Nat.lt_succ_iff_lt_or_eq.mp b.isLt
      constructor
      · intro h; rcases hb with h1 | h2; exact Or.inl ⟨h, h1⟩; exact Or.inr ⟨h, h2⟩
      · rintro (⟨h, _⟩ | ⟨h, _⟩) <;> exact h
    have hdisj : Disjoint S1 S2 := by
      rw [Finset.disjoint_left]
      intro ⟨a, b⟩ h1 h2
      rcases Finset.mem_filter.mp h1 with ⟨_, _, hb1⟩
      rcases Finset.mem_filter.mp h2 with ⟨_, _, hb2⟩
      omega
    change S.card = Nat.choose (k + 1) 2
    rw [hsplit, Finset.card_union_of_disjoint hdisj]
    have h1 :
        S1.card = ((Finset.univ ×ˢ Finset.univ).filter (fun p : Fin k × Fin k => p.1 < p.2)).card := by
      refine Finset.card_bij
        (fun p hp =>
          let h := (Finset.mem_filter.mp hp).2
          (⟨p.1.val, lt_trans (Fin.lt_def.mp h.1) h.2⟩, ⟨p.2.val, h.2⟩))
        ?_ ?_ ?_
      · intro p hp
        rcases Finset.mem_filter.mp hp with ⟨_, hlt, _⟩
        simp only [Finset.mem_filter, Finset.mem_product, Finset.mem_univ, true_and, Fin.lt_def]
        exact Fin.lt_def.mp hlt
      · intro p1 _ p2 _ heq
        simp only [Prod.mk.injEq, Fin.mk.injEq] at heq
        exact Prod.ext (Fin.ext heq.1) (Fin.ext heq.2)
      · intro q hq
        rcases Finset.mem_filter.mp hq with ⟨_, hlt⟩
        refine ⟨(q.1.castSucc, q.2.castSucc), ?_, ?_⟩
        · simp only [S1, Finset.mem_filter, Finset.mem_product, Finset.mem_univ, true_and,
            Fin.lt_def, Fin.val_castSucc]
          exact ⟨Fin.lt_def.mp hlt, q.2.isLt⟩
        · ext <;> simp
    have h2 : S2.card = k := by
      have heq : S2.card = (Finset.univ : Finset (Fin k)).card := by
        refine Finset.card_bij
          (fun p hp =>
            let h := (Finset.mem_filter.mp hp).2
            ⟨p.1.val, by have := Fin.lt_def.mp h.1; omega⟩)
          ?_ ?_ ?_
        · intro _ _; exact Finset.mem_univ _
        · intro p1 hp1 p2 hp2 h
          simp only [Fin.mk.injEq] at h
          have hb1 := (Finset.mem_filter.mp hp1).2.2
          have hb2 := (Finset.mem_filter.mp hp2).2.2
          exact Prod.ext (Fin.ext h) (Fin.ext (hb1.trans hb2.symm))
        · intro a _
          refine ⟨(a.castSucc, ⟨k, Nat.lt_succ_self k⟩), ?_, ?_⟩
          · simp only [S2, Finset.mem_filter, Finset.mem_product, Finset.mem_univ, true_and,
              Fin.lt_def, Fin.val_castSucc]
            exact ⟨a.isLt, trivial⟩
          · simp
      rw [heq, Finset.card_univ, Fintype.card_fin]
    rw [h1, ih, h2, Nat.choose_succ_succ, Nat.choose_one_right, Nat.add_comm]

/-- Chebyshev's sum inequality for `f` and `f^k` over `ℕ`. -/
theorem chebyshev_pow_sum {α : Type*} (s : Finset α) (f : α → ℕ) (k : ℕ) :
    (∑ a ∈ s, f a) * (∑ a ∈ s, (f a) ^ k) ≤ s.card * ∑ a ∈ s, (f a) ^ (k + 1) := by
  suffices h :
      ((∑ a ∈ s, f a : ℕ) : ℤ) * ((∑ a ∈ s, (f a) ^ k : ℕ) : ℤ) ≤
        (s.card : ℤ) * ((∑ a ∈ s, (f a) ^ (k + 1) : ℕ) : ℤ) by
    exact_mod_cast h
  have hnonneg :
      0 ≤ ∑ a ∈ s, ∑ b ∈ s, ((f a : ℤ) - (f b : ℤ)) * (((f a : ℤ) ^ k) - ((f b : ℤ) ^ k)) := by
    refine Finset.sum_nonneg ?_
    intro a _
    refine Finset.sum_nonneg ?_
    intro b _
    rcases le_total (f a) (f b) with hab | hba
    · have hp : (f a : ℤ) ^ k ≤ (f b : ℤ) ^ k := by
        exact_mod_cast Nat.pow_le_pow_left hab k
      have h1 : (f a : ℤ) - (f b : ℤ) ≤ 0 := by omega
      have h2 : (f a : ℤ) ^ k - (f b : ℤ) ^ k ≤ 0 := sub_nonpos.mpr hp
      exact mul_nonneg_of_nonpos_of_nonpos h1 h2
    · have hp : (f b : ℤ) ^ k ≤ (f a : ℤ) ^ k := by
        exact_mod_cast Nat.pow_le_pow_left hba k
      have h1 : 0 ≤ (f a : ℤ) - (f b : ℤ) := by omega
      have h2 : 0 ≤ (f a : ℤ) ^ k - (f b : ℤ) ^ k := sub_nonneg.mpr hp
      exact mul_nonneg h1 h2
  have hexp :
      ∑ a ∈ s, ∑ b ∈ s, ((f a : ℤ) - (f b : ℤ)) * (((f a : ℤ) ^ k) - ((f b : ℤ) ^ k)) =
        2 * ((s.card : ℤ) * (∑ a ∈ s, (f a : ℤ) ^ (k + 1)) -
          (∑ a ∈ s, (f a : ℤ)) * (∑ a ∈ s, (f a : ℤ) ^ k)) := by
    have hterm : ∀ a b : α,
        ((f a : ℤ) - (f b : ℤ)) * (((f a : ℤ) ^ k) - ((f b : ℤ) ^ k)) =
          ((f a : ℤ) ^ (k + 1) + (f b : ℤ) ^ (k + 1)) -
          ((f a : ℤ) * (f b : ℤ) ^ k + (f b : ℤ) * (f a : ℤ) ^ k) := by
      intro a b
      rw [pow_succ']
      ring
    simp_rw [hterm, Finset.sum_sub_distrib, Finset.sum_add_distrib]
    have hA : ∑ a ∈ s, ∑ _b ∈ s, (f a : ℤ) ^ (k + 1) =
        (s.card : ℤ) * ∑ a ∈ s, (f a : ℤ) ^ (k + 1) := by
      simp [Finset.sum_const, nsmul_eq_mul, Finset.mul_sum, mul_comm]
    have hB : ∑ _a ∈ s, ∑ b ∈ s, (f b : ℤ) ^ (k + 1) =
        (s.card : ℤ) * ∑ b ∈ s, (f b : ℤ) ^ (k + 1) := by
      simp [Finset.sum_const, nsmul_eq_mul]
    have hC : ∑ a ∈ s, ∑ b ∈ s, (f a : ℤ) * (f b : ℤ) ^ k =
        (∑ a ∈ s, (f a : ℤ)) * (∑ b ∈ s, (f b : ℤ) ^ k) := by
      rw [Finset.sum_mul]
      refine Finset.sum_congr rfl ?_
      intro a _
      rw [Finset.mul_sum]
    have hD : ∑ a ∈ s, ∑ b ∈ s, (f b : ℤ) * (f a : ℤ) ^ k =
        (∑ b ∈ s, (f b : ℤ)) * (∑ a ∈ s, (f a : ℤ) ^ k) := by
      rw [Finset.sum_comm, Finset.sum_mul]
      refine Finset.sum_congr rfl ?_
      intro b _
      rw [Finset.mul_sum]
    rw [hA, hB, hC, hD]
    ring
  rw [hexp] at hnonneg
  push_cast
  linarith

/-- Finite power-mean / Jensen inequality over `ℕ`:
for every `M ≥ 1`, `(∑ f)^M ≤ |s|^(M - 1) * ∑ f^M`. -/
theorem sum_pow_le_card_mul_sum_pow {α : Type*} (s : Finset α) (f : α → ℕ) :
    ∀ M : ℕ, 1 ≤ M → (∑ a ∈ s, f a) ^ M ≤ s.card ^ (M - 1) * ∑ a ∈ s, (f a) ^ M
  | 0, h => by omega
  | 1, _ => by simp
  | m + 2, _ => by
    have ih := sum_pow_le_card_mul_sum_pow s f (m + 1) (by omega)
    have hcheb := chebyshev_pow_sum s f (m + 1)
    calc
      (∑ a ∈ s, f a) ^ (m + 2)
          = (∑ a ∈ s, f a) * (∑ a ∈ s, f a) ^ (m + 1) := by rw [pow_succ']
      _ ≤ (∑ a ∈ s, f a) * (s.card ^ m * ∑ a ∈ s, (f a) ^ (m + 1)) :=
          Nat.mul_le_mul_left _ (by simpa using ih)
      _ = s.card ^ m * ((∑ a ∈ s, f a) * (∑ a ∈ s, (f a) ^ (m + 1))) := by ring
      _ ≤ s.card ^ m * (s.card * ∑ a ∈ s, (f a) ^ (m + 2)) :=
          Nat.mul_le_mul_left _ hcheb
      _ = s.card ^ (m + 1) * ∑ a ∈ s, (f a) ^ (m + 2) := by
          rw [pow_succ]; ring

/-- Elementary factorial bound: `M! ≤ M^M` for all `M : ℕ`. -/
theorem factorial_le_pow (M : ℕ) : Nat.factorial M ≤ M ^ M := by
  induction M with
  | zero => simp
  | succ m ih =>
    calc
      Nat.factorial (m + 1) = (m + 1) * Nat.factorial m := Nat.factorial_succ m
      _ ≤ (m + 1) * m ^ m := Nat.mul_le_mul_left _ ih
      _ ≤ (m + 1) * (m + 1) ^ m :=
          Nat.mul_le_mul_left _ (Nat.pow_le_pow_left (Nat.le_succ m) m)
      _ = (m + 1) ^ (m + 1) := by rw [pow_succ']

/-- Elementary bound: `C(T + 2, 2) + 1 ≤ (T + 2)^2` for all `T : ℕ`. -/
theorem choose_add_two_succ_le_sq (T : ℕ) : Nat.choose (T + 2) 2 + 1 ≤ (T + 2) ^ 2 := by
  have h : 2 * Nat.choose (T + 2) 2 = (T + 2) * (T + 1) := by
    have h1 := Nat.add_one_mul_choose_eq (T + 1) 1
    simp only [Nat.choose_one_right] at h1
    linarith
  have hsq : (T + 2) ^ 2 = (T + 2) * (T + 2) := sq (T + 2)
  nlinarith

/-!
## Part 2: Bad-Set Bound and Permutation-Fiber Symmetry on `Good(D)`
-/

/-- Bad secrets relative to an already-revealed domain `D ⊆ ZMod r`: either some non-constant
form hits `D`, or two distinct forms collide. -/
def badSet {r T : ℕ} [Fact (Nat.Prime r)]
    (A : Algo r T) (D : Finset (ZMod r)) : Finset (ZMod r) :=
  let hitSet :=
    ((Finset.univ.filter (fun i : Fin (T + 2) => (A.forms i).slope ≠ 0)) ×ˢ D).biUnion
      (fun p => Finset.univ.filter (fun x : ZMod r => (A.forms p.1).eval x = p.2))
  let collSet :=
    ((Finset.univ ×ˢ Finset.univ).filter
        (fun p : Fin (T + 2) × Fin (T + 2) => p.1 < p.2 ∧ A.forms p.1 ≠ A.forms p.2)).biUnion
      (fun p => Finset.univ.filter (fun x : ZMod r => (A.forms p.1).eval x = (A.forms p.2).eval x))
  hitSet ∪ collSet

/-- Exact cardinality bound on `badSet A D`: `|badSet A D| ≤ (T + 2) * |D| + C(T + 2, 2)`. -/
theorem badSet_card_le {r T : ℕ} [Fact (Nat.Prime r)]
    (A : Algo r T) (D : Finset (ZMod r)) :
    (badSet A D).card ≤ (T + 2) * D.card + Nat.choose (T + 2) 2 := by
  unfold badSet
  refine le_trans (Finset.card_union_le _ _) (Nat.add_le_add ?_ ?_)
  · refine le_trans Finset.card_biUnion_le ?_
    have hle1 :
        ∑ p ∈ (Finset.univ.filter (fun i : Fin (T + 2) => (A.forms i).slope ≠ 0)) ×ˢ D,
          (Finset.univ.filter (fun x : ZMod r => (A.forms p.1).eval x = p.2)).card ≤
        ∑ _p ∈ (Finset.univ.filter (fun i : Fin (T + 2) => (A.forms i).slope ≠ 0)) ×ˢ D, 1 := by
      refine Finset.sum_le_sum ?_
      intro p hp
      rcases Finset.mem_product.mp hp with ⟨hp1, _⟩
      exact affine_hit_const_card_le_one (A.forms p.1) (Finset.mem_filter.mp hp1).2 p.2
    refine le_trans hle1 ?_
    rw [Finset.sum_const, smul_eq_mul, mul_one, Finset.card_product]
    refine Nat.mul_le_mul_right _ ?_
    calc
      (Finset.univ.filter (fun i : Fin (T + 2) => (A.forms i).slope ≠ 0)).card
          ≤ (Finset.univ : Finset (Fin (T + 2))).card := Finset.card_filter_le _ _
      _ = T + 2 := by simp
  · refine le_trans Finset.card_biUnion_le ?_
    have hle2 :
        ∑ p ∈ (Finset.univ ×ˢ Finset.univ).filter
            (fun p : Fin (T + 2) × Fin (T + 2) => p.1 < p.2 ∧ A.forms p.1 ≠ A.forms p.2),
          (Finset.univ.filter (fun x : ZMod r => (A.forms p.1).eval x = (A.forms p.2).eval x)).card ≤
        ∑ _p ∈ (Finset.univ ×ˢ Finset.univ).filter
            (fun p : Fin (T + 2) × Fin (T + 2) => p.1 < p.2 ∧ A.forms p.1 ≠ A.forms p.2), 1 := by
      refine Finset.sum_le_sum ?_
      intro p hp
      exact affine_agree_card_le_one (A.forms p.1) (A.forms p.2) (Finset.mem_filter.mp hp).2.2
    refine le_trans hle2 ?_
    rw [Finset.sum_const, smul_eq_mul, mul_one, ← card_strict_pairs (T + 2)]
    refine Finset.card_le_card ?_
    intro p hp
    rcases Finset.mem_filter.mp hp with ⟨hmem, hlt, _⟩
    exact Finset.mem_filter.mpr ⟨hmem, hlt⟩

/-- Characterization of `x ∉ badSet A D`: non-constant forms avoid `D`, and distinct forms
evaluate to distinct values at `x`. -/
theorem not_mem_badSet_props {r T : ℕ} [Fact (Nat.Prime r)]
    (A : Algo r T) (D : Finset (ZMod r)) {x : ZMod r} (hx : x ∉ badSet A D) :
    (∀ i : Fin (T + 2), (A.forms i).slope ≠ 0 → (A.forms i).eval x ∉ D) ∧
    (∀ i j : Fin (T + 2), (A.forms i).eval x = (A.forms j).eval x → A.forms i = A.forms j) := by
  unfold badSet at hx
  rw [Finset.mem_union, not_or] at hx
  rcases hx with ⟨hnohit, hnocoll⟩
  refine ⟨?_, ?_⟩
  · intro i hnc hmemD
    apply hnohit
    rw [Finset.mem_biUnion]
    refine ⟨(i, (A.forms i).eval x), ?_, ?_⟩
    · exact Finset.mem_product.mpr ⟨Finset.mem_filter.mpr ⟨Finset.mem_univ _, hnc⟩, hmemD⟩
    · exact Finset.mem_filter.mpr ⟨Finset.mem_univ _, rfl⟩
  · intro i j heq
    by_contra hne
    rcases lt_trichotomy i j with hlt | rfl | hgt
    · apply hnocoll
      rw [Finset.mem_biUnion]
      refine ⟨(i, j), ?_, ?_⟩
      · exact Finset.mem_filter.mpr ⟨Finset.mem_product.mpr ⟨Finset.mem_univ _, Finset.mem_univ _⟩, hlt, hne⟩
      · exact Finset.mem_filter.mpr ⟨Finset.mem_univ _, heq⟩
    · exact hne rfl
    · apply hnocoll
      rw [Finset.mem_biUnion]
      refine ⟨(j, i), ?_, ?_⟩
      · exact Finset.mem_filter.mpr ⟨Finset.mem_product.mpr ⟨Finset.mem_univ _, Finset.mem_univ _⟩, hgt, Ne.symm hne⟩
      · exact Finset.mem_filter.mpr ⟨Finset.mem_univ _, heq.symm⟩

/-- Key permutation-extension lemma: for any two good secrets `x1, x2 ∉ badSet A D`,
there exists a permutation `π : Equiv.Perm (ZMod r)` fixing `D` pointwise and mapping
`(A.forms i).eval x2 ↦ (A.forms i).eval x1` for every `i : Fin (T + 2)`. -/
theorem exists_perm_fix_D_map_eval {r T : ℕ} [Fact (Nat.Prime r)]
    (A : Algo r T) (D : Finset (ZMod r)) {x1 x2 : ZMod r}
    (hx1 : x1 ∉ badSet A D) (hx2 : x2 ∉ badSet A D) :
    ∃ π : Equiv.Perm (ZMod r),
      (∀ z ∈ D, π z = z) ∧
      (∀ i : Fin (T + 2), π ((A.forms i).eval x2) = (A.forms i).eval x1) := by
  classical
  rcases not_mem_badSet_props A D hx1 with ⟨h1_avoid, h1_inj⟩
  rcases not_mem_badSet_props A D hx2 with ⟨h2_avoid, h2_inj⟩
  let S1 : Finset (ZMod r) := D ∪ Finset.univ.image (fun i : Fin (T + 2) => (A.forms i).eval x1)
  let S2 : Finset (ZMod r) := D ∪ Finset.univ.image (fun i : Fin (T + 2) => (A.forms i).eval x2)
  have hconst2 : ∀ i : Fin (T + 2), (A.forms i).eval x2 ∈ D → (A.forms i).eval x2 = (A.forms i).eval x1 := by
    intro i hi
    have hs : (A.forms i).slope = 0 := by
      by_contra hne
      exact h2_avoid i hne hi
    simp [AffineForm.eval, hs]
  have hconst1 : ∀ i : Fin (T + 2), (A.forms i).eval x1 ∈ D → (A.forms i).eval x1 = (A.forms i).eval x2 := by
    intro i hi
    have hs : (A.forms i).slope = 0 := by
      by_contra hne
      exact h1_avoid i hne hi
    simp [AffineForm.eval, hs]
  let fFun : {z // z ∈ S2} → {z // z ∈ S1} := fun ⟨z, hz⟩ =>
    if hzD : z ∈ D then
      ⟨z, Finset.mem_union_left _ hzD⟩
    else
      have hex : ∃ i : Fin (T + 2), (A.forms i).eval x2 = z := by
        have hmem : z ∈ Finset.univ.image (fun i : Fin (T + 2) => (A.forms i).eval x2) :=
          (Finset.mem_union.mp hz).resolve_left hzD
        rcases Finset.mem_image.mp hmem with ⟨i, _, hi⟩
        exact ⟨i, hi⟩
      let i := Classical.choose hex
      ⟨(A.forms i).eval x1, Finset.mem_union_right _ (Finset.mem_image.mpr ⟨i, Finset.mem_univ _, rfl⟩)⟩
  let gFun : {z // z ∈ S1} → {z // z ∈ S2} := fun ⟨z, hz⟩ =>
    if hzD : z ∈ D then
      ⟨z, Finset.mem_union_left _ hzD⟩
    else
      have hex : ∃ i : Fin (T + 2), (A.forms i).eval x1 = z := by
        have hmem : z ∈ Finset.univ.image (fun i : Fin (T + 2) => (A.forms i).eval x1) :=
          (Finset.mem_union.mp hz).resolve_left hzD
        rcases Finset.mem_image.mp hmem with ⟨i, _, hi⟩
        exact ⟨i, hi⟩
      let i := Classical.choose hex
      ⟨(A.forms i).eval x2, Finset.mem_union_right _ (Finset.mem_image.mpr ⟨i, Finset.mem_univ _, rfl⟩)⟩
  have hf_eval : ∀ i : Fin (T + 2),
      (fFun ⟨(A.forms i).eval x2,
        Finset.mem_union_right _ (Finset.mem_image.mpr ⟨i, Finset.mem_univ _, rfl⟩)⟩).val =
      (A.forms i).eval x1 := by
    intro i
    dsimp only [fFun]
    split_ifs with hD
    · exact hconst2 i hD
    · set j := Classical.choose (show ∃ j : Fin (T + 2), (A.forms j).eval x2 = (A.forms i).eval x2 from ⟨i, rfl⟩)
      have hj : (A.forms j).eval x2 = (A.forms i).eval x2 :=
        Classical.choose_spec (show ∃ j : Fin (T + 2), (A.forms j).eval x2 = (A.forms i).eval x2 from ⟨i, rfl⟩)
      have hform : A.forms j = A.forms i := h2_inj j i hj
      show (A.forms j).eval x1 = (A.forms i).eval x1
      rw [hform]
  have hg_eval : ∀ i : Fin (T + 2),
      (gFun ⟨(A.forms i).eval x1,
        Finset.mem_union_right _ (Finset.mem_image.mpr ⟨i, Finset.mem_univ _, rfl⟩)⟩).val =
      (A.forms i).eval x2 := by
    intro i
    dsimp only [gFun]
    split_ifs with hD
    · exact hconst1 i hD
    · set j := Classical.choose (show ∃ j : Fin (T + 2), (A.forms j).eval x1 = (A.forms i).eval x1 from ⟨i, rfl⟩)
      have hj : (A.forms j).eval x1 = (A.forms i).eval x1 :=
        Classical.choose_spec (show ∃ j : Fin (T + 2), (A.forms j).eval x1 = (A.forms i).eval x1 from ⟨i, rfl⟩)
      have hform : A.forms j = A.forms i := h1_inj j i hj
      show (A.forms j).eval x2 = (A.forms i).eval x2
      rw [hform]
  have hleft : Function.LeftInverse gFun fFun := by
    rintro ⟨z, hz⟩
    apply Subtype.ext
    by_cases hzD : z ∈ D
    · simp [fFun, gFun, hzD]
    · have hmem : z ∈ Finset.univ.image (fun i : Fin (T + 2) => (A.forms i).eval x2) :=
        (Finset.mem_union.mp hz).resolve_left hzD
      rcases Finset.mem_image.mp hmem with ⟨i, _, rfl⟩
      have h1 : fFun ⟨(A.forms i).eval x2, hz⟩ =
          ⟨(A.forms i).eval x1, Finset.mem_union_right _ (Finset.mem_image.mpr ⟨i, Finset.mem_univ _, rfl⟩)⟩ := by
        apply Subtype.ext
        exact hf_eval i
      rw [h1]
      exact hg_eval i
  have hright : Function.RightInverse gFun fFun := by
    rintro ⟨z, hz⟩
    apply Subtype.ext
    by_cases hzD : z ∈ D
    · simp [fFun, gFun, hzD]
    · have hmem : z ∈ Finset.univ.image (fun i : Fin (T + 2) => (A.forms i).eval x1) :=
        (Finset.mem_union.mp hz).resolve_left hzD
      rcases Finset.mem_image.mp hmem with ⟨i, _, rfl⟩
      have h1 : gFun ⟨(A.forms i).eval x1, hz⟩ =
          ⟨(A.forms i).eval x2, Finset.mem_union_right _ (Finset.mem_image.mpr ⟨i, Finset.mem_univ _, rfl⟩)⟩ := by
        apply Subtype.ext
        exact hg_eval i
      rw [h1]
      exact hf_eval i
  let eSub : {z // z ∈ S2} ≃ {z // z ∈ S1} := ⟨fFun, gFun, hleft, hright⟩
  have hcard_eq : S2.card = S1.card := by
    have := Fintype.card_congr eSub
    simpa [Fintype.card_coe] using this
  have hcomp_card : Fintype.card {z : ZMod r // z ∉ S2} = Fintype.card {z : ZMod r // z ∉ S1} := by
    rw [Fintype.card_subtype_compl, Fintype.card_subtype_compl, Fintype.card_coe, Fintype.card_coe, hcard_eq]
  let eComp : {z : ZMod r // z ∉ S2} ≃ {z : ZMod r // z ∉ S1} := Fintype.equivOfCardEq hcomp_card
  let π : Equiv.Perm (ZMod r) :=
    (Equiv.sumCompl (fun z : ZMod r => z ∈ S2)).symm.trans
      ((Equiv.sumCongr eSub eComp).trans (Equiv.sumCompl (fun z : ZMod r => z ∈ S1)))
  refine ⟨π, ?_, ?_⟩
  · intro z hzD
    have hzS2 : z ∈ S2 := Finset.mem_union_left _ hzD
    change ((Equiv.sumCompl (fun z : ZMod r => z ∈ S1))
      ((Equiv.sumCongr eSub eComp) ((Equiv.sumCompl (fun z : ZMod r => z ∈ S2)).symm z))) = z
    rw [Equiv.sumCompl_symm_apply_of_pos hzS2]
    simp [eSub, fFun, hzD]
  · intro i
    have hzS2 : (A.forms i).eval x2 ∈ S2 :=
      Finset.mem_union_right _ (Finset.mem_image.mpr ⟨i, Finset.mem_univ _, rfl⟩)
    change ((Equiv.sumCompl (fun z : ZMod r => z ∈ S1))
      ((Equiv.sumCongr eSub eComp)
        ((Equiv.sumCompl (fun z : ZMod r => z ∈ S2)).symm ((A.forms i).eval x2)))) =
      (A.forms i).eval x1
    rw [Equiv.sumCompl_symm_apply_of_pos hzS2]
    simpa [eSub] using hf_eval i

/-- On any fiber `F` of permutations agreeing on `D`, the number of `(σ, x)` winning pairs
with `x ∉ badSet A D` is at most `F.card`. -/
theorem fiber_good_wins_le {r T : ℕ} [Fact (Nat.Prime r)]
    (A : Algo r T) (D : Finset (ZMod r)) (v : ZMod r → ZMod r) :
    let F := (Finset.univ : Finset (Equiv.Perm (ZMod r))).filter
      (fun σ => ∀ z ∈ D, σ z = v z)
    ∑ σ ∈ F, (Finset.univ.filter (fun x : ZMod r => x ∉ badSet A D ∧ wins A σ x)).card ≤
      F.card := by
  classical
  intro F
  let G := Finset.univ.filter (fun x : ZMod r => x ∉ badSet A D)
  by_cases hG : G.Nonempty
  · rcases hG with ⟨x0, hx0G⟩
    have hx0 : x0 ∉ badSet A D := (Finset.mem_filter.mp hx0G).2
    -- Observation-count invariance across all x ∈ G:
    have hcount_eq : ∀ x ∈ G, ∀ y : Fin (T + 2) → ZMod r,
        (F.filter (fun σ => obs A σ x = y)).card =
        (F.filter (fun σ => obs A σ x0 = y)).card := by
      intro x hxG y
      have hx : x ∉ badSet A D := (Finset.mem_filter.mp hxG).2
      rcases exists_perm_fix_D_map_eval A D hx hx0 with ⟨π, hfixD, hmap⟩
      refine Finset.card_bij (fun σ _ => σ * π) ?_ ?_ ?_
      · intro σ hσ
        rcases Finset.mem_filter.mp hσ with ⟨hσF, hobs⟩
        have hσD : ∀ z ∈ D, σ z = v z := (Finset.mem_filter.mp hσF).2
        refine Finset.mem_filter.mpr ⟨Finset.mem_filter.mpr ⟨Finset.mem_univ _, ?_⟩, ?_⟩
        · intro z hzD
          change σ (π z) = v z
          rw [hfixD z hzD, hσD z hzD]
        · funext i
          change σ (π ((A.forms i).eval x0)) = y i
          rw [hmap i]
          exact congrFun hobs i
      · intro σ1 _ σ2 _ h
        exact mul_right_cancel h
      · intro τ hτ
        rcases Finset.mem_filter.mp hτ with ⟨hτF, hobsτ⟩
        have hτD : ∀ z ∈ D, τ z = v z := (Finset.mem_filter.mp hτF).2
        refine ⟨τ * π⁻¹, ?_, by simp⟩
        refine Finset.mem_filter.mpr ⟨Finset.mem_filter.mpr ⟨Finset.mem_univ _, ?_⟩, ?_⟩
        · intro z hzD
          change τ (π⁻¹ z) = v z
          have hinv : π⁻¹ z = z := by
            calc
              π⁻¹ z = π⁻¹ (π z) := by rw [hfixD z hzD]
              _ = z := by simp
          rw [hinv, hτD z hzD]
        · funext i
          change τ (π⁻¹ ((A.forms i).eval x)) = y i
          have hinv : π⁻¹ ((A.forms i).eval x) = (A.forms i).eval x0 := by
            calc
              π⁻¹ ((A.forms i).eval x) = π⁻¹ (π ((A.forms i).eval x0)) := by rw [hmap i]
              _ = (A.forms i).eval x0 := by simp
          rw [hinv]
          exact congrFun hobsτ i
    -- Re-index the double sum by (x, y) using y = obs A σ x:
    have hsum1 :
        ∑ σ ∈ F, (Finset.univ.filter (fun x : ZMod r => x ∉ badSet A D ∧ wins A σ x)).card =
        ∑ x ∈ G, (F.filter (fun σ => wins A σ x)).card := by
      have hL :
          ∑ σ ∈ F, (Finset.univ.filter (fun x : ZMod r => x ∉ badSet A D ∧ wins A σ x)).card =
          ∑ σ ∈ F, ∑ x ∈ G, if wins A σ x then 1 else 0 := by
        refine Finset.sum_congr rfl ?_
        intro σ _
        rw [← Finset.card_filter]
        congr 1
        ext x
        simp [G, Finset.mem_filter]
      rw [hL, Finset.sum_comm]
      refine Finset.sum_congr rfl ?_
      intro x _
      rw [← Finset.card_filter]
    have hsum2 :
        ∑ x ∈ G, (F.filter (fun σ => wins A σ x)).card =
        ∑ y : Fin (T + 2) → ZMod r,
          ∑ x ∈ G, if A.guess y = x then (F.filter (fun σ => obs A σ x = y)).card else 0 := by
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl ?_
      intro x _
      have hfib :
          (F.filter (fun σ => wins A σ x)).card =
          ∑ y : Fin (T + 2) → ZMod r,
            ((F.filter (fun σ => wins A σ x)).filter (fun σ => obs A σ x = y)).card := by
        simpa using Finset.card_eq_sum_card_fiberwise
          (f := fun σ => obs A σ x) (s := F.filter (fun σ => wins A σ x)) (t := Finset.univ)
          (fun _ _ => Finset.mem_univ _)
      rw [hfib]
      refine Finset.sum_congr rfl ?_
      intro y _
      by_cases hgy : A.guess y = x
      · simp only [hgy, ↓reduceIte]
        congr 1
        rw [Finset.filter_filter]
        refine Finset.filter_congr ?_
        intro σ _
        simp only [wins]
        constructor
        · exact fun h => h.2
        · exact fun h => ⟨by rw [h, hgy], h⟩
      · simp only [hgy, ↓reduceIte]
        refine Finset.card_eq_zero.mpr ?_
        rw [Finset.filter_eq_empty_iff]
        intro σ hσ hobs
        have hw : A.guess (obs A σ x) = x := (Finset.mem_filter.mp hσ).2
        rw [hobs] at hw
        exact hgy hw
    rw [hsum1, hsum2]
    calc
      ∑ y : Fin (T + 2) → ZMod r,
          ∑ x ∈ G, (if A.guess y = x then (F.filter (fun σ => obs A σ x = y)).card else 0)
          = ∑ y : Fin (T + 2) → ZMod r,
              ∑ x ∈ G, (if A.guess y = x then (F.filter (fun σ => obs A σ x0 = y)).card else 0) := by
            refine Finset.sum_congr rfl ?_
            intro y _
            refine Finset.sum_congr rfl ?_
            intro x hxG
            split_ifs with h
            · exact hcount_eq x hxG y
            · rfl
      _ ≤ ∑ y : Fin (T + 2) → ZMod r, (F.filter (fun σ => obs A σ x0 = y)).card := by
            refine Finset.sum_le_sum ?_
            intro y _
            by_cases hmem : A.guess y ∈ G
            · rw [Finset.sum_ite_eq G (A.guess y)]
              simp [hmem]
            · rw [Finset.sum_ite_eq G (A.guess y)]
              simp [hmem]
      _ = F.card := by
            simpa using (Finset.card_eq_sum_card_fiberwise
              (f := fun σ => obs A σ x0) (s := F) (t := Finset.univ)
              (fun _ _ => Finset.mem_univ _)).symm
  · have hGe : G = ∅ := Finset.not_nonempty_iff_eq_empty.mp hG
    have hz : ∀ σ ∈ F,
        (Finset.univ.filter (fun x : ZMod r => x ∉ badSet A D ∧ wins A σ x)).card = 0 := by
      intro σ _
      refine Finset.card_eq_zero.mpr ?_
      rw [Finset.filter_eq_empty_iff]
      intro x _ h
      have hxG : x ∈ G := Finset.mem_filter.mpr ⟨Finset.mem_univ _, h.1⟩
      rw [hGe] at hxG
      exact Finset.notMem_empty x hxG
    rw [Finset.sum_eq_zero hz]
    exact Nat.zero_le _

/-- Full fiber bound: on any fiber `F` of permutations agreeing on `D`,
`∑ σ ∈ F, solvedCount A σ ≤ F.card * ((badSet A D).card + 1)`. -/
theorem fiber_all_wins_le {r T : ℕ} [Fact (Nat.Prime r)]
    (A : Algo r T) (D : Finset (ZMod r)) (v : ZMod r → ZMod r) :
    let F := (Finset.univ : Finset (Equiv.Perm (ZMod r))).filter
      (fun σ => ∀ z ∈ D, σ z = v z)
    ∑ σ ∈ F, solvedCount A σ ≤ F.card * ((badSet A D).card + 1) := by
  classical
  intro F
  have hsplit : ∀ σ ∈ F,
      solvedCount A σ ≤
        (badSet A D).card +
        (Finset.univ.filter (fun x : ZMod r => x ∉ badSet A D ∧ wins A σ x)).card := by
    intro σ _
    unfold solvedCount
    have hsub :
        Finset.univ.filter (fun x : ZMod r => wins A σ x) ⊆
        badSet A D ∪ Finset.univ.filter (fun x : ZMod r => x ∉ badSet A D ∧ wins A σ x) := by
      intro x hx
      have hw : wins A σ x := (Finset.mem_filter.mp hx).2
      rw [Finset.mem_union]
      by_cases hb : x ∈ badSet A D
      · exact Or.inl hb
      · exact Or.inr (Finset.mem_filter.mpr ⟨Finset.mem_univ _, hb, hw⟩)
    exact le_trans (Finset.card_le_card hsub) (Finset.card_union_le _ _)
  calc
    ∑ σ ∈ F, solvedCount A σ
        ≤ ∑ σ ∈ F, ((badSet A D).card +
            (Finset.univ.filter (fun x : ZMod r => x ∉ badSet A D ∧ wins A σ x)).card) :=
          Finset.sum_le_sum hsplit
    _ = F.card * (badSet A D).card +
          ∑ σ ∈ F, (Finset.univ.filter (fun x : ZMod r => x ∉ badSet A D ∧ wins A σ x)).card := by
          rw [Finset.sum_add_distrib, Finset.sum_const, smul_eq_mul]
    _ ≤ F.card * (badSet A D).card + F.card :=
          Nat.add_le_add_left (fiber_good_wins_le A D v) _
    _ = F.card * ((badSet A D).card + 1) := by ring

/-!
## Part 3: Multi-Instance Zero-Advice Product Bound (`M` Runs) and Shoup (`M = 1`)
-/

/-- The domain of group elements queried across `M` prior runs on `x_prev : Fin M → ZMod r`. -/
def queriedDomain {r T M : ℕ} (A : Algo r T) (x_prev : Fin M → ZMod r) : Finset (ZMod r) :=
  (Finset.univ ×ˢ Finset.univ).image
    (fun p : Fin M × Fin (T + 2) => (A.forms p.2).eval (x_prev p.1))

/-- Cardinality bound on `queriedDomain`: `|D| ≤ M * (T + 2)`. -/
theorem queriedDomain_card_le {r T M : ℕ} (A : Algo r T) (x_prev : Fin M → ZMod r) :
    (queriedDomain A x_prev).card ≤ M * (T + 2) := by
  unfold queriedDomain
  calc
    ((Finset.univ ×ˢ Finset.univ).image
        (fun p : Fin M × Fin (T + 2) => (A.forms p.2).eval (x_prev p.1))).card
        ≤ (Finset.univ ×ˢ Finset.univ : Finset (Fin M × Fin (T + 2))).card :=
          Finset.card_image_le
    _ = M * (T + 2) := by simp

/-- Restrict a permutation `σ` to `D` (setting values outside `D` to `0`). -/
def restrictTo {r : ℕ} (D : Finset (ZMod r)) (σ : Equiv.Perm (ZMod r)) : ZMod r → ZMod r :=
  fun z => if z ∈ D then σ z else 0

/-- Exact `M`-instance winning count `∑ σ, (solvedCount A σ)^M`. -/
def multiWins {r T : ℕ} [NeZero r] (A : Algo r T) (M : ℕ) : ℕ :=
  ∑ σ : Equiv.Perm (ZMod r), (solvedCount A σ) ^ M

/-- Exact single-instance (`M = 1`) Shoup bound on a fixed zero-advice algorithm `A`:
`∑ σ, solvedCount A σ ≤ r! * (C(T + 2, 2) + 1)`. -/
theorem single_instance_shoup {r T : ℕ} [Fact (Nat.Prime r)] (A : Algo r T) :
    multiWins A 1 ≤ Nat.factorial r * (Nat.choose (T + 2) 2 + 1) := by
  classical
  unfold multiWins
  simp only [pow_one]
  have hfib := fiber_all_wins_le A ∅ (fun _ => 0)
  dsimp only at hfib
  have huniv :
      (Finset.univ : Finset (Equiv.Perm (ZMod r))).filter
        (fun σ => ∀ z ∈ (∅ : Finset (ZMod r)), σ z = 0) = Finset.univ := by
    ext σ; simp
  rw [huniv] at hfib
  have hcardP : (Finset.univ : Finset (Equiv.Perm (ZMod r))).card = Nat.factorial r := by
    rw [Finset.card_univ, Fintype.card_perm, ZMod.card]
  rw [hcardP] at hfib
  have hbad : (badSet A ∅).card ≤ Nat.choose (T + 2) 2 := by
    simpa using badSet_card_le A ∅
  exact le_trans hfib (Nat.mul_le_mul_left _ (Nat.add_le_add_right hbad 1))

/-- Inductive step for the `M`-instance product bound:
`multiWins A (M + 1) ≤ multiWins A M * ((M + 1) * (T + 2)^2)`. -/
theorem multiWins_succ_le {r T : ℕ} [Fact (Nat.Prime r)] (A : Algo r T) (M : ℕ) :
    multiWins A (M + 1) ≤ multiWins A M * ((M + 1) * (T + 2) ^ 2) := by
  classical
  -- Rewrite multiWins A M as ∑ x_prev : Fin M → ZMod r, |{σ | ∀ j, wins A σ (x_prev j)}|.
  have hpow : ∀ σ : Equiv.Perm (ZMod r),
      (solvedCount A σ) ^ M =
        (Finset.univ.filter (fun x : Fin M → ZMod r => ∀ j : Fin M, wins A σ (x j))).card := by
    intro σ
    unfold solvedCount
    have hcard :
        (Finset.univ.filter (fun x : Fin M → ZMod r => ∀ j : Fin M, wins A σ (x j))).card =
        (Fintype.piFinset (fun _ : Fin M => Finset.univ.filter (fun x : ZMod r => wins A σ x))).card := by
      congr 1
      ext x
      simp [Fintype.mem_piFinset]
    rw [hcard, Fintype.card_piFinset]
    simp
  have hM :
      multiWins A M =
        ∑ x : Fin M → ZMod r,
          (Finset.univ.filter (fun σ : Equiv.Perm (ZMod r) => ∀ j : Fin M, wins A σ (x j))).card := by
    unfold multiWins
    simp_rw [hpow]
    have h1 :
        ∑ σ : Equiv.Perm (ZMod r),
          (Finset.univ.filter (fun x : Fin M → ZMod r => ∀ j : Fin M, wins A σ (x j))).card =
        ∑ σ : Equiv.Perm (ZMod r), ∑ x : Fin M → ZMod r, if (∀ j, wins A σ (x j)) then 1 else 0 := by
      refine Finset.sum_congr rfl ?_
      intro σ _
      rw [← Finset.card_filter]
    rw [h1, Finset.sum_comm]
    refine Finset.sum_congr rfl ?_
    intro x _
    rw [← Finset.card_filter]
  have hM1 :
      multiWins A (M + 1) =
        ∑ x : Fin M → ZMod r,
          ∑ σ ∈ Finset.univ.filter (fun σ : Equiv.Perm (ZMod r) => ∀ j : Fin M, wins A σ (x j)),
            solvedCount A σ := by
    unfold multiWins
    have h1 :
        ∑ σ : Equiv.Perm (ZMod r), (solvedCount A σ) ^ (M + 1) =
        ∑ σ : Equiv.Perm (ZMod r),
          ∑ x : Fin M → ZMod r, if (∀ j, wins A σ (x j)) then solvedCount A σ else 0 := by
      refine Finset.sum_congr rfl ?_
      intro σ _
      rw [pow_succ, hpow σ, ← Finset.sum_filter]
      simp [Finset.sum_const, smul_eq_mul]
    rw [h1, Finset.sum_comm]
    refine Finset.sum_congr rfl ?_
    intro x _
    rw [Finset.sum_filter]
  rw [hM1, hM, Finset.sum_mul]
  refine Finset.sum_le_sum ?_
  intro x_prev _
  let D := queriedDomain A x_prev
  let Wx := Finset.univ.filter (fun σ : Equiv.Perm (ZMod r) => ∀ j : Fin M, wins A σ (x_prev j))
  -- Partition Wx into exact fibers of restrictTo D.
  have hpart :
      ∑ σ ∈ Wx, solvedCount A σ =
      ∑ v ∈ Wx.image (restrictTo D),
        ∑ σ ∈ Wx.filter (fun σ => restrictTo D σ = v), solvedCount A σ := by
    exact (Finset.sum_fiberwise_of_maps_to (fun _ h => Finset.mem_image_of_mem _ h) _).symm
  have hcard_part :
      Wx.card =
      ∑ v ∈ Wx.image (restrictTo D),
        (Wx.filter (fun σ => restrictTo D σ = v)).card := by
    exact Finset.card_eq_sum_card_fiberwise (fun _ h => Finset.mem_image_of_mem _ h)
  -- For every v in Wx.image (restrictTo D), Wx.filter (restrictTo D · = v) is the FULL fiber!
  have hfull : ∀ v ∈ Wx.image (restrictTo D),
      Wx.filter (fun σ => restrictTo D σ = v) =
      (Finset.univ : Finset (Equiv.Perm (ZMod r))).filter (fun σ => ∀ z ∈ D, σ z = v z) := by
    intro v hv
    rcases Finset.mem_image.mp hv with ⟨σ0, hσ0W, rfl⟩
    have hσ0win : ∀ j : Fin M, wins A σ0 (x_prev j) := (Finset.mem_filter.mp hσ0W).2
    ext σ
    simp only [Finset.mem_filter, Finset.mem_univ, true_and, Wx]
    have hiff : restrictTo D σ = restrictTo D σ0 ↔ ∀ z ∈ D, σ z = restrictTo D σ0 z := by
      constructor
      · intro h z hz
        have hz' := congrFun h z
        simpa [restrictTo, hz] using hz'
      · intro h
        funext z
        by_cases hz : z ∈ D
        · simpa [restrictTo, hz] using h z hz
        · simp [restrictTo, hz]
    constructor
    · rintro ⟨_, hreq⟩
      exact hiff.mp hreq
    · intro hag
      have hreq := hiff.mpr hag
      refine ⟨?_, hreq⟩
      intro j
      have hobseq : obs A σ (x_prev j) = obs A σ0 (x_prev j) := by
        funext i
        have hmemD : (A.forms i).eval (x_prev j) ∈ D := by
          unfold D queriedDomain
          exact Finset.mem_image.mpr ⟨(j, i), Finset.mem_product.mpr ⟨Finset.mem_univ _, Finset.mem_univ _⟩, rfl⟩
        have hz := hag _ hmemD
        simpa [obs, restrictTo, hmemD] using hz
      unfold wins
      rw [hobseq]
      exact hσ0win j
  have hbad_bound : (badSet A D).card + 1 ≤ (M + 1) * (T + 2) ^ 2 := by
    have h1 := badSet_card_le A D
    have h2 := queriedDomain_card_le A x_prev
    have h3 := choose_add_two_succ_le_sq T
    have hD : (T + 2) * D.card ≤ M * (T + 2) ^ 2 := by
      calc
        (T + 2) * D.card ≤ (T + 2) * (M * (T + 2)) := Nat.mul_le_mul_left _ h2
        _ = M * (T + 2) ^ 2 := by ring
    calc
      (badSet A D).card + 1 ≤ (T + 2) * D.card + (Nat.choose (T + 2) 2 + 1) := by omega
      _ ≤ M * (T + 2) ^ 2 + (T + 2) ^ 2 := Nat.add_le_add hD h3
      _ = (M + 1) * (T + 2) ^ 2 := by ring
  rw [hpart, hcard_part, Finset.sum_mul]
  refine Finset.sum_le_sum ?_
  intro v hv
  rw [hfull v hv]
  exact le_trans (fiber_all_wins_le A D v) (Nat.mul_le_mul_left _ hbad_bound)

/-- Unconditional `M`-instance zero-advice product bound for any fixed `A : Algo r T`:
`multiWins A M ≤ r! * M! * (T + 2)^(2 * M)`. -/
theorem multi_instance_bound {r T : ℕ} [Fact (Nat.Prime r)] (A : Algo r T) (M : ℕ) :
    multiWins A M ≤ Nat.factorial r * Nat.factorial M * (T + 2) ^ (2 * M) := by
  induction M with
  | zero =>
    unfold multiWins
    simp [Fintype.card_perm, ZMod.card]
  | succ m ih =>
    calc
      multiWins A (m + 1)
          ≤ multiWins A m * ((m + 1) * (T + 2) ^ 2) := multiWins_succ_le A m
      _ ≤ (Nat.factorial r * Nat.factorial m * (T + 2) ^ (2 * m)) * ((m + 1) * (T + 2) ^ 2) :=
          Nat.mul_le_mul_right _ ih
      _ = Nat.factorial r * ((m + 1) * Nat.factorial m) * ((T + 2) ^ (2 * m) * (T + 2) ^ 2) := by
          ring
      _ = Nat.factorial r * Nat.factorial (m + 1) * (T + 2) ^ (2 * (m + 1)) := by
          have hexp : 2 * m + 2 = 2 * (m + 1) := by omega
          rw [← Nat.factorial_succ m, ← pow_add, hexp]

/-!
## Part 4: Unconditional Corrigan-Gibbs--Kogan Tradeoffs and Shoup Corollary
-/

/-- Exact `S = 0` zero-advice Shoup corollary:
`successProb advice alg ≤ (C(T + 2, 2) + 1) / r`. -/
theorem shoup_zero_advice_corollary {r T : ℕ} [Fact (Nat.Prime r)]
    (advice : Equiv.Perm (ZMod r) → Fin (2 ^ 0))
    (alg : Fin (2 ^ 0) → Algo r T) :
    successProb advice alg ≤ ((Nat.choose (T + 2) 2 + 1 : ℕ) : ℚ) / (r : ℚ) := by
  have hrpos : 0 < r := (Fact.out : Nat.Prime r).pos
  have hfpos : 0 < Nat.factorial r := Nat.factorial_pos r
  have hden_pos : (0 : ℚ) < ((Nat.factorial r * r : ℕ) : ℚ) :=
    Nat.cast_pos.mpr (Nat.mul_pos hfpos hrpos)
  have htw : totalWins advice alg = multiWins (alg ⟨0, by decide⟩) 1 := by
    unfold totalWins multiWins
    refine Finset.sum_congr rfl ?_
    intro σ _
    have h0 : advice σ = ⟨0, by decide⟩ := by
      ext
      have := (advice σ).isLt
      simp at this
      omega
    rw [h0, pow_one]
  have hnat : totalWins advice alg ≤ Nat.factorial r * (Nat.choose (T + 2) 2 + 1) := by
    rw [htw]
    exact single_instance_shoup (alg ⟨0, by decide⟩)
  unfold successProb
  rw [div_le_div_iff₀ hden_pos (Nat.cast_pos.mpr hrpos)]
  have hq : (totalWins advice alg : ℚ) ≤
      ((Nat.factorial r * (Nat.choose (T + 2) 2 + 1) : ℕ) : ℚ) := by
    exact_mod_cast hnat
  push_cast at hq ⊢
  nlinarith

/-- Core `M`-moment integer inequality for any `S`-bit preprocessing pair `(advice, alg)`
and any `M ≥ 1`:
`(totalWins advice alg)^M ≤ (r!)^M * 2^S * M! * (T + 2)^(2 * M)`. -/
theorem totalWins_pow_le {r S T : ℕ} [Fact (Nat.Prime r)]
    (advice : Equiv.Perm (ZMod r) → Fin (2 ^ S))
    (alg : Fin (2 ^ S) → Algo r T)
    (M : ℕ) (hM : 1 ≤ M) :
    (totalWins advice alg) ^ M ≤
      (Nat.factorial r) ^ M * 2 ^ S * Nat.factorial M * (T + 2) ^ (2 * M) := by
  have hcardP : (Finset.univ : Finset (Equiv.Perm (ZMod r))).card = Nat.factorial r := by
    rw [Finset.card_univ, Fintype.card_perm, ZMod.card]
  have hjensen := sum_pow_le_card_mul_sum_pow
    (Finset.univ : Finset (Equiv.Perm (ZMod r)))
    (fun σ => solvedCount (alg (advice σ)) σ) M hM
  rw [hcardP] at hjensen
  have hunion :
      ∑ σ : Equiv.Perm (ZMod r), (solvedCount (alg (advice σ)) σ) ^ M ≤
      ∑ α : Fin (2 ^ S), multiWins (alg α) M := by
    calc
      ∑ σ : Equiv.Perm (ZMod r), (solvedCount (alg (advice σ)) σ) ^ M
          ≤ ∑ σ : Equiv.Perm (ZMod r), ∑ α : Fin (2 ^ S), (solvedCount (alg α) σ) ^ M := by
            refine Finset.sum_le_sum ?_
            intro σ _
            exact Finset.single_le_sum (f := fun α => (solvedCount (alg α) σ) ^ M)
              (fun _ _ => Nat.zero_le _) (Finset.mem_univ (advice σ))
      _ = ∑ α : Fin (2 ^ S), multiWins (alg α) M := by
            rw [Finset.sum_comm]
            rfl
  have hsum_bd :
      ∑ α : Fin (2 ^ S), multiWins (alg α) M ≤
        2 ^ S * (Nat.factorial r * Nat.factorial M * (T + 2) ^ (2 * M)) := by
    calc
      ∑ α : Fin (2 ^ S), multiWins (alg α) M
          ≤ ∑ _α : Fin (2 ^ S), (Nat.factorial r * Nat.factorial M * (T + 2) ^ (2 * M)) :=
            Finset.sum_le_sum (fun α _ => multi_instance_bound (alg α) M)
      _ = 2 ^ S * (Nat.factorial r * Nat.factorial M * (T + 2) ^ (2 * M)) := by
            simp [Finset.sum_const, smul_eq_mul]
  have hcomb := le_trans hjensen (Nat.mul_le_mul_left _ (le_trans hunion hsum_bd))
  have hpowf : (Nat.factorial r) ^ (M - 1) * Nat.factorial r = (Nat.factorial r) ^ M := by
    cases M with
    | zero => omega
    | succ k => simp [pow_succ]
  calc
    (totalWins advice alg) ^ M
        ≤ (Nat.factorial r) ^ (M - 1) *
            (2 ^ S * (Nat.factorial r * Nat.factorial M * (T + 2) ^ (2 * M))) := hcomb
    _ = ((Nat.factorial r) ^ (M - 1) * Nat.factorial r) *
            2 ^ S * Nat.factorial M * (T + 2) ^ (2 * M) := by ring
    _ = (Nat.factorial r) ^ M * 2 ^ S * Nat.factorial M * (T + 2) ^ (2 * M) := by rw [hpowf]

/-- Unconditional Corrigan-Gibbs--Kogan integer count bound for `S ≥ 1`:
`totalWins advice alg ≤ r! * (2 * S * (T + 2)^2)`. -/
theorem cgk_totalWins_le {r S T : ℕ} [Fact (Nat.Prime r)]
    (hS : 1 ≤ S)
    (advice : Equiv.Perm (ZMod r) → Fin (2 ^ S))
    (alg : Fin (2 ^ S) → Algo r T) :
    totalWins advice alg ≤ Nat.factorial r * (2 * S * (T + 2) ^ 2) := by
  have h1 := totalWins_pow_le advice alg S hS
  have hfac := factorial_le_pow S
  have hpow :
      (totalWins advice alg) ^ S ≤ (Nat.factorial r * (2 * S * (T + 2) ^ 2)) ^ S := by
    calc
      (totalWins advice alg) ^ S
          ≤ (Nat.factorial r) ^ S * 2 ^ S * Nat.factorial S * (T + 2) ^ (2 * S) := h1
      _ ≤ (Nat.factorial r) ^ S * 2 ^ S * S ^ S * (T + 2) ^ (2 * S) := by
          gcongr
      _ = (Nat.factorial r * (2 * S * (T + 2) ^ 2)) ^ S := by
          rw [mul_pow, mul_pow, mul_pow, pow_mul]
          ring
  exact (Nat.pow_le_pow_iff_left (by omega : S ≠ 0)).mp hpow

/-- Unconditional Corrigan-Gibbs--Kogan success-probability bound for `S ≥ 1`:
`successProb advice alg ≤ (2 * S * (T + 2)^2) / r`. -/
theorem cgk_main_bound {r S T : ℕ} [Fact (Nat.Prime r)]
    (hS : 1 ≤ S)
    (advice : Equiv.Perm (ZMod r) → Fin (2 ^ S))
    (alg : Fin (2 ^ S) → Algo r T) :
    successProb advice alg ≤ ((2 * S * (T + 2) ^ 2 : ℕ) : ℚ) / (r : ℚ) := by
  have hrpos : 0 < r := (Fact.out : Nat.Prime r).pos
  have hfpos : 0 < Nat.factorial r := Nat.factorial_pos r
  have hden_pos : (0 : ℚ) < ((Nat.factorial r * r : ℕ) : ℚ) :=
    Nat.cast_pos.mpr (Nat.mul_pos hfpos hrpos)
  unfold successProb
  rw [div_le_div_iff₀ hden_pos (Nat.cast_pos.mpr hrpos)]
  have hq : (totalWins advice alg : ℚ) ≤
      ((Nat.factorial r * (2 * S * (T + 2) ^ 2) : ℕ) : ℚ) := by
    exact_mod_cast cgk_totalWins_le hS advice alg
  push_cast at hq ⊢
  nlinarith

/-- Unconditional Corrigan-Gibbs--Kogan tradeoff (`S ≥ 1`):
`S * (T + 2)^2 ≥ (1 / 2) * successProb * r` (explicit constant `c = 1/2`, log exponent `k = 0`). -/
theorem cgk_tradeoff {r S T : ℕ} [Fact (Nat.Prime r)]
    (hS : 1 ≤ S)
    (advice : Equiv.Perm (ZMod r) → Fin (2 ^ S))
    (alg : Fin (2 ^ S) → Algo r T) :
    (1 / 2 : ℚ) * successProb advice alg * (r : ℚ) ≤ ((S * (T + 2) ^ 2 : ℕ) : ℚ) := by
  have hrpos : (0 : ℚ) < (r : ℚ) := Nat.cast_pos.mpr (Fact.out : Nat.Prime r).pos
  have hb := cgk_main_bound hS advice alg
  have hmul : successProb advice alg * (r : ℚ) ≤ ((2 * S * (T + 2) ^ 2 : ℕ) : ℚ) :=
    (le_div_iff₀ hrpos).mp hb
  push_cast at hmul ⊢
  linarith

/-- Unconditional bound valid for ALL `S : ℕ` (including `S = 0`, using `M = S + 1`):
`successProb advice alg ≤ (2 * (S + 1) * (T + 2)^2) / r`. -/
theorem cgk_all_S_bound {r S T : ℕ} [Fact (Nat.Prime r)]
    (advice : Equiv.Perm (ZMod r) → Fin (2 ^ S))
    (alg : Fin (2 ^ S) → Algo r T) :
    successProb advice alg ≤ ((2 * (S + 1) * (T + 2) ^ 2 : ℕ) : ℚ) / (r : ℚ) := by
  have h1 := totalWins_pow_le advice alg (S + 1) (by omega)
  have hfac := factorial_le_pow (S + 1)
  have h2pow : 2 ^ S ≤ 2 ^ (S + 1) := Nat.pow_le_pow_right (by omega) (Nat.le_succ S)
  have hpow :
      (totalWins advice alg) ^ (S + 1) ≤
        (Nat.factorial r * (2 * (S + 1) * (T + 2) ^ 2)) ^ (S + 1) := by
    calc
      (totalWins advice alg) ^ (S + 1)
          ≤ (Nat.factorial r) ^ (S + 1) * 2 ^ S * Nat.factorial (S + 1) *
              (T + 2) ^ (2 * (S + 1)) := h1
      _ ≤ (Nat.factorial r) ^ (S + 1) * 2 ^ (S + 1) * (S + 1) ^ (S + 1) *
              (T + 2) ^ (2 * (S + 1)) := by
          gcongr
      _ = (Nat.factorial r * (2 * (S + 1) * (T + 2) ^ 2)) ^ (S + 1) := by
          rw [mul_pow, mul_pow, mul_pow, pow_mul]
          ring
  have hnat : totalWins advice alg ≤ Nat.factorial r * (2 * (S + 1) * (T + 2) ^ 2) :=
    (Nat.pow_le_pow_iff_left (Nat.succ_ne_zero S)).mp hpow
  have hrpos : 0 < r := (Fact.out : Nat.Prime r).pos
  have hfpos : 0 < Nat.factorial r := Nat.factorial_pos r
  have hden_pos : (0 : ℚ) < ((Nat.factorial r * r : ℕ) : ℚ) :=
    Nat.cast_pos.mpr (Nat.mul_pos hfpos hrpos)
  unfold successProb
  rw [div_le_div_iff₀ hden_pos (Nat.cast_pos.mpr hrpos)]
  have hq : (totalWins advice alg : ℚ) ≤
      ((Nat.factorial r * (2 * (S + 1) * (T + 2) ^ 2) : ℕ) : ℚ) := by
    exact_mod_cast hnat
  push_cast at hq ⊢
  nlinarith

/-- Constant-success specialization (`successProb ≥ 1/2`, `S ≥ 1`):
`r ≤ 4 * S * (T + 2)^2` (as an exact natural-number inequality!). -/
theorem constant_success_tradeoff {r S T : ℕ} [Fact (Nat.Prime r)]
    (hS : 1 ≤ S)
    (advice : Equiv.Perm (ZMod r) → Fin (2 ^ S))
    (alg : Fin (2 ^ S) → Algo r T)
    (heps : (1 / 2 : ℚ) ≤ successProb advice alg) :
    r ≤ 4 * S * (T + 2) ^ 2 := by
  have hrnn : (0 : ℚ) ≤ (r : ℚ) := Nat.cast_nonneg r
  have ht := cgk_tradeoff hS advice alg
  have h1 : (1 / 4 : ℚ) * (r : ℚ) ≤ (1 / 2 : ℚ) * successProb advice alg * (r : ℚ) := by
    nlinarith
  have hq : (r : ℚ) ≤ ((4 * S * (T + 2) ^ 2 : ℕ) : ℚ) := by
    push_cast at ht ⊢
    linarith
  exact_mod_cast hq

end CGKPreproc
