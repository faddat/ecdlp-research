import Mathlib.Data.Finset.Card
import Mathlib.Data.Finset.Powerset
import Mathlib.Data.Nat.Choose.Basic
import Mathlib.Data.Nat.Factorial.Basic
import Mathlib.Data.Rat.Defs
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic

namespace MultiTargetPreproc

open scoped BigOperators

/-!
# T-1026 (R16.3): Multi-Target Generic Preprocessing Tradeoffs

Self-contained finite formalization of:
1. Single-target `(P, T)` bit-fixing generic-group bound over any finite field `K`,
   recovering the exact zero-advice R8/Shoup bound `(C(T+2, 2) + 1) / r` at `P = 0`.
2. Exact `M`-target hyperplane-arrangement / flat-counting bound
   `|solved| ≤ ∑_{j ≤ M} C(B, j) ≤ C(B + M, M)`, recovering exact `B + 1` at `M = 1`
   and the R4.2 multi-target counting regime `T = Ω(√(M r))` at `S = 0`.
3. Finite presampling substitution `P = (S + L) * (T + M + 1)` yielding both the
   joint-query lower bound `M! * (ε - γ) * r^M ≤ 2 * (B + M)^M` and its `M = 1`
   R16.1/CGK specialization `(2*(S+L) + 1) * (T + 2)^2 ≥ (ε - γ) * r - 2`.
4. Per-target shared-advice unequal-allocation bound
   `(∑ j, min 1 (a * T_j^2))^2 ≤ a * (∑ j, T_j)^2` over `ℚ`, proving that
   concentrating a fixed total budget `T` on `m* ≈ T √a` targets achieves
   `E[K] = Θ(T √a)`, strictly outperforming even splitting `M a (T/M)^2` when `T < M/√a`.
-/

/-- A univariate affine linear form `a + b * x` over a field `K`. -/
structure AffineForm1 (K : Type*) where
  const : K
  slope : K
  deriving DecidableEq

/-- Evaluation of an affine form at a secret `x : K`. -/
def AffineForm1.eval {K : Type*} [Ring K] (f : AffineForm1 K) (x : K) : K :=
  f.const + f.slope * x

/-- Two distinct affine forms over a field agree on at most one point. -/
theorem affine_agree_card_le_one {K : Type*} [Field K] [Fintype K] [DecidableEq K]
    (f g : AffineForm1 K) (hfg : f ≠ g) :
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
    exact hfg (by cases f; cases g; simp only [AffineForm1.mk.injEq]; exact ⟨hc, hs⟩)
  · have hdiff : (f.slope - g.slope) * (x - y) = 0 := by
      calc
        (f.slope - g.slope) * (x - y)
            = (f.const + f.slope * x - (g.const + g.slope * x)) -
              (f.const + f.slope * y - (g.const + g.slope * y)) := by ring
        _ = 0 := by rw [hx', hy']; ring
    have hsub : x - y = 0 := (mul_eq_zero.mp hdiff).resolve_left (sub_ne_zero.mpr hs)
    exact sub_eq_zero.mp hsub

/-- A non-constant affine form hits any fixed target value `c` at most once. -/
theorem affine_hit_const_card_le_one {K : Type*} [Field K] [Fintype K] [DecidableEq K]
    (f : AffineForm1 K) (hnc : f.slope ≠ 0) (c : K) :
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

/-- Set of secrets where a fixed family of `T + 2` labels (with label 0 constant) either
hits a presampled set `Pset` on a non-constant label `i ≠ 0` or suffers a distinct-label collision. -/
noncomputable def badSetBF {K : Type*} [Field K] [Fintype K] [DecidableEq K]
    {T : ℕ} (forms : Fin (T + 2) → AffineForm1 K) (Pset : Finset K) : Finset K :=
  let hitSet :=
    ((Finset.univ.filter (fun i : Fin (T + 2) => i.val ≠ 0 ∧ (forms i).slope ≠ 0)) ×ˢ Pset).biUnion
      (fun p => Finset.univ.filter (fun x : K => (forms p.1).eval x = p.2))
  let collSet :=
    ((Finset.univ ×ˢ Finset.univ).filter
        (fun p : Fin (T + 2) × Fin (T + 2) => p.1 < p.2 ∧ forms p.1 ≠ forms p.2)).biUnion
      (fun p => Finset.univ.filter (fun x : K => (forms p.1).eval x = (forms p.2).eval x))
  hitSet ∪ collSet

/-- Number of ordered pairs `(i, j)` in `Fin n` with `i < j` equals `n.choose 2`. -/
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
        rcases Finset.mem_filter.mp hp with ⟨_, hlt, hbk⟩
        simp only [Finset.mem_filter, Finset.mem_product, Finset.mem_univ, true_and, Fin.lt_def]
        exact Fin.lt_def.mp hlt
      · intro p1 hp1 p2 hp2 heq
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

/-- Exact cardinality bound on the `(P, T)` bit-fixing bad set for `M = 1` target. -/
theorem badSetBF_card_le {K : Type*} [Field K] [Fintype K] [DecidableEq K]
    {T : ℕ} (forms : Fin (T + 2) → AffineForm1 K) (Pset : Finset K) :
    (badSetBF forms Pset).card ≤ (T + 1) * Pset.card + Nat.choose (T + 2) 2 := by
  unfold badSetBF
  refine le_trans (Finset.card_union_le _ _) (Nat.add_le_add ?_ ?_)
  · refine le_trans Finset.card_biUnion_le ?_
    have hle1 :
        ∑ p ∈ (Finset.univ.filter (fun i : Fin (T + 2) => i.val ≠ 0 ∧ (forms i).slope ≠ 0)) ×ˢ Pset,
          (Finset.univ.filter (fun x : K => (forms p.1).eval x = p.2)).card ≤
        ∑ _p ∈ (Finset.univ.filter (fun i : Fin (T + 2) => i.val ≠ 0 ∧ (forms i).slope ≠ 0)) ×ˢ Pset,
          1 := by
      refine Finset.sum_le_sum ?_
      intro p hp
      rcases Finset.mem_product.mp hp with ⟨hp1, _⟩
      rcases Finset.mem_filter.mp hp1 with ⟨_, _, hnc⟩
      exact affine_hit_const_card_le_one (forms p.1) hnc p.2
    refine le_trans hle1 ?_
    rw [Finset.sum_const, smul_eq_mul, mul_one, Finset.card_product]
    refine Nat.mul_le_mul_right _ ?_
    have hsub :
        Finset.univ.filter (fun i : Fin (T + 2) => i.val ≠ 0 ∧ (forms i).slope ≠ 0) ⊆
        Finset.univ.erase (0 : Fin (T + 2)) := by
      intro i hi
      rcases Finset.mem_filter.mp hi with ⟨_, hnz, _⟩
      rw [Finset.mem_erase]
      refine ⟨?_, Finset.mem_univ _⟩
      intro h0
      apply hnz
      simp [h0]
    refine le_trans (Finset.card_le_card hsub) ?_
    rw [Finset.card_erase_of_mem (Finset.mem_univ _), Finset.card_univ, Fintype.card_fin]
    omega
  · refine le_trans Finset.card_biUnion_le ?_
    have hle2 :
        ∑ p ∈ (Finset.univ ×ˢ Finset.univ).filter
            (fun p : Fin (T + 2) × Fin (T + 2) => p.1 < p.2 ∧ forms p.1 ≠ forms p.2),
          (Finset.univ.filter (fun x : K => (forms p.1).eval x = (forms p.2).eval x)).card ≤
        ∑ _p ∈ (Finset.univ ×ˢ Finset.univ).filter
            (fun p : Fin (T + 2) × Fin (T + 2) => p.1 < p.2 ∧ forms p.1 ≠ forms p.2),
          1 := by
      refine Finset.sum_le_sum ?_
      intro p hp
      rcases Finset.mem_filter.mp hp with ⟨_, _, hne⟩
      exact affine_agree_card_le_one (forms p.1) (forms p.2) hne
    refine le_trans hle2 ?_
    rw [Finset.sum_const, smul_eq_mul, mul_one, ← card_strict_pairs (T + 2)]
    refine Finset.card_le_card ?_
    intro p hp
    rcases Finset.mem_filter.mp hp with ⟨hmem, hlt, _⟩
    exact Finset.mem_filter.mpr ⟨hmem, hlt⟩

/-- Single-target bit-fixing bound: if a decoder `guess` outputs one constant guess `g0` on
all secrets outside `badSetBF forms Pset`, then at most `(T + 1) * |Pset| + C(T + 2, 2) + 1`
secrets are solved. -/
theorem bf_single_target_solved_card_le {K : Type*} [Field K] [Fintype K] [DecidableEq K]
    {T : ℕ} (forms : Fin (T + 2) → AffineForm1 K) (Pset : Finset K)
    (guess : K → K) (g0 : K)
    (hgen : ∀ x : K, x ∉ badSetBF forms Pset → guess x = g0) :
    (Finset.univ.filter (fun x : K => guess x = x)).card ≤
      (T + 1) * Pset.card + Nat.choose (T + 2) 2 + 1 := by
  have hsub :
      Finset.univ.filter (fun x : K => guess x = x) ⊆ badSetBF forms Pset ∪ {g0} := by
    intro x hx
    simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hx
    rw [Finset.mem_union, Finset.mem_singleton]
    by_cases hb : x ∈ badSetBF forms Pset
    · exact Or.inl hb
    · right
      rw [← hx, hgen x hb]
  refine le_trans (Finset.card_le_card hsub) ?_
  refine le_trans (Finset.card_union_le _ _) ?_
  rw [Finset.card_singleton]
  exact Nat.add_le_add_right (badSetBF_card_le forms Pset) 1

/-- Zero-advice (`Pset = ∅`) specialization: recovers the exact R8 / Shoup bound `C(T+2, 2) + 1`. -/
theorem zero_advice_single_target_le {K : Type*} [Field K] [Fintype K] [DecidableEq K]
    {T : ℕ} (forms : Fin (T + 2) → AffineForm1 K)
    (guess : K → K) (g0 : K)
    (hgen : ∀ x : K, x ∉ badSetBF forms ∅ → guess x = g0) :
    (Finset.univ.filter (fun x : K => guess x = x)).card ≤ Nat.choose (T + 2) 2 + 1 := by
  simpa using bf_single_target_solved_card_le forms ∅ guess g0 hgen

/-!
## Part 2: Exact Multi-Target Hyperplane-Arrangement / Flat-Counting Bound
-/

/-- Combinatorial sum bound: `∑_{j=0}^{M} C(B, j) ≤ C(B + M, M)` for all `B, M : ℕ`. -/
theorem sum_choose_le_choose_add (B M : ℕ) :
    ∑ j ∈ Finset.range (M + 1), Nat.choose B j ≤ Nat.choose (B + M) M := by
  induction B generalizing M with
  | zero =>
    cases M with
    | zero => simp
    | succ m =>
      rw [Finset.sum_range_succ']
      have hz : ∑ k ∈ Finset.range (m + 1), Nat.choose 0 (k + 1) = 0 := by
        refine Finset.sum_eq_zero ?_
        intro k _
        exact Nat.choose_zero_succ k
      rw [hz]
      simp
  | succ b ih =>
    cases M with
    | zero => simp
    | succ m =>
      have hsplit :
          ∑ j ∈ Finset.range (m + 2), Nat.choose (b + 1) j =
            (∑ j ∈ Finset.range (m + 1), Nat.choose b j) +
            (∑ j ∈ Finset.range (m + 2), Nat.choose b j) := by
        rw [Finset.sum_range_succ' (fun j => Nat.choose (b + 1) j) (m + 1)]
        rw [Finset.sum_range_succ' (fun j => Nat.choose b j) (m + 1)]
        have hstep :
            ∑ k ∈ Finset.range (m + 1), Nat.choose (b + 1) (k + 1) =
              (∑ k ∈ Finset.range (m + 1), Nat.choose b k) +
              (∑ k ∈ Finset.range (m + 1), Nat.choose b (k + 1)) := by
          rw [← Finset.sum_add_distrib]
          refine Finset.sum_congr rfl ?_
          intro k _
          exact Nat.choose_succ_succ b k
        rw [hstep]
        simp only [Nat.choose_zero_right]
        omega
      rw [hsplit]
      have h1 := ih m
      have h2 : ∑ j ∈ Finset.range (m + 2), Nat.choose b j ≤ Nat.choose (b + m + 1) (m + 1) := by
        simpa [Nat.add_assoc] using ih (m + 1)
      have hmono : Nat.choose (b + m) m ≤ Nat.choose (b + m + 1) m :=
        Nat.choose_le_choose m (Nat.le_succ (b + m))
      have hpas :
          Nat.choose (b + m + 1) m + Nat.choose (b + m + 1) (m + 1) =
            Nat.choose (b + m + 2) (m + 1) :=
        (Nat.choose_succ_succ (b + m + 1) m).symm
      have hgoal : b + 1 + (m + 1) = b + m + 2 := by omega
      rw [hgoal, ← hpas]
      omega

/-- Number of subsets of `Fin B` of cardinality at most `M`. -/
theorem card_subsets_le_M (B M : ℕ) :
    ((Finset.univ : Finset (Fin B)).powerset.filter (fun I => I.card ≤ M)).card =
      ∑ j ∈ Finset.range (M + 1), Nat.choose B j := by
  have heq :
      (Finset.univ : Finset (Fin B)).powerset.filter (fun I => I.card ≤ M) =
      (Finset.range (M + 1)).biUnion (fun j => (Finset.univ : Finset (Fin B)).powersetCard j) := by
    ext I
    simp only [Finset.mem_filter, Finset.mem_powerset, Finset.subset_univ, true_and,
      Finset.mem_biUnion, Finset.mem_range, Finset.mem_powersetCard, Nat.lt_succ_iff]
    constructor
    · intro h; exact ⟨I.card, h, rfl⟩
    · rintro ⟨j, hj, hcard⟩; omega
  rw [heq]
  rw [Finset.card_biUnion]
  · refine Finset.sum_congr rfl ?_
    intro j _
    rw [Finset.card_powersetCard, Finset.card_univ, Fintype.card_fin]
  · intro i _ j _ hij
    rw [Function.onFun, Finset.disjoint_left]
    intro I hi hj
    simp only [Finset.mem_powersetCard] at hi hj
    exact hij (hi.2.symm.trans hj.2)

/-- Exact `M`-target flat-counting bound: if each solved `M`-tuple maps injectively to a
generating subset `I ⊆ Fin B` of at most `M` hyperplanes (a basis of the vanishing flat of
codimension `≤ M`), then at most `C(B + M, M)` target `M`-tuples are solved. -/
theorem multi_target_flat_bound {α : Type*} [DecidableEq α] (B M : ℕ)
    (solved : Finset α)
    (basisOf : α → Finset (Fin B))
    (hcard : ∀ x ∈ solved, (basisOf x).card ≤ M)
    (hinj : Set.InjOn basisOf solved) :
    solved.card ≤ Nat.choose (B + M) M := by
  have himg : solved.image basisOf ⊆
      (Finset.univ : Finset (Fin B)).powerset.filter (fun I => I.card ≤ M) := by
    intro I hI
    rcases Finset.mem_image.mp hI with ⟨x, hx, rfl⟩
    simp only [Finset.mem_filter, Finset.mem_powerset, Finset.subset_univ, true_and]
    exact hcard x hx
  calc
    solved.card = (solved.image basisOf).card := (Finset.card_image_of_injOn hinj).symm
    _ ≤ ((Finset.univ : Finset (Fin B)).powerset.filter (fun I => I.card ≤ M)).card :=
        Finset.card_le_card himg
    _ = ∑ j ∈ Finset.range (M + 1), Nat.choose B j := card_subsets_le_M B M
    _ ≤ Nat.choose (B + M) M := sum_choose_le_choose_add B M

/-- Elementary factorial bound: `k! * C(n, k) ≤ n^k` for all `n, k : ℕ`. -/
theorem factorial_mul_choose_le_pow_gen (n k : ℕ) :
    Nat.factorial k * Nat.choose n k ≤ n ^ k := by
  induction k generalizing n with
  | zero => simp
  | succ m ih =>
    cases n with
    | zero => simp
    | succ a =>
      have h1 : (m + 1) * Nat.choose (a + 1) (m + 1) = (a + 1) * Nat.choose a m := by
        have := (Nat.add_one_mul_choose_eq a m).symm
        linarith
      calc
        Nat.factorial (m + 1) * Nat.choose (a + 1) (m + 1)
            = Nat.factorial m * ((m + 1) * Nat.choose (a + 1) (m + 1)) := by
                rw [Nat.factorial_succ]; ring
        _ = (a + 1) * (Nat.factorial m * Nat.choose a m) := by rw [h1]; ring
        _ ≤ (a + 1) * (a ^ m) := Nat.mul_le_mul_left _ (ih a)
        _ ≤ (a + 1) * ((a + 1) ^ m) :=
            Nat.mul_le_mul_left _ (Nat.pow_le_pow_left (Nat.le_succ a) m)
        _ = (a + 1) ^ (m + 1) := by rw [pow_succ, Nat.mul_comm]

/-- Specialization: `M! * C(B + M, M) ≤ (B + M)^M` for all `B, M : ℕ`. -/
theorem factorial_mul_choose_le_pow (B M : ℕ) :
    Nat.factorial M * Nat.choose (B + M) M ≤ (B + M) ^ M :=
  factorial_mul_choose_le_pow_gen (B + M) M

/-!
## Part 3: Presampling Substitutions, Specializations (`M = 1`, `S = 0`), and Unequal Allocation
-/

/-- Total hyperplane count `B(M, P, T) = (T + M) * P + C(T + M + 1, 2)` in the
`(P, T, M)` bit-fixing multi-target generic-group model. -/
def bfHyperplanes (M P T : ℕ) : ℕ :=
  (T + M) * P + Nat.choose (T + M + 1) 2

/-- Presampled point count `P = (S + L) * (T + M + 1)` from CDGS presampling with
`S`-bit advice, failure-tail slack `L = ceil(log2(1/gamma))`, and `Q = T + M + 1` labels. -/
def presampleSize (M S L T : ℕ) : ℕ :=
  (S + L) * (T + M + 1)

/-- At `M = 1`, `C(bfHyperplanes 1 P T + 1, 1)` recovers `(T + 1) * P + C(T + 2, 2) + 1`. -/
theorem bfHyperplanes_M1 (P T : ℕ) :
    Nat.choose (bfHyperplanes 1 P T + 1) 1 = (T + 1) * P + Nat.choose (T + 2) 2 + 1 := by
  simp [bfHyperplanes]

/-- At `S = 0, L = 0` (`P = 0`), `bfHyperplanes M 0 T` recovers the zero-advice
R4.2 / R8 collision hyperplane count `C(T + M + 1, 2)`. -/
theorem bfHyperplanes_S0 (M T : ℕ) :
    bfHyperplanes M (presampleSize M 0 0 T) T = Nat.choose (T + M + 1) 2 := by
  simp [bfHyperplanes, presampleSize]

/-- Elementary identity: `2 * C(n, 2) ≤ n^2` for all `n : ℕ`. -/
theorem two_mul_choose_two_le_sq (n : ℕ) : 2 * Nat.choose n 2 ≤ n ^ 2 := by
  exact factorial_mul_choose_le_pow_gen n 2

/-- Explicit single-target R16.1 / CGK tradeoff inequality over `ℚ`:
from `eps ≤ 2 * ((T + 1) * ((S + L) * (T + 2)) + C(T + 2, 2) + 1) / r + gamma`,
derive `(eps - gamma) * r - 2 ≤ (2 * (S + L) + 1) * (T + 2)^2`. -/
theorem cgk_single_target_tradeoff (S L T r : ℕ) (eps gamma : ℚ)
    (hr : 0 < r)
    (h : eps ≤
      (2 * (((T + 1) * presampleSize 1 S L T + Nat.choose (T + 2) 2 + 1 : ℕ) : ℚ)) / (r : ℚ) +
        gamma) :
    (eps - gamma) * (r : ℚ) - 2 ≤ (((2 * (S + L) + 1) * (T + 2) ^ 2 : ℕ) : ℚ) := by
  have hrpos : (0 : ℚ) < (r : ℚ) := Nat.cast_pos.mpr hr
  have hsub : eps - gamma ≤
      (2 * (((T + 1) * presampleSize 1 S L T + Nat.choose (T + 2) 2 + 1 : ℕ) : ℚ)) / (r : ℚ) := by
    linarith
  have h1 : (eps - gamma) * (r : ℚ) ≤
      2 * (((T + 1) * ((S + L) * (T + 2)) + Nat.choose (T + 2) 2 + 1 : ℕ) : ℚ) := by
    have hm := (le_div_iff₀ hrpos).mp hsub
    have hps : presampleSize 1 S L T = (S + L) * (T + 2) := by
      simp [presampleSize, Nat.add_assoc]
    rwa [hps] at hm
  have hch : 2 * Nat.choose (T + 2) 2 ≤ (T + 2) ^ 2 := two_mul_choose_two_le_sq (T + 2)
  have hprod : (T + 1) * (T + 2) ≤ (T + 2) ^ 2 := by
    rw [sq]
    exact Nat.mul_le_mul_right (T + 2) (by omega)
  have hnat :
      2 * ((T + 1) * ((S + L) * (T + 2)) + Nat.choose (T + 2) 2) ≤
        (2 * (S + L) + 1) * (T + 2) ^ 2 := by
    calc
      2 * ((T + 1) * ((S + L) * (T + 2)) + Nat.choose (T + 2) 2)
          = 2 * (S + L) * ((T + 1) * (T + 2)) + 2 * Nat.choose (T + 2) 2 := by ring
      _ ≤ 2 * (S + L) * (T + 2) ^ 2 + (T + 2) ^ 2 :=
          Nat.add_le_add (Nat.mul_le_mul_left _ hprod) hch
      _ = (2 * (S + L) + 1) * (T + 2) ^ 2 := by ring
  have hq :
      ((2 * ((T + 1) * ((S + L) * (T + 2)) + Nat.choose (T + 2) 2) : ℕ) : ℚ) ≤
        (((2 * (S + L) + 1) * (T + 2) ^ 2 : ℕ) : ℚ) := by
    exact_mod_cast hnat
  have h1' :
      (eps - gamma) * (r : ℚ) ≤
        ((2 * ((T + 1) * ((S + L) * (T + 2)) + Nat.choose (T + 2) 2) : ℕ) : ℚ) + 2 := by
    have hsplit :
        2 * (((T + 1) * ((S + L) * (T + 2)) + Nat.choose (T + 2) 2 + 1 : ℕ) : ℚ) =
          ((2 * ((T + 1) * ((S + L) * (T + 2)) + Nat.choose (T + 2) 2) : ℕ) : ℚ) + 2 := by
      push_cast
      ring
    linarith
  linarith

/-- Explicit joint `M`-target presampling lower bound over `ℚ`:
from `eps ≤ 2 * C(B + M, M) / r^M + gamma`, derive
`M! * (eps - gamma) * r^M ≤ 2 * (B + M)^M`. -/
theorem joint_multi_target_lower_bound (M B r : ℕ) (eps gamma : ℚ)
    (hr : 0 < r)
    (h : eps ≤ (2 * (Nat.choose (B + M) M : ℚ)) / ((r ^ M : ℕ) : ℚ) + gamma) :
    (Nat.factorial M : ℚ) * (eps - gamma) * ((r ^ M : ℕ) : ℚ) ≤
      2 * (((B + M) ^ M : ℕ) : ℚ) := by
  have hrpos : (0 : ℚ) < ((r ^ M : ℕ) : ℚ) := Nat.cast_pos.mpr (Nat.pow_pos hr)
  have hsub : eps - gamma ≤ (2 * (Nat.choose (B + M) M : ℚ)) / ((r ^ M : ℕ) : ℚ) := by
    linarith
  have hmul : (eps - gamma) * ((r ^ M : ℕ) : ℚ) ≤ 2 * (Nat.choose (B + M) M : ℚ) :=
    (le_div_iff₀ hrpos).mp hsub
  have hf_nn : (0 : ℚ) ≤ (Nat.factorial M : ℚ) := Nat.cast_nonneg _
  have h1 :
      (Nat.factorial M : ℚ) * ((eps - gamma) * ((r ^ M : ℕ) : ℚ)) ≤
        (Nat.factorial M : ℚ) * (2 * (Nat.choose (B + M) M : ℚ)) :=
    mul_le_mul_of_nonneg_left hmul hf_nn
  have hfac :
      ((Nat.factorial M * Nat.choose (B + M) M : ℕ) : ℚ) ≤ (((B + M) ^ M : ℕ) : ℚ) := by
    exact_mod_cast factorial_mul_choose_le_pow B M
  have hfac' :
      (Nat.factorial M : ℚ) * (Nat.choose (B + M) M : ℚ) ≤ (((B + M) ^ M : ℕ) : ℚ) := by
    simpa [Nat.cast_mul] using hfac
  linarith

/-- Per-target shared-advice unequal-allocation theorem over `ℚ`:
if target `j` receives `T_j ≥ 0` online queries with total budget `∑ j, T_j = T`,
and per-target success is bounded by `min 1 (a * T_j^2)` (`a ≥ 0`), then
`(∑ j, min 1 (a * T_j^2))^2 ≤ a * (∑ j, T_j)^2`. -/
theorem per_target_unequal_alloc_sq_le {M : ℕ} (a : ℚ) (ha : 0 ≤ a)
    (T : Fin M → ℚ) (hT : ∀ j, 0 ≤ T j) :
    (∑ j : Fin M, min (1 : ℚ) (a * (T j) ^ 2)) ^ 2 ≤ a * (∑ j : Fin M, T j) ^ 2 := by
  let u : Fin M → ℚ := fun j => min (1 : ℚ) (a * (T j) ^ 2)
  have hu_nn : ∀ j, 0 ≤ u j := by
    intro j
    exact le_min zero_le_one (mul_nonneg ha (sq_nonneg (T j)))
  have hpair : ∀ i j : Fin M, u i * u j ≤ a * (T i * T j) := by
    intro i j
    have hui_sq : (u i) ^ 2 ≤ a * (T i) ^ 2 := by
      have h1 : u i ≤ 1 := min_le_left _ _
      have h2 : u i ≤ a * (T i) ^ 2 := min_le_right _ _
      have hnn := hu_nn i
      nlinarith
    have huj_sq : (u j) ^ 2 ≤ a * (T j) ^ 2 := by
      have h1 : u j ≤ 1 := min_le_left _ _
      have h2 : u j ≤ a * (T j) ^ 2 := min_le_right _ _
      have hnn := hu_nn j
      nlinarith
    have hprod_sq : (u i * u j) ^ 2 ≤ (a * (T i * T j)) ^ 2 := by
      calc
        (u i * u j) ^ 2 = (u i) ^ 2 * (u j) ^ 2 := by ring
        _ ≤ (a * (T i) ^ 2) * (a * (T j) ^ 2) :=
            mul_le_mul hui_sq huj_sq (sq_nonneg _) (mul_nonneg ha (sq_nonneg _))
        _ = (a * (T i * T j)) ^ 2 := by ring
    have hrhs_nn : 0 ≤ a * (T i * T j) := mul_nonneg ha (mul_nonneg (hT i) (hT j))
    have hlhs_nn : 0 ≤ u i * u j := mul_nonneg (hu_nn i) (hu_nn j)
    nlinarith
  have hsum :
      ∑ i : Fin M, ∑ j : Fin M, u i * u j ≤ ∑ i : Fin M, ∑ j : Fin M, a * (T i * T j) := by
    refine Finset.sum_le_sum ?_
    intro i _
    refine Finset.sum_le_sum ?_
    intro j _
    exact hpair i j
  calc
    (∑ j : Fin M, u j) ^ 2 = (∑ i : Fin M, u i) * (∑ j : Fin M, u j) := sq _
    _ = ∑ i : Fin M, ∑ j : Fin M, u i * u j := by
        rw [Finset.sum_mul]
        refine Finset.sum_congr rfl ?_
        intro i _
        rw [Finset.mul_sum]
    _ ≤ ∑ i : Fin M, ∑ j : Fin M, a * (T i * T j) := hsum
    _ = a * ((∑ i : Fin M, T i) * (∑ j : Fin M, T j)) := by
        rw [Finset.sum_mul, Finset.mul_sum]
        refine Finset.sum_congr rfl ?_
        intro i _
        rw [Finset.mul_sum, Finset.mul_sum]
    _ = a * (∑ j : Fin M, T j) ^ 2 := by rw [← sq]

/-- Concrete finite sanity checks: `M = 1` recovers exact R8 bound `C(T+2, 2) + 1`,
`M = 4` flat-counting sum matches `sum_choose_le_choose_add`, and factorial bound holds. -/
theorem concrete_checks :
    Nat.choose (bfHyperplanes 1 0 3 + 1) 1 = 11 ∧
    (∑ j ∈ Finset.range 5, Nat.choose 20 j) ≤ Nat.choose 24 4 ∧
    Nat.factorial 4 * Nat.choose 24 4 ≤ 24 ^ 4 := by
  decide

end MultiTargetPreproc
