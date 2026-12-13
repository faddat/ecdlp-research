import Mathlib.Data.ZMod.Basic
import Mathlib.Data.Nat.Sqrt
import Mathlib.Data.Real.Sqrt
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic

/-!
# Algebraic-Interpolation, Implicit Bivariate-Relation, and Rational Scalar-Inversion Barriers
# for General Prime-Field ECDLP (Task T-0001)

Zero-sorry Lean 4 formalization of the combinatorial, number-theoretic, Cauchy–Schwarz, and
abstract function-field degree-barrier cores for Theorems 1–4 of our T-0001 submission:

1. **Part 1 (Difference Double-Counting & Pigeonhole):**
   - `sum_orderedDiffCount_eq`, `exists_orderedDiffCount_ge`, `orderedDiffCount_full_one`
   - `sum_cyclicDiffCount_eq`, `exists_cyclicDiffCount_ge`
2. **Part 2 (Hasse Non-Constancy, Scalar-Inversion Divisibility, Modular-Residue Shift Balance):**
   - `exists_distinct_mod_of_lt_two_mul`: any `S ⊆ [1, r)` of size `≥ 3` with `r < 2p` hits `≥ 2`
     distinct residues mod `p` (uniformly covering `r < p`, `r = p`, and `r > p`).
   - `sq_dvd_two_mul_sq_iff`: `t^2 ∣ 2 * s^2 ↔ t ∣ s` (exact algebraic obstruction to `F ∘ [t] = x ∘ [s]`).
   - `mod_residue_shift_one_count`, `mod_residue_shift_m_count`, `mod_residue_shift_max_ge`:
     exact hit counts at `s = 1` and `s = m`, yielding `max (r - 1 - m) ((r - 2) - (r - 1) / m) ≥ r - 2 - Nat.sqrt (r - 1)`
     uniformly for all `2 ≤ m ≤ r - 1`.
3. **Part 3 (Bivariate Implicit-Relation Factor Aggregation via Cauchy–Schwarz):**
   - `bivariate_factor_bound_aux`, `bivariate_cauchy_schwarz_sum`, `bivariate_total_barrier`
   - `bivariate_full_subgroup_tradeoff`, `bivariate_max_deg_lower_bound`
     (matching the `k = D = Θ(√r)` linear-algebra / BSGS upper bound).
4. **Part 4 (Abstract Function-Field Degree Barriers):**
   - Explicit `ShiftDegreeHypothesis` / `ScalarInversionHypothesis` structures packaging only the
     standard Bézout zero-counting inequality and `⟨P⟩`-orbit polar-degree divisibility, deriving
     Theorems 1–4 cleanly.
-/

open scoped BigOperators

namespace AlgebraicInterpolationBarrier

/-! ## Part 1: Ordered and Cyclic Difference Double-Counting -/

/-- Number of ordered pairs `(n, n + s)` in `S × S` with positive integer step `s`. -/
def orderedDiffCount (S : Finset ℕ) (s : ℕ) : ℕ :=
  (S.filter (fun n => n + s ∈ S)).card

/-- Number of cyclic shifted pairs `(n, n + s)` in `S × S` over `ZMod r`. -/
def cyclicDiffCount {r : ℕ} [NeZero r] (S : Finset (ZMod r)) (s : ZMod r) : ℕ :=
  (S.filter (fun n => n + s ∈ S)).card

/-- Helper: partitioning a finset by a decidable predicate adds the two cardinalities. -/
private lemma card_filter_add_not {α : Type*} [DecidableEq α] (s : Finset α)
    (p : α → Prop) [DecidablePred p] :
    (s.filter p).card + (s.filter (fun x => ¬ p x)).card = s.card := by
  rw [← Finset.card_union_of_disjoint]
  · congr 1
    ext x
    by_cases hp : p x <;> simp [hp]
  · rw [Finset.disjoint_left]
    intro x h1 h2
    exact (Finset.mem_filter.mp h2).2 (Finset.mem_filter.mp h1).2

/-- For any `S ⊆ [1, r)`, summing `orderedDiffCount S s` over `1 ≤ s < r - 1` counts all
    strictly ordered pairs `(a, b) ∈ S × S` with `a < b`. -/
theorem sum_orderedDiffCount_eq_lt_pairs {r : ℕ} {S : Finset ℕ}
    (hS : S ⊆ Finset.Ico 1 r) :
    (∑ s ∈ Finset.Ico 1 (r - 1), orderedDiffCount S s) =
      ((S ×ˢ S).filter (fun p => p.1 < p.2)).card := by
  unfold orderedDiffCount
  rw [← Finset.card_sigma]
  refine Finset.card_bij (fun (x : Σ _ : ℕ, ℕ) _ => (x.2, x.2 + x.1)) ?_ ?_ ?_
  · intro x hx
    rcases Finset.mem_sigma.mp hx with ⟨hs, ha⟩
    rcases Finset.mem_filter.mp ha with ⟨haS, hasS⟩
    have hs1 : 1 ≤ x.1 := (Finset.mem_Ico.mp hs).1
    exact Finset.mem_filter.mpr ⟨Finset.mem_product.mpr ⟨haS, hasS⟩, by omega⟩
  · intro x1 _ x2 _ hEq
    have hfst : x1.2 = x2.2 := congrArg Prod.fst hEq
    have hsnd : x1.2 + x1.1 = x2.2 + x2.1 := congrArg Prod.snd hEq
    have h1 : x1.1 = x2.1 := by omega
    cases x1; cases x2; simp_all
  · intro p hp
    rcases p with ⟨a, b⟩
    rcases Finset.mem_filter.mp hp with ⟨hpS, hlt⟩
    rcases Finset.mem_product.mp hpS with ⟨h1, h2⟩
    rcases Finset.mem_Ico.mp (hS h1) with ⟨h1_ge, h1_lt⟩
    rcases Finset.mem_Ico.mp (hS h2) with ⟨h2_ge, h2_lt⟩
    dsimp at hlt
    refine ⟨⟨b - a, a⟩, ?_, ?_⟩
    · refine Finset.mem_sigma.mpr ⟨?_, ?_⟩
      · dsimp only
        exact Finset.mem_Ico.mpr ⟨by omega, by omega⟩
      · dsimp only
        refine Finset.mem_filter.mpr ⟨h1, ?_⟩
        have hadd : a + (b - a) = b := by omega
        rw [hadd]
        exact h2
    · ext
      · rfl
      · dsimp; omega

/-- Twice the number of strictly ordered pairs `(a, b) ∈ S × S` with `a < b` equals `|S|(|S| - 1)`. -/
theorem two_mul_card_lt_pairs (S : Finset ℕ) :
    2 * ((S ×ˢ S).filter (fun p => p.1 < p.2)).card = S.card * (S.card - 1) := by
  have hdisj : Disjoint
      ((S ×ˢ S).filter (fun p => p.1 < p.2))
      ((S ×ˢ S).filter (fun p => p.2 < p.1)) := by
    rw [Finset.disjoint_left]
    intro p h1 h2
    have a1 := (Finset.mem_filter.mp h1).2
    have a2 := (Finset.mem_filter.mp h2).2
    omega
  have hunion : ((S ×ˢ S).filter (fun p => p.1 < p.2)) ∪
      ((S ×ˢ S).filter (fun p => p.2 < p.1)) =
      (S ×ˢ S).filter (fun p => p.1 ≠ p.2) := by
    ext p
    simp only [Finset.mem_union, Finset.mem_filter, Finset.mem_product]
    constructor
    · rintro (⟨h, hlt⟩ | ⟨h, hgt⟩) <;> exact ⟨h, by omega⟩
    · rintro ⟨h, hne⟩
      rcases lt_or_gt_of_ne hne with hlt | hgt
      · exact Or.inl ⟨h, hlt⟩
      · exact Or.inr ⟨h, hgt⟩
  have hswap : ((S ×ˢ S).filter (fun p => p.2 < p.1)).card =
      ((S ×ˢ S).filter (fun p => p.1 < p.2)).card := by
    refine Finset.card_bij (fun p _ => (p.2, p.1)) ?_ ?_ ?_
    · intro p hp
      rcases Finset.mem_filter.mp hp with ⟨hprod, hgt⟩
      rcases Finset.mem_product.mp hprod with ⟨h1, h2⟩
      exact Finset.mem_filter.mpr ⟨Finset.mem_product.mpr ⟨h2, h1⟩, hgt⟩
    · intro p1 _ p2 _ hEq
      have h1 : p1.2 = p2.2 := congrArg Prod.fst hEq
      have h2 : p1.1 = p2.1 := congrArg Prod.snd hEq
      exact Prod.ext h2 h1
    · intro q hq
      rcases Finset.mem_filter.mp hq with ⟨hprod, hlt⟩
      rcases Finset.mem_product.mp hprod with ⟨h1, h2⟩
      exact ⟨(q.2, q.1), Finset.mem_filter.mpr ⟨Finset.mem_product.mpr ⟨h2, h1⟩, hlt⟩, rfl⟩
  have hdiag : ((S ×ˢ S).filter (fun p => p.1 = p.2)).card = S.card := by
    refine Finset.card_bij (fun p _ => p.1) ?_ ?_ ?_
    · intro p hp
      exact (Finset.mem_product.mp (Finset.mem_filter.mp hp).1).1
    · intro p1 hp1 p2 hp2 hEq
      have e1 : p1.1 = p1.2 := (Finset.mem_filter.mp hp1).2
      have e2 : p2.1 = p2.2 := (Finset.mem_filter.mp hp2).2
      exact Prod.ext hEq (by omega)
    · intro a ha
      exact ⟨(a, a), Finset.mem_filter.mpr ⟨Finset.mem_product.mpr ⟨ha, ha⟩, rfl⟩, rfl⟩
  have hpart : ((S ×ˢ S).filter (fun p => p.1 ≠ p.2)).card +
      ((S ×ˢ S).filter (fun p => p.1 = p.2)).card = (S ×ˢ S).card := by
    have h1 := card_filter_add_not (S ×ˢ S) (fun p => p.1 = p.2)
    have h2 : (S ×ˢ S).filter (fun p => ¬ p.1 = p.2) = (S ×ˢ S).filter (fun p => p.1 ≠ p.2) := rfl
    rw [h2] at h1
    omega
  have hcard_union : ((S ×ˢ S).filter (fun p => p.1 ≠ p.2)).card =
      2 * ((S ×ˢ S).filter (fun p => p.1 < p.2)).card := by
    rw [← hunion, Finset.card_union_of_disjoint hdisj, hswap]
    omega
  rw [Finset.card_product, hdiag, hcard_union] at hpart
  cases h : S.card with
  | zero =>
    rw [h] at hpart
    linarith
  | succ k =>
    rw [h] at hpart
    have hsub : k + 1 - 1 = k := by omega
    rw [hsub]
    have hmul : (k + 1) * (k + 1) = (k + 1) * k + (k + 1) := by ring
    linarith

/-- Double-counting identity for ordered differences:
    `2 * ∑_{s=1}^{r-2} r_S^+(s) = |S| * (|S| - 1)`. -/
theorem sum_orderedDiffCount_eq {r : ℕ} {S : Finset ℕ}
    (hS : S ⊆ Finset.Ico 1 r) :
    2 * (∑ s ∈ Finset.Ico 1 (r - 1), orderedDiffCount S s) = S.card * (S.card - 1) := by
  rw [sum_orderedDiffCount_eq_lt_pairs hS, two_mul_card_lt_pairs]

/-- Pigeonhole theorem for ordered differences: for `r ≥ 3` and `S ⊆ [1, r)`,
    there exists `s ∈ [1, r - 1)` with `|S|(|S| - 1) ≤ 2(r - 2) * r_S^+(s)`. -/
theorem exists_orderedDiffCount_ge {r : ℕ} (hr : 3 ≤ r) {S : Finset ℕ}
    (hS : S ⊆ Finset.Ico 1 r) :
    ∃ s ∈ Finset.Ico 1 (r - 1), S.card * (S.card - 1) ≤ 2 * (r - 2) * orderedDiffCount S s := by
  have hne : (Finset.Ico 1 (r - 1)).Nonempty := ⟨1, Finset.mem_Ico.mpr ⟨le_rfl, by omega⟩⟩
  obtain ⟨s, hs, hmax⟩ := Finset.exists_max_image (Finset.Ico 1 (r - 1)) (orderedDiffCount S) hne
  refine ⟨s, hs, ?_⟩
  have hsum : (∑ t ∈ Finset.Ico 1 (r - 1), orderedDiffCount S t) ≤
      (Finset.Ico 1 (r - 1)).card * orderedDiffCount S s := by
    calc (∑ t ∈ Finset.Ico 1 (r - 1), orderedDiffCount S t)
        ≤ ∑ _t ∈ Finset.Ico 1 (r - 1), orderedDiffCount S s :=
          Finset.sum_le_sum fun t ht => hmax t ht
      _ = (Finset.Ico 1 (r - 1)).card * orderedDiffCount S s := by simp
  have hcard : (Finset.Ico 1 (r - 1)).card = r - 2 := by
    rw [Nat.card_Ico]; omega
  rw [hcard] at hsum
  have heq := sum_orderedDiffCount_eq hS
  nlinarith

/-- On the full punctured subgroup `Finset.Ico 1 r`, step `s = 1` hits exactly `r - 2` pairs. -/
theorem orderedDiffCount_full_one {r : ℕ} (hr : 3 ≤ r) :
    orderedDiffCount (Finset.Ico 1 r) 1 = r - 2 := by
  unfold orderedDiffCount
  have hfilt : (Finset.Ico 1 r).filter (fun n => n + 1 ∈ Finset.Ico 1 r) =
      Finset.Ico 1 (r - 1) := by
    ext n
    simp only [Finset.mem_filter, Finset.mem_Ico]
    omega
  rw [hfilt, Nat.card_Ico]
  omega

/-- Double-counting identity for cyclic differences in `ZMod r`:
    `∑_{s ≠ 0} r_S(s) = |S| * (|S| - 1)`. -/
theorem sum_cyclicDiffCount_eq {r : ℕ} [NeZero r] (S : Finset (ZMod r)) :
    (∑ s ∈ Finset.univ.erase (0 : ZMod r), cyclicDiffCount S s) = S.card * (S.card - 1) := by
  unfold cyclicDiffCount
  rw [← Finset.card_sigma]
  have hbij : ((Finset.univ.erase (0 : ZMod r)).sigma (fun s => S.filter (fun n => n + s ∈ S))).card =
      ((S ×ˢ S).filter (fun p => p.1 ≠ p.2)).card := by
    refine Finset.card_bij (fun x _ => (x.2, x.2 + x.1)) ?_ ?_ ?_
    · intro x hx
      rcases Finset.mem_sigma.mp hx with ⟨hs, ha⟩
      have hs0 : x.1 ≠ 0 := (Finset.mem_erase.mp hs).1
      rcases Finset.mem_filter.mp ha with ⟨haS, hasS⟩
      refine Finset.mem_filter.mpr ⟨Finset.mem_product.mpr ⟨haS, hasS⟩, ?_⟩
      intro heq
      have : x.1 = 0 := by
        have h' : x.2 + 0 = x.2 + x.1 := by simpa using heq
        exact (add_left_cancel h').symm
      exact hs0 this
    · intro x1 _ x2 _ hEq
      have hfst : x1.2 = x2.2 := congrArg Prod.fst hEq
      have hsnd : x1.2 + x1.1 = x2.2 + x2.1 := congrArg Prod.snd hEq
      have h1 : x1.1 = x2.1 := add_left_cancel (hfst ▸ hsnd)
      cases x1; cases x2; simp_all
    · intro p hp
      rcases Finset.mem_filter.mp hp with ⟨hpS, hne⟩
      rcases Finset.mem_product.mp hpS with ⟨h1, h2⟩
      refine ⟨⟨p.2 - p.1, p.1⟩, ?_, ?_⟩
      · refine Finset.mem_sigma.mpr ⟨Finset.mem_erase.mpr ⟨sub_ne_zero.mpr (Ne.symm hne), Finset.mem_univ _⟩, ?_⟩
        refine Finset.mem_filter.mpr ⟨h1, ?_⟩
        simpa [add_sub_cancel] using h2
      · ext
        · rfl
        · dsimp; exact add_sub_cancel p.1 p.2
  rw [hbij]
  have hdiag : ((S ×ˢ S).filter (fun p => p.1 = p.2)).card = S.card := by
    refine Finset.card_bij (fun p _ => p.1) ?_ ?_ ?_
    · intro p hp
      exact (Finset.mem_product.mp (Finset.mem_filter.mp hp).1).1
    · intro p1 hp1 p2 hp2 hEq
      have e1 : p1.1 = p1.2 := (Finset.mem_filter.mp hp1).2
      have e2 : p2.1 = p2.2 := (Finset.mem_filter.mp hp2).2
      exact Prod.ext hEq (e1.symm.trans (hEq.trans e2))
    · intro a ha
      exact ⟨(a, a), Finset.mem_filter.mpr ⟨Finset.mem_product.mpr ⟨ha, ha⟩, rfl⟩, rfl⟩
  have hpart : ((S ×ˢ S).filter (fun p => p.1 ≠ p.2)).card +
      ((S ×ˢ S).filter (fun p => p.1 = p.2)).card = (S ×ˢ S).card := by
    have h1 := card_filter_add_not (S ×ˢ S) (fun p => p.1 = p.2)
    have h2 : (S ×ˢ S).filter (fun p => ¬ p.1 = p.2) = (S ×ˢ S).filter (fun p => p.1 ≠ p.2) := rfl
    rw [h2] at h1
    omega
  rw [Finset.card_product, hdiag] at hpart
  cases h : S.card with
  | zero =>
    rw [h] at hpart
    linarith
  | succ k =>
    rw [h] at hpart
    have hsub : k + 1 - 1 = k := by omega
    rw [hsub]
    have hmul : (k + 1) * (k + 1) = (k + 1) * k + (k + 1) := by ring
    linarith

/-- Pigeonhole theorem for cyclic differences in `ZMod r`: for `r ≥ 2`, there exists `s ≠ 0`
    with `|S|(|S| - 1) ≤ (r - 1) * r_S(s)`. -/
theorem exists_cyclicDiffCount_ge {r : ℕ} [NeZero r] (hr : 2 ≤ r) (S : Finset (ZMod r)) :
    ∃ s : ZMod r, s ≠ 0 ∧ S.card * (S.card - 1) ≤ (r - 1) * cyclicDiffCount S s := by
  have hcard_erase : (Finset.univ.erase (0 : ZMod r)).card = r - 1 := by
    rw [Finset.card_erase_of_mem (Finset.mem_univ _), Finset.card_univ, ZMod.card]
  have hne : (Finset.univ.erase (0 : ZMod r)).Nonempty :=
    Finset.card_pos.mp (by omega)
  obtain ⟨s, hs, hmax⟩ := Finset.exists_max_image (Finset.univ.erase (0 : ZMod r))
    (cyclicDiffCount S) hne
  refine ⟨s, (Finset.mem_erase.mp hs).1, ?_⟩
  have hsum : (∑ t ∈ Finset.univ.erase (0 : ZMod r), cyclicDiffCount S t) ≤
      (Finset.univ.erase (0 : ZMod r)).card * cyclicDiffCount S s := by
    calc (∑ t ∈ Finset.univ.erase (0 : ZMod r), cyclicDiffCount S t)
        ≤ ∑ _t ∈ Finset.univ.erase (0 : ZMod r), cyclicDiffCount S s :=
          Finset.sum_le_sum fun t ht => hmax t ht
      _ = (Finset.univ.erase (0 : ZMod r)).card * cyclicDiffCount S s := by simp
  rw [hcard_erase, sum_cyclicDiffCount_eq] at hsum
  exact hsum

/-! ## Part 2: Hasse Non-Constancy, Scalar-Inversion Divisibility, and Modular-Residue Balance -/

/-- Hasse non-constancy lemma: whenever `r < 2 * p` (true for every prime-field elliptic curve
    with `p > 3` by Hasse's bound) and `S ⊆ [1, r)` has size `≥ 3`, `S` contains two elements
    with distinct residues mod `p`. -/
theorem exists_distinct_mod_of_lt_two_mul {p r : ℕ} (hp : 1 ≤ p) (hrp : r < 2 * p)
    {S : Finset ℕ} (hS : S ⊆ Finset.Ico 1 r) (hM : 3 ≤ S.card) :
    ∃ a ∈ S, ∃ b ∈ S, a % p ≠ b % p := by
  by_contra hall
  push_neg at hall
  have hne : S.Nonempty := Finset.card_pos.mp (by omega)
  obtain ⟨a₀, ha₀⟩ := hne
  set c := a₀ % p
  have hsub : S ⊆ {c, c + p} := by
    intro x hx
    have hxb := Finset.mem_Ico.mp (hS hx)
    have hmod : x % p = c := hall x hx a₀ ha₀
    have hq_lt : x / p < 2 :=
      (Nat.div_lt_iff_lt_mul (by omega : 0 < p)).mpr (lt_of_lt_of_le hxb.2 (le_of_lt hrp))
    have hdiv : p * (x / p) + x % p = x := Nat.div_add_mod x p
    rcases Nat.eq_zero_or_pos (x / p) with hq0 | hqpos
    · rw [hq0, mul_zero, zero_add, hmod] at hdiv
      simp [← hdiv]
    · have hq1 : x / p = 1 := le_antisymm (Nat.lt_succ_iff.mp hq_lt) hqpos
      rw [hq1, mul_one, hmod] at hdiv
      have : x = c + p := by linarith
      simp [this]
  have hle : S.card ≤ ({c, c + p} : Finset ℕ).card := Finset.card_le_card hsub
  have hle2 : ({c, c + p} : Finset ℕ).card ≤ 2 := Finset.card_le_two
  omega

/-- Exact divisibility obstruction for Theorem 3 (rational scalar-inversion barrier):
    for any `t ≥ 1` and `s : ℕ`, `t^2 ∣ 2 * s^2 ↔ t ∣ s`. -/
theorem sq_dvd_two_mul_sq_iff {t s : ℕ} (ht : 1 ≤ t) :
    t ^ 2 ∣ 2 * s ^ 2 ↔ t ∣ s := by
  constructor
  · intro h
    by_contra hndvd
    -- Let g = Nat.gcd t s; write t = g * t', s = g * s' with gcd t' s' = 1 and t' ≥ 2.
    set g := Nat.gcd t s
    have hg_pos : 0 < g := Nat.gcd_pos_of_pos_left s (by omega)
    set t' := t / g
    set s' := s / g
    have ht_eq : t = g * t' := (Nat.mul_div_cancel' (Nat.gcd_dvd_left t s)).symm
    have hs_eq : s = g * s' := (Nat.mul_div_cancel' (Nat.gcd_dvd_right t s)).symm
    have hcop : Nat.Coprime t' s' := Nat.coprime_div_gcd_div_gcd hg_pos
    have ht'_ge2 : 2 ≤ t' := by
      by_contra hlt
      have ht'1 : t' = 1 := by
        have : 0 < t' := by
          rcases Nat.eq_zero_or_pos t' with h0 | hp
          · rw [h0, mul_zero] at ht_eq; omega
          · exact hp
        omega
      have ht_g : t = g := by rw [ht_eq, ht'1, mul_one]
      exact hndvd (ht_g ▸ Nat.gcd_dvd_right t s)
    have hdiv' : t' ^ 2 ∣ 2 * s' ^ 2 := by
      rcases h with ⟨k, hk⟩
      refine ⟨k, ?_⟩
      have h1 : g ^ 2 * (2 * s' ^ 2) = g ^ 2 * (t' ^ 2 * k) := by
        have : 2 * s ^ 2 = g ^ 2 * (2 * s' ^ 2) := by rw [hs_eq]; ring
        have : t ^ 2 * k = g ^ 2 * (t' ^ 2 * k) := by rw [ht_eq]; ring
        linarith
      exact mul_left_cancel₀ (pow_ne_zero 2 (ne_of_gt hg_pos)) h1
    have hcop_sq : Nat.Coprime (t' ^ 2) (s' ^ 2) := (hcop.pow_left 2).pow_right 2
    have hdiv2 : t' ^ 2 ∣ 2 := hcop_sq.dvd_of_dvd_mul_right hdiv'
    have hle2 : t' ^ 2 ≤ 2 := Nat.le_of_dvd (by norm_num) hdiv2
    nlinarith
  · rintro ⟨k, rfl⟩
    exact ⟨2 * k ^ 2, by ring⟩

/-- Exact hit count at shift `s = m` for `n ↦ n % m` on `[1, r)`: equals `r - 1 - m`. -/
theorem mod_residue_shift_m_count {r m : ℕ} (hm1 : 1 ≤ m) (hmr : m ≤ r - 1) :
    ((Finset.Ico 1 r).filter (fun n => n + m < r ∧ (n + m) % m = n % m)).card = r - 1 - m := by
  have hfilt : (Finset.Ico 1 r).filter (fun n => n + m < r ∧ (n + m) % m = n % m) =
      Finset.Ico 1 (r - m) := by
    ext n
    simp only [Finset.mem_filter, Finset.mem_Ico]
    constructor
    · rintro ⟨⟨h1, _⟩, hlt, _⟩; omega
    · rintro ⟨h1, hlt⟩
      refine ⟨⟨h1, by omega⟩, by omega, ?_⟩
      exact Nat.add_mod_right n m
  rw [hfilt, Nat.card_Ico]
  omega

/-- Exact count of wrap-around positions `n ∈ [1, r - 1)` with `n % m = m - 1`: equals `(r - 1) / m`. -/
theorem mod_residue_wrap_count {r m : ℕ} (hr : 2 ≤ r) (hm : 2 ≤ m) :
    ((Finset.Ico 1 (r - 1)).filter (fun n => n % m = m - 1)).card = (r - 1) / m := by
  have hbij : ((Finset.Ico 1 (r - 1)).filter (fun n => n % m = m - 1)).card =
      (Finset.Ico 1 ((r - 1) / m + 1)).card := by
    refine Finset.card_bij (fun n _ => (n + 1) / m) ?_ ?_ ?_
    · intro n hn
      rcases Finset.mem_filter.mp hn with ⟨hIco, hmod⟩
      rcases Finset.mem_Ico.mp hIco with ⟨h1, hlt⟩
      have hdiv : m * (n / m) + n % m = n := Nat.div_add_mod n m
      rw [hmod] at hdiv
      have hmul : m * (n / m + 1) = n + 1 := by
        have hstep : m * (n / m + 1) = m * (n / m) + m := by ring
        omega
      have hq : (n + 1) / m = n / m + 1 := by
        rw [← hmul, Nat.mul_div_cancel_left _ (by omega)]
      rw [hq]
      refine Finset.mem_Ico.mpr ⟨Nat.succ_pos _, ?_⟩
      have hle : (n / m + 1) * m ≤ r - 1 := by nlinarith
      have hqle : n / m + 1 ≤ (r - 1) / m := (Nat.le_div_iff_mul_le (by omega)).mpr hle
      exact Nat.lt_succ_of_le hqle
    · intro n1 hn1 n2 hn2 hEq
      rcases Finset.mem_filter.mp hn1 with ⟨_, hmod1⟩
      rcases Finset.mem_filter.mp hn2 with ⟨_, hmod2⟩
      have hdiv1 : m * (n1 / m) + n1 % m = n1 := Nat.div_add_mod n1 m
      have hdiv2 : m * (n2 / m) + n2 % m = n2 := Nat.div_add_mod n2 m
      rw [hmod1] at hdiv1
      rw [hmod2] at hdiv2
      have hm1 : m * (n1 / m + 1) = n1 + 1 := by
        have hstep : m * (n1 / m + 1) = m * (n1 / m) + m := by ring
        omega
      have hm2 : m * (n2 / m + 1) = n2 + 1 := by
        have hstep : m * (n2 / m + 1) = m * (n2 / m) + m := by ring
        omega
      have hq1 : (n1 + 1) / m = n1 / m + 1 := by
        rw [← hm1, Nat.mul_div_cancel_left _ (by omega)]
      have hq2 : (n2 + 1) / m = n2 / m + 1 := by
        rw [← hm2, Nat.mul_div_cancel_left _ (by omega)]
      rw [hq1, hq2] at hEq
      have hqeq : n1 / m = n2 / m := by omega
      rw [hqeq] at hdiv1
      omega
    · intro k hk
      rcases Finset.mem_Ico.mp hk with ⟨hk1, hklt⟩
      have hkle : k ≤ (r - 1) / m := by omega
      have hkm : k * m ≤ r - 1 := (Nat.le_div_iff_mul_le (by omega)).mp hkle
      have hkm2 : 2 ≤ k * m := by nlinarith
      refine ⟨k * m - 1, ?_, ?_⟩
      · refine Finset.mem_filter.mpr ⟨Finset.mem_Ico.mpr ⟨by omega, by omega⟩, ?_⟩
        have hrew : k * m - 1 = (k - 1) * m + (m - 1) := by
          have : k * m = (k - 1) * m + m := by
            have hk' : k = (k - 1) + 1 := by omega
            conv_lhs => rw [hk']
            ring
          omega
        rw [hrew, Nat.mul_add_mod_self_right, Nat.mod_eq_of_lt (by omega)]
      · have hadd : k * m - 1 + 1 = k * m := by omega
        rw [hadd, Nat.mul_div_cancel _ (by omega)]
  rw [hbij, Nat.card_Ico]
  simp

/-- Exact hit count at shift `s = 1` for `n ↦ n % m` on `[1, r)`:
    `((n + 1) % m = n % m + 1)` holds for exactly `(r - 2) - (r - 1) / m` indices `n ∈ [1, r - 1)`. -/
theorem mod_residue_shift_one_count {r m : ℕ} (hr : 2 ≤ r) (hm : 2 ≤ m) :
    ((Finset.Ico 1 (r - 1)).filter (fun n => (n + 1) % m = n % m + 1)).card =
      (r - 2) - (r - 1) / m := by
  have hfilt : (Finset.Ico 1 (r - 1)).filter (fun n => (n + 1) % m = n % m + 1) =
      (Finset.Ico 1 (r - 1)).filter (fun n => ¬ n % m = m - 1) := by
    ext n
    simp only [Finset.mem_filter]
    constructor
    · rintro ⟨hIco, hstep⟩
      refine ⟨hIco, fun hwrap => ?_⟩
      have hlt : n % m < m := Nat.mod_lt n (by omega)
      have hmod1 : (n + 1) % m = 0 := by
        rw [Nat.add_mod, hwrap]
        have : m - 1 + 1 % m = m := by
          rw [Nat.mod_eq_of_lt (by omega)]
          omega
        rw [this, Nat.mod_self]
      omega
    · rintro ⟨hIco, hnowrap⟩
      refine ⟨hIco, ?_⟩
      have hlt : n % m < m := Nat.mod_lt n (by omega)
      have hlt' : n % m + 1 < m := by omega
      rw [Nat.add_mod, Nat.mod_eq_of_lt (by omega : 1 < m), Nat.mod_eq_of_lt hlt']
  rw [hfilt]
  have hpart := card_filter_add_not (Finset.Ico 1 (r - 1)) (fun n => n % m = m - 1)
  rw [mod_residue_wrap_count hr hm, Nat.card_Ico] at hpart
  omega

/-- Uniform shift-balance lower bound across ALL moduli `2 ≤ m ≤ r - 1`:
    `max (r - 1 - m) ((r - 2) - (r - 1) / m) ≥ r - 2 - Nat.sqrt (r - 1)`. -/
theorem mod_residue_shift_max_ge {r m : ℕ} (hr : 5 ≤ r) (hm2 : 2 ≤ m) (_hmr : m ≤ r - 1) :
    r - 2 - Nat.sqrt (r - 1) ≤ max (r - 1 - m) ((r - 2) - (r - 1) / m) := by
  by_cases hle : m ≤ Nat.sqrt (r - 1)
  · exact le_trans (by omega) (le_max_left _ _)
  · push_neg at hle
    have hsq : r - 1 < (Nat.sqrt (r - 1) + 1) * (Nat.sqrt (r - 1) + 1) := Nat.lt_succ_sqrt (r - 1)
    have hdiv_le : (r - 1) / m ≤ Nat.sqrt (r - 1) := by
      by_contra hgt
      push_neg at hgt
      have h1 : (Nat.sqrt (r - 1) + 1) * m ≤ r - 1 :=
        (Nat.le_div_iff_mul_le (by omega)).mp (by omega)
      have h2 : (Nat.sqrt (r - 1) + 1) * (Nat.sqrt (r - 1) + 1) ≤ (Nat.sqrt (r - 1) + 1) * m :=
        Nat.mul_le_mul_left _ (by omega)
      omega
    exact le_trans (by omega) (le_max_right _ _)

/-! ## Part 3: Bivariate Implicit-Relation Factor Aggregation via Cauchy–Schwarz -/

/-- Elementary real bound: for `M ≥ 0` and `A ≥ 0`, `M * (M - 1) ≤ A → M ≤ √A + 1`. -/
lemma bivariate_factor_bound_aux {M A : ℝ} (hM : 0 ≤ M) (hA : 0 ≤ A)
    (h : M * (M - 1) ≤ A) : M ≤ Real.sqrt A + 1 := by
  by_contra hgt
  push_neg at hgt
  have hsq_nn : 0 ≤ Real.sqrt A := Real.sqrt_nonneg A
  have h1 : Real.sqrt A < M - 1 := by linarith
  have h2 : Real.sqrt A < M := by linarith
  have hmul : Real.sqrt A * Real.sqrt A < M * (M - 1) := by nlinarith
  rw [Real.mul_self_sqrt hA] at hmul
  linarith

/-- Discrete Cauchy–Schwarz for nonnegative reals in sqrt form:
    `∑ i ∈ s, √(a i * b i) ≤ √((∑ i ∈ s, a i) * (∑ i ∈ s, b i))`. -/
lemma sum_sqrt_mul_le {ι : Type*} (s : Finset ι) (a b : ι → ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hb : ∀ i ∈ s, 0 ≤ b i) :
    (∑ i ∈ s, Real.sqrt (a i * b i)) ≤
      Real.sqrt ((∑ i ∈ s, a i) * (∑ i ∈ s, b i)) := by
  have hcs := Finset.sum_mul_sq_le_sq_mul_sq s (fun i => Real.sqrt (a i)) (fun i => Real.sqrt (b i))
  have hlhs : (∑ i ∈ s, Real.sqrt (a i) * Real.sqrt (b i)) = ∑ i ∈ s, Real.sqrt (a i * b i) := by
    refine Finset.sum_congr rfl fun i hi => (Real.sqrt_mul (ha i hi) (b i)).symm
  have hrhs1 : (∑ i ∈ s, Real.sqrt (a i) ^ 2) = ∑ i ∈ s, a i := by
    refine Finset.sum_congr rfl fun i hi => Real.sq_sqrt (ha i hi)
  have hrhs2 : (∑ i ∈ s, Real.sqrt (b i) ^ 2) = ∑ i ∈ s, b i := by
    refine Finset.sum_congr rfl fun i hi => Real.sq_sqrt (hb i hi)
  rw [hlhs, hrhs1, hrhs2] at hcs
  have hnn : 0 ≤ ∑ i ∈ s, Real.sqrt (a i * b i) :=
    Finset.sum_nonneg fun i _ => Real.sqrt_nonneg _
  calc (∑ i ∈ s, Real.sqrt (a i * b i))
      = Real.sqrt ((∑ i ∈ s, Real.sqrt (a i * b i)) ^ 2) := (Real.sqrt_sq hnn).symm
    _ ≤ Real.sqrt ((∑ i ∈ s, a i) * (∑ i ∈ s, b i)) := Real.sqrt_le_sqrt hcs

/-- Theorem 2 Core (Bivariate Factor Aggregation):
    Suppose a monic factorization `∏_{i ∈ I} H_i` of `H(Q, T) ∈ L(D·O)[T]` has `T`-degrees `k_i ≥ 1`
    with `∑ k_i ≤ k`, polar degrees `D_i` with `∑ D_i ≤ D`, and vanishing counts `M_i` where each
    factor is either constant in `Q` (`M_i ≤ 2 k_i`) or non-constant (`M_i(M_i - 1) ≤ 4(r-2) k_i D_i`).
    Then `∑ M_i ≤ 2 k + 2 √((r - 2) k D)`. -/
theorem bivariate_cauchy_schwarz_sum {ι : Type*} (I : Finset ι)
    (r k D : ℕ) (hr : 3 ≤ r)
    (ki Di Mi : ι → ℕ)
    (hk_pos : ∀ i ∈ I, 1 ≤ ki i)
    (hk_sum : (∑ i ∈ I, ki i) ≤ k)
    (hD_sum : (∑ i ∈ I, Di i) ≤ D)
    (hfactor : ∀ i ∈ I,
      ((Mi i : ℝ) ≤ 2 * (ki i : ℝ)) ∨
      ((Mi i : ℝ) * ((Mi i : ℝ) - 1) ≤ 4 * ((r - 2 : ℕ) : ℝ) * (ki i : ℝ) * (Di i : ℝ))) :
    (∑ i ∈ I, (Mi i : ℝ)) ≤
      2 * (k : ℝ) + 2 * Real.sqrt (((r - 2 : ℕ) : ℝ) * (k : ℝ) * (D : ℝ)) := by
  have hr2_nn : (0 : ℝ) ≤ ((r - 2 : ℕ) : ℝ) := Nat.cast_nonneg _
  have hterm : ∀ i ∈ I,
      (Mi i : ℝ) ≤ 2 * (ki i : ℝ) + 2 * Real.sqrt (((r - 2 : ℕ) : ℝ) * ((ki i : ℝ) * (Di i : ℝ))) := by
    intro i hi
    rcases hfactor i hi with hconst | hnonconst
    · have hsqrt_nn : 0 ≤ Real.sqrt (((r - 2 : ℕ) : ℝ) * ((ki i : ℝ) * (Di i : ℝ))) :=
        Real.sqrt_nonneg _
      linarith
    · have hA_nn : 0 ≤ 4 * ((r - 2 : ℕ) : ℝ) * (ki i : ℝ) * (Di i : ℝ) := by positivity
      have hb := bivariate_factor_bound_aux (Nat.cast_nonneg (Mi i)) hA_nn hnonconst
      have hsqrt_eq : Real.sqrt (4 * ((r - 2 : ℕ) : ℝ) * (ki i : ℝ) * (Di i : ℝ)) =
          2 * Real.sqrt (((r - 2 : ℕ) : ℝ) * ((ki i : ℝ) * (Di i : ℝ))) := by
        rw [show 4 * ((r - 2 : ℕ) : ℝ) * (ki i : ℝ) * (Di i : ℝ) =
            (2 ^ 2) * (((r - 2 : ℕ) : ℝ) * ((ki i : ℝ) * (Di i : ℝ))) by ring]
        rw [Real.sqrt_mul (by norm_num : (0 : ℝ) ≤ 2 ^ 2), Real.sqrt_sq (by norm_num : (0 : ℝ) ≤ 2)]
      have hki1 : (1 : ℝ) ≤ (ki i : ℝ) := by exact_mod_cast hk_pos i hi
      rw [hsqrt_eq] at hb
      linarith
  have hsum1 : (∑ i ∈ I, (Mi i : ℝ)) ≤
      2 * (∑ i ∈ I, (ki i : ℝ)) +
        2 * Real.sqrt ((r - 2 : ℕ) : ℝ) * ∑ i ∈ I, Real.sqrt ((ki i : ℝ) * (Di i : ℝ)) := by
    calc (∑ i ∈ I, (Mi i : ℝ))
        ≤ ∑ i ∈ I, (2 * (ki i : ℝ) +
            2 * Real.sqrt (((r - 2 : ℕ) : ℝ) * ((ki i : ℝ) * (Di i : ℝ)))) :=
          Finset.sum_le_sum hterm
      _ = (∑ i ∈ I, 2 * (ki i : ℝ)) +
            ∑ i ∈ I, 2 * Real.sqrt (((r - 2 : ℕ) : ℝ) * ((ki i : ℝ) * (Di i : ℝ))) :=
          Finset.sum_add_distrib
      _ = 2 * (∑ i ∈ I, (ki i : ℝ)) +
            2 * Real.sqrt ((r - 2 : ℕ) : ℝ) * ∑ i ∈ I, Real.sqrt ((ki i : ℝ) * (Di i : ℝ)) := by
          congr 1
          · rw [Finset.mul_sum]
          · rw [Finset.mul_sum]
            refine Finset.sum_congr rfl fun i _ => ?_
            rw [Real.sqrt_mul hr2_nn, mul_assoc]
  have hcs := sum_sqrt_mul_le I (fun i => (ki i : ℝ)) (fun i => (Di i : ℝ))
    (fun i _ => Nat.cast_nonneg _) (fun i _ => Nat.cast_nonneg _)
  have hk_le : (∑ i ∈ I, (ki i : ℝ)) ≤ (k : ℝ) := by exact_mod_cast hk_sum
  have hD_le : (∑ i ∈ I, (Di i : ℝ)) ≤ (D : ℝ) := by exact_mod_cast hD_sum
  have hprod_le : (∑ i ∈ I, (ki i : ℝ)) * (∑ i ∈ I, (Di i : ℝ)) ≤ (k : ℝ) * (D : ℝ) :=
    mul_le_mul hk_le hD_le (Finset.sum_nonneg fun _ _ => Nat.cast_nonneg _) (Nat.cast_nonneg k)
  have hsqrt_le : Real.sqrt ((∑ i ∈ I, (ki i : ℝ)) * (∑ i ∈ I, (Di i : ℝ))) ≤
      Real.sqrt ((k : ℝ) * (D : ℝ)) := Real.sqrt_le_sqrt hprod_le
  have hcomb : Real.sqrt ((r - 2 : ℕ) : ℝ) * Real.sqrt ((k : ℝ) * (D : ℝ)) =
      Real.sqrt (((r - 2 : ℕ) : ℝ) * (k : ℝ) * (D : ℝ)) := by
    rw [← Real.sqrt_mul hr2_nn, mul_assoc]
  have h2r_nn : 0 ≤ 2 * Real.sqrt ((r - 2 : ℕ) : ℝ) := by positivity
  have hpart2 : 2 * Real.sqrt ((r - 2 : ℕ) : ℝ) * ∑ i ∈ I, Real.sqrt ((ki i : ℝ) * (Di i : ℝ)) ≤
      2 * Real.sqrt (((r - 2 : ℕ) : ℝ) * (k : ℝ) * (D : ℝ)) := by
    calc 2 * Real.sqrt ((r - 2 : ℕ) : ℝ) * ∑ i ∈ I, Real.sqrt ((ki i : ℝ) * (Di i : ℝ))
        ≤ 2 * Real.sqrt ((r - 2 : ℕ) : ℝ) * Real.sqrt ((k : ℝ) * (D : ℝ)) :=
          mul_le_mul_of_nonneg_left (le_trans hcs hsqrt_le) h2r_nn
      _ = 2 * (Real.sqrt ((r - 2 : ℕ) : ℝ) * Real.sqrt ((k : ℝ) * (D : ℝ))) := by ring
      _ = 2 * Real.sqrt (((r - 2 : ℕ) : ℝ) * (k : ℝ) * (D : ℝ)) := by rw [hcomb]
  linarith

/-- Full Theorem 2 Barrier Inequality:
    if `M - D ≤ ∑ M_i`, then `M ≤ D + 2k + 2 √((r - 2) k D)`. -/
theorem bivariate_total_barrier {ι : Type*} (I : Finset ι)
    (r k D M : ℕ) (hr : 3 ≤ r)
    (ki Di Mi : ι → ℕ)
    (hk_pos : ∀ i ∈ I, 1 ≤ ki i)
    (hk_sum : (∑ i ∈ I, ki i) ≤ k)
    (hD_sum : (∑ i ∈ I, Di i) ≤ D)
    (hcover : (M : ℝ) - (D : ℝ) ≤ ∑ i ∈ I, (Mi i : ℝ))
    (hfactor : ∀ i ∈ I,
      ((Mi i : ℝ) ≤ 2 * (ki i : ℝ)) ∨
      ((Mi i : ℝ) * ((Mi i : ℝ) - 1) ≤ 4 * ((r - 2 : ℕ) : ℝ) * (ki i : ℝ) * (Di i : ℝ))) :
    (M : ℝ) ≤ (D : ℝ) + 2 * (k : ℝ) + 2 * Real.sqrt (((r - 2 : ℕ) : ℝ) * (k : ℝ) * (D : ℝ)) := by
  have h := bivariate_cauchy_schwarz_sum I r k D hr ki Di Mi hk_pos hk_sum hD_sum hfactor
  linarith

/-- Quantitative `(k, D)` tradeoff on the full punctured subgroup `M = r - 1`:
    either `D + 2k ≥ (r - 1) / 2` OR `k * D ≥ (r - 1)^2 / (16 * (r - 2))`. -/
theorem bivariate_full_subgroup_tradeoff {r k D : ℕ} (hr : 5 ≤ r)
    (h : ((r - 1 : ℕ) : ℝ) ≤ (D : ℝ) + 2 * (k : ℝ) +
      2 * Real.sqrt (((r - 2 : ℕ) : ℝ) * (k : ℝ) * (D : ℝ))) :
    ((r - 1 : ℕ) : ℝ) / 2 ≤ (D : ℝ) + 2 * (k : ℝ) ∨
    ((r - 1 : ℕ) : ℝ) ^ 2 / (16 * ((r - 2 : ℕ) : ℝ)) ≤ (k : ℝ) * (D : ℝ) := by
  by_cases hlin : ((r - 1 : ℕ) : ℝ) / 2 ≤ (D : ℝ) + 2 * (k : ℝ)
  · exact Or.inl hlin
  · right
    have hr2_pos : (0 : ℝ) < ((r - 2 : ℕ) : ℝ) := Nat.cast_pos.mpr (by omega)
    have hsqrt_ge : ((r - 1 : ℕ) : ℝ) / 2 ≤
        2 * Real.sqrt (((r - 2 : ℕ) : ℝ) * (k : ℝ) * (D : ℝ)) := by linarith
    have hquarter : ((r - 1 : ℕ) : ℝ) / 4 ≤ Real.sqrt (((r - 2 : ℕ) : ℝ) * (k : ℝ) * (D : ℝ)) := by
      linarith
    have hnn1 : 0 ≤ ((r - 1 : ℕ) : ℝ) / 4 := by positivity
    have hsq : (((r - 1 : ℕ) : ℝ) / 4) ^ 2 ≤ ((r - 2 : ℕ) : ℝ) * (k : ℝ) * (D : ℝ) := by
      have hmul := mul_le_mul hquarter hquarter hnn1 (Real.sqrt_nonneg _)
      rw [Real.mul_self_sqrt (by positivity)] at hmul
      nlinarith
    rw [div_le_iff₀ (by positivity : (0 : ℝ) < 16 * ((r - 2 : ℕ) : ℝ))]
    nlinarith

/-- Symmetric degree lower bound on `max D k` for full-subgroup implicit relations:
    `(r - 1) / (3 + 2 √(r - 2)) ≤ max D k` (matching the `k = D = Θ(√r)` BSGS/nullspace upper bound). -/
theorem bivariate_max_deg_lower_bound {r k D : ℕ} (hr : 5 ≤ r)
    (h : ((r - 1 : ℕ) : ℝ) ≤ (D : ℝ) + 2 * (k : ℝ) +
      2 * Real.sqrt (((r - 2 : ℕ) : ℝ) * (k : ℝ) * (D : ℝ))) :
    ((r - 1 : ℕ) : ℝ) / (3 + 2 * Real.sqrt ((r - 2 : ℕ) : ℝ)) ≤ (max D k : ℝ) := by
  set L : ℝ := max (D : ℝ) (k : ℝ)
  have hD_le : (D : ℝ) ≤ L := le_max_left (D : ℝ) (k : ℝ)
  have hk_le : (k : ℝ) ≤ L := le_max_right (D : ℝ) (k : ℝ)
  have hL_nn : 0 ≤ L := le_trans (Nat.cast_nonneg D) hD_le
  have hr2_nn : (0 : ℝ) ≤ ((r - 2 : ℕ) : ℝ) := Nat.cast_nonneg _
  have hprod : ((r - 2 : ℕ) : ℝ) * (k : ℝ) * (D : ℝ) ≤ ((r - 2 : ℕ) : ℝ) * L ^ 2 := by
    have hkD : (k : ℝ) * (D : ℝ) ≤ L * L := mul_le_mul hk_le hD_le (Nat.cast_nonneg D) hL_nn
    nlinarith
  have hsqrt : Real.sqrt (((r - 2 : ℕ) : ℝ) * (k : ℝ) * (D : ℝ)) ≤
      Real.sqrt ((r - 2 : ℕ) : ℝ) * L := by
    calc Real.sqrt (((r - 2 : ℕ) : ℝ) * (k : ℝ) * (D : ℝ))
        ≤ Real.sqrt (((r - 2 : ℕ) : ℝ) * L ^ 2) := Real.sqrt_le_sqrt hprod
      _ = Real.sqrt ((r - 2 : ℕ) : ℝ) * Real.sqrt (L ^ 2) := Real.sqrt_mul hr2_nn _
      _ = Real.sqrt ((r - 2 : ℕ) : ℝ) * L := by rw [Real.sqrt_sq hL_nn]
  have hden_pos : 0 < 3 + 2 * Real.sqrt ((r - 2 : ℕ) : ℝ) := by positivity
  rw [div_le_iff₀ hden_pos]
  nlinarith

/-! ## Part 4: Abstract Function-Field Degree Barriers (Theorems 1, 3, 4) -/

/-- Explicit Bézout / shift-zero hypothesis for a non-constant rational function of degree `D`
    on an elliptic curve with prime-order subgroup `⟨P⟩` of order `r`:
    for any shift `s ∈ [1, r - 1)`, either the shifted difference is identically constant
    (forcing `⟨P⟩`-invariance of `div_∞(F)`, hence `r ∣ D` and `D ≥ r`), or its zero count
    at any target value is at most `2 * D`. -/
structure ShiftZeroBound (r D : ℕ) where
  hitCount : ℕ → ℕ
  shift_bound : ∀ s, 1 ≤ s → s < r → (r ≤ D ∨ hitCount s ≤ 2 * D)

/-- Theorem 1 (Abstract Subset Rational Interpolation Barrier):
    combining `ShiftZeroBound` with `exists_orderedDiffCount_ge` yields `|S|(|S| - 1) ≤ 4(r - 2) D`. -/
theorem rational_dlog_subset_barrier {r D : ℕ} (hr : 3 ≤ r) {S : Finset ℕ}
    (hS : S ⊆ Finset.Ico 1 r) (hmodel : ShiftZeroBound r D)
    (hhits : ∀ s ∈ Finset.Ico 1 (r - 1), orderedDiffCount S s ≤ hmodel.hitCount s) :
    S.card * (S.card - 1) ≤ 4 * (r - 2) * D := by
  obtain ⟨s, hs, hpig⟩ := exists_orderedDiffCount_ge hr hS
  have hs1 : 1 ≤ s := (Finset.mem_Ico.mp hs).1
  have hsr : s < r := by have := (Finset.mem_Ico.mp hs).2; omega
  have hord_le : orderedDiffCount S s ≤ r - 2 := by
    have hcard : S.card ≤ r - 1 := by
      calc S.card ≤ (Finset.Ico 1 r).card := Finset.card_le_card hS
        _ = r - 1 := by rw [Nat.card_Ico]
    unfold orderedDiffCount
    have hsub : S.filter (fun n => n + s ∈ S) ⊆ Finset.Ico 1 (r - 1) := by
      intro n hn
      rcases Finset.mem_filter.mp hn with ⟨hnS, hnsS⟩
      have h1 := Finset.mem_Ico.mp (hS hnS)
      have h2 := Finset.mem_Ico.mp (hS hnsS)
      exact Finset.mem_Ico.mpr ⟨h1.1, by omega⟩
    calc (S.filter (fun n => n + s ∈ S)).card
        ≤ (Finset.Ico 1 (r - 1)).card := Finset.card_le_card hsub
      _ = r - 2 := by rw [Nat.card_Ico]; omega
  rcases hmodel.shift_bound s hs1 hsr with hrD | h2D
  · have hle : orderedDiffCount S s ≤ 2 * D := by omega
    nlinarith
  · have hle : orderedDiffCount S s ≤ 2 * D := le_trans (hhits s hs) h2D
    nlinarith

/-- Theorem 1 Sharp Full-Subgroup Corollary: on `S = [1, r)`, `r - 2 ≤ 2 * D`
    (so `D ≥ (r - 1) / 2` for every odd prime `r ≥ 5`). -/
theorem rational_dlog_full_barrier {r D : ℕ} (hr : 5 ≤ r) (hmodel : ShiftZeroBound r D)
    (h1 : orderedDiffCount (Finset.Ico 1 r) 1 ≤ hmodel.hitCount 1) :
    r - 2 ≤ 2 * D := by
  rw [orderedDiffCount_full_one (by omega)] at h1
  rcases hmodel.shift_bound 1 le_rfl (by omega) with hrD | h2D
  · omega
  · exact le_trans h1 h2D

/-- Theorem 3 (Abstract Rational Scalar-Inversion Barrier):
    if `t ≥ 1`, `t ∤ s`, and any non-identical difference `F([t]R) - x([s]R)` has degree `≤ t^2 D + 2 s^2`
    (with identity `F ∘ [t] = x ∘ [s]` forcing `t^2 * D = 2 * s^2`), then `|S| ≤ t^2 * D + 2 * s^2`. -/
theorem rational_scalar_inversion_barrier {D s t M : ℕ} (ht : 1 ≤ t) (hndvd : ¬ t ∣ s)
    (hbezout : (t ^ 2 * D = 2 * s ^ 2) ∨ M ≤ t ^ 2 * D + 2 * s ^ 2) :
    M ≤ t ^ 2 * D + 2 * s ^ 2 := by
  rcases hbezout with heq | hle
  · exfalso
    have hdvd : t ^ 2 ∣ 2 * s ^ 2 := ⟨D, heq.symm⟩
    exact hndvd ((sq_dvd_two_mul_sq_iff ht).mp hdvd)
  · exact hle

/-- Theorem 3 Halving Corollary (`s = 1, t = 2`): `|S| ≤ 4 * D + 2`. -/
theorem rational_halving_barrier {D M : ℕ}
    (hbezout : (4 * D = 2) ∨ M ≤ 4 * D + 2) :
    M ≤ 4 * D + 2 := by
  have h := rational_scalar_inversion_barrier (D := D) (s := 1) (t := 2) (M := M)
    (by norm_num) (by decide)
  simpa using h hbezout

/-- Theorem 4(a) (Uniform Modular-Residue Barrier):
    for any odd prime `r ≥ 5` and ANY modulus `2 ≤ m ≤ r - 1`, `r - 2 - Nat.sqrt (r - 1) ≤ 2 * D`. -/
theorem rational_mod_residue_barrier {r m D : ℕ} (hr : 5 ≤ r) (hm2 : 2 ≤ m) (hmr : m ≤ r - 1)
    (hmodel : ShiftZeroBound r D)
    (h1 : (r - 2) - (r - 1) / m ≤ hmodel.hitCount 1)
    (hm : m ≤ r - 2 → r - 1 - m ≤ hmodel.hitCount m) :
    r - 2 - Nat.sqrt (r - 1) ≤ 2 * D := by
  have hbal := mod_residue_shift_max_ge hr hm2 hmr
  have hb1 : (r - 2) - (r - 1) / m ≤ 2 * D := by
    rcases hmodel.shift_bound 1 le_rfl (by omega) with hrD | h2D
    · exact le_trans (Nat.sub_le _ _) (by omega)
    · exact le_trans h1 h2D
  have hbm : r - 1 - m ≤ 2 * D := by
    by_cases hlt : m ≤ r - 2
    · rcases hmodel.shift_bound m (by omega) (by omega) with hrD | h2D
      · omega
      · exact le_trans (hm hlt) h2D
    · omega
  exact le_trans hbal (max_le hbm hb1)

/-- Theorem 4(b) (Cyclic `α^r = 1` Multiplicative-Character Barrier, including MOV `k = 1`):
    combining `ShiftZeroBound` with `exists_cyclicDiffCount_ge` yields `|S|(|S| - 1) ≤ 2(r - 1) D`. -/
theorem rational_mult_char_root_of_unity_barrier {r D : ℕ} [NeZero r] (hr : 3 ≤ r)
    (S : Finset (ZMod r))
    (hbound : ∀ s : ZMod r, s ≠ 0 → (r ≤ D ∨ cyclicDiffCount S s ≤ 2 * D)) :
    S.card * (S.card - 1) ≤ 2 * (r - 1) * D := by
  obtain ⟨s, hs0, hpig⟩ := exists_cyclicDiffCount_ge (by omega : 2 ≤ r) S
  have hcyc_le : cyclicDiffCount S s ≤ r := by
    unfold cyclicDiffCount
    calc (S.filter (fun n => n + s ∈ S)).card
        ≤ Fintype.card (ZMod r) := Finset.card_le_univ _
      _ = r := ZMod.card r
  rcases hbound s hs0 with hrD | h2D
  · have hle : cyclicDiffCount S s ≤ 2 * D := by omega
    nlinarith
  · nlinarith

end AlgebraicInterpolationBarrier
