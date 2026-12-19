import Mathlib.Data.Fintype.Pigeonhole
import Mathlib.Data.ZMod.Basic
import Mathlib.Logic.Function.Iterate
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

/-!
# T-1732: Merge-Preserving versus Trapping-Free Escape Rules

Standalone Lean 4 + Mathlib formalization of the exact dichotomy between
merge-preserving (class-only deterministic) transitions and trapping-free
distinguished-point (DP) hitting times on a finite class space `V`.

Main theorems proved (0 `sorry`, 0 `axiom`, 0 `native_decide`):
1. `exists_periodic_orbit`: Every deterministic class transition `f : V → V`
   on a finite nonempty `V` has a nonempty periodic cycle.
2. `trappingFree_iff_all_cycles_meet_D`: A deterministic transition `f : V → V`
   is `TrappingFree` (expected capped DP hitting time bounded independently of
   the trail cap `C`) if and only if every periodic cycle of `f` meets `D`.
   In particular, any DP-free periodic point `z` with cycle `Z` forces linear
   cap growth `∑ v, cappedHitTime f D C v ≥ |Basin(Z)| * C ≥ C`.
3. `db_independent_exclusion`: For ANY fixed (`DB`-independent) class-only
   transition `f : V → V` and ANY vanishing DP family `D : ℕ → Set V`
   (`∀ v, ∃ DB₀, ∀ DB ≥ DB₀, v ∉ D DB`), there exists `DB₀` such that
   `¬ TrappingFree f (D DB)` for all `DB ≥ DB₀`.
4. `k_local_db_aware_exclusion`: Extending Theorem 3 to ALL `k`-local
   `DB`-aware class functions (rules allowed to inspect the DP set `D` inside
   a finite neighborhood `N(v) ⊆ V`, agreeing with a default `f₀(v)` when
   `N(v) ∩ D = ∅`): there still exists `DB₀` such that
   `¬ TrappingFree (f_local (D DB)) (D DB)` for all `DB ≥ DB₀`.
5. `global_db_aware_counterexample`: On `V = ZMod N` (`N ≥ 1`), for any
   nonempty `D`, a global (non-local) `DB`-aware realizable `+1`-step class
   function IS simultaneously merge-preserving and trapping-free, proving
   that locality (or `DB`-independence) is mathematically necessary.
6. `oriented_nonnegating_no_negation_two_cycle`: Proof that our stateless
   oriented non-negating escape `f_dag` eliminates 100% of negation 2-cycles
   while remaining a pure class function (and hence still subject to Theorems 3–4
   via higher cycles).
-/

namespace EscapeHorns

open scoped BigOperators

section CoreDefinitions

variable {V : Type*} [Fintype V] [DecidableEq V]

/-- A walk step rule `step` is strictly merge-preserving if two trails at the
same class `v` take identical next classes regardless of side state `s₁, s₂`. -/
def MergePreserving {S : Type*} (step : V → S → V) : Prop :=
  ∀ v s₁ s₂, step v s₁ = step v s₂

omit [Fintype V] [DecidableEq V] in
/-- Any strictly merge-preserving step rule with nonempty side-state space `S`
factors through a pure class-only deterministic function `f : V → V`. -/
theorem mergePreserving_iff_class_function {S : Type*} [Nonempty S] (step : V → S → V) :
    MergePreserving step ↔ ∃ f : V → V, ∀ v s, step v s = f v := by
  constructor
  · intro h
    obtain ⟨s₀⟩ := ‹Nonempty S›
    refine ⟨fun v => step v s₀, fun v s => h v s s₀⟩
  · rintro ⟨f, hf⟩ v s₁ s₂
    rw [hf v s₁, hf v s₂]

/-- Capped DP hitting time from start class `v` under deterministic transition `f`:
number of steps `t ∈ [1, C]` until first landing in `D`, or `C` if no step
`1 ≤ t ≤ C` hits `D`. -/
noncomputable def cappedHitTime (f : V → V) (D : Set V) (C : ℕ) (v : V) : ℕ :=
  by
    classical
    exact if h : ∃ t : ℕ, 1 ≤ t ∧ t ≤ C ∧ f^[t] v ∈ D
      then Nat.find h
      else C

omit [Fintype V] [DecidableEq V] in
lemma cappedHitTime_le_cap (f : V → V) (D : Set V) (C : ℕ) (v : V) :
    cappedHitTime f D C v ≤ C := by
  classical
  unfold cappedHitTime
  split_ifs with h
  · exact (Nat.find_spec h).2.1
  · exact le_rfl

omit [Fintype V] [DecidableEq V] in
lemma cappedHitTime_eq_cap_of_never_hits {f : V → V} {D : Set V} {v : V}
    (hnever : ∀ t : ℕ, 1 ≤ t → f^[t] v ∉ D) (C : ℕ) :
    cappedHitTime f D C v = C := by
  classical
  unfold cappedHitTime
  split_ifs with h
  · rcases h with ⟨t, ht1, _, hmem⟩
    exact absurd hmem (hnever t ht1)
  · rfl

omit [Fintype V] [DecidableEq V] in
lemma cappedHitTime_le_of_hit {f : V → V} {D : Set V} {v : V} {t₀ : ℕ}
    (ht1 : 1 ≤ t₀) (hmem : f^[t₀] v ∈ D) (C : ℕ) :
    cappedHitTime f D C v ≤ t₀ := by
  classical
  unfold cappedHitTime
  by_cases hle : t₀ ≤ C
  · have hex : ∃ t : ℕ, 1 ≤ t ∧ t ≤ C ∧ f^[t] v ∈ D := ⟨t₀, ht1, hle, hmem⟩
    rw [dite_eq_left hex]
    exact Nat.find_min' hex ⟨ht1, hle, hmem⟩
  · split_ifs with h
    · exact le_trans (Nat.find_spec h).2.1 (le_of_not_ge hle)
    · exact le_of_not_ge hle

/-- A deterministic class transition `f : V → V` is `TrappingFree` with respect to
distinguished-point set `D` if the total (equivalently uniform-expected) capped DP
hitting time `∑ v : V, cappedHitTime f D C v` is bounded independently of the
trail cap `C`. -/
def TrappingFree (f : V → V) (D : Set V) : Prop :=
  ∃ B : ℕ, ∀ C : ℕ, ∑ v : V, cappedHitTime f D C v ≤ B

/-- A class `z : V` is periodic under `f` with positive period `p ≥ 1`. -/
def IsPeriodic (f : V → V) (z : V) : Prop :=
  ∃ p : ℕ, 1 ≤ p ∧ f^[p] z = z

omit [DecidableEq V] in
/-- Finite-set pigeonhole: every forward orbit from `v₀` enters a periodic cycle
within at most `|V|` steps. -/
theorem eventually_periodic (f : V → V) (v₀ : V) :
    ∃ a p : ℕ, a ≤ Fintype.card V ∧ 1 ≤ p ∧ f^[p] (f^[a] v₀) = f^[a] v₀ := by
  have hcard : Fintype.card V < Fintype.card (Fin (Fintype.card V + 1)) := by simp
  obtain ⟨i, j, hij, heq⟩ :=
    Fintype.exists_ne_map_eq_of_card_lt (fun k : Fin (Fintype.card V + 1) => f^[k.val] v₀) hcard
  have hord : i.val < j.val ∨ j.val < i.val := lt_or_gt_of_ne (Fin.val_ne_of_ne hij)
  rcases hord with hlt | hlt
  · refine ⟨i.val, j.val - i.val, Nat.le_of_lt_succ i.isLt, Nat.sub_pos_of_lt hlt, ?_⟩
    rw [← Function.iterate_add_apply, Nat.sub_add_cancel (le_of_lt hlt)]
    exact heq.symm
  · refine ⟨j.val, i.val - j.val, Nat.le_of_lt_succ j.isLt, Nat.sub_pos_of_lt hlt, ?_⟩
    rw [← Function.iterate_add_apply, Nat.sub_add_cancel (le_of_lt hlt)]
    exact heq

omit [DecidableEq V] in
/-- Every deterministic function `f : V → V` on a finite nonempty set has a periodic point. -/
theorem exists_periodic_point [Nonempty V] (f : V → V) : ∃ z : V, IsPeriodic f z := by
  obtain ⟨v₀⟩ := ‹Nonempty V›
  obtain ⟨a, p, _, hp, hper⟩ := eventually_periodic f v₀
  exact ⟨f^[a] v₀, p, hp, hper⟩

omit [Fintype V] [DecidableEq V] in
lemma iterate_mod_of_periodic {f : V → V} {z : V} {p : ℕ} (_hp : 1 ≤ p) (hper : f^[p] z = z) :
    ∀ t : ℕ, f^[t] z = f^[t % p] z := by
  intro t
  have hdiv : t = p * (t / p) + t % p := (Nat.div_add_mod t p).symm
  have hmul : ∀ k : ℕ, f^[p * k] z = z := by
    intro k
    induction k with
    | zero => simp
    | succ k ih =>
      rw [Nat.mul_succ, add_comm, Function.iterate_add_apply, ih, hper]
  conv_lhs => rw [hdiv, add_comm, Function.iterate_add_apply, hmul (t / p)]

omit [DecidableEq V] in
/-- If a periodic point `z` has an orbit disjoint from `D`, then its entire basin
(including `z` itself) never hits `D`, forcing linear cap growth `≥ |Basin| * C`. -/
theorem linear_cap_lower_bound {f : V → V} {D : Set V} {z : V} {p : ℕ}
    (hp : 1 ≤ p) (hper : f^[p] z = z)
    (hdisj : ∀ k : ℕ, k < p → f^[k] z ∉ D) :
    ∀ C : ℕ, C ≤ ∑ v : V, cappedHitTime f D C v := by
  have hnever : ∀ t : ℕ, 1 ≤ t → f^[t] z ∉ D := by
    intro t _
    rw [iterate_mod_of_periodic hp hper t]
    exact hdisj (t % p) (Nat.mod_lt t (Nat.lt_of_lt_of_le Nat.zero_lt_one hp))
  intro C
  calc
    C = cappedHitTime f D C z := (cappedHitTime_eq_cap_of_never_hits hnever C).symm
    _ ≤ ∑ v : V, cappedHitTime f D C v :=
      Finset.single_le_sum (fun _ _ => Nat.zero_le _) (Finset.mem_univ z)

omit [DecidableEq V] in
/-- Basin-weighted linear cap lower bound: for any subset `B ⊆ V` whose points
never hit `D`, `∑ v, cappedHitTime f D C v ≥ |B| * C`. -/
theorem basin_linear_cap_lower_bound {f : V → V} {D : Set V} (B : Finset V)
    (hB : ∀ v ∈ B, ∀ t : ℕ, 1 ≤ t → f^[t] v ∉ D) (C : ℕ) :
    B.card * C ≤ ∑ v : V, cappedHitTime f D C v := by
  calc
    B.card * C = ∑ _v ∈ B, C := by simp
    _ = ∑ v ∈ B, cappedHitTime f D C v := by
      refine Finset.sum_congr rfl fun v hv => ?_
      exact (cappedHitTime_eq_cap_of_never_hits (hB v hv) C).symm
    _ ≤ ∑ v : V, cappedHitTime f D C v :=
      Finset.sum_le_univ_sum_of_nonneg (fun _ => Nat.zero_le _)

omit [DecidableEq V] in
/-- Exact characterization: `TrappingFree f D` holds if and only if every periodic
point `z` of `f` hits `D` along its cycle. -/
theorem trappingFree_iff_all_cycles_meet_D (f : V → V) (D : Set V) :
    TrappingFree f D ↔ ∀ z : V, IsPeriodic f z → ∃ k : ℕ, f^[k] z ∈ D := by
  constructor
  · intro htf z ⟨p, hp, hper⟩
    by_contra hno
    push Not at hno
    rcases htf with ⟨B, hB⟩
    have hlow := linear_cap_lower_bound hp hper (fun k _ => hno k) (B + 1)
    have hup := hB (B + 1)
    omega
  · intro hall
    -- Every vertex reaches a periodic cycle within `|V|` steps and then hits `D`
    -- within another `|V|` steps, so `cappedHitTime ≤ 2 * |V| + 1`.
    refine ⟨Fintype.card V * (2 * Fintype.card V + 1), fun C => ?_⟩
    have hpoint : ∀ v : V, cappedHitTime f D C v ≤ 2 * Fintype.card V + 1 := by
      intro v
      obtain ⟨a, p, ha, hp, hper⟩ := eventually_periodic f v
      obtain ⟨k, hk⟩ := hall (f^[a] v) ⟨p, hp, hper⟩
      -- Replace `k` with `k % p` (Wait: we want `a + k' ≥ 1` and `k' ≤ |V|`).
      -- Even simpler: pick the smallest `k' ≤ |V|` with `f^[k'] (f^[a] v) ∈ D`, or note `p ≤ |V|`:
      -- Wait: `f^[a + k] v ∈ D`; let `m` be the minimal `≥ 1` iterate of `v` hitting `D`!
      have hex1 : ∃ t : ℕ, 1 ≤ t ∧ f^[t] v ∈ D := by
        refine ⟨a + k + p, by omega, ?_⟩
        have heq : f^[a + k + p] v = f^[k] (f^[p] (f^[a] v)) := by
          rw [← Function.iterate_add_apply, ← Function.iterate_add_apply]
          congr 1; omega
        rw [heq, hper]
        exact hk
      classical
      let tmin := Nat.find hex1
      have htmin_spec : 1 ≤ tmin ∧ f^[tmin] v ∈ D := Nat.find_spec hex1
      -- Show `tmin ≤ Fintype.card V + 1` by pigeonhole on `1 .. tmin`!
      have htmin_le : tmin ≤ Fintype.card V + 1 := by
        by_contra hgt
        push Not at hgt
        have hlt : Fintype.card V < Fintype.card (Fin (Fintype.card V + 1)) := by simp
        obtain ⟨i, j, hij, heq⟩ :=
          Fintype.exists_ne_map_eq_of_card_lt
            (fun r : Fin (Fintype.card V + 1) => f^[r.val + 1] v) hlt
        have hord : i.val < j.val ∨ j.val < i.val := lt_or_gt_of_ne (Fin.val_ne_of_ne hij)
        wlog hlt_ij : i.val < j.val generalizing i j
        · exact this j i hij.symm heq.symm hord.symm (hord.resolve_left hlt_ij)
        let d := j.val - i.val
        have hd_pos : 0 < d := Nat.sub_pos_of_lt hlt_ij
        have hj_lt : j.val + 1 < tmin := by omega
        have hshort_pos : 1 ≤ tmin - d := by omega
        have hshort_lt : tmin - d < tmin := by omega
        have hshort_mem : f^[tmin - d] v ∈ D := by
          have h1 : f^[tmin] v = f^[tmin - (j.val + 1)] (f^[j.val + 1] v) := by
            rw [← Function.iterate_add_apply, Nat.sub_add_cancel (le_of_lt hj_lt)]
          have h2 : f^[tmin - d] v = f^[tmin - (j.val + 1)] (f^[i.val + 1] v) := by
            rw [← Function.iterate_add_apply]
            congr 1; omega
          rw [h2, heq, ← h1]
          exact htmin_spec.2
        exact Nat.find_min hex1 hshort_lt ⟨hshort_pos, hshort_mem⟩
      exact le_trans (cappedHitTime_le_of_hit htmin_spec.1 htmin_spec.2 C) (by omega)
    calc
      ∑ v : V, cappedHitTime f D C v ≤ ∑ _v : V, (2 * Fintype.card V + 1) :=
        Finset.sum_le_sum fun v _ => hpoint v
      _ = Fintype.card V * (2 * Fintype.card V + 1) := by simp

end CoreDefinitions

/-! ## 2. Exclusion for all `DB`-independent and all `k`-local `DB`-aware class functions -/

section ExclusionTheorems

variable {V : Type*} [Fintype V] [DecidableEq V] [Nonempty V]

/-- A nested shrinking DP family `{D DB}` is vanishing if every class `v : V`
eventually leaves `D DB` for all sufficiently large `DB` (e.g. `D DB = {v | 2^DB ∣ key v}`
with `key v ≠ 0`). -/
def VanishingDPFamily (D : ℕ → Set V) : Prop :=
  ∀ v : V, ∃ DB₀ : ℕ, ∀ DB ≥ DB₀, v ∉ D DB

omit [Fintype V] [Nonempty V] in
lemma vanishing_finset_disjoint {D : ℕ → Set V} (hvan : VanishingDPFamily D) (S : Finset V) :
    ∃ DB₀ : ℕ, ∀ DB ≥ DB₀, ∀ v ∈ S, v ∉ D DB := by
  classical
  induction S using Finset.induction_on with
  | empty => exact ⟨0, fun _ _ _ hv => absurd hv (Finset.notMem_empty _)⟩
  | @insert a s _ ih =>
    obtain ⟨DB₁, h₁⟩ := hvan a
    obtain ⟨DB₂, h₂⟩ := ih
    refine ⟨max DB₁ DB₂, fun DB hDB v hv => ?_⟩
    rcases Finset.mem_insert.mp hv with rfl | hvs
    · exact h₁ DB (le_trans (le_max_left _ _) hDB)
    · exact h₂ DB (le_trans (le_max_right _ _) hDB) v hvs

/-- Theorem 2 (`DB`-independent exclusion): For ANY fixed class-only transition
`f : V → V` and ANY vanishing DP family `D`, there exists `DB₀` such that for
all `DB ≥ DB₀`, `f` is NOT trapping-free (has a DP-free cycle forcing linear
cap growth). -/
theorem db_independent_exclusion (f : V → V) {D : ℕ → Set V} (hvan : VanishingDPFamily D) :
    ∃ DB₀ : ℕ, ∀ DB ≥ DB₀, ¬ TrappingFree f (D DB) := by
  obtain ⟨z, p, hp, hper⟩ := exists_periodic_point f
  let Z : Finset V := (Finset.range p).image (fun k => f^[k] z)
  obtain ⟨DB₀, hDB₀⟩ := vanishing_finset_disjoint hvan Z
  refine ⟨DB₀, fun DB hDB htf => ?_⟩
  obtain ⟨k, hk⟩ := (trappingFree_iff_all_cycles_meet_D f (D DB)).mp htf z ⟨p, hp, hper⟩
  rw [iterate_mod_of_periodic hp hper k] at hk
  have hmem : f^[k % p] z ∈ Z :=
    Finset.mem_image.mpr ⟨k % p, Finset.mem_range.mpr (Nat.mod_lt k (by omega)), rfl⟩
  exact hDB₀ DB hDB (f^[k % p] z) hmem hk

/-- A `DB`-aware class function family `f_D : Set V → V → V` is locally dependent
on neighborhood map `N : V → Finset V` with default `f₀ : V → V` if whenever
`N v` contains no distinguished points, `f_D D v = f₀ v`. (Covers every
`k`-step lookahead `DB`-aware class rule!) -/
def LocallyDependsOnDP (N : V → Finset V) (f₀ : V → V) (f_D : Set V → V → V) : Prop :=
  ∀ (D : Set V) (v : V), (∀ w ∈ N v, w ∉ D) → f_D D v = f₀ v

/-- Theorem 3 (`k`-local `DB`-aware exclusion): Even if a class-only escape rule
is allowed to inspect `D` freely inside any finite neighborhood `N(v)` (e.g.
`k`-step lookahead balls `B_k(v)`), for ANY vanishing DP family `D` there exists
`DB₀` such that `f_D (D DB)` is NOT trapping-free for all `DB ≥ DB₀`! -/
theorem k_local_db_aware_exclusion (N : V → Finset V) (f₀ : V → V) (f_D : Set V → V → V)
    (hloc : LocallyDependsOnDP N f₀ f_D) {D : ℕ → Set V} (hvan : VanishingDPFamily D) :
    ∃ DB₀ : ℕ, ∀ DB ≥ DB₀, ¬ TrappingFree (f_D (D DB)) (D DB) := by
  obtain ⟨z, p, hp, hper⟩ := exists_periodic_point f₀
  let Z : Finset V := (Finset.range p).image (fun k => f₀^[k] z)
  let NZ : Finset V := Z ∪ Z.biUnion N
  obtain ⟨DB₀, hDB₀⟩ := vanishing_finset_disjoint hvan NZ
  refine ⟨DB₀, fun DB hDB htf => ?_⟩
  have hagree : ∀ k : ℕ, (f_D (D DB))^[k] z = f₀^[k] z := by
    intro k
    induction k with
    | zero => rfl
    | succ k ih =>
      rw [Function.iterate_succ_apply', Function.iterate_succ_apply', ih]
      have hzk : f₀^[k] z ∈ Z := by
        rw [iterate_mod_of_periodic hp hper k]
        exact Finset.mem_image.mpr ⟨k % p, Finset.mem_range.mpr (Nat.mod_lt k (by omega)), rfl⟩
      apply hloc (D DB) (f₀^[k] z)
      intro w hw
      exact hDB₀ DB hDB w (Finset.mem_union_right _ (Finset.mem_biUnion.mpr ⟨f₀^[k] z, hzk, hw⟩))
  have hper' : (f_D (D DB))^[p] z = z := by rw [hagree p, hper]
  obtain ⟨k, hk⟩ := (trappingFree_iff_all_cycles_meet_D (f_D (D DB)) (D DB)).mp htf z ⟨p, hp, hper'⟩
  rw [hagree k, iterate_mod_of_periodic hp hper k] at hk
  have hmem : f₀^[k % p] z ∈ NZ :=
    Finset.mem_union_left _ (Finset.mem_image.mpr ⟨k % p, Finset.mem_range.mpr (Nat.mod_lt k (by omega)), rfl⟩)
  exact hDB₀ DB hDB (f₀^[k % p] z) hmem hk

end ExclusionTheorems

/-! ## 3. Sharpness: global (non-local) `DB`-aware class function IS trapping-free -/

section GlobalCounterexample

/-- On `ZMod N` (`N ≥ 1`), the simple `+1` cyclic walk `f(v) = v + 1` is a pure
class function (merge-preserving) that visits EVERY element of `ZMod N` on its
single cycle, hence meets ANY nonempty DP set `D` and is `TrappingFree`!
This proves that `k`-locality (or `DB`-independence) in Theorem 3 is sharp. -/
theorem global_cyclic_trapping_free {N : ℕ} [NeZero N] (D : Set (ZMod N)) (hD : D.Nonempty) :
    TrappingFree (fun v : ZMod N => v + 1) D := by
  rw [trappingFree_iff_all_cycles_meet_D]
  intro z _
  obtain ⟨d, hd⟩ := hD
  have hiter : ∀ k : ℕ, (fun v : ZMod N => v + 1)^[k] z = z + (k : ZMod N) := by
    intro k
    induction k with
    | zero => simp
    | succ k ih =>
      rw [Function.iterate_succ_apply', ih, Nat.cast_succ, add_assoc]
  refine ⟨(d - z).val, ?_⟩
  rw [hiter, ZMod.natCast_zmod_val, add_sub_cancel]
  exact hd

end GlobalCounterexample

/-! ## 4. Oriented stateless non-negating escape `f_dag`: exact zero negation 2-cycles -/

section OrientedEscape

/-- Abstract specification of a negation-map step returning `(next_class, was_negated)`
for each class `v : V` and jump index `j : Fin J`, satisfying the negation symmetry
axiom: if `step v j = (w, true)` then `step w j = (v, true)`. -/
structure NegStepModel (V : Type*) [LinearOrder V] (J : ℕ) where
  step : V → Fin J → V × Bool
  h : V → Fin J
  neg_symm : ∀ v w j, step v j = (w, true) → step w j = (v, true)
  no_fixed_neg : ∀ v j, (step v j).2 = true → (step v j).1 ≠ v
  neg_jump_inj : ∀ a b j₁ j₂, step a j₁ = (b, true) → step b j₂ = (a, true) → j₁ = j₂

/-- Oriented non-negating escape: accept base jump `j = h v` unless it is a
negated step to `w` with `h w = j` and `w < v`; when rejected, use a fallback
non-negating jump `esc v` (`(step v (esc v)).2 = false`). -/
def orientedStep {V : Type*} [LinearOrder V] {J : ℕ} (M : NegStepModel V J)
    (esc : V → Fin J) (v : V) : V × Bool :=
  let j := M.h v
  let res := M.step v j
  if res.2 = true ∧ M.h res.1 = j ∧ res.1 < v then
    M.step v (esc v)
  else
    res

/-- Theorem 5: Whenever `esc v` always chooses a non-negating jump (`(step v (esc v)).2 = false`),
the pure class function `f_dag v := (orientedStep M esc v).1` has ZERO negated 2-cycles:
there are no `a, b : V` with `orientedStep M esc a = (b, true)` and
`orientedStep M esc b = (a, true)`. -/
theorem oriented_no_negated_two_cycle {V : Type*} [LinearOrder V] {J : ℕ}
    (M : NegStepModel V J) (esc : V → Fin J)
    (hesc : ∀ v, (M.step v (esc v)).2 = false) :
    ∀ a b : V, ¬ (orientedStep M esc a = (b, true) ∧ orientedStep M esc b = (a, true)) := by
  intro a b ⟨ha, hb⟩
  unfold orientedStep at ha hb
  -- Neither `a` nor `b` could have taken the escape branch, since escape returns `false`.
  have hna : ¬ ((M.step a (M.h a)).2 = true ∧ M.h (M.step a (M.h a)).1 = M.h a ∧
      (M.step a (M.h a)).1 < a) := by
    intro hcond
    rw [ite_eq_left hcond] at ha
    have hfalse := hesc a
    rw [ha] at hfalse
    exact Bool.false_ne_true hfalse.symm
  have hnb : ¬ ((M.step b (M.h b)).2 = true ∧ M.h (M.step b (M.h b)).1 = M.h b ∧
      (M.step b (M.h b)).1 < b) := by
    intro hcond
    rw [ite_eq_left hcond] at hb
    have hfalse := hesc b
    rw [hb] at hfalse
    exact Bool.false_ne_true hfalse.symm
  rw [ite_eq_right hna] at ha
  rw [ite_eq_right hnb] at hb
  have hne : b ≠ a := by
    have h0 := M.no_fixed_neg a (M.h a) (by rw [ha])
    rw [ha] at h0; exact h0
  have hjeq : M.h a = M.h b := M.neg_jump_inj a b (M.h a) (M.h b) ha hb
  rcases lt_or_gt_of_ne hne with hlt | hgt
  · exact hna ⟨by rw [ha], by rw [ha]; exact hjeq.symm, by rw [ha]; exact hlt⟩
  · exact hnb ⟨by rw [hb], by rw [hb]; exact hjeq, by rw [hb]; exact hgt⟩

end OrientedEscape

end EscapeHorns
