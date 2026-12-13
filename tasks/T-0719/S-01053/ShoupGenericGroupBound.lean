import Mathlib.Data.ZMod.Basic
import Mathlib.Data.Real.Sqrt
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic

/-!
# Shoup's Generic Cyclic-Group and `G_m`-Automorphism-Orbit ECDLP Lower Bounds (Task T-0719)

Complete, unconditional, zero-sorry Lean 4 formalization of:
1. **Part 1 (Unique Linear & Orbit-Scaled Collision Root over `ZMod r`):**
   - `unique_linear_collision_root`, `pairRoots_eq_empty_of_parallel`, `card_pairRoots_le_one`:
     for prime `r` and any `u : ZMod r`, distinct affine queries `ab ≠ (u * cd.1, u * cd.2)`
     collide for at most ONE secret `x : ZMod r`.
2. **Part 2 (Exact Ordered-Pair Counting):**
   - `two_mul_card_ltPairs`: `2 * (ltPairs q).card = q * (q - 1)`.
   - `card_ltPairs_eq_div_two`, `card_ltPairs_real`.
3. **Part 3 (General `G_m`-Automorphism-Orbit Shoup Lower Bound):**
   - `card_orbitCollisionScalars_le`: `|orbitCollisionScalars H queries| ≤ |H| * (q * (q - 1) / 2)`.
   - `shoup_orbit_success_prob_le`: total success probability (collision OR deterministic guess `x_hat`
     on the collision-free branch) is at most `(|H| * (q * (q - 1) : ℕ) / 2 + 1) / r`.
   - `shoup_orbit_query_lower_bound`: achieving success probability `≥ ε` unconditionally requires
     `Real.sqrt (2 * (ε * r - 1) / |H|) ≤ q` (`Ω(√(r / m))`).
4. **Part 4 (Concrete Specializations: Classic Shoup `m = 1`, Negation `G₂`, and CM `G₆`):**
   - `shoup_classic_collision_card_le`, `shoup_classic_success_prob_le`, `shoup_classic_query_lower_bound`.
   - `card_negationSet_eq_two` (`H = {1, -1}` for odd prime `r`) and `shoup_negation_G2_bound` (`√2` ceiling).
   - `card_G6Set_eq_six` (`H = {1, -1, λ, -λ, λ², -λ²}` for `λ² + λ + 1 = 0`, prime `r ≥ 5`)
     and `shoup_cm_G6_bound` (Duursma–Gaudry–Morain `√6` speedup ceiling).
-/

open scoped BigOperators

namespace ShoupGenericGroupBound

/-! ## Part 1: Unique Linear and Orbit-Scaled Collision Root over `ZMod r` -/

/-- Evaluation of an affine generic-group query `(a, b)` representing `[a]P + [b]Q = [a + b x]P`. -/
def evalAffine {r : ℕ} (ab : ZMod r × ZMod r) (x : ZMod r) : ZMod r :=
  ab.1 + ab.2 * x

/-- Set of secrets `x : ZMod r` for which `evalAffine ab x = u * evalAffine cd x`. -/
def pairRoots {r : ℕ} [NeZero r] (ab cd : ZMod r × ZMod r) (u : ZMod r) : Finset (ZMod r) :=
  Finset.univ.filter fun x => evalAffine ab x = u * evalAffine cd x

/-- Closed-form unique collision root when `ab.2 ≠ u * cd.2` over a prime-order field `ZMod r`. -/
theorem unique_linear_collision_root {r : ℕ} [Fact (Nat.Prime r)]
    (ab cd : ZMod r × ZMod r) (u : ZMod r) (hslope : ab.2 ≠ u * cd.2) (x : ZMod r) :
    evalAffine ab x = u * evalAffine cd x ↔
      x = (u * cd.1 - ab.1) * (ab.2 - u * cd.2)⁻¹ := by
  have hne : ab.2 - u * cd.2 ≠ 0 := sub_ne_zero.mpr hslope
  unfold evalAffine
  constructor
  · intro h
    have hlin : (ab.2 - u * cd.2) * x = u * cd.1 - ab.1 := by linear_combination h
    calc x = (ab.2 - u * cd.2)⁻¹ * ((ab.2 - u * cd.2) * x) := by
          rw [← mul_assoc, inv_mul_cancel₀ hne, one_mul]
      _ = (ab.2 - u * cd.2)⁻¹ * (u * cd.1 - ab.1) := by rw [hlin]
      _ = (u * cd.1 - ab.1) * (ab.2 - u * cd.2)⁻¹ := mul_comm _ _
  · intro hx
    rw [hx]
    have hmul : (ab.2 - u * cd.2) * ((u * cd.1 - ab.1) * (ab.2 - u * cd.2)⁻¹) =
        u * cd.1 - ab.1 := by
      calc (ab.2 - u * cd.2) * ((u * cd.1 - ab.1) * (ab.2 - u * cd.2)⁻¹)
          = (u * cd.1 - ab.1) * ((ab.2 - u * cd.2) * (ab.2 - u * cd.2)⁻¹) := by ring
        _ = (u * cd.1 - ab.1) * 1 := by rw [mul_inv_cancel₀ hne]
        _ = u * cd.1 - ab.1 := mul_one _
    linear_combination hmul

/-- Parallel distinct affine queries have zero colliding secrets. -/
theorem pairRoots_eq_empty_of_parallel {r : ℕ} [Fact (Nat.Prime r)]
    (ab cd : ZMod r × ZMod r) (u : ZMod r)
    (hslope : ab.2 = u * cd.2) (hconst : ab.1 ≠ u * cd.1) :
    pairRoots ab cd u = ∅ := by
  ext x
  simp only [pairRoots, Finset.mem_filter, Finset.mem_univ, true_and, Finset.notMem_empty,
    iff_false]
  intro h
  unfold evalAffine at h
  apply hconst
  linear_combination h - x * hslope

/-- Fundamental Collision Cardinality Lemma: for prime `r` and any nontrivial scaled pair
    `ab ≠ (u * cd.1, u * cd.2)`, at most ONE secret `x : ZMod r` triggers a collision. -/
theorem card_pairRoots_le_one {r : ℕ} [Fact (Nat.Prime r)]
    (ab cd : ZMod r × ZMod r) (u : ZMod r)
    (hneq : ab ≠ (u * cd.1, u * cd.2)) :
    (pairRoots ab cd u).card ≤ 1 := by
  refine Finset.card_le_one.mpr fun x hx y hy => ?_
  have hxeq : evalAffine ab x = u * evalAffine cd x := (Finset.mem_filter.mp hx).2
  have hyeq : evalAffine ab y = u * evalAffine cd y := (Finset.mem_filter.mp hy).2
  by_cases hslope : ab.2 = u * cd.2
  · exfalso
    have hconst : ab.1 = u * cd.1 := by
      unfold evalAffine at hxeq
      linear_combination hxeq - x * hslope
    exact hneq (Prod.ext hconst hslope)
  · have hx' := (unique_linear_collision_root ab cd u hslope x).mp hxeq
    have hy' := (unique_linear_collision_root ab cd u hslope y).mp hyeq
    exact hx'.trans hy'.symm

/-! ## Part 2: Exact Ordered-Pair Counting -/

/-- Set of strictly ordered query index pairs `(i, j) ∈ Fin q × Fin q` with `i < j`. -/
def ltPairs (q : ℕ) : Finset (Fin q × Fin q) :=
  Finset.univ.filter fun p => p.1 < p.2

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

/-- Exact ordered-pair counting identity: `2 * (ltPairs q).card = q * (q - 1)`. -/
theorem two_mul_card_ltPairs (q : ℕ) :
    2 * (ltPairs q).card = q * (q - 1) := by
  unfold ltPairs
  have hdisj : Disjoint
      ((Finset.univ : Finset (Fin q × Fin q)).filter (fun p => p.1 < p.2))
      ((Finset.univ : Finset (Fin q × Fin q)).filter (fun p => p.2 < p.1)) := by
    rw [Finset.disjoint_left]
    intro p h1 h2
    exact lt_asymm (Finset.mem_filter.mp h1).2 (Finset.mem_filter.mp h2).2
  have hunion :
      ((Finset.univ : Finset (Fin q × Fin q)).filter (fun p => p.1 < p.2)) ∪
      ((Finset.univ : Finset (Fin q × Fin q)).filter (fun p => p.2 < p.1)) =
      (Finset.univ : Finset (Fin q × Fin q)).filter (fun p => p.1 ≠ p.2) := by
    ext p
    simp only [Finset.mem_union, Finset.mem_filter, Finset.mem_univ, true_and]
    constructor
    · rintro (h | h)
      · exact ne_of_lt h
      · exact ne_of_gt h
    · intro hne
      exact lt_or_gt_of_ne hne
  have hswap : ((Finset.univ : Finset (Fin q × Fin q)).filter (fun p => p.2 < p.1)).card =
      ((Finset.univ : Finset (Fin q × Fin q)).filter (fun p => p.1 < p.2)).card := by
    refine Finset.card_bij (fun p _ => (p.2, p.1)) ?_ ?_ ?_
    · intro p hp
      exact Finset.mem_filter.mpr ⟨Finset.mem_univ _, (Finset.mem_filter.mp hp).2⟩
    · intro p1 _ p2 _ hEq
      exact Prod.ext (congrArg Prod.snd hEq) (congrArg Prod.fst hEq)
    · intro b hb
      exact ⟨(b.2, b.1), Finset.mem_filter.mpr ⟨Finset.mem_univ _, (Finset.mem_filter.mp hb).2⟩, rfl⟩
  have hdiag : ((Finset.univ : Finset (Fin q × Fin q)).filter (fun p => p.1 = p.2)).card = q := by
    have hbij : ((Finset.univ : Finset (Fin q × Fin q)).filter (fun p => p.1 = p.2)).card =
        (Finset.univ : Finset (Fin q)).card := by
      refine Finset.card_bij (fun p _ => p.1) ?_ ?_ ?_
      · intro _ _; exact Finset.mem_univ _
      · intro p1 hp1 p2 hp2 hEq
        have e1 : p1.1 = p1.2 := (Finset.mem_filter.mp hp1).2
        have e2 : p2.1 = p2.2 := (Finset.mem_filter.mp hp2).2
        exact Prod.ext hEq (e1.symm.trans (hEq.trans e2))
      · intro a _
        exact ⟨(a, a), Finset.mem_filter.mpr ⟨Finset.mem_univ _, rfl⟩, rfl⟩
    rw [hbij, Finset.card_univ, Fintype.card_fin]
  have hpart := card_filter_add_not (Finset.univ : Finset (Fin q × Fin q)) (fun p => p.1 = p.2)
  have hcard_univ : (Finset.univ : Finset (Fin q × Fin q)).card = q * q := by
    simp
  have hne_eq : ((Finset.univ : Finset (Fin q × Fin q)).filter (fun p => ¬ p.1 = p.2)).card =
      2 * ((Finset.univ : Finset (Fin q × Fin q)).filter (fun p => p.1 < p.2)).card := by
    have hset : (Finset.univ : Finset (Fin q × Fin q)).filter (fun p => ¬ p.1 = p.2) =
        (Finset.univ : Finset (Fin q × Fin q)).filter (fun p => p.1 ≠ p.2) := rfl
    rw [hset, ← hunion, Finset.card_union_of_disjoint hdisj, hswap]
    omega
  rw [hdiag, hne_eq, hcard_univ] at hpart
  cases q with
  | zero => simp at hpart ⊢
  | succ n =>
    have hsub : n + 1 - 1 = n := by omega
    rw [hsub]
    have hmul : (n + 1) * (n + 1) = (n + 1) * n + (n + 1) := by ring
    linarith

theorem card_ltPairs_eq_div_two (q : ℕ) :
    (ltPairs q).card = q * (q - 1) / 2 := by
  have h := two_mul_card_ltPairs q
  omega

theorem card_ltPairs_real (q : ℕ) :
    ((ltPairs q).card : ℝ) = ((q * (q - 1) : ℕ) : ℝ) / 2 := by
  have h : (2 : ℝ) * ((ltPairs q).card : ℝ) = ((q * (q - 1) : ℕ) : ℝ) := by
    exact_mod_cast two_mul_card_ltPairs q
  linarith

/-! ## Part 3: General `G_m`-Automorphism-Orbit Shoup Lower Bound -/

/-- Set of secrets `x : ZMod r` that trigger a nontrivial `H`-orbit collision among the `q`
    affine queries `queries : Fin q → ZMod r × ZMod r`. -/
def orbitCollisionScalars {r q : ℕ} [Fact (Nat.Prime r)]
    (H : Finset (ZMod r)) (queries : Fin q → ZMod r × ZMod r) : Finset (ZMod r) :=
  Finset.univ.filter fun x =>
    ∃ p ∈ ltPairs q, ∃ u ∈ H,
      queries p.1 ≠ (u * (queries p.2).1, u * (queries p.2).2) ∧
      evalAffine (queries p.1) x = u * evalAffine (queries p.2) x

/-- Complete set of secrets `x : ZMod r` on which a `q`-query generic algorithm with canonical
    collision-free query transcript `queries` and final guess `x_hat` can succeed:
    either `x` triggers a nontrivial orbit collision or `x = x_hat`. -/
def shoupOrbitSuccessScalars {r q : ℕ} [Fact (Nat.Prime r)]
    (H : Finset (ZMod r)) (queries : Fin q → ZMod r × ZMod r) (x_hat : ZMod r) :
    Finset (ZMod r) :=
  orbitCollisionScalars H queries ∪ {x_hat}

/-- Union bound on orbit-collision scalars:
    `|orbitCollisionScalars H queries| ≤ |H| * (q * (q - 1) / 2)`. -/
theorem card_orbitCollisionScalars_le {r q : ℕ} [Fact (Nat.Prime r)]
    (H : Finset (ZMod r)) (queries : Fin q → ZMod r × ZMod r) :
    (orbitCollisionScalars H queries).card ≤ H.card * (q * (q - 1) / 2) := by
  let fiber : (Fin q × Fin q) × ZMod r → Finset (ZMod r) := fun pu =>
    if queries pu.1.1 ≠ (pu.2 * (queries pu.1.2).1, pu.2 * (queries pu.1.2).2) then
      pairRoots (queries pu.1.1) (queries pu.1.2) pu.2
    else
      ∅
  have hsub : orbitCollisionScalars H queries ⊆ (ltPairs q ×ˢ H).biUnion fiber := by
    intro x hx
    rcases (Finset.mem_filter.mp hx).2 with ⟨p, hp, u, hu, hneq, heq⟩
    refine Finset.mem_biUnion.mpr ⟨(p, u), Finset.mem_product.mpr ⟨hp, hu⟩, ?_⟩
    dsimp only [fiber]
    rw [if_pos hneq]
    exact Finset.mem_filter.mpr ⟨Finset.mem_univ x, heq⟩
  have hle : (orbitCollisionScalars H queries).card ≤
      ∑ pu ∈ ltPairs q ×ˢ H, (fiber pu).card :=
    le_trans (Finset.card_le_card hsub) Finset.card_biUnion_le
  have hterm : ∀ pu ∈ ltPairs q ×ˢ H, (fiber pu).card ≤ 1 := by
    intro pu _
    dsimp only [fiber]
    split_ifs with hneq
    · exact card_pairRoots_le_one (queries pu.1.1) (queries pu.1.2) pu.2 hneq
    · simp
  calc (orbitCollisionScalars H queries).card
      ≤ ∑ pu ∈ ltPairs q ×ˢ H, (fiber pu).card := hle
    _ ≤ ∑ _pu ∈ ltPairs q ×ˢ H, 1 := Finset.sum_le_sum hterm
    _ = (ltPairs q ×ˢ H).card := by simp
    _ = (ltPairs q).card * H.card := Finset.card_product _ _
    _ = H.card * (q * (q - 1) / 2) := by rw [card_ltPairs_eq_div_two, mul_comm]

/-- Doubled natural-number form: `2 * |orbitCollisionScalars H queries| ≤ |H| * (q * (q - 1))`. -/
theorem two_mul_card_orbitCollisionScalars_le {r q : ℕ} [Fact (Nat.Prime r)]
    (H : Finset (ZMod r)) (queries : Fin q → ZMod r × ZMod r) :
    2 * (orbitCollisionScalars H queries).card ≤ H.card * (q * (q - 1)) := by
  have h1 := card_orbitCollisionScalars_le H queries
  have h2 := two_mul_card_ltPairs q
  have hdiv : 2 * (q * (q - 1) / 2) = q * (q - 1) := by omega
  calc 2 * (orbitCollisionScalars H queries).card
      ≤ 2 * (H.card * (q * (q - 1) / 2)) := Nat.mul_le_mul_left 2 h1
    _ = H.card * (2 * (q * (q - 1) / 2)) := by ring
    _ = H.card * (q * (q - 1)) := by rw [hdiv]

/-- Full Shoup `G_m`-Orbit Success Probability Bound (including the non-colliding final guess):
    `Pr[success] = |shoupOrbitSuccessScalars| / r ≤ (|H| * (q * (q - 1)) / 2 + 1) / r`. -/
theorem shoup_orbit_success_prob_le {r q : ℕ} [Fact (Nat.Prime r)]
    (H : Finset (ZMod r)) (queries : Fin q → ZMod r × ZMod r) (x_hat : ZMod r) :
    ((shoupOrbitSuccessScalars H queries x_hat).card : ℝ) / (r : ℝ) ≤
      ((H.card : ℝ) * ((q * (q - 1) : ℕ) : ℝ) / 2 + 1) / (r : ℝ) := by
  have hr_pos : (0 : ℝ) < (r : ℝ) := Nat.cast_pos.mpr (Fact.out : Nat.Prime r).pos
  have hunion : (shoupOrbitSuccessScalars H queries x_hat).card ≤
      (orbitCollisionScalars H queries).card + 1 := by
    unfold shoupOrbitSuccessScalars
    calc (orbitCollisionScalars H queries ∪ {x_hat}).card
        ≤ (orbitCollisionScalars H queries).card + ({x_hat} : Finset (ZMod r)).card :=
          Finset.card_union_le _ _
      _ = (orbitCollisionScalars H queries).card + 1 := by simp
  have h2 : (2 : ℝ) * ((orbitCollisionScalars H queries).card : ℝ) ≤
      (H.card : ℝ) * ((q * (q - 1) : ℕ) : ℝ) := by
    exact_mod_cast two_mul_card_orbitCollisionScalars_le H queries
  have hnum : ((shoupOrbitSuccessScalars H queries x_hat).card : ℝ) ≤
      (H.card : ℝ) * ((q * (q - 1) : ℕ) : ℝ) / 2 + 1 := by
    have huR : ((shoupOrbitSuccessScalars H queries x_hat).card : ℝ) ≤
        ((orbitCollisionScalars H queries).card : ℝ) + 1 := by exact_mod_cast hunion
    linarith
  exact div_le_div_of_nonneg_right hnum (le_of_lt hr_pos)

/-- Explicit `Ω(√(r / m))` Query Lower Bound for `G_m`-Orbit Generic Algorithms:
    if `H` is nonempty (`1 ≤ |H|`) and a `q`-query algorithm succeeds with probability `≥ ε`, then
    `Real.sqrt (2 * (ε * r - 1) / |H|) ≤ q`. -/
theorem shoup_orbit_query_lower_bound {r q : ℕ} [Fact (Nat.Prime r)]
    (H : Finset (ZMod r)) (hH : H.Nonempty)
    (queries : Fin q → ZMod r × ZMod r) (x_hat : ZMod r)
    {ε : ℝ} (hε : ε ≤ ((shoupOrbitSuccessScalars H queries x_hat).card : ℝ) / (r : ℝ)) :
    Real.sqrt (2 * (ε * (r : ℝ) - 1) / (H.card : ℝ)) ≤ (q : ℝ) := by
  have hr_pos : (0 : ℝ) < (r : ℝ) := Nat.cast_pos.mpr (Fact.out : Nat.Prime r).pos
  have hH_pos : (0 : ℝ) < (H.card : ℝ) := Nat.cast_pos.mpr (Finset.card_pos.mpr hH)
  have hprob := le_trans hε (shoup_orbit_success_prob_le H queries x_hat)
  have hmul : ε * (r : ℝ) ≤ (H.card : ℝ) * ((q * (q - 1) : ℕ) : ℝ) / 2 + 1 := by
    have h1 := mul_le_mul_of_nonneg_right hprob (le_of_lt hr_pos)
    rwa [div_mul_cancel₀ _ (ne_of_gt hr_pos)] at h1
  have hqle : ((q * (q - 1) : ℕ) : ℝ) ≤ (q : ℝ) ^ 2 := by
    calc ((q * (q - 1) : ℕ) : ℝ)
        ≤ ((q * q : ℕ) : ℝ) := by exact_mod_cast Nat.mul_le_mul_left q (Nat.sub_le q 1)
      _ = (q : ℝ) ^ 2 := by push_cast; ring
  have hsq : 2 * (ε * (r : ℝ) - 1) / (H.card : ℝ) ≤ (q : ℝ) ^ 2 := by
    rw [div_le_iff₀ hH_pos]
    have hH_nn : (0 : ℝ) ≤ (H.card : ℝ) := le_of_lt hH_pos
    nlinarith
  calc Real.sqrt (2 * (ε * (r : ℝ) - 1) / (H.card : ℝ))
      ≤ Real.sqrt ((q : ℝ) ^ 2) := Real.sqrt_le_sqrt hsq
    _ = (q : ℝ) := Real.sqrt_sq (Nat.cast_nonneg q)

/-! ## Part 4: Concrete Specializations (`m = 1` Classic, `m = 2` Negation `G₂`, `m = 6` CM `G₆`) -/

/-- Classic Shoup collision set (`H = {1}`). -/
def collisionScalars {r q : ℕ} [Fact (Nat.Prime r)]
    (queries : Fin q → ZMod r × ZMod r) : Finset (ZMod r) :=
  orbitCollisionScalars {(1 : ZMod r)} queries

/-- Classic Shoup success set (`H = {1}`). -/
def shoupSuccessScalars {r q : ℕ} [Fact (Nat.Prime r)]
    (queries : Fin q → ZMod r × ZMod r) (x_hat : ZMod r) : Finset (ZMod r) :=
  shoupOrbitSuccessScalars {(1 : ZMod r)} queries x_hat

/-- Classic Shoup collision bound: `|collisionScalars queries| ≤ q * (q - 1) / 2`. -/
theorem shoup_classic_collision_card_le {r q : ℕ} [Fact (Nat.Prime r)]
    (queries : Fin q → ZMod r × ZMod r) :
    (collisionScalars queries).card ≤ q * (q - 1) / 2 := by
  simpa [collisionScalars] using card_orbitCollisionScalars_le {(1 : ZMod r)} queries

/-- Classic Shoup success probability bound:
    `Pr[success] ≤ ((q * (q - 1) : ℕ) / 2 + 1) / r`. -/
theorem shoup_classic_success_prob_le {r q : ℕ} [Fact (Nat.Prime r)]
    (queries : Fin q → ZMod r × ZMod r) (x_hat : ZMod r) :
    ((shoupSuccessScalars queries x_hat).card : ℝ) / (r : ℝ) ≤
      (((q * (q - 1) : ℕ) : ℝ) / 2 + 1) / (r : ℝ) := by
  simpa [shoupSuccessScalars] using shoup_orbit_success_prob_le {(1 : ZMod r)} queries x_hat

/-- Classic Shoup query lower bound: `Real.sqrt (2 * (ε * r - 1)) ≤ q`. -/
theorem shoup_classic_query_lower_bound {r q : ℕ} [Fact (Nat.Prime r)]
    (queries : Fin q → ZMod r × ZMod r) (x_hat : ZMod r)
    {ε : ℝ} (hε : ε ≤ ((shoupSuccessScalars queries x_hat).card : ℝ) / (r : ℝ)) :
    Real.sqrt (2 * (ε * (r : ℝ) - 1)) ≤ (q : ℝ) := by
  simpa [shoupSuccessScalars] using
    shoup_orbit_query_lower_bound {(1 : ZMod r)} (Finset.singleton_nonempty _) queries x_hat hε

/-- Negation automorphism subgroup `G₂ = {1, -1} ⊆ ZMod r`. -/
def negationSet (r : ℕ) : Finset (ZMod r) := {1, -1}

lemma neg_one_ne_one_zmod {r : ℕ} [Fact (Nat.Prime r)] (hr : 3 ≤ r) :
    (-1 : ZMod r) ≠ (1 : ZMod r) := by
  intro h
  have h2 : (2 : ZMod r) = 0 := by linear_combination -h
  have hdvd : r ∣ 2 := (ZMod.natCast_eq_zero_iff 2 r).mp (by simpa using h2)
  have hle : r ≤ 2 := Nat.le_of_dvd (by norm_num) hdvd
  omega

theorem card_negationSet_eq_two {r : ℕ} [Fact (Nat.Prime r)] (hr : 3 ≤ r) :
    (negationSet r).card = 2 := by
  unfold negationSet
  rw [Finset.card_pair (Ne.symm (neg_one_ne_one_zmod hr))]

/-- Negation-Map (`G₂`) Generic ECDLP Bound (`√2` speedup ceiling):
    for any odd prime `r ≥ 3`, success probability `≤ ((q * (q - 1)) + 1) / r`
    and `Real.sqrt (ε * r - 1) ≤ q`. -/
theorem shoup_negation_G2_bound {r q : ℕ} [Fact (Nat.Prime r)] (hr : 3 ≤ r)
    (queries : Fin q → ZMod r × ZMod r) (x_hat : ZMod r) :
    ((shoupOrbitSuccessScalars (negationSet r) queries x_hat).card : ℝ) / (r : ℝ) ≤
      (((q * (q - 1) : ℕ) : ℝ) + 1) / (r : ℝ) ∧
    (∀ {ε : ℝ}, ε ≤ ((shoupOrbitSuccessScalars (negationSet r) queries x_hat).card : ℝ) / (r : ℝ) →
      Real.sqrt (ε * (r : ℝ) - 1) ≤ (q : ℝ)) := by
  have hcard : ((negationSet r).card : ℝ) = 2 := by exact_mod_cast card_negationSet_eq_two hr
  constructor
  · have h := shoup_orbit_success_prob_le (negationSet r) queries x_hat
    rw [hcard] at h
    have halg : (2 : ℝ) * ((q * (q - 1) : ℕ) : ℝ) / 2 + 1 = ((q * (q - 1) : ℕ) : ℝ) + 1 := by ring
    rwa [halg] at h
  · intro ε hε
    have hne : (negationSet r).Nonempty := Finset.card_pos.mp (by rw [card_negationSet_eq_two hr]; norm_num)
    have h := shoup_orbit_query_lower_bound (negationSet r) hne queries x_hat hε
    rw [hcard] at h
    have halg : 2 * (ε * (r : ℝ) - 1) / 2 = ε * (r : ℝ) - 1 := by ring
    rwa [halg] at h

/-- `j = 0` CM automorphism subgroup `G₆ = {1, -1, λ, -λ, λ², -λ²} ⊆ ZMod r`. -/
def G6Set {r : ℕ} (lam : ZMod r) : Finset (ZMod r) :=
  {1, -1, lam, -lam, lam ^ 2, -(lam ^ 2)}

/-- For any prime `r ≥ 5` and primitive cube root `λ : ZMod r` (`λ² + λ + 1 = 0`),
    the six elements of `G₆ = {±1, ±λ, ±λ²}` are pairwise distinct, so `|G6Set lam| = 6`. -/
theorem card_G6Set_eq_six {r : ℕ} [Fact (Nat.Prime r)] (hr : 5 ≤ r)
    {lam : ZMod r} (hlam : lam ^ 2 + lam + 1 = 0) :
    (G6Set lam).card = 6 := by
  have h2ne : (2 : ZMod r) ≠ 0 := by
    intro h0
    have hdvd : r ∣ 2 := (ZMod.natCast_eq_zero_iff 2 r).mp (by simpa using h0)
    have hle : r ≤ 2 := Nat.le_of_dvd (by norm_num) hdvd
    omega
  have h3ne : (3 : ZMod r) ≠ 0 := by
    intro h0
    have hdvd : r ∣ 3 := (ZMod.natCast_eq_zero_iff 3 r).mp (by simpa using h0)
    have hle : r ≤ 3 := Nat.le_of_dvd (by norm_num) hdvd
    omega
  have hne_neg : ∀ z : ZMod r, z ≠ 0 → z ≠ -z := by
    intro z hz heq
    have h2z : (2 : ZMod r) * z = 0 := by linear_combination heq
    exact (mul_eq_zero.mp h2z).elim h2ne hz
  have hlam_ne0 : lam ≠ 0 := by
    intro h0; rw [h0] at hlam; norm_num at hlam
  have hlam_ne1 : lam ≠ 1 := by
    intro h1; rw [h1] at hlam; exact h3ne (by linear_combination hlam)
  have hlam_neneg1 : lam ≠ -1 := by
    intro h1; rw [h1] at hlam; norm_num at hlam
  have hsq_ne1 : lam ^ 2 ≠ 1 := by
    intro h1
    have hsub : lam + 2 = 0 := by linear_combination hlam - h1
    have hlam_eq : lam = -2 := by linear_combination hsub
    rw [hlam_eq] at h1
    have : (3 : ZMod r) = 0 := by linear_combination h1
    exact h3ne this
  have hsq_neneg1 : lam ^ 2 ≠ -1 := by
    intro h1
    have : lam = 0 := by linear_combination hlam - h1
    exact hlam_ne0 this
  have hsq_nelam : lam ^ 2 ≠ lam := by
    intro h1
    have hmul : lam * (lam - 1) = 0 := by linear_combination h1
    exact (mul_eq_zero.mp hmul).elim hlam_ne0 (sub_ne_zero.mpr hlam_ne1)
  have hsq_neneglam : lam ^ 2 ≠ -lam := by
    intro h1
    have : (1 : ZMod r) = 0 := by linear_combination hlam - h1
    exact one_ne_zero this
  have h1_neneg1 : (1 : ZMod r) ≠ -1 := hne_neg 1 one_ne_zero
  have hlam_neneg : lam ≠ -lam := hne_neg lam hlam_ne0
  have hsq_neneg : lam ^ 2 ≠ -(lam ^ 2) := hne_neg (lam ^ 2) (pow_ne_zero 2 hlam_ne0)
  unfold G6Set
  have hm1 : (1 : ZMod r) ∉ ({-1, lam, -lam, lam ^ 2, -(lam ^ 2)} : Finset (ZMod r)) := by
    simp only [Finset.mem_insert, Finset.mem_singleton, not_or]
    refine ⟨h1_neneg1, Ne.symm hlam_ne1, ?_, Ne.symm hsq_ne1, ?_⟩
    · intro h; exact hlam_neneg1 (by linear_combination h)
    · intro h; exact hsq_neneg1 (by linear_combination h)
  have hm2 : (-1 : ZMod r) ∉ ({lam, -lam, lam ^ 2, -(lam ^ 2)} : Finset (ZMod r)) := by
    simp only [Finset.mem_insert, Finset.mem_singleton, not_or]
    refine ⟨?_, ?_, ?_, ?_⟩
    · intro h; exact hlam_neneg1 h.symm
    · intro h; exact hlam_ne1 (by linear_combination h)
    · intro h; exact hsq_neneg1 h.symm
    · intro h; exact hsq_ne1 (by linear_combination h)
  have hm3 : lam ∉ ({-lam, lam ^ 2, -(lam ^ 2)} : Finset (ZMod r)) := by
    simp only [Finset.mem_insert, Finset.mem_singleton, not_or]
    refine ⟨hlam_neneg, Ne.symm hsq_nelam, ?_⟩
    intro h; exact hsq_neneglam (by linear_combination h)
  have hm4 : -lam ∉ ({lam ^ 2, -(lam ^ 2)} : Finset (ZMod r)) := by
    simp only [Finset.mem_insert, Finset.mem_singleton, not_or]
    refine ⟨?_, ?_⟩
    · intro h; exact hsq_neneglam h.symm
    · intro h; exact hsq_nelam (by linear_combination h)
  have hm5 : lam ^ 2 ∉ ({-(lam ^ 2)} : Finset (ZMod r)) := by
    simp only [Finset.mem_singleton]
    exact hsq_neneg
  rw [Finset.card_insert_of_notMem hm1, Finset.card_insert_of_notMem hm2,
    Finset.card_insert_of_notMem hm3, Finset.card_insert_of_notMem hm4,
    Finset.card_insert_of_notMem hm5, Finset.card_singleton]

/-- `j = 0` CM (`G₆`) Generic ECDLP Bound (Duursma–Gaudry–Morain `√6` speedup ceiling):
    for any prime `r ≥ 5` and primitive cube root `λ` (`λ² + λ + 1 = 0`),
    success probability `≤ (3 * (q * (q - 1)) + 1) / r` and `Real.sqrt ((ε * r - 1) / 3) ≤ q`. -/
theorem shoup_cm_G6_bound {r q : ℕ} [Fact (Nat.Prime r)] (hr : 5 ≤ r)
    {lam : ZMod r} (hlam : lam ^ 2 + lam + 1 = 0)
    (queries : Fin q → ZMod r × ZMod r) (x_hat : ZMod r) :
    ((shoupOrbitSuccessScalars (G6Set lam) queries x_hat).card : ℝ) / (r : ℝ) ≤
      (3 * ((q * (q - 1) : ℕ) : ℝ) + 1) / (r : ℝ) ∧
    (∀ {ε : ℝ}, ε ≤ ((shoupOrbitSuccessScalars (G6Set lam) queries x_hat).card : ℝ) / (r : ℝ) →
      Real.sqrt ((ε * (r : ℝ) - 1) / 3) ≤ (q : ℝ)) := by
  have hcard : ((G6Set lam).card : ℝ) = 6 := by exact_mod_cast card_G6Set_eq_six hr hlam
  constructor
  · have h := shoup_orbit_success_prob_le (G6Set lam) queries x_hat
    rw [hcard] at h
    have halg : (6 : ℝ) * ((q * (q - 1) : ℕ) : ℝ) / 2 + 1 = 3 * ((q * (q - 1) : ℕ) : ℝ) + 1 := by ring
    rwa [halg] at h
  · intro ε hε
    have hne : (G6Set lam).Nonempty := Finset.card_pos.mp (by rw [card_G6Set_eq_six hr hlam]; norm_num)
    have h := shoup_orbit_query_lower_bound (G6Set lam) hne queries x_hat hε
    rw [hcard] at h
    have halg : 2 * (ε * (r : ℝ) - 1) / 6 = (ε * (r : ℝ) - 1) / 3 := by ring
    rwa [halg] at h

end ShoupGenericGroupBound
