import Mathlib

/-!
# R18.1: Adaptive Joint M-Target Flat-Recursion Barrier in Lean 4

Formalizes the unconditional adaptive equality-only generic-group lower bound
for solving all `M >= 1` discrete logarithm targets simultaneously over a prime
group `Z/rZ`:
1. Finite affine-flat / hyperplane coincidence lemma (`ZMod r` linear forms).
2. Adaptive decision-tree model with integer-linear combinations of held handles
   and equality-only oracle (`firstMatch : Option (Fin m)`).
3. Flat-recursion tree lemma `U(t, d) <= U(t-1, d) + m_t * U(t-1, d-1)` with
   `U(0, d) = U(t, 0) = 1`.
4. Exact closed form `U(ms, M) = sum_{R=0}^M e_R(ms)` and deterministic/randomized
   probability bounds `Pr[all M solved] <= U / r^M`.
5. Exact `M = 1` specialization recovering `(Nat.choose (t + 2) 2 + 1) / r`.
6. Maclaurin + Chernoff exponential bound `U / r^M <= (e * S / (M * r))^M` and
   kernel-verified query lower bound `t + M + 1 >= sqrt(2 * eps^(1/M) * M * r / e)`.

Zero `sorry`, zero custom axioms, zero `native_decide`.
-/

open scoped BigOperators Classical

namespace AdaptiveMultiTarget

/-! ## 1. Linear Forms and Affine Flats over `(ZMod r)^M` -/

abbrev Vec (r M : ℕ) := Fin M → ZMod r

/-- An affine linear form `a + b · n` on `(ZMod r)^M`. -/
structure Form (r M : ℕ) where
  a : ZMod r
  b : Vec r M
deriving DecidableEq

/-- Evaluate a linear form at secret vector `n`. -/
def Form.eval {r M : ℕ} (f : Form r M) (n : Vec r M) : ZMod r :=
  f.a + ∑ i : Fin M, f.b i * n i

/-- Integer-linear combination of `m` held linear forms. -/
def linComb {r M m : ℕ} (coeff : Fin m → ℤ) (held : Fin m → Form r M) : Form r M where
  a := ∑ j : Fin m, (coeff j : ZMod r) * (held j).a
  b := fun i => ∑ j : Fin m, (coeff j : ZMod r) * (held j).b i

/-- Initial base handle `P` corresponding to `1 + 0 · n`. -/
def baseForm (r M : ℕ) : Form r M where
  a := 1
  b := 0

/-- Target handle `Q_j` corresponding to `0 + e_j · n = n_j`. -/
def targetForm (r M : ℕ) (j : Fin M) : Form r M where
  a := 0
  b := Pi.single j 1

/-- Homomorphism property: `linComb` evaluates to the same integer-linear combination
of the evaluations of the held forms. -/
theorem eval_linComb {r M m : ℕ} (coeff : Fin m → ℤ) (held : Fin m → Form r M) (n : Vec r M) :
    (linComb coeff held).eval n = ∑ j : Fin m, (coeff j : ZMod r) * (held j).eval n := by
  simp only [Form.eval, linComb, mul_add, Finset.sum_add_distrib]
  congr 1
  simp only [Finset.sum_mul, mul_assoc]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [Finset.mul_sum]

/-- Evaluation of `baseForm` is `1`. -/
theorem eval_baseForm {r M : ℕ} (n : Vec r M) : (baseForm r M).eval n = 1 := by
  simp [Form.eval, baseForm]

/-- Evaluation of `targetForm j` is `n j`. -/
theorem eval_targetForm {r M : ℕ} (j : Fin M) (n : Vec r M) : (targetForm r M j).eval n = n j := by
  simp [Form.eval, targetForm, Pi.single_apply]

/-- Linear functional part of `f₁ - f₂`. -/
def diffLin {r M : ℕ} [Fact (Nat.Prime r)] (f₁ f₂ : Form r M) :
    Vec r M →ₗ[ZMod r] ZMod r where
  toFun v := ∑ i : Fin M, (f₁.b i - f₂.b i) * v i
  map_add' u v := by
    simp only [Pi.add_apply, mul_add, Finset.sum_add_distrib]
  map_smul' c v := by
    simp only [Pi.smul_apply, smul_eq_mul, RingHom.id_apply, Finset.mul_sum]
    refine Finset.sum_congr rfl fun i _ => by ring

theorem eval_eq_iff_diffLin {r M : ℕ} [Fact (Nat.Prime r)]
    (f₁ f₂ : Form r M) (n : Vec r M) :
    f₁.eval n = f₂.eval n ↔ (f₁.a - f₂.a) + diffLin f₁ f₂ n = 0 := by
  have h : f₁.eval n - f₂.eval n = (f₁.a - f₂.a) + diffLin f₁ f₂ n := by
    simp only [Form.eval, diffLin, LinearMap.coe_mk, AddHom.coe_mk]
    have hsum :
        (∑ i : Fin M, f₁.b i * n i) - (∑ i : Fin M, f₂.b i * n i) =
          ∑ i : Fin M, (f₁.b i - f₂.b i) * n i := by
      rw [← Finset.sum_sub_distrib]
      refine Finset.sum_congr rfl fun i _ => by ring
    linear_combination hsum
  rw [← sub_eq_zero, h]

/-- Point set of the affine flat `x₀ + W` in `(ZMod r)^M`. -/
def flatSet {r M : ℕ} [Fact (Nat.Prime r)]
    (x₀ : Vec r M) (W : Submodule (ZMod r) (Vec r M)) : Set (Vec r M) :=
  { n | n - x₀ ∈ W }

/-- Finite set of points in an affine flat `x₀ + W`. -/
noncomputable def flatFinset {r M : ℕ} [Fact (Nat.Prime r)]
    (x₀ : Vec r M) (W : Submodule (ZMod r) (Vec r M)) : Finset (Vec r M) :=
  Finset.univ.filter fun n => n - x₀ ∈ W

theorem mem_flatFinset {r M : ℕ} [Fact (Nat.Prime r)]
    {x₀ : Vec r M} {W : Submodule (ZMod r) (Vec r M)} {n : Vec r M} :
    n ∈ flatFinset x₀ W ↔ n - x₀ ∈ W := by
  simp [flatFinset]

theorem flatFinset_top {r M : ℕ} [Fact (Nat.Prime r)] (x₀ : Vec r M) :
    flatFinset x₀ (⊤ : Submodule (ZMod r) (Vec r M)) = Finset.univ := by
  ext n
  simp [flatFinset]

theorem card_flatFinset_zero {r M : ℕ} [Fact (Nat.Prime r)]
    (x₀ : Vec r M) (W : Submodule (ZMod r) (Vec r M))
    (h0 : Module.finrank (ZMod r) W = 0) :
    (flatFinset x₀ W).card = 1 := by
  have hbot : W = ⊥ := Submodule.finrank_eq_zero.mp h0
  have hsub : flatFinset x₀ W = {x₀} := by
    ext n
    simp [flatFinset, hbot, sub_eq_zero]
  rw [hsub, Finset.card_singleton]

/-- **Finite Hyperplane Lemma on an Affine Flat**:
Given any two forms `f₁, f₂` and any affine flat `x₀ + W` of dimension `d`,
either `f₁` and `f₂` coincide everywhere on `x₀ + W`, or nowhere on `x₀ + W`,
or their coincidence locus inside `x₀ + W` is an affine flat `x₁ + W'` of
dimension `d - 1` (with `W' ≤ W` and `finrank W' + 1 = finrank W`). -/
theorem hyperplane_trichotomy_on_flat {r M : ℕ} [Fact (Nat.Prime r)]
    (f₁ f₂ : Form r M) (x₀ : Vec r M) (W : Submodule (ZMod r) (Vec r M)) :
    (∀ n ∈ flatFinset x₀ W, f₁.eval n = f₂.eval n) ∨
    (∀ n ∈ flatFinset x₀ W, f₁.eval n ≠ f₂.eval n) ∨
    (∃ (x₁ : Vec r M) (W' : Submodule (ZMod r) (Vec r M)),
      W' ≤ W ∧ Module.finrank (ZMod r) W' + 1 = Module.finrank (ZMod r) W ∧
      (flatFinset x₀ W).filter (fun n => f₁.eval n = f₂.eval n) = flatFinset x₁ W') := by
  let φ := diffLin f₁ f₂
  let ψ : W →ₗ[ZMod r] ZMod r := φ.domRestrict W
  by_cases hψ : ψ = 0
  · -- Constant difference on the flat: either everywhere or nowhere
    have hconst : ∀ n ∈ flatFinset x₀ W, φ (n - x₀) = 0 := by
      intro n hn
      have hw : n - x₀ ∈ W := mem_flatFinset.mp hn
      have h0 := LinearMap.congr_fun hψ ⟨n - x₀, hw⟩
      simpa [ψ] using h0
    by_cases h0 : (f₁.a - f₂.a) + φ x₀ = 0
    · left
      intro n hn
      rw [eval_eq_iff_diffLin]
      have hadd : φ n = φ x₀ + φ (n - x₀) := by
        have := map_add φ x₀ (n - x₀)
        simpa [add_sub_cancel] using this
      rw [hadd, hconst n hn, add_zero]
      exact h0
    · right; left
      intro n hn
      rw [ne_eq, eval_eq_iff_diffLin]
      have hadd : φ n = φ x₀ + φ (n - x₀) := by
        have := map_add φ x₀ (n - x₀)
        simpa [add_sub_cancel] using this
      rw [hadd, hconst n hn, add_zero]
      exact h0
  · -- Nonzero linear functional on W: coincidence locus is a codimension-1 flat
    right; right
    have hex : ∃ w : W, ψ w ≠ 0 := by
      by_contra h
      push Not at h
      exact hψ (LinearMap.ext h)
    rcases hex with ⟨w₁, hw₁⟩
    -- Surjectivity of ψ
    have hsurj : Function.Surjective ψ := by
      intro c
      refine ⟨(c * (ψ w₁)⁻¹) • w₁, ?_⟩
      rw [map_smul, smul_eq_mul, mul_assoc, inv_mul_cancel₀ hw₁, mul_one]
    have hrange : LinearMap.range ψ = ⊤ := LinearMap.range_eq_top.mpr hsurj
    -- Dimension of ker ψ is finrank W - 1
    have hrn := LinearMap.finrank_range_add_finrank_ker ψ
    rw [hrange, finrank_top, Module.finrank_self] at hrn
    -- Pick a particular solution w* in W with ψ w* = -((f₁.a - f₂.a) + φ x₀)
    rcases hsurj (-((f₁.a - f₂.a) + φ x₀)) with ⟨wStar, hwStar⟩
    let W' : Submodule (ZMod r) (Vec r M) := (LinearMap.ker ψ).map W.subtype
    have hW'le : W' ≤ W := Submodule.map_subtype_le W (LinearMap.ker ψ)
    have hfinW' : Module.finrank (ZMod r) W' = Module.finrank (ZMod r) (LinearMap.ker ψ) :=
      (Submodule.equivMapOfInjective W.subtype Subtype.val_injective (LinearMap.ker ψ)).finrank_eq.symm
    refine ⟨x₀ + wStar.1, W', hW'le, ?_, ?_⟩
    · omega
    · ext n
      simp only [Finset.mem_filter, mem_flatFinset, eval_eq_iff_diffLin]
      constructor
      · rintro ⟨hnW, hzero⟩
        have hdiffW : n - (x₀ + wStar.1) ∈ W := by
          have hsub : n - (x₀ + wStar.1) = (n - x₀) - wStar.1 := by abel
          rw [hsub]
          exact W.sub_mem hnW wStar.2
        refine ⟨⟨n - (x₀ + wStar.1), hdiffW⟩, ?_, rfl⟩
        change φ (n - (x₀ + wStar.1)) = 0
        have hlin : φ n = φ (x₀ + wStar.1) + φ (n - (x₀ + wStar.1)) := by
          have := map_add φ (x₀ + wStar.1) (n - (x₀ + wStar.1))
          rw [add_sub_cancel] at this
          exact this
        have hφx : φ (x₀ + wStar.1) = φ x₀ + φ wStar.1 := map_add φ x₀ wStar.1
        have hwStar' : φ wStar.1 = -((f₁.a - f₂.a) + φ x₀) := hwStar
        have : (f₁.a - f₂.a) + (φ x₀ + φ wStar.1 + φ (n - (x₀ + wStar.1))) = 0 := by
          rw [← hφx, ← hlin]; exact hzero
        rw [hwStar'] at this
        linear_combination this
      · rintro ⟨⟨u, huW⟩, huKer, heq_u⟩
        have huφ : φ u = 0 := huKer
        have hsub_eq : n - x₀ = wStar.1 + u := by
          have : u = n - (x₀ + wStar.1) := heq_u
          rw [this]; abel
        have hnW : n - x₀ ∈ W := by
          rw [hsub_eq]
          exact W.add_mem wStar.2 huW
        refine ⟨hnW, ?_⟩
        have hφn : φ n = φ x₀ + φ wStar.1 + φ u := by
          have hn_eq : n = x₀ + (wStar.1 + u) := by
            have : n - x₀ = wStar.1 + u := hsub_eq
            rw [← this]; abel
          rw [hn_eq, map_add, map_add, add_assoc]
        have hwStar' : φ wStar.1 = -((f₁.a - f₂.a) + φ x₀) := hwStar
        rw [hφn, hwStar', huφ]
        ring

/-- **Part (1a): Same-slope forms coincide everywhere or nowhere on `(ZMod r)^M`.** -/
theorem same_slope_coincide_const {r M : ℕ} [Fact (Nat.Prime r)]
    (f₁ f₂ : Form r M) (hb : f₁.b = f₂.b) :
    (∀ n : Vec r M, f₁.eval n = f₂.eval n) ∨ (∀ n : Vec r M, f₁.eval n ≠ f₂.eval n) := by
  by_cases ha : f₁.a = f₂.a
  · left; intro n; simp [Form.eval, ha, hb]
  · right; intro n; simp [Form.eval, hb]; exact ha

/-- **Part (1b): Distinct-slope forms coincide on an affine hyperplane of dimension `M - 1`.** -/
theorem distinct_slope_hyperplane {r M : ℕ} [Fact (Nat.Prime r)]
    (f₁ f₂ : Form r M) (hb : f₁.b ≠ f₂.b) :
    ∃ (x₁ : Vec r M) (W' : Submodule (ZMod r) (Vec r M)),
      Module.finrank (ZMod r) W' + 1 = M ∧
      Finset.univ.filter (fun n : Vec r M => f₁.eval n = f₂.eval n) = flatFinset x₁ W' := by
  have htri := hyperplane_trichotomy_on_flat f₁ f₂ 0 (⊤ : Submodule (ZMod r) (Vec r M))
  have hfinTop : Module.finrank (ZMod r) (⊤ : Submodule (ZMod r) (Vec r M)) = M := by
    rw [finrank_top, Module.finrank_fin_fun]
  have hφne : diffLin f₁ f₂ ≠ 0 := by
    intro h0
    apply hb
    ext i
    have hi := LinearMap.congr_fun h0 (Pi.single i (1 : ZMod r))
    simp only [diffLin, LinearMap.coe_mk, AddHom.coe_mk, LinearMap.zero_apply,
      Pi.single_apply, mul_ite, mul_one, mul_zero, Finset.sum_ite_eq', Finset.mem_univ,
      ite_true] at hi
    exact sub_eq_zero.mp hi
  rcases htri with hall | hnone | ⟨x₁, W', _, hdim, hset⟩
  · exfalso
    have hdiff0 : ∀ v : Vec r M, diffLin f₁ f₂ v = 0 := by
      intro v
      have h1 := (eval_eq_iff_diffLin f₁ f₂ v).mp (hall v (by simp [flatFinset]))
      have h0 := (eval_eq_iff_diffLin f₁ f₂ 0).mp (hall 0 (by simp [flatFinset]))
      rw [map_zero, add_zero] at h0
      rw [h0, zero_add] at h1
      exact h1
    exact hφne (LinearMap.ext hdiff0)
  · exfalso
    have hex : ∃ v : Vec r M, diffLin f₁ f₂ v ≠ 0 := by
      by_contra h; push Not at h; exact hφne (LinearMap.ext h)
    rcases hex with ⟨v, hv⟩
    let n := (-(f₁.a - f₂.a) * (diffLin f₁ f₂ v)⁻¹) • v
    have hsol : f₁.eval n = f₂.eval n := by
      rw [eval_eq_iff_diffLin]
      simp only [n, map_smul, smul_eq_mul, mul_assoc, inv_mul_cancel₀ hv, mul_one, add_neg_cancel]
    exact hnone n (by simp [flatFinset]) hsol
  · refine ⟨x₁, W', by omega, ?_⟩
    simpa [flatFinset_top] using hset

/-! ## 2. Adaptive Equality-Only Linear-Form Algorithms -/

/-- Index of the first element in `held : Fin m → Form r M` whose evaluation at `n`
equals `q.eval n`, or `none` if `q.eval n` is new. -/
noncomputable def firstMatch {r M m : ℕ} (held : Fin m → Form r M) (q : Form r M)
    (n : Vec r M) : Option (Fin m) :=
  (List.finRange m).find? fun i => decide (q.eval n = (held i).eval n)

theorem firstMatch_eq_some_iff {r M m : ℕ} (held : Fin m → Form r M) (q : Form r M)
    (n : Vec r M) (i : Fin m) :
    firstMatch held q n = some i ↔
      q.eval n = (held i).eval n ∧ ∀ j : Fin m, j < i → q.eval n ≠ (held j).eval n := by
  unfold firstMatch
  rw [List.find?_eq_some_iff_append]
  constructor
  · rintro ⟨hi, xs, ys, hsplit, hbefore⟩
    refine ⟨of_decide_eq_true hi, fun j hj => ?_⟩
    intro heq
    have hmem_all : j ∈ List.finRange m := List.mem_finRange j
    rw [hsplit] at hmem_all
    have hnodup : (xs ++ i :: ys).Nodup := hsplit ▸ List.nodup_finRange m
    have hsorted : (xs ++ i :: ys).Pairwise (· < ·) := hsplit ▸ List.pairwise_lt_finRange m
    have hjxs : j ∈ xs := by
      rcases List.mem_append.mp hmem_all with h | h
      · exact h
      · rcases List.mem_cons.mp h with rfl | hys
        · exact absurd hj (lt_irrefl _)
        · have hpair := List.pairwise_append.mp hsorted
          have hi_lt : ∀ y ∈ ys, i < y := (List.pairwise_cons.mp hpair.2.1).1
          exact absurd (lt_trans hj (hi_lt j hys)) (lt_irrefl _)
    have hbf := hbefore j hjxs
    simp [heq] at hbf
  · rintro ⟨hi, hlt⟩
    refine ⟨decide_eq_true hi, (List.finRange m).take i.1, (List.finRange m).drop (i.1 + 1), ?_, ?_⟩
    · have hget : (List.finRange m)[i.1]'(by simp) = i := by simp
      have hlen : i.1 < (List.finRange m).length := by simp
      conv_lhs => rw [← List.take_append_drop i.1 (List.finRange m)]
      congr 1
      rw [List.drop_eq_getElem_cons hlen, hget]
    · intro j hj
      have hjlt : j < i := by
        rw [List.mem_take_iff_getElem] at hj
        rcases hj with ⟨k, hk, hget⟩
        have hklt : k < i.1 := lt_of_lt_of_le hk (Nat.min_le_left _ _)
        have hkj : j = ⟨k, lt_trans hklt i.2⟩ := by
          rw [← hget]; simp
        rw [hkj]
        exact hklt
      simp [hlt j hjlt]

theorem firstMatch_eq_none_iff {r M m : ℕ} (held : Fin m → Form r M) (q : Form r M)
    (n : Vec r M) :
    firstMatch held q n = none ↔ ∀ i : Fin m, q.eval n ≠ (held i).eval n := by
  unfold firstMatch
  rw [List.find?_eq_none]
  simp [List.mem_finRange]

/-- Append a newly queried form `q` to `held : Fin m → Form r M`. -/
def snocForm {r M m : ℕ} (held : Fin m → Form r M) (q : Form r M) : Fin (m + 1) → Form r M :=
  Fin.snoc held q

/-- An adaptive equality-only linear-form decision tree holding `m` forms with `t`
remaining adaptive queries, outputting a simultaneous guess in `(ZMod r)^M`. -/
inductive AdaptiveTree (r M : ℕ) : (m : ℕ) → (t : ℕ) → Type where
  | leaf {m : ℕ} (guess : Vec r M) : AdaptiveTree r M m 0
  | query {m t : ℕ}
      (coeff : Fin m → ℤ)
      (onNew : AdaptiveTree r M (m + 1) t)
      (onHit : Fin m → AdaptiveTree r M (m + 1) t) :
      AdaptiveTree r M m (t + 1)

/-- Execute an `AdaptiveTree` on secret `n` starting from `held`. -/
noncomputable def AdaptiveTree.run {r M m t : ℕ} :
    AdaptiveTree r M m t → (Fin m → Form r M) → Vec r M → Vec r M
  | .leaf g, _, _ => g
  | .query coeff onNew onHit, held, n =>
      let q := linComb coeff held
      let held' := snocForm held q
      match firstMatch held q n with
      | none => onNew.run held' n
      | some i => (onHit i).run held' n

/-- A general step-tree where the query form at each step is arbitrary (used for the
initial handle revelation phase inserting `Q_1, ..., Q_M` against `{P}` as well as
arbitrary linear-form queries). Every `AdaptiveTree` embeds into `FormTree`. -/
inductive FormTree (r M : ℕ) : (m : ℕ) → (t : ℕ) → Type where
  | leaf {m : ℕ} (guess : Vec r M) : FormTree r M m 0
  | step {m t : ℕ}
      (q : Form r M)
      (onNew : FormTree r M (m + 1) t)
      (onHit : Fin m → FormTree r M (m + 1) t) :
      FormTree r M m (t + 1)

/-- Execute a `FormTree` on secret `n` starting from `held`. -/
noncomputable def FormTree.run {r M m t : ℕ} :
    FormTree r M m t → (Fin m → Form r M) → Vec r M → Vec r M
  | .leaf g, _, _ => g
  | .step q onNew onHit, held, n =>
      let held' := snocForm held q
      match firstMatch held q n with
      | none => onNew.run held' n
      | some i => (onHit i).run held' n

/-- Embed any `AdaptiveTree` (which queries integer-linear combinations of held handles)
into a `FormTree` given the current held handles. -/
def AdaptiveTree.toFormTree {r M m t : ℕ} :
    AdaptiveTree r M m t → (Fin m → Form r M) → FormTree r M m t
  | .leaf g, _ => .leaf g
  | .query coeff onNew onHit, held =>
      let q := linComb coeff held
      let held' := snocForm held q
      .step q (onNew.toFormTree held') (fun i => (onHit i).toFormTree held')

theorem AdaptiveTree.toFormTree_run {r M m t : ℕ}
    (T : AdaptiveTree r M m t) (held : Fin m → Form r M) (n : Vec r M) :
    (T.toFormTree held).run held n = T.run held n := by
  induction T with
  | leaf g => rfl
  | query coeff onNew onHit ihNew ihHit =>
      simp only [AdaptiveTree.toFormTree, FormTree.run, AdaptiveTree.run]
      cases firstMatch held (linComb coeff held) n with
      | none => exact ihNew _
      | some i => exact ihHit i _

/-! ## 3. Flat-Recursion Bound `U_rec` and Elementary Symmetric Closed Form -/

/-- Exact flat-recursion upper bound `U_rec ms d` for held-size list `ms` and flat dimension `d`. -/
def U_rec : List ℕ → ℕ → ℕ
  | [], _ => 1
  | _, 0 => 1
  | m :: ms, d + 1 => U_rec ms (d + 1) + m * U_rec ms d

/-- Elementary symmetric polynomial `e_R(ms)` of degree `R` evaluated on `ms`. -/
def elemSym : List ℕ → ℕ → ℕ
  | _, 0 => 1
  | [], _ + 1 => 0
  | m :: ms, R + 1 => elemSym ms (R + 1) + m * elemSym ms R

theorem U_rec_nil (d : ℕ) : U_rec [] d = 1 := rfl

theorem U_rec_zero (ms : List ℕ) : U_rec ms 0 = 1 := by
  cases ms <;> rfl

theorem U_rec_cons (m : ℕ) (ms : List ℕ) (d : ℕ) :
    U_rec (m :: ms) (d + 1) = U_rec ms (d + 1) + m * U_rec ms d := rfl

/-- **Exact Closed Form (Part 3a):** `U_rec ms d = ∑_{R=0}^d e_R(ms)`. -/
theorem U_rec_eq_sum_elemSym (ms : List ℕ) (d : ℕ) :
    U_rec ms d = ∑ R ∈ Finset.range (d + 1), elemSym ms R := by
  induction ms generalizing d with
  | nil =>
      rw [U_rec_nil, Finset.sum_range_succ']
      simp [elemSym]
  | cons m ms ih =>
      cases d with
      | zero =>
          simp [U_rec, elemSym]
      | succ d =>
          rw [U_rec_cons, ih (d + 1), ih d]
          rw [Finset.sum_range_succ' (fun R => elemSym (m :: ms) R) (d + 1)]
          simp only [elemSym, Finset.sum_add_distrib, ← Finset.mul_sum]
          rw [Finset.sum_range_succ' (fun R => elemSym ms R) (d + 1)]
          simp only [elemSym]
          ring

/-- Symmetry of `elemSym` under list append with a single element at the end. -/
theorem elemSym_append_singleton (ms : List ℕ) (m : ℕ) (R : ℕ) :
    elemSym (ms ++ [m]) R =
      match R with
      | 0 => 1
      | R' + 1 => elemSym ms (R' + 1) + m * elemSym ms R' := by
  induction ms generalizing R with
  | nil =>
      cases R with
      | zero => rfl
      | succ R' =>
          cases R' <;> simp [elemSym]
  | cons a ms ih =>
      cases R with
      | zero => simp [elemSym]
      | succ R' =>
          simp only [List.cons_append, elemSym]
          rw [ih (R' + 1), ih R']
          cases R' with
          | zero => simp [elemSym]; ring
          | succ R'' => simp only [elemSym]; ring

/-- **Snoc Tree Recurrence (Part 2 form):** `U_rec (ms ++ [m_t]) (d + 1) = U_rec ms (d + 1) + m_t * U_rec ms d`. -/
theorem U_rec_snoc (ms : List ℕ) (m_t d : ℕ) :
    U_rec (ms ++ [m_t]) (d + 1) = U_rec ms (d + 1) + m_t * U_rec ms d := by
  rw [U_rec_eq_sum_elemSym, U_rec_eq_sum_elemSym, U_rec_eq_sum_elemSym]
  rw [Finset.sum_range_succ' (fun R => elemSym (ms ++ [m_t]) R) (d + 1)]
  have h1 : ∀ R ∈ Finset.range (d + 1),
      elemSym (ms ++ [m_t]) (R + 1) = elemSym ms (R + 1) + m_t * elemSym ms R := by
    intro R _; exact elemSym_append_singleton ms m_t (R + 1)
  rw [Finset.sum_congr rfl h1, Finset.sum_add_distrib, ← Finset.mul_sum]
  rw [Finset.sum_range_succ' (fun R => elemSym ms R) (d + 1)]
  simp only [elemSym]
  ring

theorem U_rec_mono_dim (ms : List ℕ) {d₁ d₂ : ℕ} (h : d₁ ≤ d₂) :
    U_rec ms d₁ ≤ U_rec ms d₂ := by
  rw [U_rec_eq_sum_elemSym, U_rec_eq_sum_elemSym]
  exact Finset.sum_le_sum_of_subset (Finset.range_mono (Nat.succ_le_succ h))

/-- Held-size sequence `[m, m+1, ..., m+t-1]` of length `t`. -/
def heldSizes (m t : ℕ) : List ℕ :=
  List.range' m t

theorem heldSizes_zero (m : ℕ) : heldSizes m 0 = [] := rfl

theorem heldSizes_succ (m t : ℕ) : heldSizes m (t + 1) = m :: heldSizes (m + 1) t := rfl

/-! ## 4. The Tree Lemma (Part 2) -/

/-- Number of secrets inside a finite set `S` on which `T` guesses `n` correctly. -/
noncomputable def solvedCount {r M m t : ℕ} (T : FormTree r M m t)
    (held : Fin m → Form r M) (S : Finset (Vec r M)) : ℕ :=
  (S.filter fun n => T.run held n = n).card

/-- **Tree Lemma on Affine Flats (Part 2):**
For any `FormTree` with `t` steps starting from `m` held handles, the number of secrets
in a `d`-dimensional affine flat `x₀ + W` solved by `T` is at most `U_rec (heldSizes m t) d`. -/
theorem solvedCount_on_flat_le {r M : ℕ} [Fact (Nat.Prime r)] :
    ∀ {m t : ℕ} (T : FormTree r M m t) (held : Fin m → Form r M)
      (x₀ : Vec r M) (W : Submodule (ZMod r) (Vec r M)) (d : ℕ),
      Module.finrank (ZMod r) W = d →
      solvedCount T held (flatFinset x₀ W) ≤ U_rec (heldSizes m t) d
  | m, 0, .leaf g, held, x₀, W, d, _ => by
      simp only [solvedCount, FormTree.run, heldSizes_zero, U_rec_nil]
      calc ((flatFinset x₀ W).filter fun n => g = n).card
          ≤ ({g} : Finset (Vec r M)).card := by
            refine Finset.card_le_card ?_
            intro n hn
            simp only [Finset.mem_filter] at hn
            simp [hn.2]
        _ = 1 := Finset.card_singleton g
  | m, t + 1, .step q onNew onHit, held, x₀, W, 0, hdim => by
      simp only [solvedCount, U_rec_zero]
      calc ((flatFinset x₀ W).filter fun n => (FormTree.step q onNew onHit).run held n = n).card
          ≤ (flatFinset x₀ W).card := Finset.card_filter_le _ _
        _ = 1 := card_flatFinset_zero x₀ W hdim
  | m, t + 1, .step q onNew onHit, held, x₀, W, d + 1, hdim => by
      let F := flatFinset x₀ W
      let held' := snocForm held q
      -- Partition solved secrets in F by `firstMatch held q n : Option (Fin m)`
      have hpart :
          solvedCount (FormTree.step q onNew onHit) held F ≤
            ((F.filter fun n => firstMatch held q n = none).filter
              fun n => onNew.run held' n = n).card +
            ∑ i : Fin m,
              ((F.filter fun n => firstMatch held q n = some i).filter
                fun n => (onHit i).run held' n = n).card := by
        unfold solvedCount
        have hsub :
            (F.filter fun n => (FormTree.step q onNew onHit).run held n = n) ⊆
              ((F.filter fun n => firstMatch held q n = none).filter
                fun n => onNew.run held' n = n) ∪
              Finset.univ.biUnion (fun i : Fin m =>
                (F.filter fun n => firstMatch held q n = some i).filter
                  fun n => (onHit i).run held' n = n) := by
          intro n hn
          simp only [Finset.mem_filter, FormTree.run] at hn
          rcases hn with ⟨hnF, hrun⟩
          cases hfm : firstMatch held q n with
          | none =>
              rw [hfm] at hrun
              exact Finset.mem_union_left _ (by simp [hnF, hfm, hrun, held'])
          | some i =>
              rw [hfm] at hrun
              refine Finset.mem_union_right _ ?_
              exact Finset.mem_biUnion.mpr ⟨i, Finset.mem_univ i, by simp [hnF, hfm, hrun, held']⟩
        calc (F.filter fun n => (FormTree.step q onNew onHit).run held n = n).card
            ≤ (((F.filter fun n => firstMatch held q n = none).filter
                fun n => onNew.run held' n = n) ∪
              Finset.univ.biUnion (fun i : Fin m =>
                (F.filter fun n => firstMatch held q n = some i).filter
                  fun n => (onHit i).run held' n = n)).card := Finset.card_le_card hsub
          _ ≤ ((F.filter fun n => firstMatch held q n = none).filter
                fun n => onNew.run held' n = n).card +
              (Finset.univ.biUnion (fun i : Fin m =>
                (F.filter fun n => firstMatch held q n = some i).filter
                  fun n => (onHit i).run held' n = n)).card := Finset.card_union_le _ _
          _ ≤ ((F.filter fun n => firstMatch held q n = none).filter
                fun n => onNew.run held' n = n).card +
              ∑ i : Fin m,
                ((F.filter fun n => firstMatch held q n = some i).filter
                  fun n => (onHit i).run held' n = n).card :=
              Nat.add_le_add_left (Finset.card_biUnion_le) _
      -- Bound any single branch i where q does NOT coincide everywhere with held i on F
      have hbranch_nonall :
          ∀ i : Fin m,
            ¬ (∀ n ∈ F, q.eval n = (held i).eval n) →
            ((F.filter fun n => firstMatch held q n = some i).filter
              fun n => (onHit i).run held' n = n).card ≤ U_rec (heldSizes (m + 1) t) d := by
        intro i hnotall
        rcases hyperplane_trichotomy_on_flat q (held i) x₀ W with hall | hnone | ⟨x₁, W', _, hdim', hset⟩
        · exact absurd hall hnotall
        · have hempty : (F.filter fun n => firstMatch held q n = some i) = ∅ := by
            rw [Finset.filter_eq_empty_iff]
            intro n hn hfm
            exact hnone n hn ((firstMatch_eq_some_iff held q n i).mp hfm).1
          rw [hempty]; simp
        · have hsub :
              ((F.filter fun n => firstMatch held q n = some i).filter
                fun n => (onHit i).run held' n = n) ⊆
              (flatFinset x₁ W').filter fun n => (onHit i).run held' n = n := by
            intro n hn
            simp only [Finset.mem_filter] at hn ⊢
            have heq : q.eval n = (held i).eval n :=
              ((firstMatch_eq_some_iff held q n i).mp hn.1.2).1
            have hn' : n ∈ F.filter (fun n => q.eval n = (held i).eval n) :=
              Finset.mem_filter.mpr ⟨hn.1.1, heq⟩
            rw [hset] at hn'
            exact ⟨hn', hn.2⟩
          calc ((F.filter fun n => firstMatch held q n = some i).filter
                  fun n => (onHit i).run held' n = n).card
              ≤ ((flatFinset x₁ W').filter fun n => (onHit i).run held' n = n).card :=
                Finset.card_le_card hsub
            _ ≤ U_rec (heldSizes (m + 1) t) d :=
                solvedCount_on_flat_le (onHit i) held' x₁ W' d (by omega)
      -- Split on whether SOME index i coincides with q everywhere on F
      by_cases hexAll : ∃ i : Fin m, ∀ n ∈ F, q.eval n = (held i).eval n
      · -- Let i₀ be the smallest index where q coincides with held i₀ everywhere on F
        let P : ℕ → Prop := fun k => ∃ hk : k < m, ∀ n ∈ F, q.eval n = (held ⟨k, hk⟩).eval n
        have hexN : ∃ k, P k := by
          rcases hexAll with ⟨i, hi⟩
          exact ⟨i.1, i.2, hi⟩
        let k₀ := Nat.find hexN
        have hk₀P : P k₀ := Nat.find_spec hexN
        rcases hk₀P with ⟨hk₀lt, hk₀all⟩
        let i₀ : Fin m := ⟨k₀, hk₀lt⟩
        have hmin : ∀ j : Fin m, j < i₀ → ¬ (∀ n ∈ F, q.eval n = (held j).eval n) := by
          intro j hj hallj
          exact Nat.find_min hexN hj ⟨j.2, hallj⟩
        -- The `none` branch is empty
        have hnone_empty : (F.filter fun n => firstMatch held q n = none) = ∅ := by
          rw [Finset.filter_eq_empty_iff]
          intro n hn hfm
          exact (firstMatch_eq_none_iff held q n).mp hfm i₀ (hk₀all n hn)
        -- Every branch `j > i₀` is empty
        have hgt_empty : ∀ j : Fin m, i₀ < j →
            (F.filter fun n => firstMatch held q n = some j) = ∅ := by
          intro j hj
          rw [Finset.filter_eq_empty_iff]
          intro n hn hfm
          exact ((firstMatch_eq_some_iff held q n j).mp hfm).2 i₀ hj (hk₀all n hn)
        -- Branch `i₀` is bounded by `U_rec (heldSizes (m+1) t) (d+1)`
        have hi₀_bound :
            ((F.filter fun n => firstMatch held q n = some i₀).filter
              fun n => (onHit i₀).run held' n = n).card ≤ U_rec (heldSizes (m + 1) t) (d + 1) := by
          calc ((F.filter fun n => firstMatch held q n = some i₀).filter
                  fun n => (onHit i₀).run held' n = n).card
              ≤ (F.filter fun n => (onHit i₀).run held' n = n).card := by
                refine Finset.card_le_card ?_
                intro n hn; simp only [Finset.mem_filter] at hn ⊢; exact ⟨hn.1.1, hn.2⟩
            _ ≤ U_rec (heldSizes (m + 1) t) (d + 1) :=
                solvedCount_on_flat_le (onHit i₀) held' x₀ W (d + 1) hdim
        -- Sum over all j : Fin m
        have hsum_le :
            ∑ j : Fin m,
              ((F.filter fun n => firstMatch held q n = some j).filter
                fun n => (onHit j).run held' n = n).card
              ≤ U_rec (heldSizes (m + 1) t) (d + 1) + m * U_rec (heldSizes (m + 1) t) d := by
          rw [← Finset.add_sum_erase _ _ (Finset.mem_univ i₀)]
          refine Nat.add_le_add hi₀_bound ?_
          calc ∑ j ∈ Finset.univ.erase i₀,
                  ((F.filter fun n => firstMatch held q n = some j).filter
                    fun n => (onHit j).run held' n = n).card
              ≤ ∑ _j ∈ Finset.univ.erase i₀, U_rec (heldSizes (m + 1) t) d := by
                refine Finset.sum_le_sum fun j hj => ?_
                have hne : j ≠ i₀ := (Finset.mem_erase.mp hj).1
                rcases lt_or_gt_of_ne hne with hlt | hgt
                · exact hbranch_nonall j (hmin j hlt)
                · rw [hgt_empty j hgt]; simp
            _ = (Finset.univ.erase i₀).card * U_rec (heldSizes (m + 1) t) d := by
                rw [Finset.sum_const, smul_eq_mul]
            _ ≤ m * U_rec (heldSizes (m + 1) t) d := by
                refine Nat.mul_le_mul_right _ ?_
                calc (Finset.univ.erase i₀).card ≤ (Finset.univ : Finset (Fin m)).card :=
                      Finset.card_le_card (Finset.erase_subset _ _)
                  _ = m := Fintype.card_fin m
        rw [hnone_empty] at hpart
        simp only [Finset.filter_empty, Finset.card_empty, zero_add] at hpart
        exact le_trans hpart hsum_le
      · -- No index coincides everywhere with q on F
        push Not at hexAll
        have hnew_le :
            ((F.filter fun n => firstMatch held q n = none).filter
              fun n => onNew.run held' n = n).card ≤ U_rec (heldSizes (m + 1) t) (d + 1) := by
          calc ((F.filter fun n => firstMatch held q n = none).filter
                  fun n => onNew.run held' n = n).card
              ≤ (F.filter fun n => onNew.run held' n = n).card := by
                refine Finset.card_le_card ?_
                intro n hn; simp only [Finset.mem_filter] at hn ⊢; exact ⟨hn.1.1, hn.2⟩
            _ ≤ U_rec (heldSizes (m + 1) t) (d + 1) :=
                solvedCount_on_flat_le onNew held' x₀ W (d + 1) hdim
        have hhit_le :
            ∑ i : Fin m,
              ((F.filter fun n => firstMatch held q n = some i).filter
                fun n => (onHit i).run held' n = n).card
              ≤ m * U_rec (heldSizes (m + 1) t) d := by
          calc ∑ i : Fin m,
                  ((F.filter fun n => firstMatch held q n = some i).filter
                    fun n => (onHit i).run held' n = n).card
              ≤ ∑ _i : Fin m, U_rec (heldSizes (m + 1) t) d := by
                refine Finset.sum_le_sum fun i _ => ?_
                exact hbranch_nonall i (by
                  intro hall
                  rcases hexAll i with ⟨n, hn, hne⟩
                  exact hne (hall n hn))
            _ = m * U_rec (heldSizes (m + 1) t) d := by
                rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, smul_eq_mul]
        exact le_trans hpart (Nat.add_le_add hnew_le hhit_le)

/-! ## 5. Full M-Target Adaptive Model (Initial Handles `P, Q_1..Q_M` + `t` Adaptive Queries) -/

/-- A full `t`-query adaptive `M`-target algorithm: starting from `P = (1, 0)`,
it observes the equality-oracle revelations of `Q_1, ..., Q_M` (giving the complete
pairwise equality pattern among `{P, Q_1, ..., Q_M}` in `M` fixed steps of sizes `1..M`),
and then performs `t` adaptive integer-linear-combination queries (of sizes `M+1..M+t`).
We represent this cleanly as a `FormTree r M 1 (M + t)` whose `t` adaptive steps come from
an `AdaptiveTree r M (M + 1) t` after the `M` initial handle steps. -/
def initialHeld (r M : ℕ) : Fin 1 → Form r M := fun _ => baseForm r M

/-- Lift a `t`-query adaptive algorithm (starting from `M + 1` handles, indexed by the
equality history of `Q_1..Q_M`) into a `FormTree r M 1 (M + t)`. More generally, any
deterministic adaptive algorithm with `M` initial target revelations and `t` adaptive
queries is a `FormTree r M 1 (M + t)` (or for a fixed initial phase, an `AdaptiveTree`). -/
noncomputable def allSolvedProb {r M m t : ℕ} [Fact (Nat.Prime r)]
    (T : FormTree r M m t) (held : Fin m → Form r M) : ℝ :=
  ((Finset.univ.filter fun n : Vec r M => T.run held n = n).card : ℝ) / (r : ℝ) ^ M

/-- Deterministic counting bound for ANY `FormTree r M m t` on `(ZMod r)^M`. -/
theorem det_solved_card_le {r M m t : ℕ} [Fact (Nat.Prime r)]
    (T : FormTree r M m t) (held : Fin m → Form r M) :
    (Finset.univ.filter fun n : Vec r M => T.run held n = n).card ≤
      ∑ R ∈ Finset.range (M + 1), elemSym (heldSizes m t) R := by
  have hfin : Module.finrank (ZMod r) (⊤ : Submodule (ZMod r) (Vec r M)) = M := by
    rw [finrank_top, Module.finrank_fin_fun]
  have h := solvedCount_on_flat_le T held 0 (⊤ : Submodule (ZMod r) (Vec r M)) M hfin
  rw [flatFinset_top, U_rec_eq_sum_elemSym] at h
  exact h

/-- **Deterministic All-M-Targets Probability Bound (Part 3b):**
For any `t`-step `FormTree` starting from `m` held handles (in particular, `m = 1`
with `M + t` total steps covering initial handles `P, Q_1..Q_M` plus `t` adaptive queries,
or `m = M + 1` with `t` adaptive queries):
`Pr[all M solved] <= (∑_{R=0}^M e_R(heldSizes m t)) / r^M`. -/
theorem det_allSolvedProb_le {r M m t : ℕ} [Fact (Nat.Prime r)]
    (T : FormTree r M m t) (held : Fin m → Form r M) :
    allSolvedProb T held ≤
      ((∑ R ∈ Finset.range (M + 1), elemSym (heldSizes m t) R : ℕ) : ℝ) / (r : ℝ) ^ M := by
  unfold allSolvedProb
  have hr : (0 : ℝ) < (r : ℝ) ^ M := by
    have hp : 0 < r := (Fact.out : Nat.Prime r).pos
    positivity
  exact div_le_div_of_nonneg_right (Nat.cast_le.mpr (det_solved_card_le T held)) (le_of_lt hr)

/-- Specialization to `AdaptiveTree` (explicit integer-linear combination queries). -/
theorem adaptive_allSolvedProb_le {r M m t : ℕ} [Fact (Nat.Prime r)]
    (T : AdaptiveTree r M m t) (held : Fin m → Form r M) :
    ((Finset.univ.filter fun n : Vec r M => T.run held n = n).card : ℝ) / (r : ℝ) ^ M ≤
      ((∑ R ∈ Finset.range (M + 1), elemSym (heldSizes m t) R : ℕ) : ℝ) / (r : ℝ) ^ M := by
  have hEq :
      (Finset.univ.filter fun n : Vec r M => T.run held n = n) =
      (Finset.univ.filter fun n : Vec r M => (T.toFormTree held).run held n = n) := by
    ext n
    simp [AdaptiveTree.toFormTree_run]
  rw [hEq]
  exact det_allSolvedProb_le (T.toFormTree held) held

/-- **Randomized All-M-Targets Probability Bound (Part 3c, by averaging):**
For any finite probability distribution `w : Fin K → ℝ` (`w k ≥ 0`, `∑ k, w k = 1`)
over deterministic adaptive algorithms `T k`:
`∑ k, w k * Pr[T k solves all M] <= (∑_{R=0}^M e_R(heldSizes m t)) / r^M`. -/
theorem rand_allSolvedProb_le {r M m t K : ℕ} [Fact (Nat.Prime r)]
    (w : Fin K → ℝ) (hw_nonneg : ∀ k, 0 ≤ w k) (hw_sum : ∑ k : Fin K, w k = 1)
    (T : Fin K → FormTree r M m t) (held : Fin m → Form r M) :
    (∑ k : Fin K, w k * allSolvedProb (T k) held) ≤
      ((∑ R ∈ Finset.range (M + 1), elemSym (heldSizes m t) R : ℕ) : ℝ) / (r : ℝ) ^ M := by
  let B : ℝ := ((∑ R ∈ Finset.range (M + 1), elemSym (heldSizes m t) R : ℕ) : ℝ) / (r : ℝ) ^ M
  calc ∑ k : Fin K, w k * allSolvedProb (T k) held
      ≤ ∑ k : Fin K, w k * B :=
        Finset.sum_le_sum fun k _ => mul_le_mul_of_nonneg_left (det_allSolvedProb_le (T k) held) (hw_nonneg k)
    _ = (∑ k : Fin K, w k) * B := (Finset.sum_mul _ _ _).symm
    _ = B := by rw [hw_sum, one_mul]

/-! ## 6. Exact `M = 1` Specialization Recovering `(C(t+2, 2) + 1) / r` -/

theorem elemSym_one_eq_sum (ms : List ℕ) : elemSym ms 1 = ms.sum := by
  induction ms with
  | nil => rfl
  | cons m ms ih =>
      simp only [elemSym, List.sum_cons, ih, mul_one]
      ring

theorem range'_snoc (a k : ℕ) : List.range' a (k + 1) = List.range' a k ++ [a + k] := by
  induction k generalizing a with
  | zero => simp [List.range']
  | succ k ih =>
      change a :: List.range' (a + 1) (k + 1) = (a :: List.range' (a + 1) k) ++ [a + (k + 1)]
      rw [ih (a + 1), List.cons_append, show a + 1 + k = a + (k + 1) by omega]

theorem sum_heldSizes_one (k : ℕ) : (heldSizes 1 k).sum = Nat.choose (k + 1) 2 := by
  induction k with
  | zero => rfl
  | succ k ih =>
      have hsnoc : heldSizes 1 (k + 1) = heldSizes 1 k ++ [k + 1] := by
        unfold heldSizes
        rw [range'_snoc]
        congr 2
        omega
      rw [hsnoc, List.sum_append, List.sum_singleton, ih]
      have hch : Nat.choose (k + 1 + 1) 2 = Nat.choose (k + 1) 1 + Nat.choose (k + 1) 2 :=
        Nat.choose_succ_succ (k + 1) 1
      rw [hch, Nat.choose_one_right]
      omega

/-- Exact `M = 1` counting value: for initial handles `P, Q_1` plus `t` adaptive queries
(held-size sequence `1, 2, ..., t + 1`), `U_rec (heldSizes 1 (t + 1)) 1 = C(t + 2, 2) + 1`. -/
theorem m1_U_rec_eq_choose_add_one (t : ℕ) :
    ∑ R ∈ Finset.range 2, elemSym (heldSizes 1 (t + 1)) R = Nat.choose (t + 2) 2 + 1 := by
  rw [Finset.sum_range_succ, Finset.sum_range_one]
  simp only [elemSym, elemSym_one_eq_sum, sum_heldSizes_one]
  change 1 + Nat.choose (t + 2) 2 = Nat.choose (t + 2) 2 + 1
  omega

/-- **Exact `M = 1` Deterministic Specialization (Criterion 2):**
Recovers `Pr[solved] <= (Nat.choose (t + 2) 2 + 1) / r`, matching R8/R9. -/
theorem m1_det_allSolvedProb_le {r t : ℕ} [Fact (Nat.Prime r)]
    (T : FormTree r 1 1 (t + 1)) :
    allSolvedProb T (initialHeld r 1) ≤ ((Nat.choose (t + 2) 2 + 1 : ℕ) : ℝ) / (r : ℝ) := by
  have h := det_allSolvedProb_le T (initialHeld r 1)
  rw [m1_U_rec_eq_choose_add_one, pow_one] at h
  exact h

/-- **Exact `M = 1` Randomized Specialization (Criterion 2):**
Recovers `Pr[solved] <= (Nat.choose (t + 2) 2 + 1) / r` for randomized adaptive algorithms. -/
theorem m1_rand_allSolvedProb_le {r t K : ℕ} [Fact (Nat.Prime r)]
    (w : Fin K → ℝ) (hw_nonneg : ∀ k, 0 ≤ w k) (hw_sum : ∑ k : Fin K, w k = 1)
    (T : Fin K → FormTree r 1 1 (t + 1)) :
    (∑ k : Fin K, w k * allSolvedProb (T k) (initialHeld r 1)) ≤
      ((Nat.choose (t + 2) 2 + 1 : ℕ) : ℝ) / (r : ℝ) := by
  have h := rand_allSolvedProb_le w hw_nonneg hw_sum T (initialHeld r 1)
  rw [m1_U_rec_eq_choose_add_one, pow_one] at h
  exact h

/-! ## 7. Maclaurin + Chernoff Exponential Bound and `t = Omega(sqrt(M r / e))` -/

/-- **Maclaurin / Multinomial Bound:** `R! * e_R(ms) <= (ms.sum)^R` for all lists `ms` and `R`. -/
theorem factorial_mul_elemSym_le_sum_pow (ms : List ℕ) (R : ℕ) :
    Nat.factorial R * elemSym ms R ≤ ms.sum ^ R := by
  induction ms generalizing R with
  | nil =>
      cases R with
      | zero => simp [elemSym]
      | succ R' => simp [elemSym]
  | cons m ms ih =>
      cases R with
      | zero => simp [elemSym]
      | succ R' =>
          simp only [elemSym, List.sum_cons, mul_add]
          have h1 : Nat.factorial (R' + 1) * elemSym ms (R' + 1) ≤ ms.sum ^ (R' + 1) :=
            ih (R' + 1)
          have h2 : Nat.factorial (R' + 1) * (m * elemSym ms R') ≤
              (R' + 1) * m * ms.sum ^ R' := by
            rw [Nat.factorial_succ]
            have hih := ih R'
            calc (R' + 1) * Nat.factorial R' * (m * elemSym ms R')
                = (R' + 1) * m * (Nat.factorial R' * elemSym ms R') := by ring
              _ ≤ (R' + 1) * m * ms.sum ^ R' := Nat.mul_le_mul_left _ hih
          have hbin : ms.sum ^ (R' + 1) + (R' + 1) * m * ms.sum ^ R' ≤ (m + ms.sum) ^ (R' + 1) := by
            have hbi := add_pow m ms.sum (R' + 1)
            rw [hbi]
            -- Extract the k = 0 and k = 1 terms from the binomial sum
            have hsplit :
                ∑ k ∈ Finset.range (R' + 2), m ^ k * ms.sum ^ (R' + 1 - k) * (R' + 1).choose k
                  ≥ m ^ 0 * ms.sum ^ (R' + 1 - 0) * (R' + 1).choose 0 +
                    m ^ 1 * ms.sum ^ (R' + 1 - 1) * (R' + 1).choose 1 := by
              have hsub : ({0, 1} : Finset ℕ) ⊆ Finset.range (R' + 2) := by
                intro k hk
                simp only [Finset.mem_insert, Finset.mem_singleton] at hk
                simp only [Finset.mem_range]
                omega
              have hle := Finset.sum_le_sum_of_subset
                (f := fun k => m ^ k * ms.sum ^ (R' + 1 - k) * (R' + 1).choose k) hsub
              rw [Finset.sum_pair (by decide : (0 : ℕ) ≠ 1)] at hle
              exact hle
            simp only [pow_zero, one_mul, Nat.sub_zero, Nat.choose_zero_right, mul_one,
              pow_one, Nat.add_sub_cancel, Nat.choose_one_right] at hsplit
            linarith
          exact le_trans (Nat.add_le_add h1 h2) hbin

/-- **Chernoff Tail Bound on Truncated Exponential Series:**
For all `M >= 1` and real `S >= M`,
`∑_{R=0}^M S^R / R! <= (e * S / M)^M`. -/
theorem sum_pow_div_factorial_le_exp_bound (M : ℕ) (hM : 1 ≤ M) {S : ℝ} (hS : (M : ℝ) ≤ S) :
    (∑ R ∈ Finset.range (M + 1), S ^ R / (Nat.factorial R : ℝ)) ≤
      (Real.exp 1 * S / (M : ℝ)) ^ M := by
  have hMpos : (0 : ℝ) < (M : ℝ) := Nat.cast_pos.mpr (Nat.pos_of_ne_zero (by omega))
  have hSpos : (0 : ℝ) < S := lt_of_lt_of_le hMpos hS
  set lam : ℝ := (M : ℝ) / S
  have hlam_pos : 0 < lam := div_pos hMpos hSpos
  have hlam_le1 : lam ≤ 1 := (div_le_one hSpos).mpr hS
  -- Step 1: lam^M * ∑_{R=0}^M S^R / R! <= ∑_{R=0}^M (lam * S)^R / R! = ∑_{R=0}^M M^R / R!
  have h1 :
      lam ^ M * (∑ R ∈ Finset.range (M + 1), S ^ R / (Nat.factorial R : ℝ)) ≤
        ∑ R ∈ Finset.range (M + 1), (M : ℝ) ^ R / (Nat.factorial R : ℝ) := by
    rw [Finset.mul_sum]
    refine Finset.sum_le_sum fun R hR => ?_
    have hRM : R ≤ M := Nat.lt_succ_iff.mp (Finset.mem_range.mp hR)
    have hpow : lam ^ M ≤ lam ^ R := pow_le_pow_of_le_one (le_of_lt hlam_pos) hlam_le1 hRM
    have hterm_nonneg : 0 ≤ S ^ R / (Nat.factorial R : ℝ) := by positivity
    have hlamS : lam * S = (M : ℝ) := div_mul_cancel₀ (M : ℝ) (ne_of_gt hSpos)
    calc lam ^ M * (S ^ R / (Nat.factorial R : ℝ))
        ≤ lam ^ R * (S ^ R / (Nat.factorial R : ℝ)) :=
          mul_le_mul_of_nonneg_right hpow hterm_nonneg
      _ = (lam * S) ^ R / (Nat.factorial R : ℝ) := by
          rw [mul_pow]; ring
      _ = (M : ℝ) ^ R / (Nat.factorial R : ℝ) := by rw [hlamS]
  -- Step 2: ∑_{R=0}^M M^R / R! <= exp(M) = (exp 1)^M
  have h2 :
      (∑ R ∈ Finset.range (M + 1), (M : ℝ) ^ R / (Nat.factorial R : ℝ)) ≤ Real.exp (M : ℝ) :=
    Real.sum_le_exp_of_nonneg (le_of_lt hMpos) (M + 1)
  have h3 : lam ^ M * (∑ R ∈ Finset.range (M + 1), S ^ R / (Nat.factorial R : ℝ)) ≤
      (Real.exp 1) ^ M := by
    have hexp : Real.exp (M : ℝ) = (Real.exp 1) ^ M := by
      rw [← Real.exp_nat_mul, mul_one]
    rw [← hexp]
    exact le_trans h1 h2
  -- Divide by lam^M > 0
  have hlamM_pos : 0 < lam ^ M := pow_pos hlam_pos M
  have hdiv := (le_div_iff₀' hlamM_pos).mpr h3
  refine le_trans hdiv ?_
  have hrew : (Real.exp 1) ^ M / lam ^ M = (Real.exp 1 * S / (M : ℝ)) ^ M := by
    rw [← div_pow]
    congr 1
    simp only [lam]
    field_simp [ne_of_gt hMpos, ne_of_gt hSpos]
  exact le_of_eq hrew

/-- **Combined Exponential Bound on `U_rec`:**
For any list `ms` with `ms.sum >= M >= 1`,
`(∑_{R=0}^M e_R(ms) : ℝ) <= (e * ms.sum / M)^M`. -/
theorem sum_elemSym_le_exp_bound (ms : List ℕ) (M : ℕ) (hM : 1 ≤ M) (hsum : M ≤ ms.sum) :
    ((∑ R ∈ Finset.range (M + 1), elemSym ms R : ℕ) : ℝ) ≤
      (Real.exp 1 * (ms.sum : ℝ) / (M : ℝ)) ^ M := by
  calc ((∑ R ∈ Finset.range (M + 1), elemSym ms R : ℕ) : ℝ)
      = ∑ R ∈ Finset.range (M + 1), (elemSym ms R : ℝ) := by push_cast; rfl
    _ ≤ ∑ R ∈ Finset.range (M + 1), ((ms.sum : ℝ) ^ R / (Nat.factorial R : ℝ)) := by
        refine Finset.sum_le_sum fun R _ => ?_
        have hfac : (0 : ℝ) < (Nat.factorial R : ℝ) := Nat.cast_pos.mpr (Nat.factorial_pos R)
        rw [le_div_iff₀' hfac]
        have hnat := factorial_mul_elemSym_le_sum_pow ms R
        exact_mod_cast hnat
    _ ≤ (Real.exp 1 * (ms.sum : ℝ) / (M : ℝ)) ^ M :=
        sum_pow_div_factorial_le_exp_bound M hM (Nat.cast_le.mpr hsum)

/-- For the full `M`-target model (`ms = heldSizes 1 (M + t)`), `ms.sum = C(M + t + 1, 2) >= M`
holds unconditionally for every `M >= 1` and every `t >= 0`. -/
theorem sum_heldSizes_ge_M (M t : ℕ) (hM : 1 ≤ M) :
    M ≤ (heldSizes 1 (M + t)).sum := by
  rw [sum_heldSizes_one]
  have h1 : M + 1 ≤ M + t + 1 := by omega
  have h2 : Nat.choose (M + 1) 2 ≤ Nat.choose (M + t + 1) 2 := Nat.choose_le_choose 2 h1
  have h3 : M ≤ Nat.choose (M + 1) 2 := by
    have : Nat.choose (M + 1) 2 = M * (M + 1) / 2 := by
      rw [Nat.choose_two_right]
      simp [Nat.mul_comm]
    rw [this]
    have hge : 2 * M ≤ M * (M + 1) := by nlinarith
    omega
  exact le_trans h3 h2

/-- **All-M-Targets Exponential Probability Barrier (Deterministic):**
For all prime `r`, `M >= 1`, `t >= 0`, and any `FormTree r M 1 (M + t)`:
`Pr[all M solved] <= (e * C(M + t + 1, 2) / (M * r))^M`. -/
theorem det_allSolvedProb_le_exp_bound {r M t : ℕ} [Fact (Nat.Prime r)] (hM : 1 ≤ M)
    (T : FormTree r M 1 (M + t)) :
    allSolvedProb T (initialHeld r M) ≤
      (Real.exp 1 * (Nat.choose (M + t + 1) 2 : ℝ) / ((M : ℝ) * (r : ℝ))) ^ M := by
  have hprob := det_allSolvedProb_le T (initialHeld r M)
  have hexp := sum_elemSym_le_exp_bound (heldSizes 1 (M + t)) M hM (sum_heldSizes_ge_M M t hM)
  rw [sum_heldSizes_one] at hexp
  have hrpos : (0 : ℝ) < (r : ℝ) ^ M := by
    have hp : 0 < r := (Fact.out : Nat.Prime r).pos
    positivity
  calc allSolvedProb T (initialHeld r M)
      ≤ ((∑ R ∈ Finset.range (M + 1), elemSym (heldSizes 1 (M + t)) R : ℕ) : ℝ) / (r : ℝ) ^ M :=
        hprob
    _ ≤ (Real.exp 1 * (Nat.choose (M + t + 1) 2 : ℝ) / (M : ℝ)) ^ M / (r : ℝ) ^ M :=
        div_le_div_of_nonneg_right hexp (le_of_lt hrpos)
    _ = (Real.exp 1 * (Nat.choose (M + t + 1) 2 : ℝ) / ((M : ℝ) * (r : ℝ))) ^ M := by
        rw [← div_pow, div_div]

/-- **All-M-Targets Exponential Probability Barrier (Randomized):**
Same bound for any finite randomized adaptive algorithm. -/
theorem rand_allSolvedProb_le_exp_bound {r M t K : ℕ} [Fact (Nat.Prime r)] (hM : 1 ≤ M)
    (w : Fin K → ℝ) (hw_nonneg : ∀ k, 0 ≤ w k) (hw_sum : ∑ k : Fin K, w k = 1)
    (T : Fin K → FormTree r M 1 (M + t)) :
    (∑ k : Fin K, w k * allSolvedProb (T k) (initialHeld r M)) ≤
      (Real.exp 1 * (Nat.choose (M + t + 1) 2 : ℝ) / ((M : ℝ) * (r : ℝ))) ^ M := by
  let B : ℝ := (Real.exp 1 * (Nat.choose (M + t + 1) 2 : ℝ) / ((M : ℝ) * (r : ℝ))) ^ M
  calc ∑ k : Fin K, w k * allSolvedProb (T k) (initialHeld r M)
      ≤ ∑ k : Fin K, w k * B :=
        Finset.sum_le_sum fun k _ =>
          mul_le_mul_of_nonneg_left (det_allSolvedProb_le_exp_bound hM (T k)) (hw_nonneg k)
    _ = (∑ k : Fin K, w k) * B := (Finset.sum_mul _ _ _).symm
    _ = B := by rw [hw_sum, one_mul]

/-- **Query Lower Bound Corollary (`t = Omega(sqrt(M r / e))`, Criterion 3):**
If a randomized (or deterministic) `t`-query adaptive `M`-target algorithm achieves
all-targets success probability `>= eps` (`eps > 0`), then
`t + M + 1 >= sqrt(2 * eps^(1/M) * M * r / e)`. -/
theorem query_lower_bound_of_prob {r M t K : ℕ} [Fact (Nat.Prime r)] (hM : 1 ≤ M)
    (w : Fin K → ℝ) (hw_nonneg : ∀ k, 0 ≤ w k) (hw_sum : ∑ k : Fin K, w k = 1)
    (T : Fin K → FormTree r M 1 (M + t))
    {eps : ℝ} (heps_pos : 0 < eps)
    (hsucc : eps ≤ ∑ k : Fin K, w k * allSolvedProb (T k) (initialHeld r M)) :
    Real.sqrt (2 * eps ^ (1 / (M : ℝ)) * (M : ℝ) * (r : ℝ) / Real.exp 1) ≤ (t + M + 1 : ℝ) := by
  have hbound := le_trans hsucc (rand_allSolvedProb_le_exp_bound hM w hw_nonneg hw_sum T)
  have hMpos : (0 : ℝ) < (M : ℝ) := Nat.cast_pos.mpr (by omega)
  have hrpos : (0 : ℝ) < (r : ℝ) := Nat.cast_pos.mpr (Fact.out : Nat.Prime r).pos
  have hexp_pos : (0 : ℝ) < Real.exp 1 := Real.exp_pos 1
  set X : ℝ := Real.exp 1 * (Nat.choose (M + t + 1) 2 : ℝ) / ((M : ℝ) * (r : ℝ))
  have hX_nonneg : 0 ≤ X := by positivity
  -- Take M-th root of eps <= X^M
  have hroot : eps ^ (1 / (M : ℝ)) ≤ X := by
    have h1 : eps ^ (1 / (M : ℝ)) ≤ (X ^ M) ^ (1 / (M : ℝ)) :=
      Real.rpow_le_rpow (le_of_lt heps_pos) hbound (by positivity)
    have h2 : (X ^ M) ^ (1 / (M : ℝ)) = X := by
      rw [← Real.rpow_natCast X M, ← Real.rpow_mul hX_nonneg]
      simp [ne_of_gt hMpos]
    rwa [h2] at h1
  -- Rearrange eps^(1/M) <= e * C(M+t+1, 2) / (M * r)
  have hC_ge : eps ^ (1 / (M : ℝ)) * (M : ℝ) * (r : ℝ) / Real.exp 1 ≤
      (Nat.choose (M + t + 1) 2 : ℝ) := by
    have hmul : eps ^ (1 / (M : ℝ)) * ((M : ℝ) * (r : ℝ)) ≤
        Real.exp 1 * (Nat.choose (M + t + 1) 2 : ℝ) := by
      have := (le_div_iff₀ (mul_pos hMpos hrpos)).mp hroot
      linarith
    rw [div_le_iff₀ hexp_pos]
    linarith
  -- Bound 2 * C(M+t+1, 2) <= (t + M + 1)^2
  have h2C_le : 2 * (Nat.choose (M + t + 1) 2 : ℝ) ≤ (t + M + 1 : ℝ) ^ 2 := by
    have hnat : 2 * Nat.choose (M + t + 1) 2 ≤ (t + M + 1) ^ 2 := by
      have hc : 2 * Nat.choose (M + t + 1) 2 = (M + t + 1) * (M + t) := by
        rw [Nat.choose_two_right, Nat.add_sub_cancel]
        have heven : Even ((M + t + 1) * (M + t)) := Nat.even_mul_pred_self (M + t + 1)
        rcases heven with ⟨k, hk⟩
        omega
      rw [hc]
      nlinarith
    exact_mod_cast hnat
  have hsq : 2 * eps ^ (1 / (M : ℝ)) * (M : ℝ) * (r : ℝ) / Real.exp 1 ≤ (t + M + 1 : ℝ) ^ 2 := by
    have h2mul : 2 * eps ^ (1 / (M : ℝ)) * (M : ℝ) * (r : ℝ) / Real.exp 1 =
        2 * (eps ^ (1 / (M : ℝ)) * (M : ℝ) * (r : ℝ) / Real.exp 1) := by ring
    rw [h2mul]
    linarith
  have hnonneg : (0 : ℝ) ≤ (t + M + 1 : ℝ) := by positivity
  calc Real.sqrt (2 * eps ^ (1 / (M : ℝ)) * (M : ℝ) * (r : ℝ) / Real.exp 1)
      ≤ Real.sqrt ((t + M + 1 : ℝ) ^ 2) := Real.sqrt_le_sqrt hsq
    _ = (t + M + 1 : ℝ) := Real.sqrt_sq hnonneg

end AdaptiveMultiTarget
