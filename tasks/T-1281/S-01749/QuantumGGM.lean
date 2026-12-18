import Mathlib

open scoped BigOperators
open Finset

/-!
# T-1281 (R29.1): Finite Quantum Generic-Group Model, BBBV Hybrid Lemma, and Exact 0-Query Tightness

This standalone Lean 4 + Mathlib file formalizes a finite quantum generic-group model
for prime-order cyclic groups `ZMod r`:
1. Random injective labellings `Labelling r := Equiv.Perm (ZMod r)`.
2. Classical labelled group-addition oracle `addLabel π a b := π (π.symm a + π.symm b)`
   and its unitary quantum superposition lift `qadd π` on `(ZMod r × ZMod r × ZMod r × α) → ℂ`
   (two group-label registers, one scalar output register, and an arbitrary finite ancilla `α`).
3. Challenge-parameterized `q`-query quantum strategies receiving the actual public challenge
   labels `(π 1, π n)` and scored on measuring the *scalar* `n` (not the label `π n`).
4. Kernel-verified theorems:
   - Exact unitarity & isometry of `qadd π` (`normSq_qadd`, `distSq_qadd`, `dist_qadd`).
   - Exact triangle inequality (`dist_triangle`) and measurement stability
     `|successProb u n - successProb v n| ≤ 2 * dist u v` (`abs_successProb_sub_le`).
   - Exact Bennett-Bernstein-Brassard-Vazirani (BBBV) `q`-query hybrid perturbation bound
     (`hybrid_dist_le` and `hybrid_successProb_le`).
   - Exact `q = 0` average success bound `≤ 2 / r` even when given `(π 1, π n)` via
     `Equiv.swap` labelling symmetry (`q0_challenge_bound`), matching `classicalBound r 2 = 2 / r`,
     together with a constructive optimal `q = 0` strategy attaining exact `2 / r` (`q0_challenge_tight`).
   - Explicit Shor-consistent `o(log r)` open quantum query conjecture (`QuantumLogQueryConjecture`)
     and kernel-checked small-`r` examples.

No classical `o(sqrt r)` claim is made.
-/

namespace QuantumGGM

/-- Random injective labelling of `ZMod r`. -/
abbrev Labelling (r : ℕ) := Equiv.Perm (ZMod r)

/-- Classical labelled group-operation oracle: independent of any secret `n`. -/
def addLabel {r : ℕ} (π : Labelling r) (a b : ZMod r) : ZMod r :=
  π (π.symm a + π.symm b)

/-- Full finite quantum basis register: two group-label registers `(a, b)`,
one scalar output register `out`, and an arbitrary finite ancilla register `α`. -/
abbrev QReg (r : ℕ) (α : Type) := ZMod r × ZMod r × ZMod r × α

/-- Labelled group-addition bijection on the full register `(a, b, out, w) ↦ (a, addLabel π a b, out, w)`. -/
def addEquiv {r : ℕ} (π : Labelling r) (α : Type) : QReg r α ≃ QReg r α where
  toFun p := (p.1, addLabel π p.1 p.2.1, p.2.2.1, p.2.2.2)
  invFun p := (p.1, π (π.symm p.2.1 - π.symm p.1), p.2.2.1, p.2.2.2)
  left_inv p := by
    rcases p with ⟨a, b, out, w⟩
    simp [addLabel]
  right_inv p := by
    rcases p with ⟨a, b, out, w⟩
    simp [addLabel]

/-- Finite-dimensional quantum state space. -/
abbrev QState (r : ℕ) (α : Type) := QReg r α → ℂ

/-- Squared `ℓ²` norm of a quantum state. -/
noncomputable def normSq {r : ℕ} {α : Type} [NeZero r] [Fintype α] (v : QState r α) : ℝ :=
  ∑ x : QReg r α, Complex.normSq (v x)

/-- Squared `ℓ²` distance between two quantum states. -/
noncomputable def distSq {r : ℕ} {α : Type} [NeZero r] [Fintype α] (u v : QState r α) : ℝ :=
  normSq (fun x => u x - v x)

/-- `ℓ²` distance between two quantum states. -/
noncomputable def dist {r : ℕ} {α : Type} [NeZero r] [Fintype α] (u v : QState r α) : ℝ :=
  Real.sqrt (distSq u v)

/-- Unitary quantum superposition lift of `addLabel π`. -/
def qadd {r : ℕ} {α : Type} (π : Labelling r) (v : QState r α) : QState r α :=
  fun x => v ((addEquiv π α).symm x)

/-- A map on `QState r α` is an isometry (norm- and distance-preserving). -/
def IsIsometry {r : ℕ} {α : Type} [NeZero r] [Fintype α]
    (U : QState r α → QState r α) : Prop :=
  (∀ v, normSq (U v) = normSq v) ∧ (∀ u v, distSq (U u) (U v) = distSq u v)

theorem normSq_nonneg {r : ℕ} {α : Type} [NeZero r] [Fintype α] (v : QState r α) :
    0 ≤ normSq v :=
  Finset.sum_nonneg (fun _ _ => Complex.normSq_nonneg _)

theorem distSq_nonneg {r : ℕ} {α : Type} [NeZero r] [Fintype α] (u v : QState r α) :
    0 ≤ distSq u v :=
  normSq_nonneg _

theorem dist_nonneg {r : ℕ} {α : Type} [NeZero r] [Fintype α] (u v : QState r α) :
    0 ≤ dist u v :=
  Real.sqrt_nonneg _

theorem dist_self {r : ℕ} {α : Type} [NeZero r] [Fintype α] (v : QState r α) :
    dist v v = 0 := by
  simp [dist, distSq, normSq]

theorem normSq_qadd {r : ℕ} {α : Type} [NeZero r] [Fintype α]
    (π : Labelling r) (v : QState r α) :
    normSq (qadd π v) = normSq v := by
  unfold normSq qadd
  exact Equiv.sum_comp (addEquiv π α).symm (fun x => Complex.normSq (v x))

theorem distSq_qadd {r : ℕ} {α : Type} [NeZero r] [Fintype α]
    (π : Labelling r) (u v : QState r α) :
    distSq (qadd π u) (qadd π v) = distSq u v := by
  unfold distSq normSq qadd
  exact Equiv.sum_comp (addEquiv π α).symm (fun x => Complex.normSq (u x - v x))

theorem qadd_isIsometry {r : ℕ} {α : Type} [NeZero r] [Fintype α] (π : Labelling r) :
    IsIsometry (qadd (α := α) π) :=
  ⟨normSq_qadd π, distSq_qadd π⟩

theorem dist_eq_of_isometry {r : ℕ} {α : Type} [NeZero r] [Fintype α]
    {U : QState r α → QState r α} (hU : IsIsometry U) (u v : QState r α) :
    dist (U u) (U v) = dist u v := by
  simp [dist, hU.2 u v]

/-- Auxiliary `ℓ²` Cauchy-Schwarz inequality over a finite index set. -/
private theorem sum_abs_mul_le {ι : Type*} [Fintype ι] (f g : ι → ℝ)
    (hf : ∀ x, 0 ≤ f x) (hg : ∀ x, 0 ≤ g x) :
    ∑ x : ι, f x * g x ≤ Real.sqrt (∑ x : ι, f x ^ 2) * Real.sqrt (∑ x : ι, g x ^ 2) := by
  have hcs : (∑ x : ι, f x * g x) ^ 2 ≤ (∑ x : ι, f x ^ 2) * (∑ x : ι, g x ^ 2) :=
    Finset.sum_mul_sq_le_sq_mul_sq Finset.univ f g
  have h1 : 0 ≤ ∑ x : ι, f x * g x := Finset.sum_nonneg (fun x _ => mul_nonneg (hf x) (hg x))
  have h2 : 0 ≤ ∑ x : ι, f x ^ 2 := Finset.sum_nonneg (fun x _ => sq_nonneg (f x))
  have h3 : 0 ≤ ∑ x : ι, g x ^ 2 := Finset.sum_nonneg (fun x _ => sq_nonneg (g x))
  rw [← Real.sqrt_mul h2]
  exact Real.le_sqrt_of_sq_le hcs

/-- Triangle inequality for the `ℓ²` state distance `dist`. -/
theorem dist_triangle {r : ℕ} {α : Type} [NeZero r] [Fintype α]
    (u v w : QState r α) :
    dist u w ≤ dist u v + dist v w := by
  unfold dist
  have hA : 0 ≤ distSq u v := distSq_nonneg u v
  have hB : 0 ≤ distSq v w := distSq_nonneg v w
  have hC : 0 ≤ distSq u w := distSq_nonneg u w
  have hsum : distSq u w ≤ distSq u v + distSq v w + 2 * (Real.sqrt (distSq u v) * Real.sqrt (distSq v w)) := by
    have hpt : ∀ x : QReg r α,
        Complex.normSq (u x - w x) ≤
          Complex.normSq (u x - v x) + Complex.normSq (v x - w x) +
          2 * (‖u x - v x‖ * ‖v x - w x‖) := by
      intro x
      have h1 : ‖u x - w x‖ ≤ ‖u x - v x‖ + ‖v x - w x‖ := by
        have : u x - w x = (u x - v x) + (v x - w x) := by ring
        rw [this]
        exact norm_add_le _ _
      have hsq : ‖u x - w x‖ ^ 2 ≤ (‖u x - v x‖ + ‖v x - w x‖) ^ 2 := by
        nlinarith [norm_nonneg (u x - w x), norm_nonneg (u x - v x), norm_nonneg (v x - w x)]
      have hnorm : ∀ z : ℂ, Complex.normSq z = ‖z‖ ^ 2 := fun z => Complex.normSq_eq_norm_sq z
      rw [hnorm, hnorm, hnorm]
      linarith
    have hle1 : distSq u w ≤ distSq u v + distSq v w +
        2 * ∑ x : QReg r α, ‖u x - v x‖ * ‖v x - w x‖ := by
      unfold distSq normSq
      calc
        ∑ x : QReg r α, Complex.normSq (u x - w x)
            ≤ ∑ x : QReg r α, (Complex.normSq (u x - v x) + Complex.normSq (v x - w x) +
                2 * (‖u x - v x‖ * ‖v x - w x‖)) := Finset.sum_le_sum (fun x _ => hpt x)
        _ = (∑ x : QReg r α, Complex.normSq (u x - v x)) +
            (∑ x : QReg r α, Complex.normSq (v x - w x)) +
            2 * ∑ x : QReg r α, ‖u x - v x‖ * ‖v x - w x‖ := by
              simp [Finset.sum_add_distrib, Finset.mul_sum]
    have hcs := sum_abs_mul_le (fun x : QReg r α => ‖u x - v x‖)
      (fun x : QReg r α => ‖v x - w x‖) (fun _ => norm_nonneg _) (fun _ => norm_nonneg _)
    have hsq1 : (∑ x : QReg r α, ‖u x - v x‖ ^ 2) = distSq u v := by
      unfold distSq normSq
      exact Finset.sum_congr rfl (fun x _ => (Complex.normSq_eq_norm_sq _).symm)
    have hsq2 : (∑ x : QReg r α, ‖v x - w x‖ ^ 2) = distSq v w := by
      unfold distSq normSq
      exact Finset.sum_congr rfl (fun x _ => (Complex.normSq_eq_norm_sq _).symm)
    rw [hsq1, hsq2] at hcs
    linarith
  have hrhs : 0 ≤ Real.sqrt (distSq u v) + Real.sqrt (distSq v w) :=
    add_nonneg (Real.sqrt_nonneg _) (Real.sqrt_nonneg _)
  apply Real.sqrt_le_iff.mpr
  refine ⟨hrhs, ?_⟩
  have hsq : (Real.sqrt (distSq u v) + Real.sqrt (distSq v w)) ^ 2 =
      distSq u v + distSq v w + 2 * (Real.sqrt (distSq u v) * Real.sqrt (distSq v w)) := by
    have h1 : (Real.sqrt (distSq u v) + Real.sqrt (distSq v w)) ^ 2 =
        Real.sqrt (distSq u v) ^ 2 + Real.sqrt (distSq v w) ^ 2 +
        2 * (Real.sqrt (distSq u v) * Real.sqrt (distSq v w)) := by ring
    rw [h1, Real.sq_sqrt hA, Real.sq_sqrt hB]
  linarith

/-! ### Challenge-Parameterized `q`-Query Quantum Algorithm and BBBV Hybrid Lemma -/

/-- Execute a list of `(g_lbl, q_lbl)`-dependent gates interleaved with oracle calls `O`. -/
def runQList {r : ℕ} {α : Type} (O : QState r α → QState r α)
    (g_lbl q_lbl : ZMod r) (v : QState r α) :
    List (ZMod r → ZMod r → QState r α → QState r α) → QState r α
  | [] => v
  | U :: gs => runQList O g_lbl q_lbl (U g_lbl q_lbl (O v)) gs

/-- Sum of per-query oracle perturbation distances along the trajectory under `O₁`. -/
noncomputable def hybridErrorSum {r : ℕ} {α : Type} [NeZero r] [Fintype α]
    (O₁ O₂ : QState r α → QState r α) (g_lbl q_lbl : ZMod r) (v : QState r α) :
    List (ZMod r → ZMod r → QState r α → QState r α) → ℝ
  | [] => 0
  | U :: gs =>
      dist (O₁ v) (O₂ v) + hybridErrorSum O₁ O₂ g_lbl q_lbl (U g_lbl q_lbl (O₁ v)) gs

/-- A finite quantum algorithm in the generic-group model:
given ONLY the public challenge labels `(g_lbl, q_lbl)` (instantiated at `(π 1, π n)`),
it prepares `init g_lbl q_lbl` and applies `gates.length` oracle calls interleaved with gates. -/
structure QAlg (r : ℕ) (α : Type) where
  init : ZMod r → ZMod r → QState r α
  gates : List (ZMod r → ZMod r → QState r α → QState r α)

/-- Number of quantum oracle queries made by `A`. -/
def QAlg.queries {r : ℕ} {α : Type} (A : QAlg r α) : ℕ := A.gates.length

/-- All gates of `A` are isometries for every challenge pair `(g, q)`. -/
def QAlg.Valid {r : ℕ} {α : Type} [NeZero r] [Fintype α] (A : QAlg r α) : Prop :=
  (∀ g q, normSq (A.init g q) = 1) ∧
  (∀ U ∈ A.gates, ∀ g q, IsIsometry (U g q))

/-- Run `A` on secret `n` under random labelling `π` (receiving challenge `(π 1, π n)`). -/
def runQ {r : ℕ} {α : Type} (A : QAlg r α) (π : Labelling r) (n : ZMod r) : QState r α :=
  runQList (qadd π) (π 1) (π n) (A.init (π 1) (π n)) A.gates

theorem runQList_normSq {r : ℕ} {α : Type} [NeZero r] [Fintype α]
    {O : QState r α → QState r α} (hO : IsIsometry O)
    (g_lbl q_lbl : ZMod r) :
    ∀ (gs : List (ZMod r → ZMod r → QState r α → QState r α))
      (_ : ∀ U ∈ gs, IsIsometry (U g_lbl q_lbl)) (v : QState r α),
      normSq (runQList O g_lbl q_lbl v gs) = normSq v
  | [], _, _ => rfl
  | U :: gs, hgs, v => by
      have hU : IsIsometry (U g_lbl q_lbl) := hgs U (by simp)
      have hrest : ∀ W ∈ gs, IsIsometry (W g_lbl q_lbl) := fun W hW => hgs W (by simp [hW])
      rw [runQList, runQList_normSq hO g_lbl q_lbl gs hrest, hU.1, hO.1]

theorem runQList_dist {r : ℕ} {α : Type} [NeZero r] [Fintype α]
    {O : QState r α → QState r α} (hO : IsIsometry O)
    (g_lbl q_lbl : ZMod r) :
    ∀ (gs : List (ZMod r → ZMod r → QState r α → QState r α))
      (_ : ∀ U ∈ gs, IsIsometry (U g_lbl q_lbl)) (u v : QState r α),
      dist (runQList O g_lbl q_lbl u gs) (runQList O g_lbl q_lbl v gs) = dist u v
  | [], _, _, _ => rfl
  | U :: gs, hgs, u, v => by
      have hU : IsIsometry (U g_lbl q_lbl) := hgs U (by simp)
      have hrest : ∀ W ∈ gs, IsIsometry (W g_lbl q_lbl) := fun W hW => hgs W (by simp [hW])
      rw [runQList, runQList, runQList_dist hO g_lbl q_lbl gs hrest,
          dist_eq_of_isometry hU, dist_eq_of_isometry hO]

theorem runQ_normSq {r : ℕ} {α : Type} [NeZero r] [Fintype α]
    {A : QAlg r α} (hA : A.Valid) (π : Labelling r) (n : ZMod r) :
    normSq (runQ A π n) = 1 := by
  unfold runQ
  rw [runQList_normSq (qadd_isIsometry π) (π 1) (π n) A.gates
    (fun U hU => hA.2 U hU (π 1) (π n))]
  exact hA.1 (π 1) (π n)

/-- **BBBV Hybrid Oracle-Perturbation Theorem**: the final `ℓ²` distance between running
the same quantum algorithm under two unitary oracles `O₁` and `O₂` is bounded by the sum
of single-query perturbation distances along the `O₁` trajectory. -/
theorem hybrid_dist_le {r : ℕ} {α : Type} [NeZero r] [Fintype α]
    (O₁ O₂ : QState r α → QState r α) (hO₂ : IsIsometry O₂)
    (g_lbl q_lbl : ZMod r) :
    ∀ (gs : List (ZMod r → ZMod r → QState r α → QState r α))
      (_ : ∀ U ∈ gs, IsIsometry (U g_lbl q_lbl)) (v : QState r α),
      dist (runQList O₁ g_lbl q_lbl v gs) (runQList O₂ g_lbl q_lbl v gs) ≤
        hybridErrorSum O₁ O₂ g_lbl q_lbl v gs
  | [], _, v => by simp [runQList, hybridErrorSum, dist_self]
  | U :: gs, hgs, v => by
      have hU : IsIsometry (U g_lbl q_lbl) := hgs U (by simp)
      have hrest : ∀ W ∈ gs, IsIsometry (W g_lbl q_lbl) := fun W hW => hgs W (by simp [hW])
      simp only [runQList, hybridErrorSum]
      have htri := dist_triangle
        (runQList O₁ g_lbl q_lbl (U g_lbl q_lbl (O₁ v)) gs)
        (runQList O₂ g_lbl q_lbl (U g_lbl q_lbl (O₁ v)) gs)
        (runQList O₂ g_lbl q_lbl (U g_lbl q_lbl (O₂ v)) gs)
      have hih := hybrid_dist_le O₁ O₂ hO₂ g_lbl q_lbl gs hrest (U g_lbl q_lbl (O₁ v))
      have hiso : dist (runQList O₂ g_lbl q_lbl (U g_lbl q_lbl (O₁ v)) gs)
                       (runQList O₂ g_lbl q_lbl (U g_lbl q_lbl (O₂ v)) gs) =
                  dist (O₁ v) (O₂ v) := by
        rw [runQList_dist hO₂ g_lbl q_lbl gs hrest, dist_eq_of_isometry hU]
      linarith

/-! ### Scalar-Output Measurement Semantics and Stability -/

/-- Probability that measuring the *scalar output register* `out` of state `v` yields
the true discrete logarithm `n : ZMod r` (NOT the label `π n`). -/
noncomputable def successProb {r : ℕ} {α : Type} [NeZero r] [Fintype α]
    (v : QState r α) (n : ZMod r) : ℝ :=
  ∑ a : ZMod r, ∑ b : ZMod r, ∑ w : α, Complex.normSq (v (a, b, n, w))

theorem successProb_nonneg {r : ℕ} {α : Type} [NeZero r] [Fintype α]
    (v : QState r α) (n : ZMod r) : 0 ≤ successProb v n :=
  Finset.sum_nonneg (fun _ _ => Finset.sum_nonneg (fun _ _ =>
    Finset.sum_nonneg (fun _ _ => Complex.normSq_nonneg _)))

theorem sum_successProb_eq_normSq {r : ℕ} {α : Type} [NeZero r] [Fintype α]
    (v : QState r α) :
    ∑ n : ZMod r, successProb v n = normSq v := by
  unfold successProb normSq
  rw [Fintype.sum_prod_type]
  conv_rhs =>
    arg 2; ext a
    rw [Fintype.sum_prod_type]
    arg 2; ext b
    rw [Fintype.sum_prod_type]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro a _
  rw [Finset.sum_comm]

theorem successProb_le_normSq {r : ℕ} {α : Type} [NeZero r] [Fintype α]
    (v : QState r α) (n : ZMod r) :
    successProb v n ≤ normSq v := by
  rw [← sum_successProb_eq_normSq v]
  exact Finset.single_le_sum (f := fun m => successProb v m)
    (fun m _ => successProb_nonneg v m) (Finset.mem_univ n)

/-- **Measurement Stability Bound**: for any two normalized states `u, v`, the difference in
scalar-output success probability is bounded by `2 * dist u v`. -/
theorem abs_successProb_sub_le {r : ℕ} {α : Type} [NeZero r] [Fintype α]
    (u v : QState r α) (hu : normSq u = 1) (hv : normSq v = 1) (n : ZMod r) :
    |successProb u n - successProb v n| ≤ 2 * dist u v := by
  -- Bound difference by full-register sum of |normSq(u x) - normSq(v x)|
  have hdiff : |successProb u n - successProb v n| ≤
      ∑ x : QReg r α, |Complex.normSq (u x) - Complex.normSq (v x)| := by
    have h1 : |successProb u n - successProb v n| ≤
        ∑ a : ZMod r, ∑ b : ZMod r, ∑ w : α,
          |Complex.normSq (u (a, b, n, w)) - Complex.normSq (v (a, b, n, w))| := by
      unfold successProb
      simp_rw [← Finset.sum_sub_distrib]
      calc
        |∑ a : ZMod r, ∑ b : ZMod r, ∑ w : α,
            (Complex.normSq (u (a, b, n, w)) - Complex.normSq (v (a, b, n, w)))|
            ≤ ∑ a : ZMod r, |∑ b : ZMod r, ∑ w : α,
                (Complex.normSq (u (a, b, n, w)) - Complex.normSq (v (a, b, n, w)))| :=
              Finset.abs_sum_le_sum_abs _ _
        _ ≤ ∑ a : ZMod r, ∑ b : ZMod r, |∑ w : α,
                (Complex.normSq (u (a, b, n, w)) - Complex.normSq (v (a, b, n, w)))| :=
              Finset.sum_le_sum (fun a _ => Finset.abs_sum_le_sum_abs _ _)
        _ ≤ ∑ a : ZMod r, ∑ b : ZMod r, ∑ w : α,
                |Complex.normSq (u (a, b, n, w)) - Complex.normSq (v (a, b, n, w))| :=
              Finset.sum_le_sum (fun a _ => Finset.sum_le_sum (fun b _ => Finset.abs_sum_le_sum_abs _ _))
    have h2 : (∑ a : ZMod r, ∑ b : ZMod r, ∑ w : α,
          |Complex.normSq (u (a, b, n, w)) - Complex.normSq (v (a, b, n, w))|) ≤
        ∑ m : ZMod r, ∑ a : ZMod r, ∑ b : ZMod r, ∑ w : α,
          |Complex.normSq (u (a, b, m, w)) - Complex.normSq (v (a, b, m, w))| :=
      Finset.single_le_sum
        (f := fun m => ∑ a : ZMod r, ∑ b : ZMod r, ∑ w : α,
          |Complex.normSq (u (a, b, m, w)) - Complex.normSq (v (a, b, m, w))|)
        (fun _ _ => Finset.sum_nonneg (fun _ _ => Finset.sum_nonneg (fun _ _ =>
          Finset.sum_nonneg (fun _ _ => abs_nonneg _))))
        (Finset.mem_univ n)
    have h3 : (∑ m : ZMod r, ∑ a : ZMod r, ∑ b : ZMod r, ∑ w : α,
          |Complex.normSq (u (a, b, m, w)) - Complex.normSq (v (a, b, m, w))|) =
        ∑ x : QReg r α, |Complex.normSq (u x) - Complex.normSq (v x)| := by
      rw [Fintype.sum_prod_type]
      conv_rhs =>
        arg 2; ext a
        rw [Fintype.sum_prod_type]
        arg 2; ext b
        rw [Fintype.sum_prod_type]
      rw [Finset.sum_comm]
      apply Finset.sum_congr rfl
      intro a _
      rw [Finset.sum_comm]
    linarith
  -- Pointwise |normSq z - normSq w| = |‖z‖ - ‖w‖| * (‖z‖ + ‖w‖) ≤ ‖z - w‖ * (‖z‖ + ‖w‖)
  have hpt : ∀ x : QReg r α,
      |Complex.normSq (u x) - Complex.normSq (v x)| ≤ ‖u x - v x‖ * (‖u x‖ + ‖v x‖) := by
    intro x
    rw [Complex.normSq_eq_norm_sq, Complex.normSq_eq_norm_sq]
    have hfac : ‖u x‖ ^ 2 - ‖v x‖ ^ 2 = (‖u x‖ - ‖v x‖) * (‖u x‖ + ‖v x‖) := by ring
    rw [hfac, abs_mul, abs_of_nonneg (add_nonneg (norm_nonneg _) (norm_nonneg _))]
    exact mul_le_mul_of_nonneg_right (abs_norm_sub_norm_le (u x) (v x))
      (add_nonneg (norm_nonneg _) (norm_nonneg _))
  have hsum1 : ∑ x : QReg r α, |Complex.normSq (u x) - Complex.normSq (v x)| ≤
      ∑ x : QReg r α, ‖u x - v x‖ * ‖u x‖ + ∑ x : QReg r α, ‖u x - v x‖ * ‖v x‖ := by
    rw [← Finset.sum_add_distrib]
    apply Finset.sum_le_sum
    intro x _
    calc
      |Complex.normSq (u x) - Complex.normSq (v x)| ≤ ‖u x - v x‖ * (‖u x‖ + ‖v x‖) := hpt x
      _ = ‖u x - v x‖ * ‖u x‖ + ‖u x - v x‖ * ‖v x‖ := by ring
  have hcs1 := sum_abs_mul_le (fun x : QReg r α => ‖u x - v x‖) (fun x : QReg r α => ‖u x‖)
    (fun _ => norm_nonneg _) (fun _ => norm_nonneg _)
  have hcs2 := sum_abs_mul_le (fun x : QReg r α => ‖u x - v x‖) (fun x : QReg r α => ‖v x‖)
    (fun _ => norm_nonneg _) (fun _ => norm_nonneg _)
  have hsqd : (∑ x : QReg r α, ‖u x - v x‖ ^ 2) = distSq u v := by
    unfold distSq normSq
    exact Finset.sum_congr rfl (fun x _ => (Complex.normSq_eq_norm_sq _).symm)
  have hsqu : (∑ x : QReg r α, ‖u x‖ ^ 2) = 1 := by
    rw [← hu]; unfold normSq
    exact Finset.sum_congr rfl (fun x _ => (Complex.normSq_eq_norm_sq _).symm)
  have hsqv : (∑ x : QReg r α, ‖v x‖ ^ 2) = 1 := by
    rw [← hv]; unfold normSq
    exact Finset.sum_congr rfl (fun x _ => (Complex.normSq_eq_norm_sq _).symm)
  rw [hsqd, hsqu, Real.sqrt_one, mul_one] at hcs1
  rw [hsqd, hsqv, Real.sqrt_one, mul_one] at hcs2
  unfold dist
  linarith

/-- Corollary: difference in success probability under two unitary oracles `O₁, O₂`
is bounded by twice the BBBV hybrid error sum. -/
theorem hybrid_successProb_le {r : ℕ} {α : Type} [NeZero r] [Fintype α]
    {O₁ O₂ : QState r α → QState r α} (hO₁ : IsIsometry O₁) (hO₂ : IsIsometry O₂)
    (g_lbl q_lbl : ZMod r)
    (gs : List (ZMod r → ZMod r → QState r α → QState r α))
    (hgs : ∀ U ∈ gs, IsIsometry (U g_lbl q_lbl))
    (v : QState r α) (hv : normSq v = 1) (n : ZMod r) :
    |successProb (runQList O₁ g_lbl q_lbl v gs) n -
     successProb (runQList O₂ g_lbl q_lbl v gs) n| ≤
      2 * hybridErrorSum O₁ O₂ g_lbl q_lbl v gs := by
  have hu1 : normSq (runQList O₁ g_lbl q_lbl v gs) = 1 := by
    rw [runQList_normSq hO₁ g_lbl q_lbl gs hgs, hv]
  have hu2 : normSq (runQList O₂ g_lbl q_lbl v gs) = 1 := by
    rw [runQList_normSq hO₂ g_lbl q_lbl gs hgs, hv]
  have hstab := abs_successProb_sub_le _ _ hu1 hu2 n
  have hhyb := hybrid_dist_le O₁ O₂ hO₂ g_lbl q_lbl gs hgs v
  linarith

/-! ### Exact Success Probability Semantics, `q = 0` Tight Bound `2/r`, and Classical Comparison -/

/-- Success probability of `A` on secret `n`, averaged uniformly over all random labellings `π`. -/
noncomputable def P_succ {r : ℕ} {α : Type} [NeZero r] [Fintype α]
    (A : QAlg r α) (n : ZMod r) : ℝ :=
  (1 / (Fintype.card (Labelling r) : ℝ)) * ∑ π : Labelling r, successProb (runQ A π n) n

/-- Overall average success probability across uniform secret `n ∈ ZMod r` and uniform labelling `π`. -/
noncomputable def avgSucc {r : ℕ} {α : Type} [NeZero r] [Fintype α] (A : QAlg r α) : ℝ :=
  (1 / (r : ℝ)) * ∑ n : ZMod r, P_succ A n

/-- Classical comparison-only finite bound `(C(t, 2) + 1) / r`. -/
def classicalBound (r t : ℕ) : ℚ := (Nat.choose t 2 + 1 : ℚ) / (r : ℚ)

theorem classicalBound_two (r : ℕ) : classicalBound r 2 = (2 : ℚ) / r := by
  simp [classicalBound]
  ring

/-- Key symmetry lemma: for a `q = 0` algorithm receiving challenge `(π 1, π n)`,
all secrets `n ≠ 1` induce the exact same distribution of `(π 1, π n)` over uniform `π`,
so swapping `n` with `0` (for `r ≥ 2`, where `0 ≠ 1`) preserves the sum over `π`. -/
theorem q0_swap_symmetry {r : ℕ} {α : Type} [NeZero r] [Fintype α] (hr : 2 ≤ r)
    (A : QAlg r α) (hq : A.gates = []) (n k : ZMod r) (hn : n ≠ 1) :
    ∑ π : Labelling r, successProb (runQ A π n) k =
    ∑ π : Labelling r, successProb (A.init (π 1) (π 0)) k := by
  haveI : Fact (1 < r) := ⟨by omega⟩
  have h01 : (0 : ZMod r) ≠ 1 := zero_ne_one
  let τ : Equiv.Perm (ZMod r) := Equiv.swap n 0
  have hτ1 : τ 1 = 1 := Equiv.swap_apply_of_ne_of_ne hn.symm h01.symm
  have hτn : τ n = 0 := Equiv.swap_apply_left n 0
  let φ : Labelling r ≃ Labelling r := Equiv.mulRight τ
  have hrun : ∀ π : Labelling r, runQ A π n = A.init (π 1) (π n) := by
    intro π; simp [runQ, hq, runQList]
  simp_rw [hrun]
  have hre : ∀ π : Labelling r,
      successProb (A.init (π 1) (π n)) k =
      successProb (A.init ((φ π) 1) ((φ π) 0)) k := by
    intro π
    have h1 : (φ π) 1 = π 1 := by
      show (π * τ) 1 = π 1
      simp [Equiv.Perm.mul_apply, hτ1]
    have h2 : (φ π) 0 = π n := by
      show (π * τ) 0 = π n
      simp [Equiv.Perm.mul_apply, τ, Equiv.swap_apply_right]
    rw [h1, h2]
  calc
    ∑ π : Labelling r, successProb (A.init (π 1) (π n)) k
        = ∑ π : Labelling r, successProb (A.init ((φ π) 1) ((φ π) 0)) k :=
          Finset.sum_congr rfl (fun π _ => hre π)
    _ = ∑ π : Labelling r, successProb (A.init (π 1) (π 0)) k :=
          Equiv.sum_comp φ (fun π => successProb (A.init (π 1) (π 0)) k)

/-- **Exact `q = 0` Challenge-Input Upper Bound**: every valid `0`-query quantum algorithm
receiving the challenge labels `(π 1, π n)` has average success probability at most `2 / r`
(matching `classicalBound r 2 = 2 / r` for comparing the two initial handles `{1, n}`). -/
theorem q0_challenge_bound {r : ℕ} {α : Type} [NeZero r] [Fintype α] (hr : 2 ≤ r)
    (A : QAlg r α) (hA : A.Valid) (hq : A.gates = []) :
    avgSucc A ≤ 2 / (r : ℝ) := by
  have hrpos : (0 : ℝ) < (r : ℝ) := by exact_mod_cast (by omega : 0 < r)
  have hLpos : (0 : ℝ) < (Fintype.card (Labelling r) : ℝ) := by
    exact_mod_cast Fintype.card_pos (α := Labelling r)
  have hP1 : P_succ A 1 ≤ 1 := by
    unfold P_succ
    have hle : ∑ π : Labelling r, successProb (runQ A π 1) 1 ≤
        ∑ _π : Labelling r, (1 : ℝ) := by
      apply Finset.sum_le_sum
      intro π _
      calc
        successProb (runQ A π 1) 1 ≤ normSq (runQ A π 1) := successProb_le_normSq _ _
        _ = 1 := runQ_normSq hA π 1
    simp only [Finset.sum_const, Finset.card_univ, nsmul_eq_mul, mul_one] at hle
    have : (1 / (Fintype.card (Labelling r) : ℝ)) *
        ∑ π : Labelling r, successProb (runQ A π 1) 1 ≤
        (1 / (Fintype.card (Labelling r) : ℝ)) * (Fintype.card (Labelling r) : ℝ) :=
      mul_le_mul_of_nonneg_left hle (by positivity)
    rwa [one_div_mul_cancel (ne_of_gt hLpos)] at this
  have hPne1 : ∑ n ∈ Finset.univ.erase (1 : ZMod r), P_succ A n ≤ 1 := by
    have hrew : ∑ n ∈ Finset.univ.erase (1 : ZMod r), P_succ A n =
        (1 / (Fintype.card (Labelling r) : ℝ)) *
        ∑ π : Labelling r, ∑ n ∈ Finset.univ.erase (1 : ZMod r),
          successProb (A.init (π 1) (π 0)) n := by
      unfold P_succ
      rw [← Finset.mul_sum]
      congr 1
      have hsym : ∀ n ∈ Finset.univ.erase (1 : ZMod r),
          ∑ π : Labelling r, successProb (runQ A π n) n =
          ∑ π : Labelling r, successProb (A.init (π 1) (π 0)) n := by
        intro n hn
        exact q0_swap_symmetry hr A hq n n (Finset.ne_of_mem_erase hn)
      rw [Finset.sum_congr rfl hsym, Finset.sum_comm]
    rw [hrew]
    have hle : ∑ π : Labelling r, ∑ n ∈ Finset.univ.erase (1 : ZMod r),
          successProb (A.init (π 1) (π 0)) n ≤
        ∑ _π : Labelling r, (1 : ℝ) := by
      apply Finset.sum_le_sum
      intro π _
      calc
        ∑ n ∈ Finset.univ.erase (1 : ZMod r), successProb (A.init (π 1) (π 0)) n
            ≤ ∑ n : ZMod r, successProb (A.init (π 1) (π 0)) n :=
              Finset.sum_le_sum_of_subset_of_nonneg (Finset.erase_subset _ _)
                (fun m _ _ => successProb_nonneg _ m)
        _ = normSq (A.init (π 1) (π 0)) := sum_successProb_eq_normSq _
        _ = 1 := hA.1 (π 1) (π 0)
    simp only [Finset.sum_const, Finset.card_univ, nsmul_eq_mul, mul_one] at hle
    have : (1 / (Fintype.card (Labelling r) : ℝ)) *
        ∑ π : Labelling r, ∑ n ∈ Finset.univ.erase (1 : ZMod r),
          successProb (A.init (π 1) (π 0)) n ≤
        (1 / (Fintype.card (Labelling r) : ℝ)) * (Fintype.card (Labelling r) : ℝ) :=
      mul_le_mul_of_nonneg_left hle (by positivity)
    rwa [one_div_mul_cancel (ne_of_gt hLpos)] at this
  have htot : ∑ n : ZMod r, P_succ A n ≤ 2 := by
    have hsplit := Finset.add_sum_erase Finset.univ (fun n => P_succ A n) (Finset.mem_univ (1 : ZMod r))
    linarith
  unfold avgSucc
  calc
    (1 / (r : ℝ)) * ∑ n : ZMod r, P_succ A n ≤ (1 / (r : ℝ)) * 2 :=
      mul_le_mul_of_nonneg_left htot (by positivity)
    _ = 2 / (r : ℝ) := by ring

/-- Constructive optimal `0`-query strategy: outputs scalar `1` if `q_lbl = g_lbl`,
and scalar `0` otherwise. -/
noncomputable def optQ0Alg (r : ℕ) : QAlg r Unit where
  init g q := fun x =>
    if x = (0, 0, (if q = g then (1 : ZMod r) else 0), ()) then 1 else 0
  gates := []

theorem optQ0Alg_valid {r : ℕ} [NeZero r] : (optQ0Alg r).Valid := by
  refine ⟨?_, by simp [optQ0Alg]⟩
  intro g q
  unfold normSq optQ0Alg
  simp [Complex.normSq_one]

/-- **Tightness of the `q = 0` Bound**: `optQ0Alg` achieves exact average success `2 / r`
for every `r ≥ 2`. -/
theorem q0_challenge_tight {r : ℕ} [NeZero r] (hr : 2 ≤ r) :
    avgSucc (optQ0Alg r) = 2 / (r : ℝ) := by
  haveI : Fact (1 < r) := ⟨by omega⟩
  have h01 : (0 : ZMod r) ≠ 1 := zero_ne_one
  have hLpos : (0 : ℝ) < (Fintype.card (Labelling r) : ℝ) := by
    exact_mod_cast Fintype.card_pos (α := Labelling r)
  have hsp : ∀ (π : Labelling r) (n : ZMod r),
      successProb (runQ (optQ0Alg r) π n) n =
        if n = 1 ∨ n = 0 then (1 : ℝ) else 0 := by
    intro π n
    unfold runQ optQ0Alg runQList successProb
    simp only
    by_cases hn1 : n = 1
    · subst hn1
      simp only [↓reduceIte, true_or]
      rw [Finset.sum_eq_single (0 : ZMod r)]
      · rw [Finset.sum_eq_single (0 : ZMod r)]
        · simp [Complex.normSq_one]
        · intro b _ hb; simp [hb]
        · simp
      · intro a _ ha; apply Finset.sum_eq_zero; intro b _; simp [ha]
      · simp
    · have hne : π n ≠ π 1 := fun h => hn1 (π.injective h)
      simp only [hne, ↓reduceIte, hn1, false_or]
      by_cases hn0 : n = 0
      · subst hn0
        simp only [↓reduceIte]
        rw [Finset.sum_eq_single (0 : ZMod r)]
        · rw [Finset.sum_eq_single (0 : ZMod r)]
          · simp [Complex.normSq_one]
          · intro b _ hb; simp [hb]
          · simp
        · intro a _ ha; apply Finset.sum_eq_zero; intro b _; simp [ha]
        · simp
      · simp only [hn0, ↓reduceIte]
        apply Finset.sum_eq_zero; intro a _
        apply Finset.sum_eq_zero; intro b _
        simp [hn0]
  have hP : ∀ n : ZMod r, P_succ (optQ0Alg r) n = if n = 1 ∨ n = 0 then (1 : ℝ) else 0 := by
    intro n
    unfold P_succ
    simp_rw [hsp]
    simp only [Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
    split_ifs <;> field_simp [ne_of_gt hLpos]
  unfold avgSucc
  simp_rw [hP]
  have hsum : (∑ n : ZMod r, if n = 1 ∨ n = 0 then (1 : ℝ) else 0) = 2 := by
    have hfilt : (Finset.univ.filter (fun n : ZMod r => n = 1 ∨ n = 0)) = {1, 0} := by
      ext n; simp
    rw [Finset.sum_ite, Finset.sum_const_zero, add_zero, Finset.sum_const, hfilt,
        Finset.card_pair h01.symm]
    norm_num
  rw [hsum]
  ring

/-! ### Open Shor-Consistent `o(log r)` Quantum Query Conjecture & Small-`r` Checks -/

/-- Explicitly unproved quantitative conjecture (consistent with Shor's `O(log r)`
quantum group-addition queries): any valid algorithm making `q` queries with `4*(q + 1) ≤ log₂ r`
has average success probability at most `1 / 2`. Stated as a `Prop` only (NOT proved). -/
def QuantumLogQueryConjecture (r : ℕ) [NeZero r] : Prop :=
  Nat.Prime r →
    ∀ (α : Type) [Fintype α] (A : QAlg r α),
      A.Valid → 4 * (A.queries + 1) ≤ Nat.log 2 r → avgSucc A ≤ (1 / 2 : ℝ)

-- Kernel-checked small-r arithmetic examples
example : addLabel (Equiv.refl (ZMod 5)) (2 : ZMod 5) (4 : ZMod 5) = 1 := by decide
example : (addEquiv (Equiv.refl (ZMod 7)) Unit (3, 5, 0, ())).2.1 = (1 : ZMod 7) := by decide
example : classicalBound 7 2 = 2 / 7 := by simp [classicalBound, Nat.choose]; norm_num
example : classicalBound 13 4 = 7 / 13 := by simp [classicalBound, Nat.choose]; norm_num
example : avgSucc (optQ0Alg 7) = 2 / 7 := by
  simpa using q0_challenge_tight (r := 7) (by omega)
example : avgSucc (optQ0Alg 13) = 2 / 13 := by
  simpa using q0_challenge_tight (r := 13) (by omega)

end QuantumGGM
