import Mathlib
open scoped BigOperators
namespace T1281Quantum

/-- A random injective labelling of the cyclic group `ZMod r`. -/
abbrev Labelling (r : ℕ) := Equiv.Perm (ZMod r)

/-- The labelled group-operation oracle: add the two hidden group elements and
return the label of their sum.  This uses a random permutation and does NOT take
the secret scalar as an argument. -/
def addLabel {r : ℕ} (π : Labelling r) (a b : ZMod r) : ZMod r :=
  π (π.symm a + π.symm b)

/-- The classical labelled addition query is `addLabel`.  The same bijection is a
permutation of the two-label state space, hence gives the quantum superposition
oracle via the amplitude permutation below. -/
def addEquiv {r : ℕ} (π : Labelling r) :
    ZMod r × ZMod r ≃ ZMod r × ZMod r where
  toFun p := (p.1, addLabel π p.1 p.2)
  invFun p := (p.1, π (π.symm p.2 - π.symm p.1))
  left_inv p := by
    rcases p with ⟨a, b⟩
    simp [addLabel]
  right_inv p := by
    rcases p with ⟨a, b⟩
    simp [addLabel]

abbrev QPair (r : ℕ) := ZMod r × ZMod r → ℂ

noncomputable def pairNormSq {r : ℕ} [NeZero r] (v : QPair r) : ℝ :=
  ∑ p : ZMod r × ZMod r, Complex.normSq (v p)

/-- A quantum superposition group-addition query: apply the oracle permutation
to the amplitudes.  The secret scalar enters only through the random labelling of
the given target point, never as an operator parameter such as a shift by n. -/
def qadd {r : ℕ} (π : Labelling r) (v : QPair r) : QPair r :=
  fun p => v ((addEquiv π).symm p)

theorem pairNormSq_qadd {r : ℕ} [NeZero r] (π : Labelling r) (v : QPair r) :
    pairNormSq (qadd π v) = pairNormSq v := by
  unfold pairNormSq qadd
  exact Equiv.sum_comp ((addEquiv π).symm) (fun p => Complex.normSq (v p))

/-- Measurement in the labelled basis: after measuring the first label register,
`successProb π v n` is the probability that the measured label equals the label
of the target secret `n`.  It is secret-dependent and equals `1/r` for an
uninformed uniform state, not identically. -/
noncomputable def successProb {r : ℕ} [NeZero r]
    (π : Labelling r) (v : QPair r) (n : ZMod r) : ℝ :=
  ∑ b : ZMod r, Complex.normSq (v (π n, b))

/-- Uniform average over the secret (the usual average success probability). -/
noncomputable def averageSuccessProb {r : ℕ} [NeZero r]
    (π : Labelling r) (v : QPair r) : ℝ :=
  (1 / (Fintype.card (ZMod r) : ℝ)) * ∑ n : ZMod r, successProb π v n

/-- Uniform averaging over all random labellings. -/
noncomputable def averageOverLabellings {r : ℕ} [NeZero r]
    (f : Labelling r → ℝ) : ℝ :=
  (1 / (Fintype.card (Labelling r) : ℝ)) * ∑ π : Labelling r, f π

/-- Classical comparison-only finite bound `(C(t,2)+1)/r` (S-01498). -/
def classicalBound (r t : ℕ) : ℚ := (Nat.choose t 2 + 1 : ℚ) / (r : ℚ)

example : addLabel (Equiv.refl (ZMod 3)) (1 : ZMod 3) (1 : ZMod 3) = 2 := by
  decide

example : (addEquiv (Equiv.refl (ZMod 3)) (1, 1)).2 = (2 : ZMod 3) := by
  decide

/-- A finite q-query strategy: an initial pair-state and q π-independent gate maps
interleaved with q applications of the labelled addition oracle.  This is a merely
semantic (Prose-explicit) finite type; no bound is asserted for it. -/
structure QStrategy (r q : ℕ) where
  init : QPair r
  gate : Fin q → QPair r → QPair r

def runQ {r q : ℕ} (A : QStrategy r q) (π : Labelling r) : QPair r :=
  (List.finRange q).foldl (fun v i => A.gate i (qadd π v)) A.init

/-- Success probability of a strategy at a fixed secret n, averaged uniformly over
random labellings π.  The secret enters through the measured target label π n. -/
noncomputable def P_succ {r q : ℕ} [NeZero r] (A : QStrategy r q) (n : ZMod r) : ℝ :=
  averageOverLabellings (fun π => successProb π (runQ A π) n)

/-- Exact finite quantum query conjecture in Lean: for prime r and q^4 ≤ r/16,
every q-query norm-preserving strategy with normalised initial state has average
success probability at most 1/2.  This is a Prop definition, **not proved**. -/
def QuantumQueryConjecture (r : ℕ) [NeZero r] : Prop :=
  Nat.Prime r → ∀ q : ℕ, 16 * q ^ 4 ≤ r →
    ∀ A : QStrategy r q,
      (∀ i v, pairNormSq (A.gate i v) = pairNormSq v) →
      pairNormSq A.init = 1 →
      (1 / (r : ℝ)) * ∑ n : ZMod r, P_succ A n ≤ (1 / 2 : ℝ)

theorem classicalBound_zero (r : ℕ) : classicalBound r 0 = (1 : ℚ) / r := by
  simp [classicalBound]

theorem q0_average_success {r : ℕ} [NeZero r] (A : QStrategy r 0)
    (hinit : pairNormSq A.init = 1) :
    (1 / (r : ℝ)) * ∑ n : ZMod r, P_succ A n = 1 / (r : ℝ) := by
  have hrun : ∀ π : Labelling r, runQ A π = A.init := by
    intro π
    simp [runQ, List.finRange]
  simp only [P_succ, hrun, averageOverLabellings, successProb]
  have hsumπ : ∀ π : Labelling r,
      (∑ n : ZMod r, ∑ x : ZMod r, Complex.normSq (A.init (π n, x))) = 1 := by
    intro π
    calc
      ∑ n : ZMod r, ∑ x : ZMod r, Complex.normSq (A.init (π n, x))
          = ∑ y : ZMod r, ∑ x : ZMod r, Complex.normSq (A.init (y, x)) :=
              Equiv.sum_comp π (fun y : ZMod r => ∑ x : ZMod r,
                Complex.normSq (A.init (y, x)))
      _ = pairNormSq A.init := by
            unfold pairNormSq
            exact (Fintype.sum_prod_type (fun p : ZMod r × ZMod r =>
              Complex.normSq (A.init p))).symm
      _ = 1 := hinit
  rw [← Finset.mul_sum]
  have hswap : (∑ n : ZMod r, ∑ π : Labelling r,
        ∑ x : ZMod r, Complex.normSq (A.init (π n, x)))
      = ∑ π : Labelling r, ∑ n : ZMod r,
        ∑ x : ZMod r, Complex.normSq (A.init (π n, x)) := Finset.sum_comm
  rw [hswap]
  simp [hsumπ]

end T1281Quantum
