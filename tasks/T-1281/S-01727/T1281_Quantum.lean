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

end T1281Quantum
