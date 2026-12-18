import Mathlib

open scoped BigOperators
open Finset

namespace T1281Quantum

/-- The finite computational Hilbert space of the (label-indexed) generic game. -/
abbrev QState (r : ℕ) := ZMod r → ℂ

noncomputable def qnormSq {r : ℕ} [NeZero r] (v : QState r) : ℝ :=
  ∑ x : ZMod r, Complex.normSq (v x)

/-- A classical group-operation oracle query: label x goes to label x+n. -/
def classicalQuery {r : ℕ} (n x : ZMod r) : ZMod r := x + n

/-- A quantum superposition query to the same oracle: the unitary shift of
amplitudes by n.  `shift n v` is the amplitude vector after querying a state v. -/
def shift {r : ℕ} (n : ZMod r) (v : QState r) : QState r := fun x => v (x - n)

/-- A label change of basis / random naming: the same state expressed on labels.
`labelling` is a permutation of ZMod r, i.e. the random injective encoding. -/
abbrev Labelling (r : ℕ) := Equiv.Perm (ZMod r)

def labelShift {r : ℕ} (e : Labelling r) (n : ZMod r) (v : QState r) : QState r :=
  fun x => v (e.symm (e x - n))

theorem qnormSq_shift {r : ℕ} [NeZero r] (n : ZMod r) (v : QState r) :
    qnormSq (shift n v) = qnormSq v := by
  unfold qnormSq shift
  let e : ZMod r ≃ ZMod r := Equiv.addRight (-n)
  calc
    ∑ x : ZMod r, Complex.normSq (v (x - n))
        = ∑ x : ZMod r, Complex.normSq (v (e x)) := by
            apply Finset.sum_congr rfl
            intro x _
            simp [e, sub_eq_add_neg]
    _ = ∑ x : ZMod r, Complex.normSq (v x) := Equiv.sum_comp e (fun y => Complex.normSq (v y))

/-- If v is a normalised final state, `Complex.normSq (v x)` is the probability
of measuring the label x. -/
noncomputable def outcomeProb {r : ℕ} [NeZero r] (v : QState r) (x : ZMod r) : ℝ :=
  Complex.normSq (v x)

noncomputable def averageOutcomeProb {r : ℕ} [NeZero r] (v : QState r) : ℝ :=
  (1 / (Fintype.card (ZMod r) : ℝ)) * ∑ x : ZMod r, outcomeProb v x

/-- Uniform average over all random labellings `Equiv.Perm (ZMod r)` (the random
injective encoding of the generic-group model). -/
noncomputable def averageOverLabellings {r : ℕ} [NeZero r]
    (f : Labelling r → ℝ) : ℝ :=
  (1 / (Fintype.card (Labelling r) : ℝ)) * ∑ e : Labelling r, f e

/-- The classical comparison-only finite success bound`(C(t,2)+1)/r` used for
comparison (S-01498). -/
def classicalBound (r t : ℕ) : ℚ := (Nat.choose t 2 + 1 : ℚ) / (r : ℚ)

-- The general quantum query bound is NOT proved in this file.  See the report for
-- the exact open quantitative statement.

end T1281Quantum
