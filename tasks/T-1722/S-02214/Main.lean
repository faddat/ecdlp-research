import Mathlib

/-! T-1722: the negation walk has no closures of odd period.

Definitions are those of S-02180 (T-1688): patterns
`(Fin m -> Fin M) × (Fin m -> Fin 2)` (jump indices and sign choices,
0 = +1, 1 = -1), suffix coefficient of step `i` = product of signs from
`i` to the end, and a pattern is *class-closed* when every per-index
coefficient sum vanishes (no condition on total sign: quotient by
`{+1,-1}`).

Main theorem: for every odd period `m` and every jump-table size `M`,
`(classSet M m).card = 0`.  Proof: class closure forces the sum of all
suffix coefficients to vanish (it is the sum over indices of the
per-index sums), but each suffix coefficient is `±1`, so vanishing sum
forces equally many `+1` and `-1` coefficients, i.e. `m` even.

Detector correspondence: in the free-jump idealisation, a detector lag-`m`
repeat (canonical x equal to the x `m` steps earlier, with generic jump
coefficients) is exactly a class-closed pattern of length `m`; primitive
closures are a subset of class closures.  Hence odd lags 3, 5, 7, ...
have count zero in that model, for every odd `m`, not only `m = 3`. -/

namespace T1722

/-- Sign value: `0` means `+1`, `1` means `-1` (S-02180 definition). -/
def sval (b : Fin 2) : ℤ := if b = 0 then 1 else -1

lemma sval_cases (b : Fin 2) : sval b = 1 ∨ sval b = -1 := by
  fin_cases b <;> simp [sval]

/-- A sign-index pattern of length `m` over a jump table of size `M`
(S-02180 definition). -/
abbrev Pat (M m : ℕ) := (Fin m → Fin M) × (Fin m → Fin 2)

/-- Suffix coefficient multiplying jump `i` in the signed sum
(S-02180 definition). -/
def coeff {m : ℕ} (a : Fin m → Fin 2) (i : Fin m) : ℤ :=
  ∏ j ∈ Finset.univ.filter (fun j : Fin m => i ≤ j), sval (a j)

/-- Class closure: every per-index coefficient sum vanishes, with no
condition on the total sign (S-02180 definition). -/
def classClosed (M m : ℕ) (p : Pat M m) : Prop :=
  ∀ j : Fin M, (∑ i, if p.1 i = j then coeff p.2 i else 0) = 0

instance decidableClassClosed (M m : ℕ) (p : Pat M m) :
    Decidable (classClosed M m p) := by
  unfold classClosed
  infer_instance

/-- The finset of class-closed patterns (S-02180 definition). -/
noncomputable def classSet (M m : ℕ) : Finset (Pat M m) := by
  classical
  exact Finset.univ.filter (classClosed M m)

/-- Primitive closures: any primitivity-filtered subset of the
class closures (e.g. no shorter closed subsegment). -/
noncomputable def primitiveSet (M m : ℕ) (prim : Pat M m → Prop)
    [DecidablePred prim] : Finset (Pat M m) :=
  (classSet M m).filter prim

/-- A product of signs is a sign. -/
lemma prod_sval_cases {α : Type*} [DecidableEq α] (s : Finset α) (f : α → Fin 2) :
    (∏ j ∈ s, sval (f j)) = 1 ∨ (∏ j ∈ s, sval (f j)) = -1 := by
  induction s using Finset.induction with
  | empty => left; simp
  | insert a s ha ih =>
      rw [Finset.prod_insert ha]
      rcases sval_cases (f a) with h1 | h1 <;> rcases ih with h2 | h2 <;>
        simp [h1, h2]

/-- Every suffix coefficient is `±1`. -/
lemma coeff_cases {m : ℕ} (a : Fin m → Fin 2) (i : Fin m) :
    coeff a i = 1 ∨ coeff a i = -1 :=
  prod_sval_cases _ _

/-- Class closure forces the total coefficient sum to vanish: it is the
sum over jump indices of the per-index sums. -/
lemma sum_coeff_eq_zero {M m : ℕ} {p : Pat M m} (h : classClosed M m p) :
    (∑ i, coeff p.2 i) = 0 := by
  have hsum : (∑ i, coeff p.2 i)
      = ∑ j : Fin M, ∑ i, (if p.1 i = j then coeff p.2 i else 0) := by
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl
    intro i _
    symm
    rw [Finset.sum_ite_eq Finset.univ (p.1 i) (fun _ => coeff p.2 i)]
    simp
  rw [hsum]
  exact Finset.sum_eq_zero fun j _ => h j

/-- No class-closed pattern has odd length. -/
theorem not_classClosed_of_odd {M m : ℕ} (hm : Odd m) (p : Pat M m) :
    ¬ classClosed M m p := by
  intro h
  classical
  set P : Finset (Fin m) := Finset.univ.filter (fun i => coeff p.2 i = 1)
    with hP
  have hsplit := Finset.sum_filter_add_sum_filter_not Finset.univ
    (fun i => coeff p.2 i = 1) (fun i => coeff p.2 i)
  rw [sum_coeff_eq_zero h] at hsplit
  have hPsum : (∑ i ∈ P, coeff p.2 i) = (P.card : ℤ) := by
    calc (∑ i ∈ P, coeff p.2 i) = ∑ _i ∈ P, (1 : ℤ) :=
          Finset.sum_congr rfl (fun i hi => (Finset.mem_filter.mp hi).2)
      _ = (P.card : ℤ) := by simp
  have hNsum : (∑ i ∈ Finset.univ.filter (fun i => ¬ coeff p.2 i = 1),
      coeff p.2 i)
      = -((Finset.univ.filter (fun i => ¬ coeff p.2 i = 1)).card : ℤ) := by
    calc (∑ i ∈ Finset.univ.filter (fun i => ¬ coeff p.2 i = 1), coeff p.2 i)
        = ∑ _i ∈ Finset.univ.filter (fun i => ¬ coeff p.2 i = 1), (-1 : ℤ) :=
          Finset.sum_congr rfl (fun i hi => by
            have hne := (Finset.mem_filter.mp hi).2
            rcases coeff_cases p.2 i with h1 | h1
            · exact absurd h1 hne
            · exact h1)
      _ = -((Finset.univ.filter (fun i => ¬ coeff p.2 i = 1)).card : ℤ) := by
          simp [Finset.sum_const, nsmul_eq_mul]
  rw [hPsum, hNsum] at hsplit
  have hcard : P.card
      + (Finset.univ.filter (fun i => ¬ coeff p.2 i = 1)).card = m := by
    have := Finset.card_filter_add_card_filter_not
      (s := Finset.univ) (p := fun i => coeff p.2 i = 1)
    simpa using this
  have heq : (P.card : ℤ)
      = ((Finset.univ.filter (fun i => ¬ coeff p.2 i = 1)).card : ℤ) := by
    linarith
  have heqN : P.card
      = (Finset.univ.filter (fun i => ¬ coeff p.2 i = 1)).card := by
    exact_mod_cast heq
  obtain ⟨k, hk⟩ := hm
  omega

/-- Main theorem: the number of class closures of any odd period is
zero, for an arbitrary jump table of size `M` and the unit group
`{+1, -1}`. -/
theorem classSet_odd_card (M : ℕ) {m : ℕ} (hm : Odd m) :
    (classSet M m).card = 0 := by
  classical
  rw [Finset.card_eq_zero]
  apply Finset.eq_empty_of_forall_notMem
  intro p hp
  have hclosed : classClosed M m p := by
    have := Finset.mem_filter.mp hp
    exact this.2
  exact not_classClosed_of_odd hm p hclosed

/-- Corollary: primitive closures of odd period also number zero, for
any primitivity predicate, since they form a subset of the class
closures. -/
theorem primitiveSet_odd_card (M : ℕ) {m : ℕ} (hm : Odd m)
    (prim : Pat M m → Prop) [DecidablePred prim] :
    (primitiveSet M m prim).card = 0 := by
  classical
  have hsub : primitiveSet M m prim ⊆ classSet M m :=
    Finset.filter_subset _ _
  have hempty : classSet M m = ∅ := by
    rw [← Finset.card_eq_zero]
    exact classSet_odd_card M hm
  rw [hempty] at hsub
  exact Finset.card_eq_zero.mpr (Finset.subset_empty.mp hsub)

/-- Detector correspondence, as a lemma: a lag-`m` repeat in the
free-jump idealisation yields a class-closed pattern, so for odd `m`
no such repeat pattern exists.  Stated contrapositively over patterns:
every length-`m` pattern with `m` odd fails at least one per-index
closure equation. -/
theorem odd_lag_no_closure (M : ℕ) {m : ℕ} (hm : Odd m) (p : Pat M m) :
    ∃ j : Fin M, (∑ i, if p.1 i = j then coeff p.2 i else 0) ≠ 0 := by
  by_contra hcon
  push_neg at hcon
  exact not_classClosed_of_odd hm p hcon

end T1722
