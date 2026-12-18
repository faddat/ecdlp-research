import Mathlib

/-!
# T-1452: finite systems of rho collision equations in the ZMod r scalar model

In the scalar model P=1, Q(n)=n (x ↦ xP identifies the order-r group with
additive `ZMod r`), a collision equation is `a + b*n = a' + b'*n`.
This file proves uniqueness/recovery and the degenerate all-or-empty case
for an arbitrary finite list of such equations.
-/

namespace T1452

structure Eqn (r : ℕ) where
  a : ZMod r
  b : ZMod r
  a' : ZMod r
  b' : ZMod r

def Eqn.holds {r : ℕ} (e : Eqn r) (n : ZMod r) : Prop :=
  e.a + e.b * n = e.a' + e.b' * n

def Sat {r : ℕ} (l : List (Eqn r)) (n : ZMod r) : Prop :=
  ∀ e ∈ l, e.holds n

def AllDegenerate {r : ℕ} (l : List (Eqn r)) : Prop :=
  ∀ e ∈ l, e.b = e.b'

section
variable {r : ℕ} [Fact r.Prime]

theorem eqn_unique (e : Eqn r) {n : ZMod r} (hn : e.holds n) (hb : e.b ≠ e.b') :
    n = (e.a - e.a') / (e.b' - e.b) ∧
      ∀ m : ZMod r, e.holds m → m = n := by
  unfold Eqn.holds at hn
  have hden : e.b' - e.b ≠ 0 := sub_ne_zero.mpr (Ne.symm hb)
  have key : (e.b' - e.b) * n = e.a - e.a' := by linear_combination -hn
  constructor
  · rw [eq_div_iff hden]
    simpa [mul_comm] using key
  · intro m hm
    unfold Eqn.holds at hm
    have keym : (e.b' - e.b) * m = e.a - e.a' := by linear_combination -hm
    have hEq : (e.b' - e.b) * m = (e.b' - e.b) * n := by rw [keym, key]
    exact mul_left_cancel₀ hden hEq

/-- If a list has a solution and one of its equations is nondegenerate,
that equation gives the unique common solution and all other equations
hold at the recovered value. -/
theorem nondeg_recovery (l : List (Eqn r)) {n : ZMod r} (hn : Sat l n)
    (e : Eqn r) (he : e ∈ l) (hb : e.b ≠ e.b') :
    n = (e.a - e.a') / (e.b' - e.b) ∧
      (∀ m : ZMod r, Sat l m → m = n) ∧
      Sat l ((e.a - e.a') / (e.b' - e.b)) := by
  have h := eqn_unique e (hn e he) hb
  refine ⟨h.1, ?_, ?_⟩
  · intro m hm
    exact h.2 m (hm e he)
  · intro e' he'
    simpa [h.1] using hn e' he'

theorem nondeg_exists_unique (l : List (Eqn r)) {n : ZMod r} (hn : Sat l n)
    (h : ∃ e, e ∈ l ∧ e.b ≠ e.b') :
    ∃ e, e ∈ l ∧ e.b ≠ e.b' ∧
      n = (e.a - e.a') / (e.b' - e.b) ∧
      (∀ m : ZMod r, Sat l m → m = n) ∧
      Sat l ((e.a - e.a') / (e.b' - e.b)) := by
  obtain ⟨e, he, hb⟩ := h
  exact ⟨e, he, hb, nondeg_recovery l hn e he hb⟩

/-- Degenerate system theorem: if every equation has b=b', the solution set
is exactly the set of n for which all constants a and a' agree. -/
theorem sat_iff_of_all_deg (l : List (Eqn r)) (hdeg : AllDegenerate l) :
    Sat l n ↔ ∀ e ∈ l, e.a = e.a' := by
  constructor
  · intro hn e he
    have hb := hdeg e he
    have hh := hn e he
    unfold Eqn.holds at hh
    rw [hb] at hh
    exact add_right_cancel hh
  · intro ha e he
    unfold Eqn.holds
    rw [ha e he, hdeg e he]

theorem degenerate_all_or_empty (l : List (Eqn r)) (hdeg : AllDegenerate l) :
    (∀ n : ZMod r, Sat l n) ∨ (∀ n : ZMod r, ¬ Sat l n) := by
  by_cases h : ∀ e ∈ l, e.a = e.a'
  · left
    intro n
    exact (sat_iff_of_all_deg l hdeg).2 h
  · right
    intro n hn
    exact h ((sat_iff_of_all_deg l hdeg).mp hn)

theorem degenerate_exists_iff (l : List (Eqn r)) (hdeg : AllDegenerate l) :
    (∃ n : ZMod r, Sat l n) ↔ ∀ e ∈ l, e.a = e.a' := by
  constructor
  · rintro ⟨n, hn⟩
    exact (sat_iff_of_all_deg l hdeg).mp hn
  · intro h
    exact ⟨0, (sat_iff_of_all_deg l hdeg).2 h⟩

end

instance : Fact (Nat.Prime 101) := ⟨by decide⟩

def Lnon : List (Eqn 101) := [⟨5, 11, 99, 3⟩, ⟨1, 2, 28, 4⟩]
def Lall : List (Eqn 101) := [⟨5, 7, 5, 7⟩, ⟨1, 2, 1, 2⟩]
def Lnone : List (Eqn 101) := [⟨5, 7, 99, 7⟩]

theorem numeric_nondegenerate :
    Sat Lnon (37 : ZMod 101) ∧
      (37 : ZMod 101) = ((5 : ZMod 101) - 99) / ((3 : ZMod 101) - 11) := by
  have hden : ((3 : ZMod 101) - 11) ≠ 0 := by decide
  constructor
  · unfold Sat Eqn.holds Lnon
    decide
  · rw [eq_div_iff hden]
    decide

theorem numeric_all_degenerate : ∀ n : ZMod 101, Sat Lall n := by
  intro n
  unfold Sat Eqn.holds Lall
  decide +revert

theorem numeric_none_degenerate : ∀ n : ZMod 101, ¬ Sat Lnone n := by
  intro n
  unfold Sat Eqn.holds Lnone
  decide +revert

end T1452
