/-
Birthday collision tail bounds for batch rho.

A random function on a set of size `N` observed on `k` independent uniform starting points has
collision probability at least `1 - exp(-k(k-1)/(2N))` and at most `k(k-1)/(2N)`.  The key finite
inequality is `∏_{i<k} (1 - i/N) ≤ exp(-k(k-1)/(2N))`.
-/
import Mathlib

namespace BatchRho

open Finset

/-- Pointwise inequality `1 - x ≤ exp(-x)`. -/
theorem one_sub_le_exp_neg (x : ℝ) : 1 - x ≤ Real.exp (-x) := by
  have h := Real.add_one_le_exp (-x)
  linarith

/-- Sum of the first `k` natural numbers, as a real identity. -/
theorem sum_range_cast (k : ℕ) :
    (Finset.sum (Finset.range k) (fun i => (i : ℝ))) = (k : ℝ) * ((k : ℝ) - 1) / 2 := by
  induction k with
  | zero => simp
  | succ n ih =>
      rw [Finset.sum_range_succ, ih]
      push_cast
      ring

/-- **Collision tail bound (finite product form).**  If `k ≤ N` independent uniform draws are
made from a set of size `N`, the probability that all `k` draws are distinct,
`∏_{i<k} (1 - i/N)`, is at most `exp(-k(k-1)/(2N))`. -/
theorem no_collision_le_exp (N k : ℕ) (hN : 0 < N) (hk : k ≤ N) :
    Finset.prod (Finset.range k) (fun i => (1 - (i : ℝ) / N)) ≤
      Real.exp (-((k : ℝ) * ((k : ℝ) - 1) / (2 * (N : ℝ)))) := by
  have hNpos : (0 : ℝ) < N := by exact_mod_cast hN
  have aux : ∀ m : ℕ, m ≤ N →
      Finset.prod (Finset.range m) (fun i => (1 - (i : ℝ) / N)) ≤
        Real.exp (-((m : ℝ) * ((m : ℝ) - 1) / (2 * (N : ℝ)))) := by
    intro m
    induction m with
    | zero =>
        intro _
        simp
    | succ j ih =>
        intro hj
        rw [Finset.prod_range_succ]
        have hjN : j ≤ N := Nat.le_of_succ_le hj
        have ih' := ih hjN
        have hnonneg : 0 ≤ Finset.prod (Finset.range j) (fun i => (1 - (i : ℝ) / N)) := by
          apply Finset.prod_nonneg
          intro i hi
          have hik : i < j := Finset.mem_range.mp hi
          have hile : (i : ℝ) ≤ (N : ℝ) := by
            exact_mod_cast (le_of_lt (lt_of_lt_of_le hik hjN))
          have hdiv : (i : ℝ) / N ≤ 1 := (div_le_one hNpos).mpr hile
          linarith
        have hfac : 0 ≤ 1 - (j : ℝ) / N := by
          have hjle : (j : ℝ) ≤ (N : ℝ) := by exact_mod_cast hjN
          have hdiv : (j : ℝ) / N ≤ 1 := (div_le_one hNpos).mpr hjle
          linarith
        have hstep : (1 - (j : ℝ) / N) ≤ Real.exp (-((j : ℝ) / N)) := one_sub_le_exp_neg _
        calc Finset.prod (Finset.range j) (fun i => (1 - (i : ℝ) / N)) * (1 - (j : ℝ) / N)
            ≤ Real.exp (-((j : ℝ) * ((j : ℝ) - 1) / (2 * (N : ℝ)))) * Real.exp (-((j : ℝ) / N)) :=
              mul_le_mul ih' hstep hfac (Real.exp_pos _).le
          _ = Real.exp (-(((j + 1 : ℕ) : ℝ) * (((j + 1 : ℕ) : ℝ) - 1) / (2 * (N : ℝ)))) := by
              rw [← Real.exp_add]
              congr 1
              push_cast
              field_simp
              ring
  exact aux k hk

/-- **Collision probability lower bound.**  For `k ≤ N` independent uniform draws, the collision
probability is at least `1 - exp(-k(k-1)/(2N))`. -/
theorem collision_lower_bound (N k : ℕ) (hN : 0 < N) (hk : k ≤ N) :
    1 - Real.exp (-((k : ℝ) * ((k : ℝ) - 1) / (2 * (N : ℝ)))) ≤
      1 - (Finset.prod (Finset.range k) (fun i => (1 - (i : ℝ) / N))) := by
  have hprod := no_collision_le_exp N k hN hk
  linarith

end BatchRho
