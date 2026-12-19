/-
ECDLP lab task T-1776: Lean 4 + Mathlib formalization of mu_k-folded
Floyd cycle-parity cancellation and 1-extra-lap recovery (S-02269).

Model: a folded Pollard walker holds states x = a*P + b*Q; each lap applies
an automorphism sigma of exact order d (d = 2 negation fold, d = 3 cubic
class fold on j = 0 curves, d = 6 full mu_6 fold) to the scalar pair and
then adds a fixed jump offset O = (da, db).  The step map is

    addO sigma O x = sigma x + O.

Contents:
  * Abstract layer in an arbitrary AddCommGroup G:
      - m-lap iterate formula  addO^[m] x = sigma^[m] x + sum_{j<m} sigma^[j] O;
      - degenerate-collision theorem: exact order d >= 2 and d | m imply
        addO^[m] x = x (zero drift: the m-lap Floyd meeting is forced and
        useless even on real cycles);
      - one-extra-lap theorem: addO^[m+1] x = sigma x + O (a genuine new
        state: one extra meeting resolves the false collision with no restart).
  * Concrete coordinate model G = ZMod r x ZMod r (r prime), sigma =
    multiplication by a unit zeta of exact order d:
      - explicit m-lap iterate;
      - geom_sum_period_zero: sum_{j<d} zeta^j = 0 for zeta of exact order
        d > 1, hence zero drift for every d | m;
      - recovery_unique: the (m, m+1)-lap collision between (a, b) and
        (zeta*a + da, zeta*b + db) uniquely determines
        n = ((zeta - 1)*a + da) / ((zeta - 1)*b + db) whenever the
        denominator is nonzero.
  * Machine-checked numeric examples for k = 2, 3, 6 over ZMod 7
    (zeta = 6, 2, 3 with exact orders 2, 3, 6): degenerate m-lap meetings,
    genuine (m+1)-lap folded states, and the recovery equation.  All checks
    are kernel `decide` on computable ZMod 7 arithmetic.

No sorry, no axiom, no native_decide.  Constant-factor algebraic
verification only; no o(sqrt r) claim.
-/

import Mathlib.Data.ZMod.Basic
import Mathlib.Tactic

namespace EcdlpWalk

section Abstract

variable {G : Type*} [AddCommGroup G]

/-- One lap of the folded walk: apply the automorphism `σ`, then add the
fixed offset `O`. -/
def addO (σ : G →+ G) (O : G) : G → G := fun x => σ x + O

/-- Telescoping with an extra term: `∑_{i<n} f (i+1) = (∑_{i<n} f i) + (f n - f 0)`. -/
theorem telescope' (f : ℕ → G) (n : ℕ) :
    (∑ i ∈ Finset.range n, f (i + 1))
      = (∑ i ∈ Finset.range n, f i) + (f n - f 0) := by
  induction n with
  | zero => simp
  | succ n ih => rw [Finset.sum_range_succ, Finset.sum_range_succ, ih]; abel

/-- Key drift identity: for `σ` with `σ^[d] = id` and no nonzero fixed point,
the d-lap drift sum vanishes exactly. -/
theorem sum_iterates_eq_zero (σ : G →+ G) (O : G) (d : ℕ)
    (hσ : ∀ x, (σ : G → G)^[d] x = x)
    (hfaith : ∀ y, σ y = y → y = 0) :
    (∑ j ∈ Finset.range d, ((σ : G → G)^[j] O)) = 0 := by
  have hkey : ((σ : G → G)) (∑ j ∈ Finset.range d, ((σ : G → G)^[j] O))
      = (∑ j ∈ Finset.range d, ((σ : G → G)^[j] O)) := by
    rw [map_sum]
    have hshift : (∑ j ∈ Finset.range d, ((σ : G → G) ((σ : G → G)^[j] O)))
        = (∑ j ∈ Finset.range d, ((σ : G → G)^[j + 1] O)) := by
      exact Finset.sum_congr rfl fun j _ => by rw [Function.iterate_succ_apply']
    rw [hshift, telescope' (fun j => ((σ : G → G)^[j] O)) d, hσ O]
    simp [Function.iterate_zero_apply]
  exact hfaith _ hkey

/-- The drift sum over `m` laps vanishes whenever `d ∣ m`: the sum is a
concatenation of zero blocks. -/
theorem sum_iterates_zero_of_dvd (σ : G →+ G) (O : G) (d m : ℕ)
    (hσ : ∀ x, (σ : G → G)^[d] x = x)
    (hfaith : ∀ y, σ y = y → y = 0)
    (hmd : d ∣ m) :
    (∑ j ∈ Finset.range m, ((σ : G → G)^[j] O)) = 0 := by
  have hσq : ∀ q' x, ((σ : G → G)^[d * q'] x) = x := by
    intro q'
    induction q' with
    | zero => intro x; simp
    | succ q' ih =>
      intro x
      rw [Nat.mul_succ, Function.iterate_add_apply, ih x, hσ]
  obtain ⟨q, rfl⟩ := hmd
  induction q with
  | zero => simp
  | succ q ih =>
    have hshift : (∑ i ∈ Finset.range d, ((σ : G → G)^[d * q + i] O))
        = (∑ i ∈ Finset.range d, ((σ : G → G)^[i] O)) := by
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [Nat.add_comm, Function.iterate_add_apply, hσq O]
    rw [Nat.mul_succ, Finset.sum_range_add, ih, add_zero, hshift,
      sum_iterates_eq_zero σ O d hσ hfaith]

/-- **m-lap iterate formula.**  After `m` laps the walker state is
`σ^[m] x + ∑_{j<m} σ^[j] O`. -/
theorem addO_iterate (σ : G →+ G) (O : G) (m : ℕ) (x : G) :
    (addO σ O)^[m] x
      = ((σ : G → G)^[m] x) + (∑ j ∈ Finset.range m, ((σ : G → G)^[j] O)) := by
  induction m generalizing x with
  | zero => simp
  | succ m ih =>
    rw [Function.iterate_succ_apply', ih]
    show ((σ : G → G) (((σ : G → G)^[m] x)
        + (∑ j ∈ Finset.range m, ((σ : G → G)^[j] O))) ) + O
        = ((σ : G → G)^[m + 1] x)
          + (∑ j ∈ Finset.range (m + 1), ((σ : G → G)^[j] O))
    rw [map_add, map_sum, Function.iterate_succ_apply',
      Finset.sum_range_succ', Function.iterate_zero_apply]
    simp only [Function.iterate_succ_apply']
    abel

/-- **Degenerate collision / zero drift.**  If `σ` has exact order `d ≥ 2`
and `d ∣ m`, then after `m` laps the walker returns exactly to `x`: the
m-lap Floyd meeting is degenerate even on real cycles. -/
theorem addO_period_degenerate (σ : G →+ G) (O : G) (d m : ℕ)
    (hσ : ∀ x, (σ : G → G)^[d] x = x)
    (hfaith : ∀ y, σ y = y → y = 0)
    (hmd : d ∣ m) (x : G) :
    (addO σ O)^[m] x = x := by
  have hσq : ∀ q' x, ((σ : G → G)^[d * q'] x) = x := by
    intro q'
    induction q' with
    | zero => intro x; simp
    | succ q' ih =>
      intro x
      rw [Nat.mul_succ, Function.iterate_add_apply, ih x, hσ]
  rw [addO_iterate]
  obtain ⟨q, rfl⟩ := hmd
  rw [hσq q x, sum_iterates_zero_of_dvd σ O d (d * q) hσ hfaith (Nat.dvd_mul_left d q),
    add_zero]

/-- **One-extra-lap recovery collision.**  Advancing one extra lap from the
degenerate `m`-lap meeting gives the folded state `σ x + O`: this is why a
single extra meeting resolves every even-lap (d = 2) false collision with
no restart. -/
theorem addO_extra_lap (σ : G →+ G) (O : G) (d m : ℕ)
    (hσ : ∀ x, (σ : G → G)^[d] x = x)
    (hfaith : ∀ y, σ y = y → y = 0)
    (hmd : d ∣ m) (x : G) :
    (addO σ O)^[m + 1] x = σ x + O := by
  have hσq : ∀ q' x, ((σ : G → G)^[d * q'] x) = x := by
    intro q'
    induction q' with
    | zero => intro x; simp
    | succ q' ih =>
      intro x
      rw [Nat.mul_succ, Function.iterate_add_apply, ih x, hσ]
  obtain ⟨q, rfl⟩ := hmd
  rw [addO_iterate]
  rw [Function.iterate_add_apply, hσq q, Function.iterate_one]
  rw [Finset.sum_range_succ,
    sum_iterates_zero_of_dvd σ O d (d * q) hσ hfaith (Nat.dvd_mul_left d q),
    hσq q O, add_zero]

end Abstract

section Concrete

variable {r : ℕ} [Fact (Nat.Prime r)]

instance factPrime7 : Fact (Nat.Prime 7) := ⟨by decide⟩

/-- Multiplication of the scalar pair by `ζ`: the mu_k folding automorphism
in coordinates. -/
def sigmaMul (ζ : ZMod r) : ZMod r × ZMod r →+ ZMod r × ZMod r where
  toFun x := (ζ * x.1, ζ * x.2)
  map_zero' := by
    show ((ζ * 0, ζ * 0)) = 0
    simp
  map_add' := by
    intro x y
    show ((ζ * (x.1 + y.1), ζ * (x.2 + y.2)))
        = ((ζ * x.1 + ζ * y.1, ζ * x.2 + ζ * y.2))
    refine Prod.ext ?_ ?_ <;> rw [mul_add]

theorem sigmaMul_apply (ζ : ZMod r) (x : ZMod r × ZMod r) :
    sigmaMul ζ x = (ζ * x.1, ζ * x.2) := rfl

/-- Geometric sum shift: `∑_{j<m+1} ζ^j = 1 + ζ * ∑_{j<m} ζ^j`. -/
theorem geom_sum_succ' (ζ : ZMod r) (m : ℕ) :
    (∑ j ∈ Finset.range (m + 1), ζ ^ j) = 1 + ζ * (∑ j ∈ Finset.range m, ζ ^ j) := by
  induction m with
  | zero => simp
  | succ m ih =>
    rw [Finset.sum_range_succ, ih, Finset.sum_range_succ, pow_succ]
    ring

/-- Exact-order geometric cancellation: `ζ^d = 1`, `ζ ≠ 1`, prime `r` give
`∑_{j<d} ζ^j = 0` (since `ζ - 1` is invertible in the field `ZMod r`). -/
theorem geom_sum_period_zero {ζ : ZMod r} {d : ℕ}
    (hζd : ζ ^ d = 1) (h1 : ζ ≠ 1) (hpos : 0 < d) :
    (∑ j ∈ Finset.range d, ζ ^ j) = 0 := by
  have h2 : (∑ j ∈ Finset.range d, ζ ^ (j + 1)) - (∑ j ∈ Finset.range d, ζ ^ j)
      = ζ ^ d - 1 := by
    induction d with
    | zero => simp
    | succ d ih => rw [Finset.sum_range_succ, Finset.sum_range_succ, ih]; ring
  have hkey : (∑ j ∈ Finset.range d, ζ ^ j) * (ζ - 1) = 0 := by
    have e1 : (∑ j ∈ Finset.range d, ζ ^ j) * (ζ - 1)
        = (∑ j ∈ Finset.range d, ζ ^ j) * ζ - (∑ j ∈ Finset.range d, ζ ^ j) := by
      ring
    have e2 : (∑ j ∈ Finset.range d, ζ ^ j) * ζ
        = (∑ j ∈ Finset.range d, ζ ^ (j + 1)) := by
      rw [Finset.sum_mul]
      exact Finset.sum_congr rfl fun j _ => by rw [pow_succ]
    rw [e1, e2, h2, hζd]
    simp
  rcases mul_eq_zero.mp hkey with h | h
  · exact h
  · exact absurd (sub_eq_zero.mp h) h1

/-- Zero drift in coordinates: the geometric drift sum over `m` laps with
`d ∣ m` vanishes for `ζ` of exact order `d ≥ 2`. -/
theorem geom_sum_zero_of_dvd {ζ : ZMod r} {d m : ℕ}
    (hζd : ζ ^ d = 1) (h1 : ζ ≠ 1) (hpos : 0 < d) (hmd : d ∣ m) :
    (∑ j ∈ Finset.range m, ζ ^ j) = 0 := by
  obtain ⟨q, rfl⟩ := hmd
  induction q with
  | zero => simp
  | succ q ih =>
    have hshift : (∑ i ∈ Finset.range d, ζ ^ (d * q + i))
        = ζ ^ (d * q) * (∑ i ∈ Finset.range d, ζ ^ i) := by
      rw [Finset.mul_sum]
      exact Finset.sum_congr rfl fun i _ => by rw [pow_add]
    rw [Nat.mul_succ, Finset.sum_range_add, ih, zero_add, hshift,
      geom_sum_period_zero hζd h1 hpos, mul_zero]

/-- **Explicit m-lap iterate in coordinates.** -/
theorem concrete_iterate (ζ : ZMod r) (da db : ZMod r) (m : ℕ) (a b : ZMod r) :
    (addO (sigmaMul ζ) (da, db))^[m] (a, b)
      = (ζ ^ m * a + (∑ j ∈ Finset.range m, ζ ^ j) * da,
         ζ ^ m * b + (∑ j ∈ Finset.range m, ζ ^ j) * db) := by
  induction m generalizing a b with
  | zero => simp
  | succ m ih =>
    rw [Function.iterate_succ_apply', ih]
    simp only [addO, sigmaMul_apply]
    rw [geom_sum_succ']
    refine Prod.ext ?_ ?_
    · show ζ * (ζ ^ m * a + (∑ j ∈ Finset.range m, ζ ^ j) * da) + da
          = ζ ^ (m + 1) * a + (1 + ζ * (∑ j ∈ Finset.range m, ζ ^ j)) * da
      ring
    · show ζ * (ζ ^ m * b + (∑ j ∈ Finset.range m, ζ ^ j) * db) + db
          = ζ ^ (m + 1) * b + (1 + ζ * (∑ j ∈ Finset.range m, ζ ^ j)) * db
      ring

/-- **Degenerate m-lap Floyd collision in coordinates:** for `ζ` of exact
order `d ≥ 2` and `d ∣ m`, `addO^[m] (a, b) = (a, b)` identically. -/
theorem concrete_degenerate {ζ : ZMod r} {d m : ℕ}
    (hζd : ζ ^ d = 1) (h1 : ζ ≠ 1) (hpos : 0 < d) (hmd : d ∣ m)
    (a b da db : ZMod r) :
    (addO (sigmaMul ζ) (da, db))^[m] (a, b) = (a, b) := by
  rw [concrete_iterate, geom_sum_zero_of_dvd hζd h1 hpos hmd, mul_zero, add_zero]
  have hζm : ζ ^ m = 1 := by
    obtain ⟨q, rfl⟩ := hmd
    induction q with
    | zero => simp
    | succ q ih => rw [Nat.mul_succ, pow_add, ih, one_mul, hζd]
  rw [hζm, one_mul]

/-- **Unique recovery from the (m, m+1)-lap collision.**  The colliding
states `(a, b)` and `σ (a, b) + O = (ζ·a + da, ζ·b + db)` represent the same
group point, i.e. `(a - (ζ·a + da))·P = ((ζ·b + db) - b)·Q = ((ζ·b + db)·n)·P`,
so as soon as `(ζ - 1)·b + db ≠ 0` the discrete log is uniquely
`n = ((ζ - 1)·a + da) / ((ζ - 1)·b + db)`. -/
theorem recovery_unique {ζ da db a b n : ZMod r}
    (hden : (ζ - 1) * b + db ≠ 0)
    (hcol : n * ((ζ - 1) * b + db) = (ζ - 1) * a + da) :
    n = ((ζ - 1) * a + da) / ((ζ - 1) * b + db)
      ∧ ∀ n' : ZMod r, n' * ((ζ - 1) * b + db) = (ζ - 1) * a + da → n' = n := by
  refine ⟨?_, ?_⟩
  · exact (eq_div_iff hden).mpr hcol
  · intro n' hn'
    exact mul_right_cancel₀ hden (hn'.trans hcol.symm)

/-! ### Machine-checked numeric examples: k = 2, 3, 6 over ZMod 7 -/

/-- zeta = 6 has exact order 2 (the negation fold, k = 2). -/
example : (6 : ZMod 7) ^ 2 = 1 ∧ (6 : ZMod 7) ≠ 1 ∧ 0 < 2 := by decide

/-- zeta = 2 has exact order 3 (the cubic class fold, k = 3). -/
example : (2 : ZMod 7) ^ 3 = 1 ∧ (2 : ZMod 7) ^ 2 ≠ 1 ∧ (2 : ZMod 7) ≠ 1 := by decide

/-- zeta = 3 has exact order 6 (the full mu_6 fold, k = 6). -/
example : (3 : ZMod 7) ^ 6 = 1 ∧ (3 : ZMod 7) ^ 3 ≠ 1 ∧ (3 : ZMod 7) ^ 2 ≠ 1
    ∧ (3 : ZMod 7) ≠ 1 := by decide

/-- **k = 2, even laps:** with ζ = 6 (σ = negation), offset (1, 4), start
(2, 3): the 2-lap meeting is exactly degenerate (`T^2 = id` on the state)
while the 1-extra-lap meeting is the genuinely new folded state σx + O =
(6, 1).  This is the even-lap cancellation observed in S-02269. -/
example :
    (addO (sigmaMul (6 : ZMod 7)) ((1 : ZMod 7), 4))^[2] ((2 : ZMod 7), 3) = ((2 : ZMod 7), 3)
    ∧ (addO (sigmaMul (6 : ZMod 7)) ((1 : ZMod 7), 4))^[3] ((2 : ZMod 7), 3) = ((6 : ZMod 7), 1)
    ∧ (sigmaMul (6 : ZMod 7)) ((2 : ZMod 7), 3) + ((1 : ZMod 7), 4) = ((6 : ZMod 7), 1) := by
  decide

/-- **k = 2 recovery:** denominator (6-1)*3+4 = 5 ≠ 0 in ZMod 7, and the
collision equation holds for n = 5: 5 * 5 = 25 = 4 = (6-1)*2+1. -/
example : (5 : ZMod 7) * ((6 - 1) * 3 + 4) = (6 - 1) * 2 + 1
    ∧ (6 - 1) * 3 + 4 ≠ 0 := by decide

/-- **k = 3, laps divisible by 3:** with ζ = 2, offset (5, 3), start (1, 2):
the 3-lap meeting is exactly degenerate and the 4th lap gives the folded
state (0, 0) = σx + O. -/
example :
    (addO (sigmaMul (2 : ZMod 7)) ((5 : ZMod 7), 3))^[3] ((1 : ZMod 7), 2) = ((1 : ZMod 7), 2)
    ∧ (addO (sigmaMul (2 : ZMod 7)) ((5 : ZMod 7), 3))^[4] ((1 : ZMod 7), 2) = ((0 : ZMod 7), 0)
    ∧ (sigmaMul (2 : ZMod 7)) ((1 : ZMod 7), 2) + ((5 : ZMod 7), 3) = ((0 : ZMod 7), 0) := by
  decide

/-- **k = 3 recovery:** denominator (2-1)*2+3 = 5 ≠ 0, and n = 4 satisfies
4 * 5 = 20 = 6 = (2-1)*1+5 in ZMod 7. -/
example : (4 : ZMod 7) * ((2 - 1) * 2 + 3) = (2 - 1) * 1 + 5
    ∧ (2 - 1) * 2 + 3 ≠ 0 := by decide

/-- **k = 6, laps divisible by 6:** with ζ = 3 (order 6), offset (2, 5),
start (1, 1): the 6-lap meeting is exactly degenerate and the 7th lap gives
the folded state (5, 1) = σx + O. -/
example :
    (addO (sigmaMul (3 : ZMod 7)) ((2 : ZMod 7), 5))^[6] ((1 : ZMod 7), 1) = ((1 : ZMod 7), 1)
    ∧ (addO (sigmaMul (3 : ZMod 7)) ((2 : ZMod 7), 5))^[7] ((1 : ZMod 7), 1) = ((5 : ZMod 7), 1)
    ∧ (sigmaMul (3 : ZMod 7)) ((1 : ZMod 7), 1) + ((2 : ZMod 7), 5) = ((5 : ZMod 7), 1) := by
  decide

/-- **k = 6 recovery:** with start b = 2 (so denominator (3-1)*2+5 = 2 ≠ 0
in ZMod 7), n = 2 satisfies 2 * 2 = 4 = (3-1)*1+2. -/
example : (2 : ZMod 7) * ((3 - 1) * 2 + 5) = (3 - 1) * 1 + 2
    ∧ (3 - 1) * 2 + 5 ≠ 0 := by decide

end Concrete

end EcdlpWalk
