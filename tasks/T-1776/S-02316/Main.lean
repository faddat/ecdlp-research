import Mathlib.Algebra.Group.Basic
import Mathlib.Data.ZMod.Basic
import Mathlib.Tactic

/-!
# mu_k-folded Floyd: cycle-parity cancellation and 1-extra-lap recovery

Machine-checked formalization of the algebraic mechanism observed in S-02269 (T-1746):
on a real cycle whose class action `sigma` has exact finite order `d >= 2`, the affine
iteration `f x = sigma x + O` laps the cycle with *zero drift* whenever `d | m`
(a degenerate Floyd collision), and advancing exactly one extra lap resolves the
degeneracy with a nonzero drift, so the collision equation determines `n` uniquely.
The specializations `d = 2, 3, 6` correspond to the negation map, the order-3
automorphism, and the full order-6 automorphism group of a j = 0 curve.

Constant-factor claim only: no o(sqrt r) statement is made or used.
-/

namespace MuKFolded

variable {G : Type*} [AddCommGroup G]

/-- The one-lap affine map of the folded Floyd walk: `sigma` is the class action,
`O` the per-lap jump offset. -/
def lapFun (sigma : G →+ G) (O : G) : G → G := fun x => sigma x + O

/-- The drift accumulated over `m` laps: the geometric partial sum of the class
action applied to `O`. -/
def drift (sigma : G →+ G) (O : G) (m : ℕ) : G := ∑ j ∈ Finset.range m, sigma^[j] O

/-- The shifted drift: the geometric sum starting at one application of `sigma`. -/
def drift' (sigma : G →+ G) (O : G) (m : ℕ) : G := ∑ j ∈ Finset.range m, sigma^[j + 1] O

theorem drift_succ (sigma : G →+ G) (O : G) (m : ℕ) :
    drift sigma O (m + 1) = drift sigma O m + sigma^[m] O := by
  simp [drift, Finset.sum_range_succ]

theorem drift'_succ (sigma : G →+ G) (O : G) (m : ℕ) :
    drift' sigma O (m + 1) = drift' sigma O m + sigma^[m + 1] O := by
  simp [drift', Finset.sum_range_succ]

/-- Iterates of an additive homomorphism are additive. -/
theorem iterate_add_distrib (sigma : G →+ G) (a : ℕ) (x y : G) :
    sigma^[a] (x + y) = sigma^[a] x + sigma^[a] y := by
  induction a with
  | zero => simp
  | succ a ih =>
    rw [Function.iterate_succ_apply', Function.iterate_succ_apply', ih, map_add,
      Function.iterate_succ_apply']

/-- Applying `sigma` to the drift shifts the geometric sum. -/
theorem map_drift (sigma : G →+ G) (O : G) (m : ℕ) :
    sigma (drift sigma O m) = drift' sigma O m := by
  rw [drift, drift', map_sum]
  exact Finset.sum_congr rfl fun j _ =>
      (Function.iterate_succ_apply' sigma j O).symm

/-- Splitting a partial geometric sum at an arbitrary index. -/
theorem drift_add (sigma : G →+ G) (O : G) (a b : ℕ) :
    drift sigma O (a + b) = drift sigma O a + sigma^[a] (drift sigma O b) := by
  induction b with
  | zero => simp [drift]
  | succ b ih =>
    have h : a + (b + 1) = (a + b) + 1 := by ring
    have hiter : sigma^[a + b] O = sigma^[a] (sigma^[b] O) :=
      Function.iterate_add_apply sigma a b O
    rw [h, drift_succ, drift_succ, ih, hiter, iterate_add_distrib, add_assoc]

/-- The shift identity behind the telescoping. -/
theorem shift_sum (sigma : G →+ G) (O : G) (d : ℕ) :
    O + drift' sigma O d = drift sigma O d + sigma^[d] O := by
  induction d with
  | zero => simp [drift, drift']
  | succ d ih =>
    rw [drift'_succ, drift_succ, ← add_assoc, ih]

/-- The order-`d` geometric sum is `sigma`-fixed. -/
theorem geo_sum_fixed (sigma : G →+ G) (O : G) (d : ℕ) (hσ : ∀ x, sigma^[d] x = x) :
    sigma (drift sigma O d) = drift sigma O d := by
  rw [map_drift]
  have h2 := shift_sum sigma O d
  rw [hσ O] at h2
  rw [add_comm O (drift' sigma O d)] at h2
  exact add_right_cancel h2

/-- Iterating `sigma` a multiple of its order is the identity. -/
theorem iterate_mul_id (sigma : G →+ G) (d q : ℕ) (hσ : ∀ x, sigma^[d] x = x) (x : G) :
    sigma^[d * q] x = x := by
  induction q with
  | zero => simp
  | succ q ih =>
    have h : d * (q + 1) = d * q + d := by ring
    rw [h, Function.iterate_add_apply, hσ, ih]

/-- Main structural lemma: iterating the affine map `m` times gives the `m`-th power
of the class action plus the partial geometric drift. -/
theorem lap_iterate (sigma : G →+ G) (O : G) (m : ℕ) (x : G) :
    (lapFun sigma O)^[m] x = sigma^[m] x + drift sigma O m := by
  induction m generalizing x with
  | zero => simp [drift]
  | succ m ih =>
    rw [Function.iterate_succ', Function.comp_apply, ih]
    show sigma (sigma^[m] x + drift sigma O m) + O = _
    rw [map_add]
    have hcomm : sigma (sigma^[m] x) = sigma^[m + 1] x :=
      (Function.iterate_succ_apply' sigma m x).symm
    rw [hcomm, map_drift, add_assoc, add_comm (drift' sigma O m) O,
      shift_sum sigma O m, drift_succ]

/-- **Zero-drift cancellation**: if `sigma` has order `d` (its `d`-th iterate is the
identity) with no nonzero fixed point, and `d ∣ m`, then `m` laps of the folded walk
return every point to itself: the Floyd collision is degenerate even on a real cycle. -/
theorem drift_zero (sigma : G →+ G) (O : G) (d m : ℕ) (hσ : ∀ x, sigma^[d] x = x)
    (hfix : ∀ y, sigma y = y → y = 0) (hd : d ∣ m) :
    drift sigma O m = 0 := by
  have hd0 : drift sigma O d = 0 := hfix (drift sigma O d) (geo_sum_fixed sigma O d hσ)
  obtain ⟨q, hq⟩ := hd
  subst hq
  induction q with
  | zero => simp [drift]
  | succ q ih =>
    have h : d * (q + 1) = d * q + d := by ring
    rw [h, drift_add, ih, hd0] <;> simp

/-- **One-extra-lap recovery**: under the same hypotheses, one extra lap gives the
nonzero drift `sigma x + O`, which resolves the degenerate collision. -/
theorem one_extra_lap (sigma : G →+ G) (O : G) (d m : ℕ) (hσ : ∀ x, sigma^[d] x = x)
    (hfix : ∀ y, sigma y = y → y = 0) (hd : d ∣ m) (x : G) :
    (lapFun sigma O)^[m + 1] x = sigma x + O := by
  rw [lap_iterate]
  obtain ⟨q, hq⟩ := hd
  have h1 : sigma^[m + 1] x = sigma x := by
    have h : m + 1 = d * q + 1 := by rw [hq]
    rw [h, Function.iterate_add_apply, iterate_mul_id sigma d q hσ]
    exact congrFun (Function.iterate_one sigma) x
  have h2 : drift sigma O (m + 1) = O := by
    rw [drift_succ, drift_zero sigma O d m hσ hfix ⟨q, hq⟩, hq,
      iterate_mul_id sigma d q hσ]
    all_goals simp
  rw [h1, h2]

/-- **Uniqueness of the recovered discrete log**: the collision equation
`(zeta - 1) * a + da + n * ((zeta - 1) * b + db) = 0` with a nonvanishing coefficient
`(zeta - 1) * b + db` determines `n` uniquely. -/
theorem recovery_unique {F : Type*} [Field F]
    (a b n da db zeta : F) (hden : (zeta - 1) * b + db ≠ 0)
    (hcol : (zeta - 1) * a + da + n * ((zeta - 1) * b + db) = 0) :
    n = -((zeta - 1) * a + da) / ((zeta - 1) * b + db) := by
  rw [eq_div_iff hden]
  exact eq_neg_of_add_eq_zero_right hcol

/-! ### Specializations to d = 2, 3, 6 -/

/-- d = 2 (the negation map): zero drift at even lap counts. -/
theorem drift_zero_d2 (sigma : G →+ G) (O : G) (m : ℕ) (hσ : ∀ x, sigma^[2] x = x)
    (hfix : ∀ y, sigma y = y → y = 0) (hm : 2 ∣ m) : drift sigma O m = 0 :=
  drift_zero sigma O 2 m hσ hfix hm

/-- d = 3: zero drift at lap counts divisible by 3. -/
theorem drift_zero_d3 (sigma : G →+ G) (O : G) (m : ℕ) (hσ : ∀ x, sigma^[3] x = x)
    (hfix : ∀ y, sigma y = y → y = 0) (hm : 3 ∣ m) : drift sigma O m = 0 :=
  drift_zero sigma O 3 m hσ hfix hm

/-- d = 6: zero drift at lap counts divisible by 6. -/
theorem drift_zero_d6 (sigma : G →+ G) (O : G) (m : ℕ) (hσ : ∀ x, sigma^[6] x = x)
    (hfix : ∀ y, sigma y = y → y = 0) (hm : 6 ∣ m) : drift sigma O m = 0 :=
  drift_zero sigma O 6 m hσ hfix hm

/-- One-extra-lap, d = 2. -/
theorem one_extra_lap_d2 (sigma : G →+ G) (O : G) (m : ℕ) (hσ : ∀ x, sigma^[2] x = x)
    (hfix : ∀ y, sigma y = y → y = 0) (hm : 2 ∣ m) (x : G) :
    (lapFun sigma O)^[m + 1] x = sigma x + O :=
  one_extra_lap sigma O 2 m hσ hfix hm x

/-- One-extra-lap, d = 3. -/
theorem one_extra_lap_d3 (sigma : G →+ G) (O : G) (m : ℕ) (hσ : ∀ x, sigma^[3] x = x)
    (hfix : ∀ y, sigma y = y → y = 0) (hm : 3 ∣ m) (x : G) :
    (lapFun sigma O)^[m + 1] x = sigma x + O :=
  one_extra_lap sigma O 3 m hσ hfix hm x

/-- One-extra-lap, d = 6. -/
theorem one_extra_lap_d6 (sigma : G →+ G) (O : G) (m : ℕ) (hσ : ∀ x, sigma^[6] x = x)
    (hfix : ∀ y, sigma y = y → y = 0) (hm : 6 ∣ m) (x : G) :
    (lapFun sigma O)^[m + 1] x = sigma x + O :=
  one_extra_lap sigma O 6 m hσ hfix hm x

end MuKFolded

/-! ### Numeric examples on r = 7 (k = 2, 3, 6)

All examples are machine-checked by `decide` on explicit ZMod 7 arithmetic; the
recovered values of `n` are 2, 5, 1 respectively. -/

-- Global prime-7 fact so ZMod 7 field instances carry no local hypotheses.
instance factPrime7 : Fact (Nat.Prime 7) := ⟨by norm_num⟩

namespace MuKFoldedExamples

open MuKFolded

/-- k = 2: zeta = 6 has order 2 in (ZMod 7)*; affine lap map with offset (1, 2). -/
def f2 : ZMod 7 × ZMod 7 → ZMod 7 × ZMod 7 :=
  fun p => (6 * p.1 + 1, 6 * p.2 + 2)

/-- k = 3: zeta = 2 has order 3; affine lap map with offset (3, 5). -/
def f3 : ZMod 7 × ZMod 7 → ZMod 7 × ZMod 7 :=
  fun p => (2 * p.1 + 3, 2 * p.2 + 5)

/-- k = 6: zeta = 3 has order 6; affine lap map with offset (4, 1). -/
def f6 : ZMod 7 × ZMod 7 → ZMod 7 × ZMod 7 :=
  fun p => (3 * p.1 + 4, 3 * p.2 + 1)

-- k = 2: zero drift after 2 laps, one extra lap after 3.
example : f2^[2] (3, 5) = (3, 5) := by decide
example : f2^[3] (3, 5) ≠ (3, 5) := by decide
example : f2^[3] (3, 5) = (6 * 3 + 1, 6 * 5 + 2) := by decide
-- the collision equation holds exactly for n = 2
example : (6 - 1) * 3 + 1 + 2 * ((6 - 1) * 5 + 2) = (0 : ZMod 7) := by decide

-- k = 3: zero drift after 3 laps, one extra lap after 4.
example : f3^[3] (3, 5) = (3, 5) := by decide
example : f3^[4] (3, 5) ≠ (3, 5) := by decide
example : f3^[4] (3, 5) = (2 * 3 + 3, 2 * 5 + 5) := by decide
example : (2 - 1) * 3 + 3 + 5 * ((2 - 1) * 5 + 5) = (0 : ZMod 7) := by decide

-- k = 6: zero drift after 6 laps, one extra lap after 7.
example : f6^[6] (3, 5) = (3, 5) := by decide
example : f6^[7] (3, 5) ≠ (3, 5) := by decide
example : f6^[7] (3, 5) = (3 * 3 + 4, 3 * 5 + 1) := by decide
example : (3 - 1) * 3 + 4 + 1 * ((3 - 1) * 5 + 1) = (0 : ZMod 7) := by decide

-- Uniqueness of the recovered n, by the abstract theorem at F = ZMod 7.
example : ∀ n : ZMod 7, (6 - 1) * 3 + 1 + n * ((6 - 1) * 5 + 2) = 0 → n = 2 := by
  intro n h
  have hden : (6 - 1) * 5 + (2 : ZMod 7) ≠ 0 := by decide
  have key := recovery_unique (3 : ZMod 7) 5 n 1 2 6 hden h
  rw [eq_div_iff hden] at key
  have h2 := congrArg (fun z : ZMod 7 => z * 6) key
  norm_num at h2
  rw [mul_assoc, show ((27 : ZMod 7) * 6 = 1) from by decide, mul_one] at h2
  exact h2

example : ∀ n : ZMod 7, (2 - 1) * 3 + 3 + n * ((2 - 1) * 5 + 5) = 0 → n = 5 := by
  intro n h
  have hden : (2 - 1) * 5 + (5 : ZMod 7) ≠ 0 := by decide
  have key := recovery_unique (3 : ZMod 7) 5 n 3 5 2 hden h
  rw [eq_div_iff hden] at key
  have h2 := congrArg (fun z : ZMod 7 => z * 5) key
  norm_num at h2
  rw [mul_assoc, show ((10 : ZMod 7) * 5 = 1) from by decide, mul_one] at h2
  exact h2

example : ∀ n : ZMod 7, (3 - 1) * 3 + 4 + n * ((3 - 1) * 5 + 1) = 0 → n = 1 := by
  intro n h
  have hden : (3 - 1) * 5 + (1 : ZMod 7) ≠ 0 := by decide
  have key := recovery_unique (3 : ZMod 7) 5 n 4 1 3 hden h
  rw [eq_div_iff hden] at key
  have h2 := congrArg (fun z : ZMod 7 => z * 2) key
  norm_num at h2
  rw [mul_assoc, show ((11 : ZMod 7) * 2 = 1) from by decide, mul_one] at h2
  exact h2

end MuKFoldedExamples
