import Mathlib.Data.ZMod.Basic
import Mathlib.Algebra.Polynomial.Div
import Mathlib.Algebra.Polynomial.AlgebraMap
import Mathlib.Algebra.Polynomial.FieldDivision
import Mathlib.Tactic

/-!
# Cyclic Linear-Complexity Dichotomy and Subgroup Sum Vanishing Lemmas (Task T-0690)

This file provides a zero-sorry, axiom-free Lean 4 formalization of the cyclic annihilator
dichotomy and abstract subgroup-sum vanishing lemmas for period-`r` sequences over a field `K`:

1. **Shift-operator module action:** `K[X]` acts on `ZMod r → K` via `Polynomial.aeval shiftEnd`,
   where `(shiftEnd s) n = s (n + 1)`.
2. **Canonical monic minimal annihilator `minAnnihilator s`:** constructed as the unique monic
   polynomial of minimal `natDegree` annihilating `s`, generating the annihilator ideal
   (`minAnnihilator_dvd_iff : minAnnihilator s ∣ p ↔ annihilates s p`).
3. **Dichotomy theorems:**
   - **(1)** `minAnnihilator_dvd_X_pow_sub_one`: `m ∣ X ^ r - 1`.
   - **(2)** `seqSum_eq_zero_iff_dvd_phiPoly`: `σ = 0 ↔ m ∣ Φ_r`.
   - **(3)** `minAnnihilator_dichotomy`: when `r` is prime, `(r : K) ≠ 0`, `Φ_r` is irreducible
     over `K`, and `s` is nonconstant, `m = Φ_r` if `σ = 0` and `m = X ^ r - 1` if `σ ≠ 0`
     (hence `m.natDegree ∈ {r - 1, r}`). We also formalize `phiPoly_eval_one` (`Φ_r(1) = r`),
     `isCoprime_X_sub_one_phiPoly` (for `(r : K) ≠ 0`), and `not_irreducible_phiPoly_of_char_dvd`.
4. **Abstract vanishing lemmas:**
   - `odd_sum_zero`: if `s (-n) = -s n` for all `n : ZMod r` and `(2 : K) ≠ 0`, then `∑ n, s n = 0`.
   - `odd_sum_zero_of_odd_prime`: paired version for odd prime `r` and `s 0 = 0` with
     `∀ n ≠ 0, s (-n) = -s n` (matching periodized odd elliptic-curve observables with `s 0 := 0`).
   - `scaled_sum_zero`: if `u : (ZMod r)ˣ`, `w ≠ 1`, and `∀ n, s (u * n) = w * s n`, then
     `∑ n, s n = 0` (capturing `F_p`-rational CM automorphisms preserving `⟨P⟩`, with explicit
     corollaries for `j = 0` and `j = 1728`).
-/

open Polynomial BigOperators

namespace CyclicLinearComplexity

section ShiftAction

variable (K : Type*) [Field K] (r : ℕ)

/-- The `K`-linear cyclic left-shift operator `(shiftEnd s) n = s (n + 1)` on `ZMod r → K`. -/
def shiftEnd : Module.End K (ZMod r → K) where
  toFun s n := s (n + 1)
  map_add' _ _ := rfl
  map_smul' _ _ := rfl

/-- Action of a polynomial `p : K[X]` on a period-`r` sequence `s : ZMod r → K` via the shift
    operator `T = shiftEnd K r`. -/
noncomputable def act {K : Type*} [Field K] {r : ℕ} (p : K[X]) (s : ZMod r → K) : ZMod r → K :=
  Polynomial.aeval (shiftEnd K r) p s

/-- A polynomial `p : K[X]` annihilates `s : ZMod r → K` iff `act p s = 0`. -/
def annihilates {K : Type*} [Field K] {r : ℕ} (s : ZMod r → K) (p : K[X]) : Prop :=
  act p s = 0

/-- The cyclotomic-like orbit-sum polynomial `Φ_r(X) = ∑_{i < r} X^i = 1 + X + ... + X^(r-1)`. -/
noncomputable def phiPoly (K : Type*) [Field K] (r : ℕ) : K[X] :=
  ∑ i ∈ Finset.range r, (X : K[X]) ^ i

/-- Total orbit sum `σ = ∑_{n : ZMod r} s n`. -/
def seqSum {K : Type*} [Field K] {r : ℕ} [NeZero r] (s : ZMod r → K) : K :=
  ∑ n : ZMod r, s n

variable {K r}

@[simp]
lemma act_zero (s : ZMod r → K) : act (0 : K[X]) s = 0 := by
  simp [act]

@[simp]
lemma act_one (s : ZMod r → K) : act (1 : K[X]) s = s := by
  simp [act]

lemma act_add (p q : K[X]) (s : ZMod r → K) : act (p + q) s = act p s + act q s := by
  simp [act]

lemma act_sub (p q : K[X]) (s : ZMod r → K) : act (p - q) s = act p s - act q s := by
  simp [act]

lemma act_mul (p q : K[X]) (s : ZMod r → K) : act (p * q) s = act p (act q s) := by
  simp [act, map_mul, Module.End.mul_apply]

lemma act_smul (c : K) (p : K[X]) (s : ZMod r → K) : act (C c * p) s = c • act p s := by
  rw [act_mul]
  simp [act, Polynomial.aeval_C, Algebra.algebraMap_eq_smul_one]

lemma act_X_pow (k : ℕ) (s : ZMod r → K) (n : ZMod r) :
    act ((X : K[X]) ^ k) s n = s (n + (k : ZMod r)) := by
  induction k generalizing n with
  | zero => simp [act]
  | succ k ih =>
    rw [pow_succ', act_mul]
    have hX : ∀ (t : ZMod r → K) (m : ZMod r), act (X : K[X]) t m = t (m + 1) := by
      intro t m; simp [act, shiftEnd]
    rw [hX, ih (n + 1), Nat.cast_succ]
    congr 1
    ring

lemma act_X_sub_one (s : ZMod r → K) (n : ZMod r) :
    act (X - 1 : K[X]) s n = s (n + 1) - s n := by
  rw [act_sub, act_one]
  change act (X : K[X]) s n - s n = s (n + 1) - s n
  simp [act, shiftEnd]

lemma act_X_pow_r_sub_one (s : ZMod r → K) :
    annihilates s ((X : K[X]) ^ r - 1) := by
  unfold annihilates
  ext n
  rw [act_sub, act_one]
  change act ((X : K[X]) ^ r) s n - s n = 0
  rw [act_X_pow, ZMod.natCast_self, add_zero, sub_self]

lemma act_sum {ι : Type*} (S : Finset ι) (f : ι → K[X]) (s : ZMod r → K) (n : ZMod r) :
    act (∑ i ∈ S, f i) s n = ∑ i ∈ S, act (f i) s n := by
  unfold act
  rw [map_sum, LinearMap.sum_apply, Finset.sum_apply]

lemma act_phiPoly [NeZero r] (s : ZMod r → K) (n : ZMod r) :
    act (phiPoly K r) s n = seqSum s := by
  unfold phiPoly seqSum
  rw [act_sum]
  have h1 : (∑ i ∈ Finset.range r, act ((X : K[X]) ^ i) s n) =
      ∑ i ∈ Finset.range r, s (n + (i : ZMod r)) := by
    refine Finset.sum_congr rfl fun i _ => act_X_pow i s n
  rw [h1]
  rcases Nat.exists_eq_succ_of_ne_zero (NeZero.ne r) with ⟨k, rfl⟩
  have h2 : (∑ i ∈ Finset.range (k + 1), s (n + (i : ZMod (k + 1)))) =
      ∑ m : ZMod (k + 1), s (n + m) := by
    rw [← Fin.sum_univ_eq_sum_range (fun i : ℕ => s (n + (i : ZMod (k + 1)))) (k + 1)]
    refine Finset.sum_congr rfl fun (m : ZMod (k + 1)) _ => ?_
    congr 2
    exact ZMod.natCast_zmod_val m
  rw [h2]
  exact Fintype.sum_equiv (Equiv.addLeft n) _ _ (fun _ => rfl)

lemma X_pow_sub_one_eq_mul_phiPoly (K : Type*) [Field K] (r : ℕ) :
    (X : K[X]) ^ r - 1 = (X - 1) * phiPoly K r := by
  unfold phiPoly
  induction r with
  | zero => simp
  | succ r ih =>
    rw [Finset.sum_range_succ, mul_add, ← ih]
    ring

private lemma X_sub_one_eq_X_sub_C_one (K : Type*) [Field K] :
    (X - 1 : K[X]) = X - C (1 : K) := by
  simp

lemma phiPoly_eval_one (K : Type*) [Field K] (r : ℕ) :
    (phiPoly K r).eval 1 = (r : K) := by
  unfold phiPoly
  rw [← Polynomial.coe_evalRingHom, map_sum]
  simp

lemma X_pow_sub_one_monic {r : ℕ} (hr : 1 ≤ r) : ((X : K[X]) ^ r - 1).Monic := by
  have hlt : (1 : K[X]).degree < ((X : K[X]) ^ r).degree := by
    rw [Polynomial.degree_one, Polynomial.degree_X_pow]
    exact_mod_cast hr
  exact (Polynomial.monic_X_pow r).sub_of_left hlt

lemma phiPoly_monic {r : ℕ} (hr : 1 ≤ r) : (phiPoly K r).Monic := by
  have hfac := X_pow_sub_one_eq_mul_phiPoly K r
  have hX1 : (X - 1 : K[X]).Monic := by
    rw [X_sub_one_eq_X_sub_C_one]; exact Polynomial.monic_X_sub_C 1
  have hXr : ((X : K[X]) ^ r - 1).Monic := X_pow_sub_one_monic hr
  rw [hfac] at hXr
  have hlc : (X - 1 : K[X]).leadingCoeff * (phiPoly K r).leadingCoeff = 1 := by
    rw [← Polynomial.leadingCoeff_mul]
    exact hXr
  rw [hX1.leadingCoeff, one_mul] at hlc
  exact hlc

lemma phiPoly_natDegree {r : ℕ} (hr : 1 ≤ r) : (phiPoly K r).natDegree = r - 1 := by
  have hfac := X_pow_sub_one_eq_mul_phiPoly K r
  have hX1_ne : (X - 1 : K[X]) ≠ 0 := by
    rw [X_sub_one_eq_X_sub_C_one]; exact Polynomial.X_sub_C_ne_zero 1
  have hphi_ne : phiPoly K r ≠ 0 := (phiPoly_monic (K := K) hr).ne_zero
  have hdeg_Xr : ((X : K[X]) ^ r - 1).natDegree = r := by
    have hlt : (1 : K[X]).natDegree < ((X : K[X]) ^ r).natDegree := by
      rw [Polynomial.natDegree_one, Polynomial.natDegree_X_pow]
      omega
    rw [Polynomial.natDegree_sub_eq_left_of_natDegree_lt hlt, Polynomial.natDegree_X_pow]
  have hsum : r = (X - 1 : K[X]).natDegree + (phiPoly K r).natDegree := by
    calc r = ((X : K[X]) ^ r - 1).natDegree := hdeg_Xr.symm
      _ = ((X - 1 : K[X]) * phiPoly K r).natDegree := by rw [hfac]
      _ = (X - 1 : K[X]).natDegree + (phiPoly K r).natDegree :=
        Polynomial.natDegree_mul hX1_ne hphi_ne
  rw [X_sub_one_eq_X_sub_C_one, Polynomial.natDegree_X_sub_C] at hsum
  omega

/-- For `(r : K) ≠ 0`, `X - 1` and `Φ_r` are coprime in `K[X]` because `Φ_r(1) = r ≠ 0`. -/
theorem isCoprime_X_sub_one_phiPoly {r : ℕ} (hchar : (r : K) ≠ 0) :
    IsCoprime (X - 1 : K[X]) (phiPoly K r) := by
  rw [X_sub_one_eq_X_sub_C_one]
  have h1 : ¬ ((X - C (1 : K)) ∣ phiPoly K r) := by
    intro hdvd
    have hroot : (phiPoly K r).IsRoot 1 := Polynomial.dvd_iff_isRoot.mp hdvd
    rw [Polynomial.IsRoot.def, phiPoly_eval_one] at hroot
    exact hchar hroot
  have hirr : Irreducible (X - C (1 : K)) := Polynomial.irreducible_X_sub_C 1
  exact hirr.coprime_iff_not_dvd.mpr h1

/-- If `r ≥ 3` and `(r : K) = 0`, then `(X - 1) ∣ Φ_r` and `deg Φ_r = r - 1 ≥ 2`, so `Φ_r` is
    reducible over `K`. This shows non-anomalousness `(r : K) ≠ 0` is necessary for irreducibility
    of `Φ_r` when `r` is an odd prime. -/
theorem not_irreducible_phiPoly_of_char_dvd {r : ℕ} (hr : 3 ≤ r) (hchar : (r : K) = 0) :
    ¬ Irreducible (phiPoly K r) := by
  intro hirr
  have hroot : (phiPoly K r).IsRoot 1 := by
    rw [Polynomial.IsRoot.def, phiPoly_eval_one]
    exact hchar
  rcases Polynomial.dvd_iff_isRoot.mpr hroot with ⟨u, hu⟩
  have hphi_ne : phiPoly K r ≠ 0 := (phiPoly_monic (K := K) (by omega)).ne_zero
  have hu_ne : u ≠ 0 := by
    intro h0; rw [h0, mul_zero] at hu; exact hphi_ne hu
  have hu_deg : u.natDegree = r - 2 := by
    have h1 := congrArg Polynomial.natDegree hu
    rw [phiPoly_natDegree (K := K) (by omega),
      Polynomial.natDegree_mul (Polynomial.X_sub_C_ne_zero 1) hu_ne,
      Polynomial.natDegree_X_sub_C] at h1
    omega
  have hnu1 : ¬ IsUnit (X - C (1 : K)) := by
    intro hunit
    have h0 := Polynomial.natDegree_eq_zero_of_isUnit hunit
    rw [Polynomial.natDegree_X_sub_C] at h0
    omega
  have hnu2 : ¬ IsUnit u := by
    intro hunit
    have h0 := Polynomial.natDegree_eq_zero_of_isUnit hunit
    omega
  rcases hirr.isUnit_or_isUnit hu with h1 | h2
  · exact hnu1 h1
  · exact hnu2 h2

end ShiftAction

/-! ## Canonical Monic Minimal Annihilator and Cyclic Dichotomy (Items 1–3) -/

section MinimalAnnihilator

open scoped Classical

variable {K : Type*} [Field K] {r : ℕ}

private lemma exists_monic_annihilator [NeZero r] (s : ZMod r → K) :
    ∃ d : ℕ, ∃ m : K[X], m.Monic ∧ m.natDegree = d ∧ annihilates s m := by
  refine ⟨r, (X : K[X]) ^ r - 1, X_pow_sub_one_monic (NeZero.one_le), ?_,
    act_X_pow_r_sub_one s⟩
  have hlt : (1 : K[X]).natDegree < ((X : K[X]) ^ r).natDegree := by
    rw [Polynomial.natDegree_one, Polynomial.natDegree_X_pow]
    exact NeZero.pos r
  rw [Polynomial.natDegree_sub_eq_left_of_natDegree_lt hlt, Polynomial.natDegree_X_pow]

/-- The canonical monic minimal annihilating polynomial of `s : ZMod r → K`. -/
noncomputable def minAnnihilator [NeZero r] (s : ZMod r → K) : K[X] :=
  Classical.choose (Nat.find_spec (exists_monic_annihilator s))

lemma minAnnihilator_monic [NeZero r] (s : ZMod r → K) :
    (minAnnihilator s).Monic :=
  (Classical.choose_spec (Nat.find_spec (exists_monic_annihilator s))).1

lemma minAnnihilator_natDegree [NeZero r] (s : ZMod r → K) :
    (minAnnihilator s).natDegree = Nat.find (exists_monic_annihilator s) :=
  (Classical.choose_spec (Nat.find_spec (exists_monic_annihilator s))).2.1

lemma minAnnihilator_annihilates [NeZero r] (s : ZMod r → K) :
    annihilates s (minAnnihilator s) :=
  (Classical.choose_spec (Nat.find_spec (exists_monic_annihilator s))).2.2

/-- Ideal-generator property: `minAnnihilator s` divides `p` iff `p` annihilates `s`. -/
theorem minAnnihilator_dvd_iff [NeZero r] (s : ZMod r → K) (p : K[X]) :
    minAnnihilator s ∣ p ↔ annihilates s p := by
  constructor
  · rintro ⟨q, rfl⟩
    unfold annihilates
    rw [mul_comm, act_mul, minAnnihilator_annihilates s]
    simp [act]
  · intro hp
    set m := minAnnihilator s
    have hm_monic : m.Monic := minAnnihilator_monic s
    have hm_ne : m ≠ 0 := hm_monic.ne_zero
    set rem := p % m
    set quot := p / m
    have hdiv : rem + m * quot = p := EuclideanDomain.mod_add_div p m
    have hrem_ann : annihilates s rem := by
      unfold annihilates
      have h1 : act p s = act rem s + act (m * quot) s := by
        rw [← hdiv, act_add]
      have h2 : act (m * quot) s = 0 := by
        rw [mul_comm, act_mul, minAnnihilator_annihilates s]
        simp [act]
      rw [hp, h2, add_zero] at h1
      exact h1.symm
    have hrem_zero : rem = 0 := by
      by_contra hne
      have hlt_deg : rem.natDegree < m.natDegree := by
        have hlt_d : rem.degree < m.degree := Polynomial.degree_mod_lt p hm_ne
        exact Polynomial.natDegree_lt_natDegree hne hlt_d
      set c := rem.leadingCoeff
      have hc_ne : c ≠ 0 := Polynomial.leadingCoeff_ne_zero.mpr hne
      set rem_monic : K[X] := C c⁻¹ * rem
      have hrm_monic : rem_monic.Monic := by
        rw [Polynomial.Monic, Polynomial.leadingCoeff_mul, Polynomial.leadingCoeff_C,
          inv_mul_cancel₀ hc_ne]
      have hrm_deg : rem_monic.natDegree = rem.natDegree := by
        rw [Polynomial.natDegree_C_mul (inv_ne_zero hc_ne)]
      have hrm_ann : annihilates s rem_monic := by
        unfold annihilates
        rw [act_smul, hrem_ann, smul_zero]
      have hmin := Nat.find_min (exists_monic_annihilator s)
        (show rem_monic.natDegree < Nat.find (exists_monic_annihilator s) by
          rw [hrm_deg, ← minAnnihilator_natDegree s]; exact hlt_deg)
      exact hmin ⟨rem_monic, hrm_monic, rfl, hrm_ann⟩
    rw [hrem_zero, zero_add] at hdiv
    exact ⟨quot, hdiv.symm⟩

/-- Uniqueness of the monic generator of the annihilator ideal. -/
theorem eq_minAnnihilator_of_isGenerator [NeZero r] {s : ZMod r → K} {m : K[X]}
    (hmonic : m.Monic) (hann : annihilates s m)
    (hgen : ∀ p : K[X], annihilates s p → m ∣ p) :
    m = minAnnihilator s := by
  have h1 : minAnnihilator s ∣ m := (minAnnihilator_dvd_iff s m).mpr hann
  have h2 : m ∣ minAnnihilator s := hgen (minAnnihilator s) (minAnnihilator_annihilates s)
  exact Polynomial.eq_of_monic_of_associated hmonic (minAnnihilator_monic s)
    (associated_of_dvd_dvd h2 h1)

/-- Item (1): The minimal annihilator always divides `X ^ r - 1`. -/
theorem minAnnihilator_dvd_X_pow_sub_one [NeZero r] (s : ZMod r → K) :
    minAnnihilator s ∣ (X : K[X]) ^ r - 1 :=
  (minAnnihilator_dvd_iff s _).mpr (act_X_pow_r_sub_one s)

/-- Item (2): The total orbit sum `σ = ∑ n, s n` vanishes iff `minAnnihilator s ∣ Φ_r`. -/
theorem seqSum_eq_zero_iff_dvd_phiPoly [NeZero r] (s : ZMod r → K) :
    seqSum s = 0 ↔ minAnnihilator s ∣ phiPoly K r := by
  rw [minAnnihilator_dvd_iff]
  constructor
  · intro hσ
    unfold annihilates
    ext n
    rw [act_phiPoly, hσ]
    rfl
  · intro hann
    have h0 := congrFun hann (0 : ZMod r)
    simpa [act_phiPoly] using h0

/-- A sequence annihilated by `X - 1` is constant on `ZMod r`. -/
lemma const_of_annihilates_X_sub_one [NeZero r] {s : ZMod r → K}
    (h : annihilates s (X - 1 : K[X])) :
    ∀ n : ZMod r, s n = s 0 := by
  have hstep : ∀ n : ZMod r, s (n + 1) = s n := by
    intro n
    have h0 := congrFun h n
    rw [act_X_sub_one] at h0
    exact sub_eq_zero.mp h0
  have hnat : ∀ k : ℕ, s (k : ZMod r) = s 0 := by
    intro k
    induction k with
    | zero => simp
    | succ k ih => rw [Nat.cast_succ, hstep, ih]
  intro n
  have hcast : ((n.val : ℕ) : ZMod r) = n := ZMod.natCast_zmod_val n
  rw [← hcast]
  exact hnat n.val

private lemma eq_one_of_monic_of_isUnit {p : K[X]} (hm : p.Monic) (hu : IsUnit p) : p = 1 :=
  Polynomial.eq_of_monic_of_associated hm Polynomial.monic_one (associated_one_iff_isUnit.mpr hu)

/-- Item (3a): If `Φ_r` is irreducible over `K`, `s` is nonconstant, and `σ = 0`, then
    `minAnnihilator s = Φ_r`. -/
theorem minAnnihilator_eq_phiPoly_of_sum_zero [NeZero r] {s : ZMod r → K}
    (hirr : Irreducible (phiPoly K r))
    (hnonconst : ¬ ∃ c : K, ∀ n : ZMod r, s n = c)
    (hσ : seqSum s = 0) :
    minAnnihilator s = phiPoly K r := by
  set m := minAnnihilator s
  have hm_monic : m.Monic := minAnnihilator_monic s
  have hphi_monic : (phiPoly K r).Monic := phiPoly_monic (K := K) NeZero.one_le
  have hdvd : m ∣ phiPoly K r := (seqSum_eq_zero_iff_dvd_phiPoly s).mp hσ
  rcases hdvd with ⟨u, hu⟩
  rcases hirr.isUnit_or_isUnit hu with hunit_m | hunit_u
  · exfalso
    have hm1 : m = 1 := eq_one_of_monic_of_isUnit hm_monic hunit_m
    have hs0 : s = 0 := by
      have h : act m s = 0 := minAnnihilator_annihilates s
      rw [hm1, act_one] at h
      exact h
    exact hnonconst ⟨0, fun n => congrFun hs0 n⟩
  · have hassoc : Associated m (phiPoly K r) := by
      rcases hunit_u with ⟨v, rfl⟩
      exact ⟨v, hu.symm⟩
    exact Polynomial.eq_of_monic_of_associated hm_monic hphi_monic hassoc

/-- Item (3b): If `Φ_r` is irreducible over `K`, `s` is nonconstant, and `σ ≠ 0`, then
    `minAnnihilator s = X ^ r - 1`. -/
theorem minAnnihilator_eq_X_pow_sub_one_of_sum_ne_zero [NeZero r] {s : ZMod r → K}
    (hirr : Irreducible (phiPoly K r))
    (hnonconst : ¬ ∃ c : K, ∀ n : ZMod r, s n = c)
    (hσ : seqSum s ≠ 0) :
    minAnnihilator s = (X : K[X]) ^ r - 1 := by
  set m := minAnnihilator s
  have hm_monic : m.Monic := minAnnihilator_monic s
  have hphi_monic : (phiPoly K r).Monic := phiPoly_monic (K := K) NeZero.one_le
  have hphi_ne : phiPoly K r ≠ 0 := hphi_monic.ne_zero
  have hnot_dvd : ¬ (m ∣ phiPoly K r) := fun h => hσ ((seqSum_eq_zero_iff_dvd_phiPoly s).mpr h)
  have hdvd_Xr : m ∣ (X - 1 : K[X]) * phiPoly K r := by
    rw [← X_pow_sub_one_eq_mul_phiPoly]
    exact minAnnihilator_dvd_X_pow_sub_one s
  rcases hdvd_Xr with ⟨u, hu⟩
  have hphi_dvd : phiPoly K r ∣ m * u := ⟨X - 1, by rw [← hu, mul_comm]⟩
  rcases hirr.prime.dvd_or_dvd hphi_dvd with hphi_m | hphi_u
  · -- Case `Φ_r ∣ m`: write `m = Φ_r * w`, cancel `Φ_r` to get `w ∣ X - 1`.
    rcases hphi_m with ⟨w, hw⟩
    have hw_mul : w * u = X - 1 := by
      apply mul_left_cancel₀ hphi_ne
      calc phiPoly K r * (w * u) = (phiPoly K r * w) * u := by ring
        _ = m * u := by rw [← hw]
        _ = (X - 1) * phiPoly K r := hu.symm
        _ = phiPoly K r * (X - 1) := by ring
    have hw_monic : w.Monic := by
      have hlc : (phiPoly K r).leadingCoeff * w.leadingCoeff = 1 := by
        rw [← Polynomial.leadingCoeff_mul, ← hw]
        exact hm_monic
      rw [hphi_monic.leadingCoeff, one_mul] at hlc
      exact hlc
    have hirr_X1 : Irreducible (X - 1 : K[X]) := by
      rw [X_sub_one_eq_X_sub_C_one]; exact Polynomial.irreducible_X_sub_C 1
    rcases hirr_X1.isUnit_or_isUnit hw_mul.symm with hunit_w | hunit_u
    · exfalso
      have hw1 : w = 1 := eq_one_of_monic_of_isUnit hw_monic hunit_w
      rw [hw1, mul_one] at hw
      exact hnot_dvd ⟨1, by rw [mul_one, hw]⟩
    · have hw_eq : w = X - 1 := by
        have hassoc : Associated w (X - 1 : K[X]) := by
          rcases hunit_u with ⟨v, rfl⟩
          exact ⟨v, hw_mul⟩
        have hX1_monic : (X - 1 : K[X]).Monic := by
          rw [X_sub_one_eq_X_sub_C_one]; exact Polynomial.monic_X_sub_C 1
        exact Polynomial.eq_of_monic_of_associated hw_monic hX1_monic hassoc
      rw [hw, hw_eq, mul_comm, ← X_pow_sub_one_eq_mul_phiPoly]
  · -- Case `Φ_r ∣ u`: cancel `Φ_r` to get `m ∣ X - 1`, forcing `s` constant (contradiction).
    exfalso
    rcases hphi_u with ⟨v, hv⟩
    have hm_mul : m * v = X - 1 := by
      apply mul_left_cancel₀ hphi_ne
      calc phiPoly K r * (m * v) = m * (phiPoly K r * v) := by ring
        _ = m * u := by rw [← hv]
        _ = (X - 1) * phiPoly K r := hu.symm
        _ = phiPoly K r * (X - 1) := by ring
    have hirr_X1 : Irreducible (X - 1 : K[X]) := by
      rw [X_sub_one_eq_X_sub_C_one]; exact Polynomial.irreducible_X_sub_C 1
    rcases hirr_X1.isUnit_or_isUnit hm_mul.symm with hunit_m | hunit_v
    · have hm1 : m = 1 := eq_one_of_monic_of_isUnit hm_monic hunit_m
      have hs0 : s = 0 := by
        have h : act m s = 0 := minAnnihilator_annihilates s
        rw [hm1, act_one] at h
        exact h
      exact hnonconst ⟨0, fun n => congrFun hs0 n⟩
    · have hm_eq : m = X - 1 := by
        have hassoc : Associated m (X - 1 : K[X]) := by
          rcases hunit_v with ⟨u', rfl⟩
          exact ⟨u', hm_mul⟩
        have hX1_monic : (X - 1 : K[X]).Monic := by
          rw [X_sub_one_eq_X_sub_C_one]; exact Polynomial.monic_X_sub_C 1
        exact Polynomial.eq_of_monic_of_associated hm_monic hX1_monic hassoc
      have hX1_ann : annihilates s (X - 1 : K[X]) := by
        rw [← hm_eq]; exact minAnnihilator_annihilates s
      exact hnonconst ⟨s 0, const_of_annihilates_X_sub_one hX1_ann⟩

/-- Combined Item (3) Dichotomy: for a prime `r`, `(r : K) ≠ 0`, `Φ_r` irreducible over `K`, and
    a nonconstant period-`r` sequence `s : ZMod r → K`, either:
    - `σ = 0` and `minAnnihilator s = Φ_r` (degree `r - 1`), or
    - `σ ≠ 0` and `minAnnihilator s = X ^ r - 1` (degree `r`). -/
theorem minAnnihilator_dichotomy {r : ℕ} (hr : Nat.Prime r)
    (_hchar : (r : K) ≠ 0)
    (hirr : Irreducible (phiPoly K r))
    {s : ZMod r → K}
    (hnonconst : ¬ ∃ c : K, ∀ n : ZMod r, s n = c) :
    haveI : NeZero r := ⟨hr.ne_zero⟩
    (seqSum s = 0 ∧ minAnnihilator s = phiPoly K r ∧ (minAnnihilator s).natDegree = r - 1) ∨
    (seqSum s ≠ 0 ∧ minAnnihilator s = (X : K[X]) ^ r - 1 ∧ (minAnnihilator s).natDegree = r) := by
  haveI : NeZero r := ⟨hr.ne_zero⟩
  by_cases hσ : seqSum s = 0
  · left
    have hm := minAnnihilator_eq_phiPoly_of_sum_zero hirr hnonconst hσ
    refine ⟨hσ, hm, ?_⟩
    rw [hm, phiPoly_natDegree (K := K) hr.one_le]
  · right
    have hm := minAnnihilator_eq_X_pow_sub_one_of_sum_ne_zero hirr hnonconst hσ
    refine ⟨hσ, hm, ?_⟩
    rw [hm]
    have hlt : (1 : K[X]).natDegree < ((X : K[X]) ^ r).natDegree := by
      rw [Polynomial.natDegree_one, Polynomial.natDegree_X_pow]
      exact hr.pos
    rw [Polynomial.natDegree_sub_eq_left_of_natDegree_lt hlt, Polynomial.natDegree_X_pow]

end MinimalAnnihilator

/-! ## Abstract Subgroup-Sum Vanishing Lemmas (Item 4) -/

section VanishingLemmas

variable {K : Type*} [Field K]

/-- Odd-symmetry vanishing lemma: if `(2 : K) ≠ 0` and `s : ZMod r → K` satisfies
    `∀ n, s (-n) = -s n`, then `∑ n : ZMod r, s n = 0`. -/
theorem odd_sum_zero {r : ℕ} [NeZero r] (h2 : (2 : K) ≠ 0) {s : ZMod r → K}
    (hodd : ∀ n : ZMod r, s (-n) = -s n) :
    seqSum s = 0 := by
  unfold seqSum
  have hneg : (∑ n : ZMod r, s n) = -(∑ n : ZMod r, s n) := by
    calc (∑ n : ZMod r, s n)
        = ∑ n : ZMod r, s (-n) :=
          (Fintype.sum_equiv (Equiv.neg (ZMod r)) _ _ (fun _ => rfl)).symm
      _ = ∑ n : ZMod r, -s n := Finset.sum_congr rfl fun n _ => hodd n
      _ = -(∑ n : ZMod r, s n) := by rw [Finset.sum_neg_distrib]
  have htwo : (2 : K) * (∑ n : ZMod r, s n) = 0 := by
    linear_combination hneg
  exact (mul_eq_zero.mp htwo).resolve_left h2

/-- Periodized odd-observable vanishing lemma for odd prime `r`: if `s 0 = 0` (the pole
    convention at `𝒪`) and `s (-n) = -s n` for all `n ≠ 0`, and `(2 : K) ≠ 0`, then
    `∑ n : ZMod r, s n = 0`. -/
theorem odd_sum_zero_of_odd_prime {r : ℕ} (hr : Nat.Prime r) (_hr_odd : r ≠ 2)
    (h2 : (2 : K) ≠ 0) {s : ZMod r → K}
    (hs0 : s 0 = 0) (hodd : ∀ n : ZMod r, n ≠ 0 → s (-n) = -s n) :
    haveI : NeZero r := ⟨hr.ne_zero⟩
    seqSum s = 0 := by
  haveI : NeZero r := ⟨hr.ne_zero⟩
  apply odd_sum_zero h2
  intro n
  by_cases hn : n = 0
  · subst hn; simp [hs0]
  · exact hodd n hn

/-- Abstract CM-scaling vanishing lemma: if an automorphism acts on `⟨P⟩ ≅ ZMod r` by a unit
    `u : (ZMod r)ˣ` and scales the observable by `w ≠ 1` (`∀ n, s (u * n) = w * s n`), then
    `∑ n : ZMod r, s n = 0`. -/
theorem scaled_sum_zero {r : ℕ} [NeZero r] {u : (ZMod r)ˣ} {w : K} (hw : w ≠ 1)
    {s : ZMod r → K} (hscale : ∀ n : ZMod r, s ((u : ZMod r) * n) = w * s n) :
    seqSum s = 0 := by
  unfold seqSum
  have heq : (∑ n : ZMod r, s n) = w * (∑ n : ZMod r, s n) := by
    calc (∑ n : ZMod r, s n)
        = ∑ n : ZMod r, s ((u : ZMod r) * n) :=
          (Fintype.sum_equiv (Units.mulLeft u) _ _ (fun _ => rfl)).symm
      _ = ∑ n : ZMod r, w * s n := Finset.sum_congr rfl fun n _ => hscale n
      _ = w * (∑ n : ZMod r, s n) := (Finset.mul_sum _ _ _).symm
  have hfac : (1 - w) * (∑ n : ZMod r, s n) = 0 := by
    linear_combination heq
  have h1w : (1 : K) - w ≠ 0 := sub_ne_zero.mpr hw.symm
  exact (mul_eq_zero.mp hfac).resolve_left h1w

/-- Specialization to `F_p`-rational `j = 0` CM (`φ(x, y) = (β x, y)` with `β^2 + β + 1 = 0`,
    `β ≠ 1`) preserving `⟨P⟩` via `φ([n]P) = [u * n]P`. -/
theorem j0_cm_sum_zero {r : ℕ} [NeZero r] {u : (ZMod r)ˣ} {β : K}
    (hβ_ne : β ≠ 1) (_hβ_prim : β ^ 2 + β + 1 = 0)
    {s : ZMod r → K} (hs0 : s 0 = 0)
    (hscale : ∀ n : ZMod r, n ≠ 0 → s ((u : ZMod r) * n) = β * s n) :
    seqSum s = 0 := by
  apply scaled_sum_zero (u := u) hβ_ne
  intro n
  by_cases hn : n = 0
  · subst hn; simp [hs0]
  · exact hscale n hn

/-- Specialization to `F_p`-rational `j = 1728` CM (`i(x, y) = (-x, i y)` with `(2 : K) ≠ 0`)
    preserving `⟨P⟩` via `i([n]P) = [u * n]P`. -/
theorem j1728_cm_sum_zero {r : ℕ} [NeZero r] {u : (ZMod r)ˣ} (h2 : (2 : K) ≠ 0)
    {s : ZMod r → K} (hs0 : s 0 = 0)
    (hscale : ∀ n : ZMod r, n ≠ 0 → s ((u : ZMod r) * n) = -s n) :
    seqSum s = 0 := by
  have hneg1 : (-1 : K) ≠ 1 := by
    intro h
    apply h2
    linear_combination -h
  apply scaled_sum_zero (u := u) hneg1
  intro n
  by_cases hn : n = 0
  · subst hn; simp [hs0]
  · simpa using hscale n hn

end VanishingLemmas

end CyclicLinearComplexity
