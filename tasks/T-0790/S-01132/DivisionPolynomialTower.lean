import Mathlib.Algebra.Polynomial.Degree.Lemmas
import Mathlib.Algebra.Polynomial.Eval.Defs
import Mathlib.Tactic

/-!
# Short-Weierstrass Division-Polynomial Tower: Exact Degree, Leading Coefficient,
# Quadratic `x`-Multiplication Degree Explosion, and `j = 0` / `j = 1728` Sparse Support Laws

Zero-sorry Lean 4 formalization over an arbitrary commutative ring `R` (and `IsDomain R`,
`CharZero R` for exact degree / leading-coefficient non-cancellation) for the short Weierstrass
curve `E : y^2 = f(x) = x^3 + A*x + B`:
1. **Reduced Division Polynomials `psiRed A B n : Polynomial R`** (with full division polynomial
   `ψ_n = psiRed n` for odd `n` and `ψ_n = 2y * psiRed n` for even `n`):
   - `psiRed_degree_and_leadingCoeff`: for every `n ≥ 1` (over `[CommRing R] [IsDomain R] [CharZero R]`),
     `natDegree (psiRed A B n) = degSpec n` (`(n^2 - 1)/2` if `n` odd, `(n^2 - 4)/2` if `n` even)
     and `leadingCoeff (psiRed A B n) = (leadSpec n : R)` (`n` if `n` odd, `n/2` if `n` even).
2. **`x`-Multiplication Numerator `phiPoly A B n : Polynomial R` (Quadratic Degree Barrier):**
   - `phiPoly_degree_and_monic`: for every `n ≥ 1`, `phiPoly A B n` is **monic** of exact degree
     `n^2` (`natDegree = n^2`, `leadingCoeff = 1`), establishing unconditionally the `Θ(n^2)`
     polynomial degree explosion of direct scalar-multiplication elimination `[n]P = Q`.
3. **Universal `j = 0` (`A = 0`) Exact Mod-3 Sparse Support Law (over ANY `CommRing R`):**
   - `j0_psiRed_mod3_support`: for every `n ≥ 1` and every `k`,
     `(psiRed 0 B n).coeff k ≠ 0 → k % 3 = degSpec n % 3`.
   - `j0_psiRed_cube_support_of_not_dvd`: when `¬ 3 ∣ n`, every nonzero monomial has `3 ∣ k`
     (`psiRed 0 B n ∈ R[x^3]`, 3× sparser).
   - `j0_psiRed_eval_zero_of_dvd_three`: when `3 ∣ n` (`n ≥ 1`), every nonzero monomial has
     `k % 3 = 1`, hence `(psiRed 0 B n).eval 0 = 0`.
4. **Universal `j = 1728` (`B = 0`) Exact Even-Polynomial Law (over ANY `CommRing R`):**
   - `j1728_psiRed_even_support`: for EVERY `n : ℕ`, every odd-degree coefficient of
     `psiRed A 0 n` vanishes (`coeff (2*k + 1) = 0`), hence `eval (-x) = eval x` (2× sparser).
   - `j1728_phiPoly_parity`: for every `n ≥ 1`, `phiPoly A 0 n` has pure parity `n % 2`
     (odd when `n` odd, even when `n` even).
-/

open Polynomial

namespace DivisionPolynomialTower

section Definitions

variable {R : Type*} [CommRing R]

/-- Short-Weierstrass cubic `f(x) = x^3 + A*x + B`. -/
noncomputable def weierstrassF (A B : R) : Polynomial R :=
  X ^ 3 + C A * X + C B

/-- Expected degree of `psiRed A B n`: `(n^2 - 1)/2` for odd `n`, `(n^2 - 4)/2` for even `n ≥ 2`. -/
def degSpec (n : ℕ) : ℕ :=
  if n % 2 = 1 then (n ^ 2 - 1) / 2 else (n ^ 2 - 4) / 2

/-- Expected leading coefficient of `psiRed A B n`: `n` for odd `n`, `n / 2` for even `n`. -/
def leadSpec (n : ℕ) : ℕ :=
  if n % 2 = 1 then n else n / 2

/-- Polynomial-only reduced division polynomials `psiRed A B n ∈ R[x]` for `y^2 = x^3 + A*x + B`. -/
noncomputable def psiRed (A B : R) : ℕ → Polynomial R
  | 0 => 0
  | 1 => 1
  | 2 => 1
  | 3 => C 3 * X ^ 4 + C (6 * A) * X ^ 2 + C (12 * B) * X - C (A ^ 2)
  | 4 => C 2 * X ^ 6 + C (10 * A) * X ^ 4 + C (40 * B) * X ^ 3 -
         C (10 * A ^ 2) * X ^ 2 - C (8 * A * B) * X - C (16 * B ^ 2 + 2 * A ^ 3)
  | n + 5 =>
      if (n + 5) % 2 = 1 then
        let m := (n + 5) / 2
        if m % 2 = 0 then
          C 16 * (weierstrassF A B) ^ 2 * psiRed A B (m + 2) * (psiRed A B m) ^ 3 -
          psiRed A B (m - 1) * (psiRed A B (m + 1)) ^ 3
        else
          psiRed A B (m + 2) * (psiRed A B m) ^ 3 -
          C 16 * (weierstrassF A B) ^ 2 * psiRed A B (m - 1) * (psiRed A B (m + 1)) ^ 3
      else
        let m := (n + 5) / 2
        psiRed A B m *
          (psiRed A B (m + 2) * (psiRed A B (m - 1)) ^ 2 -
           psiRed A B (m - 2) * (psiRed A B (m + 1)) ^ 2)
termination_by n => n
decreasing_by all_goals omega

/-- Polynomial-only `x`-multiplication numerator `φ_n(x)` (such that `x([n]P) = φ_n(x) / ψ_n(x)^2`). -/
noncomputable def phiPoly (A B : R) (n : ℕ) : Polynomial R :=
  if n % 2 = 1 then
    X * (psiRed A B n) ^ 2 - C 4 * weierstrassF A B * psiRed A B (n + 1) * psiRed A B (n - 1)
  else
    C 4 * weierstrassF A B * X * (psiRed A B n) ^ 2 - psiRed A B (n + 1) * psiRed A B (n - 1)

lemma psiRed_odd_even (A B : R) {m : ℕ} (hm : 2 ≤ m) (heven : m % 2 = 0) :
    psiRed A B (2 * m + 1) =
      C 16 * (weierstrassF A B) ^ 2 * psiRed A B (m + 2) * (psiRed A B m) ^ 3 -
      psiRed A B (m - 1) * (psiRed A B (m + 1)) ^ 3 := by
  have hk : 2 * m + 1 = (2 * m - 4) + 5 := by omega
  rw [hk, psiRed]
  have hodd : ((2 * m - 4) + 5) % 2 = 1 := by omega
  have hdiv : ((2 * m - 4) + 5) / 2 = m := by omega
  simp only [hodd, ↓reduceIte, hdiv, heven]

lemma psiRed_odd_odd (A B : R) {m : ℕ} (hm : 2 ≤ m) (hodd_m : m % 2 = 1) :
    psiRed A B (2 * m + 1) =
      psiRed A B (m + 2) * (psiRed A B m) ^ 3 -
      C 16 * (weierstrassF A B) ^ 2 * psiRed A B (m - 1) * (psiRed A B (m + 1)) ^ 3 := by
  have hk : 2 * m + 1 = (2 * m - 4) + 5 := by omega
  rw [hk, psiRed]
  have hodd : ((2 * m - 4) + 5) % 2 = 1 := by omega
  have hdiv : ((2 * m - 4) + 5) / 2 = m := by omega
  have hne : m % 2 ≠ 0 := by omega
  simp only [hodd, ↓reduceIte, hdiv, hne]

lemma psiRed_even (A B : R) {m : ℕ} (hm : 3 ≤ m) :
    psiRed A B (2 * m) =
      psiRed A B m *
        (psiRed A B (m + 2) * (psiRed A B (m - 1)) ^ 2 -
         psiRed A B (m - 2) * (psiRed A B (m + 1)) ^ 2) := by
  have hk : 2 * m = (2 * m - 5) + 5 := by omega
  rw [hk, psiRed]
  have hev : ((2 * m - 5) + 5) % 2 ≠ 1 := by omega
  have hdiv : ((2 * m - 5) + 5) / 2 = m := by omega
  simp only [hev, ↓reduceIte, hdiv]

end Definitions

/-! ## Section 1: Polynomial Degree & Leading-Coefficient Helper Lemmas -/

section DegreeHelpers

variable {R : Type*} [CommRing R] [IsDomain R]

/-- Convenient bundled predicate: `P` has exact `natDegree = d` and `leadingCoeff = c ≠ 0`. -/
def HasDegLead (P : Polynomial R) (d : ℕ) (c : R) : Prop :=
  P.natDegree = d ∧ P.leadingCoeff = c ∧ c ≠ 0

lemma hasDegLead_ne_zero {P : Polynomial R} {d : ℕ} {c : R} (h : HasDegLead P d c) :
    P ≠ 0 := by
  intro h0
  rcases h with ⟨_, hl, hc⟩
  rw [h0, leadingCoeff_zero] at hl
  exact hc hl.symm

lemma hasDegLead_mul {P Q : Polynomial R} {d₁ d₂ : ℕ} {c₁ c₂ : R}
    (hP : HasDegLead P d₁ c₁) (hQ : HasDegLead Q d₂ c₂) :
    HasDegLead (P * Q) (d₁ + d₂) (c₁ * c₂) := by
  have hP0 : P ≠ 0 := hasDegLead_ne_zero hP
  have hQ0 : Q ≠ 0 := hasDegLead_ne_zero hQ
  refine ⟨?_, ?_, mul_ne_zero hP.2.2 hQ.2.2⟩
  · rw [natDegree_mul hP0 hQ0, hP.1, hQ.1]
  · rw [leadingCoeff_mul, hP.2.1, hQ.2.1]

lemma hasDegLead_pow {P : Polynomial R} {d : ℕ} {c : R} (hP : HasDegLead P d c) (k : ℕ) :
    HasDegLead (P ^ k) (k * d) (c ^ k) := by
  induction k with
  | zero =>
    simp [HasDegLead]
  | succ n ih =>
    rw [pow_succ, Nat.succ_mul, pow_succ]
    exact hasDegLead_mul ih hP

lemma hasDegLead_C {c : R} (hc : c ≠ 0) : HasDegLead (C c) 0 c :=
  ⟨natDegree_C c, leadingCoeff_C c, hc⟩

lemma hasDegLead_X : HasDegLead (X : Polynomial R) 1 1 :=
  ⟨natDegree_X, leadingCoeff_X, one_ne_zero⟩

lemma hasDegLead_sub_same_deg {P Q : Polynomial R} {d : ℕ} {c₁ c₂ : R}
    (hP : HasDegLead P d c₁) (hQ : HasDegLead Q d c₂) (hne : c₁ - c₂ ≠ 0) :
    HasDegLead (P - Q) d (c₁ - c₂) := by
  have hcoeff_d : (P - Q).coeff d = c₁ - c₂ := by
    rw [coeff_sub]
    have h1 : P.coeff d = c₁ := by rw [← hP.1, coeff_natDegree, hP.2.1]
    have h2 : Q.coeff d = c₂ := by rw [← hQ.1, coeff_natDegree, hQ.2.1]
    rw [h1, h2]
  have hle : (P - Q).natDegree ≤ d := by
    refine le_trans (natDegree_sub_le P Q) ?_
    rw [hP.1, hQ.1, max_self]
  have hge : d ≤ (P - Q).natDegree := by
    apply le_natDegree_of_ne_zero
    rw [hcoeff_d]
    exact hne
  have hdeg : (P - Q).natDegree = d := le_antisymm hle hge
  refine ⟨hdeg, ?_, hne⟩
  rw [leadingCoeff, hdeg, hcoeff_d]

/-- Helper to certify `HasDegLead` for explicit low-degree polynomials via coefficient check. -/
lemma hasDegLead_of_coeff_and_le {P : Polynomial R} {d : ℕ} {c : R}
    (hle : P.natDegree ≤ d) (hcd : P.coeff d = c) (hc : c ≠ 0) :
    HasDegLead P d c := by
  have hge : d ≤ P.natDegree := le_natDegree_of_ne_zero (by rw [hcd]; exact hc)
  have hdeg : P.natDegree = d := le_antisymm hle hge
  exact ⟨hdeg, by rw [leadingCoeff, hdeg, hcd], hc⟩

lemma natDegree_C_mul_X_pow_le (c : R) (k : ℕ) : (C c * X ^ k).natDegree ≤ k :=
  le_trans natDegree_mul_le (by simp [natDegree_C, natDegree_X_pow])

lemma natDegree_C_mul_X_le (c : R) : (C c * X).natDegree ≤ 1 :=
  le_trans natDegree_mul_le (by simp [natDegree_C, natDegree_X])

lemma hasDegLead_weierstrassF (A B : R) : HasDegLead (weierstrassF A B) 3 1 := by
  unfold weierstrassF
  apply hasDegLead_of_coeff_and_le
  · refine le_trans (natDegree_add_le _ _) (max_le ?_ (by rw [natDegree_C]; exact Nat.zero_le _))
    refine le_trans (natDegree_add_le _ _) (max_le (by simp) ?_)
    exact le_trans (natDegree_C_mul_X_le A) (by decide)
  · simp only [coeff_add, coeff_C_mul, coeff_X_pow, coeff_X, coeff_C]
    norm_num
  · exact one_ne_zero

lemma hasDegLead_psiRed_three [CharZero R] (A B : R) :
    HasDegLead (psiRed A B 3) 4 (3 : R) := by
  unfold psiRed
  apply hasDegLead_of_coeff_and_le
  · refine le_trans (natDegree_sub_le _ _) (max_le ?_ (by rw [natDegree_C]; exact Nat.zero_le _))
    refine le_trans (natDegree_add_le _ _) (max_le ?_ (le_trans (natDegree_C_mul_X_le _) (by decide)))
    refine le_trans (natDegree_add_le _ _) (max_le ?_ (le_trans (natDegree_C_mul_X_pow_le _ 2) (by decide)))
    exact natDegree_C_mul_X_pow_le _ 4
  · simp only [coeff_sub, coeff_add, coeff_C_mul, coeff_X_pow, coeff_X, coeff_C]
    norm_num
  · norm_num

lemma hasDegLead_psiRed_four [CharZero R] (A B : R) :
    HasDegLead (psiRed A B 4) 6 (2 : R) := by
  unfold psiRed
  apply hasDegLead_of_coeff_and_le
  · refine le_trans (natDegree_sub_le _ _) (max_le ?_ (by rw [natDegree_C]; exact Nat.zero_le _))
    refine le_trans (natDegree_sub_le _ _) (max_le ?_ (le_trans (natDegree_C_mul_X_le _) (by decide)))
    refine le_trans (natDegree_sub_le _ _) (max_le ?_ (le_trans (natDegree_C_mul_X_pow_le _ 2) (by decide)))
    refine le_trans (natDegree_add_le _ _) (max_le ?_ (le_trans (natDegree_C_mul_X_pow_le _ 3) (by decide)))
    refine le_trans (natDegree_add_le _ _) (max_le ?_ (le_trans (natDegree_C_mul_X_pow_le _ 4) (by decide)))
    exact natDegree_C_mul_X_pow_le _ 6
  · simp only [coeff_sub, coeff_add, coeff_C_mul, coeff_X_pow, coeff_X, coeff_C]
    norm_num
  · norm_num

/-! ## Section 2: Exact Degree & Leading Coefficient for ALL `n ≥ 1` -/

lemma degSpec_odd (m : ℕ) : degSpec (2 * m + 1) = 2 * m ^ 2 + 2 * m := by
  unfold degSpec
  have hodd : (2 * m + 1) % 2 = 1 := by omega
  simp only [hodd, ↓reduceIte]
  have h1 : (2 * m + 1) ^ 2 - 1 = 2 * (2 * m ^ 2 + 2 * m) := by
    have : (2 * m + 1) ^ 2 = 4 * m ^ 2 + 4 * m + 1 := by ring
    omega
  rw [h1, Nat.mul_div_cancel_left _ (by norm_num)]

lemma degSpec_even {m : ℕ} (hm : 1 ≤ m) : degSpec (2 * m) = 2 * m ^ 2 - 2 := by
  unfold degSpec
  have hev : (2 * m) % 2 ≠ 1 := by omega
  simp only [hev, ↓reduceIte]
  have hm2 : 1 ≤ m ^ 2 := by nlinarith
  have h1 : (2 * m) ^ 2 - 4 = 2 * (2 * m ^ 2 - 2) := by
    have : (2 * m) ^ 2 = 4 * m ^ 2 := by ring
    omega
  rw [h1, Nat.mul_div_cancel_left _ (by norm_num)]

lemma leadSpec_odd (m : ℕ) : leadSpec (2 * m + 1) = 2 * m + 1 := by
  unfold leadSpec
  have hodd : (2 * m + 1) % 2 = 1 := by omega
  simp only [hodd, ↓reduceIte]

lemma leadSpec_even (m : ℕ) : leadSpec (2 * m) = m := by
  unfold leadSpec
  have hev : (2 * m) % 2 ≠ 1 := by omega
  simp only [hev, ↓reduceIte]
  omega

/-- **Main Degree & Leading-Coefficient Theorem for Division Polynomials:**
    Over any characteristic-zero integral domain `R` and any short Weierstrass curve
    `y^2 = x^3 + A*x + B`, for EVERY `n ≥ 1`:
    `natDegree (psiRed A B n) = degSpec n` and `leadingCoeff (psiRed A B n) = (leadSpec n : R)`. -/
theorem psiRed_hasDegLead [CharZero R] (A B : R) :
    ∀ n : ℕ, 1 ≤ n → HasDegLead (psiRed A B n) (degSpec n) (leadSpec n : R) := by
  intro n
  induction n using Nat.strong_induction_on with
  | ind n ih =>
    intro hn
    match n with
    | 0 => omega
    | 1 =>
      have hdeg : degSpec 1 = 0 := by decide
      have hlead : leadSpec 1 = 1 := by decide
      rw [psiRed, hdeg, hlead, Nat.cast_one]
      exact ⟨natDegree_one, leadingCoeff_one, one_ne_zero⟩
    | 2 =>
      have hdeg : degSpec 2 = 0 := by decide
      have hlead : leadSpec 2 = 1 := by decide
      rw [psiRed, hdeg, hlead, Nat.cast_one]
      exact ⟨natDegree_one, leadingCoeff_one, one_ne_zero⟩
    | 3 =>
      have hdeg : degSpec 3 = 4 := by decide
      have hlead : leadSpec 3 = 3 := by decide
      rw [hdeg, hlead, Nat.cast_ofNat]
      exact hasDegLead_psiRed_three A B
    | 4 =>
      have hdeg : degSpec 4 = 6 := by decide
      have hlead : leadSpec 4 = 2 := by decide
      rw [hdeg, hlead, Nat.cast_ofNat]
      exact hasDegLead_psiRed_four A B
    | k + 5 =>
      have hf2 : HasDegLead (C (16 : R) * (weierstrassF A B) ^ 2) 6 (16 : R) := by
        have h16 : HasDegLead (C (16 : R)) 0 (16 : R) := hasDegLead_C (by norm_num)
        have hpow := hasDegLead_pow (hasDegLead_weierstrassF A B) 2
        simpa using hasDegLead_mul h16 hpow
      by_cases hodd : (k + 5) % 2 = 1
      · set m := (k + 5) / 2
        have hm2 : 2 ≤ m := by omega
        have hn_eq : k + 5 = 2 * m + 1 := by omega
        rw [hn_eq]
        have hm_ih := ih m (by omega) (by omega)
        have hm1_ih := ih (m + 1) (by omega) (by omega)
        have hm2_ih := ih (m + 2) (by omega) (by omega)
        have hmm1_ih := ih (m - 1) (by omega) (by omega)
        by_cases hmev : m % 2 = 0
        · rw [psiRed_odd_even A B hm2 hmev]
          set j := m / 2
          have hj1 : 1 ≤ j := by omega
          have hm_eq : m = 2 * j := by omega
          have hm2_eq : m + 2 = 2 * (j + 1) := by omega
          have hmm1_eq : m - 1 = 2 * (j - 1) + 1 := by omega
          have hm1_eq : m + 1 = 2 * j + 1 := by omega
          have ht1 := hasDegLead_mul (hasDegLead_mul hf2 hm2_ih) (hasDegLead_pow hm_ih 3)
          have ht2 := hasDegLead_mul hmm1_ih (hasDegLead_pow hm1_ih 3)
          have hd1 : 6 + degSpec (m + 2) + 3 * degSpec m = degSpec (2 * m + 1) := by
            rw [hm2_eq, hm_eq, degSpec_even (by omega), degSpec_even hj1, degSpec_odd]
            have h1 : 2 ≤ 2 * j ^ 2 := by nlinarith
            have h2 : 2 ≤ 2 * (j + 1) ^ 2 := by nlinarith
            zify [h1, h2]
            ring
          have hd2 : degSpec (m - 1) + 3 * degSpec (m + 1) = degSpec (2 * m + 1) := by
            rw [hmm1_eq, hm1_eq, hm_eq, degSpec_odd, degSpec_odd, degSpec_odd]
            zify [hj1]
            ring
          have hc : (16 : R) * (leadSpec (m + 2) : R) * (leadSpec m : R) ^ 3 -
              (leadSpec (m - 1) : R) * (leadSpec (m + 1) : R) ^ 3 = (leadSpec (2 * m + 1) : R) := by
            rw [hm2_eq, hmm1_eq, hm1_eq, hm_eq, leadSpec_even, leadSpec_even,
                leadSpec_odd, leadSpec_odd, leadSpec_odd]
            have hj_cast : ((j - 1 : ℕ) : R) = (j : R) - 1 := by
              rw [Nat.cast_sub hj1, Nat.cast_one]
            push_cast
            rw [hj_cast]
            ring
          rw [hd1] at ht1
          rw [hd2] at ht2
          have hsub := hasDegLead_sub_same_deg ht1 ht2 (by
            rw [hc, leadSpec_odd]
            exact_mod_cast (by omega : 2 * m + 1 ≠ 0))
          rwa [hc] at hsub
        · have hmodd : m % 2 = 1 := by omega
          rw [psiRed_odd_odd A B hm2 hmodd]
          set j := m / 2
          have hj1 : 1 ≤ j := by omega
          have hm_eq : m = 2 * j + 1 := by omega
          have hm2_eq : m + 2 = 2 * (j + 1) + 1 := by omega
          have hmm1_eq : m - 1 = 2 * j := by omega
          have hm1_eq : m + 1 = 2 * (j + 1) := by omega
          have ht1 := hasDegLead_mul hm2_ih (hasDegLead_pow hm_ih 3)
          have ht2 := hasDegLead_mul (hasDegLead_mul hf2 hmm1_ih) (hasDegLead_pow hm1_ih 3)
          have hd1 : degSpec (m + 2) + 3 * degSpec m = degSpec (2 * m + 1) := by
            rw [hm2_eq, hm_eq, degSpec_odd, degSpec_odd, degSpec_odd]
            zify
            ring
          have hd2 : 6 + degSpec (m - 1) + 3 * degSpec (m + 1) = degSpec (2 * m + 1) := by
            rw [hmm1_eq, hm1_eq, hm_eq, degSpec_even hj1, degSpec_even (by omega), degSpec_odd]
            have hj2 : 2 ≤ 2 * j ^ 2 := by nlinarith
            have hj2' : 2 ≤ 2 * (j + 1) ^ 2 := by nlinarith
            zify [hj2, hj2']
            ring
          have hc : (leadSpec (m + 2) : R) * (leadSpec m : R) ^ 3 -
              (16 : R) * (leadSpec (m - 1) : R) * (leadSpec (m + 1) : R) ^ 3 =
              (leadSpec (2 * m + 1) : R) := by
            rw [hm2_eq, hmm1_eq, hm1_eq, hm_eq, leadSpec_odd, leadSpec_odd,
                leadSpec_even, leadSpec_even, leadSpec_odd]
            push_cast
            ring
          rw [hd1] at ht1
          rw [hd2] at ht2
          have hsub := hasDegLead_sub_same_deg ht1 ht2 (by
            rw [hc, leadSpec_odd]
            exact_mod_cast (by omega : 2 * m + 1 ≠ 0))
          rwa [hc] at hsub
      · set m := (k + 5) / 2
        have hm3 : 3 ≤ m := by omega
        have hn_eq : k + 5 = 2 * m := by omega
        rw [hn_eq, psiRed_even A B hm3]
        have hm_ih := ih m (by omega) (by omega)
        have hm2_ih := ih (m + 2) (by omega) (by omega)
        have hmm1_ih := ih (m - 1) (by omega) (by omega)
        have hmm2_ih := ih (m - 2) (by omega) (by omega)
        have hm1_ih := ih (m + 1) (by omega) (by omega)
        have ht1 := hasDegLead_mul hm2_ih (hasDegLead_pow hmm1_ih 2)
        have ht2 := hasDegLead_mul hmm2_ih (hasDegLead_pow hm1_ih 2)
        by_cases hmev : m % 2 = 0
        · set j := m / 2
          have hj2 : 2 ≤ j := by omega
          have hm_eq : m = 2 * j := by omega
          have hm2_eq : m + 2 = 2 * (j + 1) := by omega
          have hmm2_eq : m - 2 = 2 * (j - 1) := by omega
          have hmm1_eq : m - 1 = 2 * (j - 1) + 1 := by omega
          have hm1_eq : m + 1 = 2 * j + 1 := by omega
          have hd_in1 : degSpec (m + 2) + 2 * degSpec (m - 1) = 6 * j ^ 2 := by
            rw [hm2_eq, hmm1_eq, degSpec_even (by omega), degSpec_odd]
            have h1 : 1 ≤ j := by omega
            have h2 : 2 ≤ 2 * (j + 1) ^ 2 := by nlinarith
            zify [h1, h2]; ring
          have hd_in2 : degSpec (m - 2) + 2 * degSpec (m + 1) = 6 * j ^ 2 := by
            rw [hmm2_eq, hm1_eq, degSpec_even (by omega), degSpec_odd]
            have h1 : 1 ≤ j := by omega
            have hjm1 : 1 ≤ j - 1 := by omega
            have h2 : 2 ≤ 2 * (j - 1) ^ 2 := by nlinarith
            zify [h1, h2]; ring
          have hc_in : (leadSpec (m + 2) : R) * (leadSpec (m - 1) : R) ^ 2 -
              (leadSpec (m - 2) : R) * (leadSpec (m + 1) : R) ^ 2 = (2 : R) := by
            rw [hm2_eq, hmm1_eq, hmm2_eq, hm1_eq, leadSpec_even, leadSpec_odd,
                leadSpec_even, leadSpec_odd]
            have hj_cast : ((j - 1 : ℕ) : R) = (j : R) - 1 := by
              rw [Nat.cast_sub (by omega : 1 ≤ j), Nat.cast_one]
            push_cast; rw [hj_cast]; ring
          rw [hd_in1] at ht1; rw [hd_in2] at ht2
          have hin := hasDegLead_sub_same_deg ht1 ht2 (by rw [hc_in]; norm_num)
          rw [hc_in] at hin
          have htot := hasDegLead_mul hm_ih hin
          have hd_tot : degSpec m + 6 * j ^ 2 = degSpec (2 * m) := by
            rw [hm_eq, degSpec_even (by omega), degSpec_even (by omega)]
            have h1 : 2 ≤ 2 * j ^ 2 := by nlinarith
            have h2 : 2 ≤ 2 * (2 * j) ^ 2 := by nlinarith
            zify [h1, h2]; ring
          have hc_tot : (leadSpec m : R) * 2 = (leadSpec (2 * m) : R) := by
            rw [hm_eq, leadSpec_even, leadSpec_even]; push_cast; ring
          rwa [hd_tot, hc_tot] at htot
        · set j := m / 2
          have hj1 : 1 ≤ j := by omega
          have hm_eq : m = 2 * j + 1 := by omega
          have hm2_eq : m + 2 = 2 * (j + 1) + 1 := by omega
          have hmm2_eq : m - 2 = 2 * (j - 1) + 1 := by omega
          have hmm1_eq : m - 1 = 2 * j := by omega
          have hm1_eq : m + 1 = 2 * (j + 1) := by omega
          have hd_in1 : degSpec (m + 2) + 2 * degSpec (m - 1) = 6 * j ^ 2 + 6 * j := by
            rw [hm2_eq, hmm1_eq, degSpec_odd, degSpec_even hj1]
            have h1 : 2 ≤ 2 * j ^ 2 := by nlinarith
            zify [h1]; ring
          have hd_in2 : degSpec (m - 2) + 2 * degSpec (m + 1) = 6 * j ^ 2 + 6 * j := by
            rw [hmm2_eq, hm1_eq, degSpec_odd, degSpec_even (by omega)]
            have h1 : 2 ≤ 2 * (j + 1) ^ 2 := by nlinarith
            zify [hj1, h1]; ring
          have hc_in : (leadSpec (m + 2) : R) * (leadSpec (m - 1) : R) ^ 2 -
              (leadSpec (m - 2) : R) * (leadSpec (m + 1) : R) ^ 2 = (1 : R) := by
            rw [hm2_eq, hmm1_eq, hmm2_eq, hm1_eq, leadSpec_odd, leadSpec_even,
                leadSpec_odd, leadSpec_even]
            have hj_cast : ((j - 1 : ℕ) : R) = (j : R) - 1 := by
              rw [Nat.cast_sub hj1, Nat.cast_one]
            push_cast; rw [hj_cast]; ring
          rw [hd_in1] at ht1; rw [hd_in2] at ht2
          have hin := hasDegLead_sub_same_deg ht1 ht2 (by rw [hc_in]; norm_num)
          rw [hc_in] at hin
          have htot := hasDegLead_mul hm_ih hin
          have hd_tot : degSpec m + (6 * j ^ 2 + 6 * j) = degSpec (2 * m) := by
            rw [hm_eq, degSpec_odd, degSpec_even (by omega)]
            have h1 : 2 ≤ 2 * (2 * j + 1) ^ 2 := by nlinarith
            zify [h1]; ring
          have hc_tot : (leadSpec m : R) * 1 = (leadSpec (2 * m) : R) := by
            rw [hm_eq, leadSpec_odd, leadSpec_even]; push_cast; ring
          rwa [hd_tot, hc_tot] at htot

/-- Corollary: exact `natDegree` and `leadingCoeff` of `psiRed A B n` for every `n ≥ 1`. -/
theorem psiRed_degree_and_leadingCoeff [CharZero R] (A B : R) {n : ℕ} (hn : 1 ≤ n) :
    (psiRed A B n).natDegree = degSpec n ∧ (psiRed A B n).leadingCoeff = (leadSpec n : R) :=
  ⟨(psiRed_hasDegLead A B n hn).1, (psiRed_hasDegLead A B n hn).2.1⟩

/-- **Quadratic Degree Explosion of `[n]P` (`phiPoly`):**
    For every `n ≥ 1`, the `x`-multiplication numerator `phiPoly A B n` is **monic** of exact
    degree `n^2` (`natDegree = n^2`, `leadingCoeff = 1`). -/
theorem phiPoly_degree_and_monic [CharZero R] (A B : R) {n : ℕ} (hn : 1 ≤ n) :
    (phiPoly A B n).natDegree = n ^ 2 ∧ (phiPoly A B n).leadingCoeff = 1 := by
  have hmain : HasDegLead (phiPoly A B n) (n ^ 2) 1 := by
    unfold phiPoly
    by_cases hodd : n % 2 = 1
    · simp only [hodd, ↓reduceIte]
      obtain ⟨m, hn_eq⟩ : ∃ m, n = 2 * m + 1 := ⟨n / 2, by omega⟩
      cases m with
      | zero =>
        have hn1 : n = 1 := by omega
        subst hn1
        simp [psiRed]
        exact hasDegLead_X
      | succ k =>
        have hnm1 : 1 ≤ n - 1 := by omega
        have ht1 := hasDegLead_mul hasDegLead_X (hasDegLead_pow (psiRed_hasDegLead A B n hn) 2)
        have h4f := hasDegLead_mul (hasDegLead_C (by norm_num : (4 : R) ≠ 0)) (hasDegLead_weierstrassF A B)
        have ht2 := hasDegLead_mul (hasDegLead_mul h4f (psiRed_hasDegLead A B (n + 1) (by omega)))
            (psiRed_hasDegLead A B (n - 1) hnm1)
        have hn1_eq : n + 1 = 2 * (k + 2) := by omega
        have hnm1_eq : n - 1 = 2 * (k + 1) := by omega
        have hd1 : 1 + 2 * degSpec n = n ^ 2 := by
          rw [hn_eq, degSpec_odd]; ring
        have hd2 : 0 + 3 + degSpec (n + 1) + degSpec (n - 1) = n ^ 2 := by
          rw [hn1_eq, hnm1_eq, degSpec_even (by omega), degSpec_even (by omega)]
          have h1 : 2 ≤ 2 * (k + 2) ^ 2 := by nlinarith
          have h2 : 2 ≤ 2 * (k + 1) ^ 2 := by nlinarith
          zify [h1, h2]
          rw [show (n : ℤ) = 2 * ((k : ℤ) + 1) + 1 by omega]; ring
        have hc : (1 : R) * (leadSpec n : R) ^ 2 -
            (4 : R) * 1 * (leadSpec (n + 1) : R) * (leadSpec (n - 1) : R) = 1 := by
          rw [hn1_eq, hnm1_eq, leadSpec_even, leadSpec_even, hn_eq, leadSpec_odd]
          push_cast; ring
        rw [hd1] at ht1; rw [hd2] at ht2
        have hsub := hasDegLead_sub_same_deg ht1 ht2 (by rw [hc]; exact one_ne_zero)
        rwa [hc] at hsub
    · simp only [hodd, ↓reduceIte]
      set m := n / 2
      have hm1 : 1 ≤ m := by omega
      have hn_eq : n = 2 * m := by omega
      have h4fx := hasDegLead_mul (hasDegLead_mul (hasDegLead_C (by norm_num : (4 : R) ≠ 0))
          (hasDegLead_weierstrassF A B)) hasDegLead_X
      have ht1 := hasDegLead_mul h4fx (hasDegLead_pow (psiRed_hasDegLead A B n hn) 2)
      have ht2 := hasDegLead_mul (psiRed_hasDegLead A B (n + 1) (by omega))
          (psiRed_hasDegLead A B (n - 1) (by omega))
      have hn1_eq : n + 1 = 2 * m + 1 := by omega
      have hnm1_eq : n - 1 = 2 * (m - 1) + 1 := by omega
      have hd1 : 0 + 3 + 1 + 2 * degSpec n = n ^ 2 := by
        rw [hn_eq, degSpec_even hm1]
        have h1 : 2 ≤ 2 * m ^ 2 := by nlinarith
        zify [h1]; ring
      have hd2 : degSpec (n + 1) + degSpec (n - 1) = n ^ 2 := by
        rw [hn1_eq, hnm1_eq, degSpec_odd, degSpec_odd]
        zify [hm1]
        rw [show (n : ℤ) = 2 * (m : ℤ) by omega]; ring
      have hc : (4 : R) * 1 * 1 * (leadSpec n : R) ^ 2 -
          (leadSpec (n + 1) : R) * (leadSpec (n - 1) : R) = 1 := by
        rw [hn1_eq, hnm1_eq, leadSpec_odd, leadSpec_odd, hn_eq, leadSpec_even]
        have hm_c : ((m - 1 : ℕ) : R) = (m : R) - 1 := by rw [Nat.cast_sub hm1, Nat.cast_one]
        push_cast; rw [hm_c]; ring
      rw [hd1] at ht1; rw [hd2] at ht2
      have hsub := hasDegLead_sub_same_deg ht1 ht2 (by rw [hc]; exact one_ne_zero)
      rwa [hc] at hsub
  exact ⟨hmain.1, hmain.2.1⟩

end DegreeHelpers

/-! ## Section 3: Universal Modular Sparse-Support Laws (`j = 0` and `j = 1728`) -/

section SparseSupport

variable {R : Type*} [CommRing R]

/-- `HasModSupport P q r` means every nonzero monomial `x^k` in `P` satisfies `k % q = r % q`. -/
def HasModSupport (P : Polynomial R) (q r : ℕ) : Prop :=
  ∀ k : ℕ, P.coeff k ≠ 0 → k % q = r % q

lemma hasModSupport_zero (q r : ℕ) : HasModSupport (0 : Polynomial R) q r := by
  intro k hk; exact absurd (coeff_zero k) hk

lemma hasModSupport_C (c : R) (q : ℕ) : HasModSupport (C c) q 0 := by
  intro k hk
  have hk0 : k = 0 := by
    by_contra hne
    exact hk (by simp [coeff_C, hne])
  simp [hk0]

lemma hasModSupport_X_pow (m q : ℕ) : HasModSupport (X ^ m : Polynomial R) q m := by
  intro k hk
  have hkm : k = m := by
    by_contra hne
    exact hk (by simp [coeff_X_pow, hne])
  rw [hkm]

lemma hasModSupport_X (q : ℕ) : HasModSupport (X : Polynomial R) q 1 := by
  simpa using hasModSupport_X_pow (R := R) 1 q

lemma hasModSupport_congr {P : Polynomial R} {q r₁ r₂ : ℕ} (h : HasModSupport P q r₁)
    (heq : r₁ % q = r₂ % q) : HasModSupport P q r₂ := by
  intro k hk; rw [h k hk, heq]

lemma hasModSupport_add {P Q : Polynomial R} {q r : ℕ}
    (hP : HasModSupport P q r) (hQ : HasModSupport Q q r) :
    HasModSupport (P + Q) q r := by
  intro k hk
  rw [coeff_add] at hk
  by_cases h1 : P.coeff k = 0
  · rw [h1, zero_add] at hk
    exact hQ k hk
  · exact hP k h1

lemma hasModSupport_sub {P Q : Polynomial R} {q r : ℕ}
    (hP : HasModSupport P q r) (hQ : HasModSupport Q q r) :
    HasModSupport (P - Q) q r := by
  intro k hk
  rw [coeff_sub] at hk
  by_cases h1 : P.coeff k = 0
  · rw [h1, zero_sub, neg_ne_zero] at hk
    exact hQ k hk
  · exact hP k h1

lemma hasModSupport_mul {P Q : Polynomial R} {q r₁ r₂ : ℕ}
    (hP : HasModSupport P q r₁) (hQ : HasModSupport Q q r₂) :
    HasModSupport (P * Q) q (r₁ + r₂) := by
  intro k hk
  rw [coeff_mul] at hk
  obtain ⟨⟨a, b⟩, hab, hne⟩ := Finset.exists_ne_zero_of_sum_ne_zero hk
  have hsum : a + b = k := Finset.mem_antidiagonal.mp hab
  have ha : P.coeff a ≠ 0 := left_ne_zero_of_mul hne
  have hb : Q.coeff b ≠ 0 := right_ne_zero_of_mul hne
  have hma := hP a ha
  have hmb := hQ b hb
  rw [← hsum, Nat.add_mod, hma, hmb, ← Nat.add_mod]

lemma hasModSupport_pow {P : Polynomial R} {q r : ℕ} (hP : HasModSupport P q r) (e : ℕ) :
    HasModSupport (P ^ e) q (e * r) := by
  induction e with
  | zero => simpa using hasModSupport_C (1 : R) q
  | succ m ih =>
    rw [pow_succ, Nat.succ_mul]
    exact hasModSupport_mul ih hP

lemma degSpec_mod_three (n : ℕ) (hn : 1 ≤ n) :
    degSpec n % 3 = if 3 ∣ n then 1 else 0 := by
  unfold degSpec
  by_cases hodd : n % 2 = 1
  · simp only [hodd, ↓reduceIte]
    have hmod : n % 6 = 1 ∨ n % 6 = 3 ∨ n % 6 = 5 := by omega
    rcases hmod with h1 | h3 | h5
    · have hnd : ¬ 3 ∣ n := by omega
      simp only [hnd, ↓reduceIte]
      obtain ⟨q, rfl⟩ : ∃ q, n = 6 * q + 1 := ⟨n / 6, by omega⟩
      have hsq : (6 * q + 1) ^ 2 - 1 = 2 * (3 * (6 * q ^ 2 + 2 * q)) := by
        have : (6 * q + 1) ^ 2 = 36 * q ^ 2 + 12 * q + 1 := by ring
        omega
      rw [hsq, Nat.mul_div_cancel_left _ (by norm_num)]
      omega
    · have hd : 3 ∣ n := by omega
      simp only [hd, ↓reduceIte]
      obtain ⟨q, rfl⟩ : ∃ q, n = 6 * q + 3 := ⟨n / 6, by omega⟩
      have hsq : (6 * q + 3) ^ 2 - 1 = 2 * (3 * (6 * q ^ 2 + 6 * q + 1) + 1) := by
        have : (6 * q + 3) ^ 2 = 36 * q ^ 2 + 36 * q + 9 := by ring
        omega
      rw [hsq, Nat.mul_div_cancel_left _ (by norm_num)]
      omega
    · have hnd : ¬ 3 ∣ n := by omega
      simp only [hnd, ↓reduceIte]
      obtain ⟨q, rfl⟩ : ∃ q, n = 6 * q + 5 := ⟨n / 6, by omega⟩
      have hsq : (6 * q + 5) ^ 2 - 1 = 2 * (3 * (6 * q ^ 2 + 10 * q + 4)) := by
        have : (6 * q + 5) ^ 2 = 36 * q ^ 2 + 60 * q + 25 := by ring
        omega
      rw [hsq, Nat.mul_div_cancel_left _ (by norm_num)]
      omega
  · simp only [hodd, ↓reduceIte]
    have hmod : n % 6 = 0 ∨ n % 6 = 2 ∨ n % 6 = 4 := by omega
    rcases hmod with h0 | h2 | h4
    · have hd : 3 ∣ n := by omega
      simp only [hd, ↓reduceIte]
      obtain ⟨q, hq⟩ : ∃ q, n = 6 * q := ⟨n / 6, by omega⟩
      have hq1 : 1 ≤ q := by omega
      subst hq
      have hsq : (6 * q) ^ 2 - 4 = 2 * (3 * (6 * q ^ 2 - 1) + 1) := by
        have h1 : 1 ≤ 6 * q ^ 2 := by nlinarith
        have h2 : (6 * q) ^ 2 = 36 * q ^ 2 := by ring
        omega
      rw [hsq, Nat.mul_div_cancel_left _ (by norm_num)]
      omega
    · have hnd : ¬ 3 ∣ n := by omega
      simp only [hnd, ↓reduceIte]
      obtain ⟨q, rfl⟩ : ∃ q, n = 6 * q + 2 := ⟨n / 6, by omega⟩
      have hsq : (6 * q + 2) ^ 2 - 4 = 2 * (3 * (6 * q ^ 2 + 4 * q)) := by
        have : (6 * q + 2) ^ 2 = 36 * q ^ 2 + 24 * q + 4 := by ring
        omega
      rw [hsq, Nat.mul_div_cancel_left _ (by norm_num)]
      omega
    · have hnd : ¬ 3 ∣ n := by omega
      simp only [hnd, ↓reduceIte]
      obtain ⟨q, rfl⟩ : ∃ q, n = 6 * q + 4 := ⟨n / 6, by omega⟩
      have hsq : (6 * q + 4) ^ 2 - 4 = 2 * (3 * (6 * q ^ 2 + 8 * q + 2)) := by
        have : (6 * q + 4) ^ 2 = 36 * q ^ 2 + 48 * q + 16 := by ring
        omega
      rw [hsq, Nat.mul_div_cancel_left _ (by norm_num)]
      omega

/-- **Universal `j = 0` (`A = 0`) Mod-3 Sparse Support Theorem (over ANY `CommRing R`):**
    For every `n ≥ 1`, every nonzero monomial `x^k` of `psiRed 0 B n` satisfies
    `k % 3 = degSpec n % 3` (`0` if `¬ 3 ∣ n`, `1` if `3 ∣ n`). -/
theorem j0_psiRed_mod3_support (B : R) :
    ∀ n : ℕ, 1 ≤ n → HasModSupport (psiRed (0 : R) B n) 3 (degSpec n) := by
  intro n
  induction n using Nat.strong_induction_on with
  | ind n ih =>
    intro hn
    have hf : HasModSupport (weierstrassF (0 : R) B) 3 0 := by
      unfold weierstrassF
      simp only [map_zero, zero_mul, add_zero]
      exact hasModSupport_add (hasModSupport_congr (hasModSupport_X_pow 3 3) (by decide))
        (hasModSupport_C B 3)
    have h16f2 : HasModSupport (C (16 : R) * (weierstrassF (0 : R) B) ^ 2) 3 0 := by
      exact hasModSupport_congr
        (hasModSupport_mul (hasModSupport_C 16 3) (hasModSupport_pow hf 2)) (by decide)
    match n with
    | 0 => omega
    | 1 => simpa [psiRed, degSpec] using hasModSupport_C (1 : R) 3
    | 2 => simpa [psiRed, degSpec] using hasModSupport_C (1 : R) 3
    | 3 =>
      have h3 : psiRed (0 : R) B 3 = C 3 * X ^ 4 + C (12 * B) * X := by
        simp [psiRed]
      rw [h3]
      have ht1 := hasModSupport_congr
        (hasModSupport_mul (hasModSupport_C (3 : R) 3) (hasModSupport_X_pow 4 3)) (by decide : (0 + 4) % 3 = degSpec 3 % 3)
      have ht2 := hasModSupport_congr
        (hasModSupport_mul (hasModSupport_C (12 * B) 3) (hasModSupport_X_pow 1 3)) (by decide : (0 + 1) % 3 = degSpec 3 % 3)
      simpa using hasModSupport_add ht1 ht2
    | 4 =>
      have h4 : psiRed (0 : R) B 4 = C 2 * X ^ 6 + C (40 * B) * X ^ 3 - C (16 * B ^ 2) := by
        simp [psiRed]
      rw [h4]
      have ht1 := hasModSupport_congr
        (hasModSupport_mul (hasModSupport_C (2 : R) 3) (hasModSupport_X_pow 6 3)) (by decide : (0 + 6) % 3 = degSpec 4 % 3)
      have ht2 := hasModSupport_congr
        (hasModSupport_mul (hasModSupport_C (40 * B) 3) (hasModSupport_X_pow 3 3)) (by decide : (0 + 3) % 3 = degSpec 4 % 3)
      have ht3 := hasModSupport_congr (hasModSupport_C (16 * B ^ 2) 3) (by decide : 0 % 3 = degSpec 4 % 3)
      exact hasModSupport_sub (hasModSupport_add ht1 ht2) ht3
    | k + 5 =>
      by_cases hodd : (k + 5) % 2 = 1
      · set m := (k + 5) / 2
        have hm2 : 2 ≤ m := by omega
        have hn_eq : k + 5 = 2 * m + 1 := by omega
        rw [hn_eq]
        have hm_s := ih m (by omega) (by omega)
        have hm1_s := ih (m + 1) (by omega) (by omega)
        have hm2_s := ih (m + 2) (by omega) (by omega)
        have hmm1_s := ih (m - 1) (by omega) (by omega)
        have hmod1 : (degSpec (m + 2) + 3 * degSpec m) % 3 = degSpec (2 * m + 1) % 3 := by
          rw [Nat.add_mod, Nat.mul_mod_right, add_zero, Nat.mod_mod]
          rw [degSpec_mod_three (m + 2) (by omega), degSpec_mod_three (2 * m + 1) (by omega)]
          have hiff : 3 ∣ (m + 2) ↔ 3 ∣ (2 * m + 1) := by omega
          simp [hiff]
        have hmod2 : (degSpec (m - 1) + 3 * degSpec (m + 1)) % 3 = degSpec (2 * m + 1) % 3 := by
          rw [Nat.add_mod, Nat.mul_mod_right, add_zero, Nat.mod_mod]
          rw [degSpec_mod_three (m - 1) (by omega), degSpec_mod_three (2 * m + 1) (by omega)]
          have hiff : 3 ∣ (m - 1) ↔ 3 ∣ (2 * m + 1) := by omega
          simp [hiff]
        by_cases hmev : m % 2 = 0
        · rw [psiRed_odd_even (0 : R) B hm2 hmev]
          have t1 := hasModSupport_mul (hasModSupport_mul h16f2 hm2_s) (hasModSupport_pow hm_s 3)
          have t2 := hasModSupport_mul hmm1_s (hasModSupport_pow hm1_s 3)
          exact hasModSupport_sub (hasModSupport_congr t1 (by simpa using hmod1))
            (hasModSupport_congr t2 hmod2)
        · rw [psiRed_odd_odd (0 : R) B hm2 (by omega)]
          have t1 := hasModSupport_mul hm2_s (hasModSupport_pow hm_s 3)
          have t2 := hasModSupport_mul (hasModSupport_mul h16f2 hmm1_s) (hasModSupport_pow hm1_s 3)
          exact hasModSupport_sub (hasModSupport_congr t1 hmod1)
            (hasModSupport_congr t2 (by simpa using hmod2))
      · set m := (k + 5) / 2
        have hm3 : 3 ≤ m := by omega
        have hn_eq : k + 5 = 2 * m := by omega
        rw [hn_eq, psiRed_even (0 : R) B hm3]
        have hm_s := ih m (by omega) (by omega)
        have hm2_s := ih (m + 2) (by omega) (by omega)
        have hmm1_s := ih (m - 1) (by omega) (by omega)
        have hmm2_s := ih (m - 2) (by omega) (by omega)
        have hm1_s := ih (m + 1) (by omega) (by omega)
        have hmod_in1 : (degSpec (m + 2) + 2 * degSpec (m - 1)) % 3 = 0 := by
          rw [Nat.add_mod, Nat.mul_mod, degSpec_mod_three (m + 2) (by omega),
              degSpec_mod_three (m - 1) (by omega)]
          have hiff : 3 ∣ (m + 2) ↔ 3 ∣ (m - 1) := by omega
          simp only [hiff]
          by_cases h3 : 3 ∣ (m - 1) <;> simp [h3]
        have hmod_in2 : (degSpec (m - 2) + 2 * degSpec (m + 1)) % 3 = 0 := by
          rw [Nat.add_mod, Nat.mul_mod, degSpec_mod_three (m - 2) (by omega),
              degSpec_mod_three (m + 1) (by omega)]
          have hiff : 3 ∣ (m - 2) ↔ 3 ∣ (m + 1) := by omega
          simp only [hiff]
          by_cases h3 : 3 ∣ (m + 1) <;> simp [h3]
        have hin := hasModSupport_sub
          (hasModSupport_congr (r₂ := 0) (hasModSupport_mul hm2_s (hasModSupport_pow hmm1_s 2)) (by simpa using hmod_in1))
          (hasModSupport_congr (r₂ := 0) (hasModSupport_mul hmm2_s (hasModSupport_pow hm1_s 2)) (by simpa using hmod_in2))
        have hmod_tot : (degSpec m + 0) % 3 = degSpec (2 * m) % 3 := by
          rw [add_zero, degSpec_mod_three m (by omega), degSpec_mod_three (2 * m) (by omega)]
          have hiff : 3 ∣ m ↔ 3 ∣ (2 * m) := by omega
          simp [hiff]
        exact hasModSupport_congr (hasModSupport_mul hm_s hin) hmod_tot

/-- Corollary (`j = 0`, `3 ∤ n`): every nonzero monomial `x^k` of `psiRed 0 B n` has `3 ∣ k`
    (so `psiRed 0 B n ∈ R[x^3]`, 3× sparser). -/
theorem j0_psiRed_cube_support_of_not_dvd (B : R) {n : ℕ} (hn : 1 ≤ n) (hnd : ¬ 3 ∣ n)
    {k : ℕ} (hk : (psiRed (0 : R) B n).coeff k ≠ 0) :
    3 ∣ k := by
  have h := j0_psiRed_mod3_support B n hn k hk
  rw [degSpec_mod_three n hn] at h
  simp only [hnd, ↓reduceIte] at h
  exact Nat.dvd_of_mod_eq_zero h

/-- Corollary (`j = 0`, `3 ∣ n`): every nonzero monomial has `k % 3 = 1`, hence `eval 0 = 0`. -/
theorem j0_psiRed_eval_zero_of_dvd_three (B : R) {n : ℕ} (hn : 1 ≤ n) (hd : 3 ∣ n) :
    (psiRed (0 : R) B n).eval 0 = 0 := by
  rw [← coeff_zero_eq_eval_zero]
  by_contra hne
  have h := j0_psiRed_mod3_support B n hn 0 hne
  rw [degSpec_mod_three n hn] at h
  simp only [hd, ↓reduceIte] at h
  norm_num at h

/-- **Universal `j = 1728` (`B = 0`) Even-Polynomial Theorem (over ANY `CommRing R`):**
    For EVERY `n : ℕ`, every nonzero monomial `x^k` of `psiRed A 0 n` has even degree `k % 2 = 0`. -/
theorem j1728_psiRed_even_support (A : R) :
    ∀ n : ℕ, HasModSupport (psiRed A (0 : R) n) 2 0 := by
  intro n
  induction n using Nat.strong_induction_on with
  | ind n ih =>
    have hf : HasModSupport (weierstrassF A (0 : R)) 2 1 := by
      unfold weierstrassF
      simp only [map_zero, add_zero]
      exact hasModSupport_add (hasModSupport_congr (r₂ := 1) (hasModSupport_X_pow 3 2) (by decide))
        (hasModSupport_congr (r₂ := 1) (hasModSupport_mul (hasModSupport_C A 2) (hasModSupport_X 2)) (by decide))
    have h16f2 : HasModSupport (C (16 : R) * (weierstrassF A (0 : R)) ^ 2) 2 0 := by
      exact hasModSupport_congr (r₂ := 0)
        (hasModSupport_mul (hasModSupport_C 16 2) (hasModSupport_pow hf 2)) (by decide)
    match n with
    | 0 => simpa [psiRed] using hasModSupport_zero (R := R) 2 0
    | 1 => simpa [psiRed] using hasModSupport_C (1 : R) 2
    | 2 => simpa [psiRed] using hasModSupport_C (1 : R) 2
    | 3 =>
      have h3 : psiRed A (0 : R) 3 = C 3 * X ^ 4 + C (6 * A) * X ^ 2 - C (A ^ 2) := by
        simp [psiRed]
      rw [h3]
      have t1 := hasModSupport_congr (r₂ := 0) (hasModSupport_mul (hasModSupport_C (3 : R) 2) (hasModSupport_X_pow 4 2)) (by decide)
      have t2 := hasModSupport_congr (r₂ := 0) (hasModSupport_mul (hasModSupport_C (6 * A) 2) (hasModSupport_X_pow 2 2)) (by decide)
      exact hasModSupport_sub (hasModSupport_add t1 t2) (hasModSupport_C (A ^ 2) 2)
    | 4 =>
      have h4 : psiRed A (0 : R) 4 =
          C 2 * X ^ 6 + C (10 * A) * X ^ 4 - C (10 * A ^ 2) * X ^ 2 - C (2 * A ^ 3) := by
        simp [psiRed]
      rw [h4]
      have t1 := hasModSupport_congr (r₂ := 0) (hasModSupport_mul (hasModSupport_C (2 : R) 2) (hasModSupport_X_pow 6 2)) (by decide)
      have t2 := hasModSupport_congr (r₂ := 0) (hasModSupport_mul (hasModSupport_C (10 * A) 2) (hasModSupport_X_pow 4 2)) (by decide)
      have t3 := hasModSupport_congr (r₂ := 0) (hasModSupport_mul (hasModSupport_C (10 * A ^ 2) 2) (hasModSupport_X_pow 2 2)) (by decide)
      exact hasModSupport_sub (hasModSupport_sub (hasModSupport_add t1 t2) t3) (hasModSupport_C (2 * A ^ 3) 2)
    | k + 5 =>
      by_cases hodd : (k + 5) % 2 = 1
      · set m := (k + 5) / 2
        have hm2 : 2 ≤ m := by omega
        have hn_eq : k + 5 = 2 * m + 1 := by omega
        rw [hn_eq]
        have hm_s := ih m (by omega)
        have hm1_s := ih (m + 1) (by omega)
        have hm2_s := ih (m + 2) (by omega)
        have hmm1_s := ih (m - 1) (by omega)
        by_cases hmev : m % 2 = 0
        · rw [psiRed_odd_even A (0 : R) hm2 hmev]
          have t1 := hasModSupport_congr (r₂ := 0)
            (hasModSupport_mul (hasModSupport_mul h16f2 hm2_s) (hasModSupport_pow hm_s 3)) (by decide)
          have t2 := hasModSupport_congr (r₂ := 0)
            (hasModSupport_mul hmm1_s (hasModSupport_pow hm1_s 3)) (by decide)
          exact hasModSupport_sub t1 t2
        · rw [psiRed_odd_odd A (0 : R) hm2 (by omega)]
          have t1 := hasModSupport_congr (r₂ := 0)
            (hasModSupport_mul hm2_s (hasModSupport_pow hm_s 3)) (by decide)
          have t2 := hasModSupport_congr (r₂ := 0)
            (hasModSupport_mul (hasModSupport_mul h16f2 hmm1_s) (hasModSupport_pow hm1_s 3)) (by decide)
          exact hasModSupport_sub t1 t2
      · set m := (k + 5) / 2
        have hm3 : 3 ≤ m := by omega
        have hn_eq : k + 5 = 2 * m := by omega
        rw [hn_eq, psiRed_even A (0 : R) hm3]
        have hm_s := ih m (by omega)
        have hm2_s := ih (m + 2) (by omega)
        have hmm1_s := ih (m - 1) (by omega)
        have hmm2_s := ih (m - 2) (by omega)
        have hm1_s := ih (m + 1) (by omega)
        have t1 := hasModSupport_congr (r₂ := 0) (hasModSupport_mul hm2_s (hasModSupport_pow hmm1_s 2)) (by decide)
        have t2 := hasModSupport_congr (r₂ := 0) (hasModSupport_mul hmm2_s (hasModSupport_pow hm1_s 2)) (by decide)
        exact hasModSupport_congr (r₂ := 0) (hasModSupport_mul hm_s (hasModSupport_sub t1 t2)) (by decide)

/-- Corollary (`j = 1728`): every odd-degree coefficient of `psiRed A 0 n` vanishes. -/
theorem j1728_psiRed_odd_coeff_eq_zero (A : R) (n k : ℕ) :
    (psiRed A (0 : R) n).coeff (2 * k + 1) = 0 := by
  by_contra hne
  have h := j1728_psiRed_even_support A n (2 * k + 1) hne
  omega

/-- Corollary (`j = 1728`): `phiPoly A 0 n` has pure parity `n % 2` (odd for odd `n`, even for even `n`). -/
theorem j1728_phiPoly_parity (A : R) (n : ℕ) :
    HasModSupport (phiPoly A (0 : R) n) 2 n := by
  have hf : HasModSupport (weierstrassF A (0 : R)) 2 1 := by
    unfold weierstrassF
    simp only [map_zero, add_zero]
    exact hasModSupport_add (hasModSupport_congr (r₂ := 1) (hasModSupport_X_pow 3 2) (by decide))
      (hasModSupport_congr (r₂ := 1) (hasModSupport_mul (hasModSupport_C A 2) (hasModSupport_X 2)) (by decide))
  have hpsi := j1728_psiRed_even_support A
  unfold phiPoly
  by_cases hodd : n % 2 = 1
  · simp only [hodd, ↓reduceIte]
    have t1 := hasModSupport_congr (r₂ := n)
      (hasModSupport_mul (hasModSupport_X 2) (hasModSupport_pow (hpsi n) 2)) (by omega)
    have t2 := hasModSupport_congr (r₂ := n)
      (hasModSupport_mul (hasModSupport_mul (hasModSupport_mul (hasModSupport_C 4 2) hf) (hpsi (n + 1))) (hpsi (n - 1))) (by omega)
    exact hasModSupport_sub t1 t2
  · simp only [hodd, ↓reduceIte]
    have t1 := hasModSupport_congr (r₂ := n)
      (hasModSupport_mul (hasModSupport_mul (hasModSupport_mul (hasModSupport_C 4 2) hf) (hasModSupport_X 2))
        (hasModSupport_pow (hpsi n) 2)) (by omega)
    have t2 := hasModSupport_congr (r₂ := n) (hasModSupport_mul (hpsi (n + 1)) (hpsi (n - 1))) (by omega)
    exact hasModSupport_sub t1 t2

end SparseSupport

end DivisionPolynomialTower
