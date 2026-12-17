import Mathlib

open Polynomial

/-!
# T-1160 (R23.1): Ward Recurrence, EDS Mod-p Quasi-Periodicity, and Division-Polynomial Degree Barrier

This standalone Lean 4 file formalizes three core results for Branch R23 (Elliptic Divisibility
Sequences and division polynomials on prime-field elliptic curves `E : y^2 = x^3 + a*x + b`):

1. **Exact univariate division-polynomial degree & leading-coefficient theorems (`Polynomial ℚ`):**
   We define the exact x-coordinate division polynomials `fPoly a b n : Polynomial ℚ` (where
   `ψ_{2k+1}(x, y) = fPoly a b (2k+1)` and `ψ_{2k}(x, y) = (2y) * fPoly a b (2k)`),
   `psiSqPoly a b n` (`ψ_n^2` as a polynomial in `x`), `phiPoly a b n` (`φ_n(x) = x*ψ_n^2 - ψ_{n-1}ψ_{n+1}`),
   and the target-elimination polynomial `elimPoly a b xQ n = φ_n(x) - xQ * ψ_n^2(x)`.
   We prove unconditionally for all `a, b, xQ : ℚ` and all `n ≥ 1`:
   - `natDegree (fPoly a b (2k+1)) = 2k(k+1)` and `leadingCoeff = 2k + 1`
   - `natDegree (fPoly a b (2k)) = 2k^2 - 2` and `leadingCoeff = k` (`k ≥ 1`)
   - `natDegree (psiSqPoly a b n) = n^2 - 1` and `leadingCoeff = n^2`
   - `natDegree (phiPoly a b n) = n^2` and `leadingCoeff = 1`
   - `natDegree (elimPoly a b xQ n) = n^2` (no leading-term cancellation for any `xQ`).

2. **Ward's bilinear EDS recurrence & full quasi-periodicity over an arbitrary field `K`:**
   For any sequence `W : ℕ → K` over a field `K` satisfying `W 0 = 0`, `W 1 = 1`, Ward's bilinear
   recurrence `W(m+n) * W(m-n) = W(m+1) * W(m-1) * W(n)^2 - W(n+1) * W(n-1) * W(m)^2` (`n ≤ m`),
   and rank of apparition `r ≥ 5` (`W r = 0`, `W k ≠ 0` for `1 ≤ k < r`, `W (r+1) ≠ 0`), we prove
   with explicit `α = W(r+2) / (W 2 * W(r+1))` and `c = W(r+1) / α`:
   - `α^2 = - W(r+1) / W(r-1)` and `c^2 = α^r`
   - `∀ k ≤ r, W(r - k) = -c * (α⁻¹)^k * W k`
   - `∀ n : ℕ, W(n + r) = c * α^n * W n` (exact quasi-periodicity for ALL `n : ℕ`)
   - `∀ n : ℕ, W n = 0 ↔ r ∣ n` (exact zero-set characterization)
   - `∀ q n : ℕ, W(n + q * r) = c^q * α^(q * n + r * (q * (q - 1) / 2)) * W n`.
   In particular, `c` and `α` are completely determined by `(W 2, W(r+1), W(r+2))` and are
   independent of any target scalar `n`.

3. **Algebraic degree and meet-in-the-middle barriers:**
   Direct scalar elimination via `elimPoly` has exact degree `n^2 = Θ(r^2)` (`≥ n`), and any
   meet-in-the-middle EDS-BSGS split covering `r` scalars (`r ≤ m * k`) satisfies
   `4 * r ≤ (m + k)^2` and `r ≤ (max m k)^2`. No `o(sqrt r)` algorithm is claimed.
-/

namespace R23_EDS

/-! ## Section 1: Exact Division Polynomials in `Polynomial ℚ` and Quadratic Degree Growth -/

/-- `F(X) = 4 (X^3 + a X + b) = (2y)^2` on the Weierstrass curve `y^2 = x^3 + a x + b`. -/
noncomputable def curveF (a b : ℚ) : Polynomial ℚ :=
  C 4 * (X ^ 3 + C a * X + C b)

/-- Clean direct proof of `sub_deg_lc'` via `coeff` without assuming `lp ≠ 0` individually. -/
lemma sub_deg_lc' {p q : Polynomial ℚ} {d : ℕ} {lp lq : ℚ}
    (hp_deg : p.natDegree ≤ d) (hq_deg : q.natDegree ≤ d)
    (hp_c : p.coeff d = lp) (hq_c : q.coeff d = lq)
    (hne : lp - lq ≠ 0) :
    (p - q).natDegree = d ∧ (p - q).leadingCoeff = lp - lq := by
  have hc : (p - q).coeff d = lp - lq := by rw [coeff_sub, hp_c, hq_c]
  have hle : (p - q).natDegree ≤ d := le_trans (natDegree_sub_le p q) (max_le hp_deg hq_deg)
  have hge : d ≤ (p - q).natDegree := le_natDegree_of_ne_zero (by rw [hc]; exact hne)
  have hdeg : (p - q).natDegree = d := le_antisymm hle hge
  refine ⟨hdeg, ?_⟩
  rw [leadingCoeff, hdeg, hc]

/-- Helper: adding a strictly lower-degree polynomial `q` preserves `natDegree` and `leadingCoeff`. -/
lemma add_deg_lc_left {p q : Polynomial ℚ} {d : ℕ} {l : ℚ}
    (hp : p.natDegree = d ∧ p.leadingCoeff = l) (hl : l ≠ 0) (hlt : q.natDegree < d) :
    (p + q).natDegree = d ∧ (p + q).leadingCoeff = l := by
  have hneg : (-q).natDegree ≤ d := by rw [natDegree_neg]; omega
  have hcoeff : (-q).coeff d = 0 := by
    rw [coeff_neg, coeff_eq_zero_of_natDegree_lt hlt, neg_zero]
  have hpc : p.coeff d = l := by rw [← hp.1]; exact hp.2
  have hsub := sub_deg_lc' (le_of_eq hp.1) hneg hpc hcoeff (by simpa using hl)
  simpa [sub_neg_eq_add] using hsub

lemma natDegree_C_mul_X_pow_le (c : ℚ) (k : ℕ) : (C c * X ^ k).natDegree ≤ k := by
  have h := natDegree_mul_le (p := C c) (q := X ^ k)
  rw [natDegree_C, natDegree_X_pow, zero_add] at h
  exact h

lemma curveF_deg_lc (a b : ℚ) :
    (curveF a b).natDegree = 3 ∧ (curveF a b).leadingCoeff = 4 := by
  have hpoly : curveF a b = C 4 * X ^ 3 + (C (4 * a) * X + C (4 * b)) := by
    unfold curveF
    simp only [map_mul]
    ring
  have hp : (C (4 : ℚ) * X ^ 3).natDegree = 3 ∧ (C (4 : ℚ) * X ^ 3).leadingCoeff = 4 :=
    ⟨natDegree_C_mul_X_pow 3 4 (by norm_num), by simp [leadingCoeff_C_mul_X_pow]⟩
  have hq : (C (4 * a) * X + C (4 * b)).natDegree < 3 := by
    have hlt1 : (C (4 * a) * X).natDegree ≤ 1 := by
      simpa using natDegree_C_mul_X_pow_le (4 * a) 1
    have hlt2 : (C (4 * b)).natDegree ≤ 0 := by rw [natDegree_C]
    have hsum := natDegree_add_le (C (4 * a) * X) (C (4 * b))
    omega
  rw [hpoly]
  exact add_deg_lc_left hp (by norm_num) hq

/-- Exact reduced division polynomials `f_n(X) ∈ ℚ[X]` where `ψ_{2k+1} = f_{2k+1}` and `ψ_{2k} = (2y) f_{2k}`. -/
noncomputable def fPoly (a b : ℚ) : ℕ → Polynomial ℚ
  | 0 => 0
  | 1 => 1
  | 2 => 1
  | 3 => C 3 * X ^ 4 + C (6 * a) * X ^ 2 + C (12 * b) * X - C (a ^ 2)
  | 4 => C 2 * (X ^ 6 + C (5 * a) * X ^ 4 + C (20 * b) * X ^ 3 - C (5 * a ^ 2) * X ^ 2
          - C (4 * a * b) * X - C (8 * b ^ 2 + a ^ 3))
  | n + 5 =>
    let k := n + 5
    if k % 2 = 1 then
      let m := k / 2
      if m % 2 = 0 then
        (curveF a b) ^ 2 * fPoly a b (m + 2) * (fPoly a b m) ^ 3
          - fPoly a b (m - 1) * (fPoly a b (m + 1)) ^ 3
      else
        fPoly a b (m + 2) * (fPoly a b m) ^ 3
          - (curveF a b) ^ 2 * fPoly a b (m - 1) * (fPoly a b (m + 1)) ^ 3
    else
      let m := k / 2
      fPoly a b m * (fPoly a b (m + 2) * (fPoly a b (m - 1)) ^ 2
        - fPoly a b (m - 2) * (fPoly a b (m + 1)) ^ 2)
termination_by n => n
decreasing_by all_goals omega

lemma fPoly_add5 (a b : ℚ) (k : ℕ) :
    fPoly a b (k + 5) =
      let N := k + 5
      if N % 2 = 1 then
        let m := N / 2
        if m % 2 = 0 then
          (curveF a b) ^ 2 * fPoly a b (m + 2) * (fPoly a b m) ^ 3
            - fPoly a b (m - 1) * (fPoly a b (m + 1)) ^ 3
        else
          fPoly a b (m + 2) * (fPoly a b m) ^ 3
            - (curveF a b) ^ 2 * fPoly a b (m - 1) * (fPoly a b (m + 1)) ^ 3
      else
        let m := N / 2
        fPoly a b m * (fPoly a b (m + 2) * (fPoly a b (m - 1)) ^ 2
          - fPoly a b (m - 2) * (fPoly a b (m + 1)) ^ 2) := by
  rw [fPoly]

/-- Helper: if `p.natDegree = d` and `p.leadingCoeff = l` with `l ≠ 0`, then `p ≠ 0` and `p.coeff d = l`. -/
lemma deg_lc_mul {p q : Polynomial ℚ} {dp dq : ℕ} {lp lq : ℚ}
    (hp : p.natDegree = dp ∧ p.leadingCoeff = lp)
    (hq : q.natDegree = dq ∧ q.leadingCoeff = lq)
    (hlp : lp ≠ 0) (hlq : lq ≠ 0) :
    (p * q).natDegree = dp + dq ∧ (p * q).leadingCoeff = lp * lq := by
  have hp0 : p ≠ 0 := fun h => hlp (by rw [h, leadingCoeff_zero] at hp; exact hp.2.symm)
  have hq0 : q ≠ 0 := fun h => hlq (by rw [h, leadingCoeff_zero] at hq; exact hq.2.symm)
  refine ⟨?_, ?_⟩
  · rw [natDegree_mul hp0 hq0, hp.1, hq.1]
  · rw [leadingCoeff_mul, hp.2, hq.2]

lemma deg_lc_pow {p : Polynomial ℚ} {d : ℕ} {l : ℚ} (k : ℕ)
    (hp : p.natDegree = d ∧ p.leadingCoeff = l) (hl : l ≠ 0) :
    (p ^ k).natDegree = k * d ∧ (p ^ k).leadingCoeff = l ^ k := by
  refine ⟨?_, ?_⟩
  · rw [natDegree_pow', hp.1]
    rw [hp.2]; exact pow_ne_zero k hl
  · rw [leadingCoeff_pow, hp.2]

/-- Expected `natDegree` of `fPoly a b n` for `n ≥ 1`. -/
def expectedFDeg (n : ℕ) : ℕ :=
  if n % 2 = 1 then (n ^ 2 - 1) / 2 else (n ^ 2 - 4) / 2

lemma expectedFDeg_odd (k : ℕ) : expectedFDeg (2 * k + 1) = 2 * k ^ 2 + 2 * k := by
  unfold expectedFDeg
  rw [show (2 * k + 1) % 2 = 1 by omega, if_pos rfl]
  have h : (2 * k + 1) ^ 2 - 1 = 2 * (2 * k ^ 2 + 2 * k) := by
    have h1 : 1 ≤ (2 * k + 1) ^ 2 := Nat.one_le_pow 2 (2 * k + 1) (by omega)
    zify [h1]; ring
  rw [h, Nat.mul_div_cancel_left _ (by omega)]

lemma expectedFDeg_even (k : ℕ) (hk : 1 ≤ k) : expectedFDeg (2 * k) = 2 * k ^ 2 - 2 := by
  unfold expectedFDeg
  rw [show (2 * k) % 2 = 0 by omega, if_neg (by decide)]
  have h : (2 * k) ^ 2 - 4 = 2 * (2 * k ^ 2 - 2) := by
    have h1 : 4 ≤ (2 * k) ^ 2 := by nlinarith
    have h2 : 2 ≤ 2 * k ^ 2 := by nlinarith
    zify [h1, h2]; ring
  rw [h, Nat.mul_div_cancel_left _ (by omega)]

lemma expectedFDeg_odd_sub1 (k : ℕ) (hk : 1 ≤ k) : expectedFDeg (2 * k - 1) = 2 * k ^ 2 - 2 * k := by
  have heq : 2 * k - 1 = 2 * (k - 1) + 1 := by omega
  rw [heq, expectedFDeg_odd]
  have h1 : 2 * k ≤ 2 * k ^ 2 := by nlinarith
  zify [hk, h1]; ring

/-- Expected `leadingCoeff` of `fPoly a b n` for `n ≥ 1`. -/
def expectedFLC (n : ℕ) : ℚ :=
  if n % 2 = 1 then (n : ℚ) else ((n / 2 : ℕ) : ℚ)

lemma expectedFLC_ne_zero (n : ℕ) (hn : 1 ≤ n) : expectedFLC n ≠ 0 := by
  unfold expectedFLC
  split_ifs with h
  · exact_mod_cast (by omega : n ≠ 0)
  · have : n / 2 ≠ 0 := by omega
    exact_mod_cast this

lemma fPoly_3_deg_lc (a b : ℚ) :
    (fPoly a b 3).natDegree = 4 ∧ (fPoly a b 3).leadingCoeff = 3 := by
  unfold fPoly
  set p : Polynomial ℚ := C (3 : ℚ) * X ^ 4
  set q : Polynomial ℚ := C (6 * a) * X ^ 2 + C (12 * b) * X - C (a ^ 2)
  have heq : C (3 : ℚ) * X ^ 4 + C (6 * a) * X ^ 2 + C (12 * b) * X - C (a ^ 2) = p + q := by
    simp only [p, q]; ring
  rw [heq]
  have hp : p.natDegree = 4 ∧ p.leadingCoeff = 3 :=
    ⟨natDegree_C_mul_X_pow 4 3 (by norm_num), by simp [p, leadingCoeff_C_mul_X_pow]⟩
  have hq : q.natDegree < 4 := by
    have h1 : (C (6 * a) * X ^ 2).natDegree ≤ 2 := by
      have h := natDegree_mul_le (p := C (6 * a)) (q := X ^ 2)
      simp only [natDegree_C, natDegree_X_pow, zero_add] at h
      exact h
    have h2 : (C (12 * b) * X).natDegree ≤ 1 := by
      have h := natDegree_mul_le (p := C (12 * b)) (q := X)
      simp only [natDegree_C, natDegree_X, zero_add] at h
      exact h
    have h3 : (C (a ^ 2)).natDegree ≤ 0 := by simp
    have h12 : (C (6 * a) * X ^ 2 + C (12 * b) * X).natDegree ≤ 2 :=
      le_trans (natDegree_add_le _ _) (max_le h1 (by omega))
    have hqle : q.natDegree ≤ 2 := le_trans (natDegree_sub_le _ _) (max_le h12 (by omega))
    omega
  exact add_deg_lc_left hp (by norm_num) hq

lemma fPoly_4_deg_lc (a b : ℚ) :
    (fPoly a b 4).natDegree = 6 ∧ (fPoly a b 4).leadingCoeff = 2 := by
  unfold fPoly
  set p : Polynomial ℚ := X ^ 6
  set q : Polynomial ℚ := C (5 * a) * X ^ 4 + C (20 * b) * X ^ 3 - C (5 * a ^ 2) * X ^ 2
            - C (4 * a * b) * X - C (8 * b ^ 2 + a ^ 3)
  have heq : (X ^ 6 + C (5 * a) * X ^ 4 + C (20 * b) * X ^ 3 - C (5 * a ^ 2) * X ^ 2
      - C (4 * a * b) * X - C (8 * b ^ 2 + a ^ 3) : Polynomial ℚ) = p + q := by
    simp only [p, q]; ring
  rw [heq]
  have hp : p.natDegree = 6 ∧ p.leadingCoeff = 1 := by simp [p]
  have hq : q.natDegree < 6 := by
    have d4 : (C (5 * a) * X ^ 4).natDegree ≤ 4 := natDegree_C_mul_X_pow_le (5 * a) 4
    have d3 : (C (20 * b) * X ^ 3).natDegree ≤ 3 := natDegree_C_mul_X_pow_le (20 * b) 3
    have d2 : (C (5 * a ^ 2) * X ^ 2).natDegree ≤ 2 := natDegree_C_mul_X_pow_le (5 * a ^ 2) 2
    have d1 : (C (4 * a * b) * X).natDegree ≤ 1 := by
      simpa using natDegree_C_mul_X_pow_le (4 * a * b) 1
    have d0 : (C (8 * b ^ 2 + a ^ 3)).natDegree ≤ 0 := by rw [natDegree_C]
    have s1 : (C (5 * a) * X ^ 4 + C (20 * b) * X ^ 3).natDegree ≤ 4 :=
      le_trans (natDegree_add_le _ _) (max_le d4 (by omega))
    have s2 : (C (5 * a) * X ^ 4 + C (20 * b) * X ^ 3 - C (5 * a ^ 2) * X ^ 2).natDegree ≤ 4 :=
      le_trans (natDegree_sub_le _ _) (max_le s1 (by omega))
    have s3 : (C (5 * a) * X ^ 4 + C (20 * b) * X ^ 3 - C (5 * a ^ 2) * X ^ 2 - C (4 * a * b) * X).natDegree ≤ 4 :=
      le_trans (natDegree_sub_le _ _) (max_le s2 (by omega))
    have s4 : q.natDegree ≤ 4 :=
      le_trans (natDegree_sub_le _ _) (max_le s3 (by omega))
    omega
  have hinner := add_deg_lc_left hp (by norm_num) hq
  have hC2 : (C (2 : ℚ)).natDegree = 0 ∧ (C (2 : ℚ)).leadingCoeff = 2 := by simp
  have := deg_lc_mul hC2 hinner (by norm_num) (by norm_num)
  simpa using this

/-- Main division-polynomial degree & leading-coefficient theorem: for all `a, b : ℚ` and every
`n ≥ 1`, `fPoly a b n` has exact degree `expectedFDeg n` and exact leading coefficient `expectedFLC n`. -/
theorem fPoly_deg_lc (a b : ℚ) :
    ∀ n : ℕ, 1 ≤ n →
      (fPoly a b n).natDegree = expectedFDeg n ∧ (fPoly a b n).leadingCoeff = expectedFLC n := by
  intro n
  induction n using Nat.strong_induction_on with
  | ind n ih =>
    intro hn
    match n with
    | 0 => omega
    | 1 => simp [fPoly, expectedFDeg, expectedFLC]
    | 2 => simp [fPoly, expectedFDeg, expectedFLC]
    | 3 => simpa [expectedFDeg, expectedFLC] using fPoly_3_deg_lc a b
    | 4 => simpa [expectedFDeg, expectedFLC] using fPoly_4_deg_lc a b
    | k + 5 =>
      set N := k + 5
      set m := N / 2
      have hm1 : 1 ≤ m - 1 := by omega
      have hm0 : 1 ≤ m := by omega
      have hmp1 : 1 ≤ m + 1 := by omega
      have hmp2 : 1 ≤ m + 2 := by omega
      have ih_m := ih m (by omega) hm0
      have ih_mp1 := ih (m + 1) (by omega) hmp1
      have ih_mp2 := ih (m + 2) (by omega) hmp2
      have ih_mm1 := ih (m - 1) (by omega) hm1
      have hF2 : ((curveF a b) ^ 2).natDegree = 6 ∧ ((curveF a b) ^ 2).leadingCoeff = 16 := by
        have h := deg_lc_pow 2 (curveF_deg_lc a b) (by norm_num)
        exact ⟨by simpa using h.1, by rw [h.2]; norm_num⟩
      by_cases hodd : N % 2 = 1
      · -- Odd `N = 2m + 1`
        have hN : N = 2 * m + 1 := by omega
        by_cases hmev : m % 2 = 0
        · -- `m` even: `f_N = F^2 * f_{m+2} * f_m^3 - f_{m-1} * f_{m+1}^3`
          have hdef : fPoly a b N =
              (curveF a b) ^ 2 * fPoly a b (m + 2) * (fPoly a b m) ^ 3
                - fPoly a b (m - 1) * (fPoly a b (m + 1)) ^ 3 := by
            change fPoly a b (k + 5) = _
            rw [fPoly_add5]
            dsimp only
            rw [if_pos hodd, if_pos hmev]
          rw [hdef]
          have hfm3 := deg_lc_pow 3 ih_m (expectedFLC_ne_zero m hm0)
          have hfm1_3 := deg_lc_pow 3 ih_mp1 (expectedFLC_ne_zero (m + 1) hmp1)
          have ht1a := deg_lc_mul hF2 ih_mp2 (by norm_num) (expectedFLC_ne_zero (m + 2) hmp2)
          have ht1 := deg_lc_mul ht1a hfm3 (mul_ne_zero (by norm_num) (expectedFLC_ne_zero (m + 2) hmp2))
            (pow_ne_zero 3 (expectedFLC_ne_zero m hm0))
          have ht2 := deg_lc_mul ih_mm1 hfm1_3 (expectedFLC_ne_zero (m - 1) hm1)
            (pow_ne_zero 3 (expectedFLC_ne_zero (m + 1) hmp1))
          have hd1 : 6 + expectedFDeg (m + 2) + 3 * expectedFDeg m = expectedFDeg N := by
            set j := m / 2
            have hj1 : 1 ≤ j := by omega
            have hjp : 1 ≤ j + 1 := by omega
            rw [show m + 2 = 2 * (j + 1) by omega, show m = 2 * j by omega,
              show N = 2 * (2 * j) + 1 by omega,
              expectedFDeg_even (j + 1) hjp, expectedFDeg_even j hj1, expectedFDeg_odd]
            have h1 : 2 ≤ 2 * (j + 1) ^ 2 := Nat.mul_le_mul_left 2 (Nat.one_le_pow 2 (j + 1) hjp)
            have h2 : 2 ≤ 2 * j ^ 2 := Nat.mul_le_mul_left 2 (Nat.one_le_pow 2 j hj1)
            zify [h1, h2]; ring
          have hd2 : expectedFDeg (m - 1) + 3 * expectedFDeg (m + 1) = expectedFDeg N := by
            set j := m / 2
            have hj1 : 1 ≤ j := by omega
            rw [show m - 1 = 2 * j - 1 by omega, show m + 1 = 2 * j + 1 by omega,
              show N = 2 * (2 * j) + 1 by omega,
              expectedFDeg_odd_sub1 j hj1, expectedFDeg_odd j, expectedFDeg_odd]
            have h1 : 2 * j ≤ 2 * j ^ 2 := by
              rw [sq, ← mul_assoc]; exact Nat.le_mul_of_pos_right _ (by omega)
            zify [h1]; ring
          have hlc : 16 * expectedFLC (m + 2) * (expectedFLC m) ^ 3
              - expectedFLC (m - 1) * (expectedFLC (m + 1)) ^ 3 = expectedFLC N := by
            unfold expectedFLC
            have h1 : (m + 2) % 2 = 0 := by omega
            have h2 : (m - 1) % 2 = 1 := by omega
            have h3 : (m + 1) % 2 = 1 := by omega
            simp only [hmev, h1, h2, h3, hodd, ite_true, show (0 : ℕ) ≠ 1 by decide, ite_false]
            set j := m / 2
            have hm_eq : m = 2 * j := by omega
            have hN_eq : N = 4 * j + 1 := by omega
            have hd_m2 : (m + 2) / 2 = j + 1 := by omega
            have hmm1 : m - 1 = 2 * j - 1 := by omega
            have hmp1' : m + 1 = 2 * j + 1 := by omega
            rw [hd_m2, hN_eq, hmm1, hmp1']
            have hj1 : 1 ≤ 2 * j := by omega
            push_cast [hj1]
            ring
          have hne : 16 * expectedFLC (m + 2) * (expectedFLC m) ^ 3
              - expectedFLC (m - 1) * (expectedFLC (m + 1)) ^ 3 ≠ 0 := by
            rw [hlc]; exact expectedFLC_ne_zero N (by omega)
          have ht1c : ((curveF a b) ^ 2 * fPoly a b (m + 2) * (fPoly a b m) ^ 3).coeff (expectedFDeg N)
              = 16 * expectedFLC (m + 2) * (expectedFLC m) ^ 3 := by
            rw [← hd1, ← ht1.1]; exact ht1.2
          have ht2c : (fPoly a b (m - 1) * (fPoly a b (m + 1)) ^ 3).coeff (expectedFDeg N)
              = expectedFLC (m - 1) * (expectedFLC (m + 1)) ^ 3 := by
            rw [← hd2, ← ht2.1]; exact ht2.2
          have hres := sub_deg_lc' (le_of_eq (ht1.1.trans hd1)) (le_of_eq (ht2.1.trans hd2)) ht1c ht2c hne
          rw [hlc] at hres
          exact hres
        · -- `m` odd: `f_N = f_{m+2} * f_m^3 - F^2 * f_{m-1} * f_{m+1}^3`
          have hmodd : m % 2 = 1 := by omega
          have hdef : fPoly a b N =
              fPoly a b (m + 2) * (fPoly a b m) ^ 3
                - (curveF a b) ^ 2 * fPoly a b (m - 1) * (fPoly a b (m + 1)) ^ 3 := by
            change fPoly a b (k + 5) = _
            rw [fPoly_add5]
            dsimp only
            rw [if_pos hodd, if_neg hmev]
          rw [hdef]
          have hfm3 := deg_lc_pow 3 ih_m (expectedFLC_ne_zero m hm0)
          have hfm1_3 := deg_lc_pow 3 ih_mp1 (expectedFLC_ne_zero (m + 1) hmp1)
          have ht1 := deg_lc_mul ih_mp2 hfm3 (expectedFLC_ne_zero (m + 2) hmp2)
            (pow_ne_zero 3 (expectedFLC_ne_zero m hm0))
          have ht2a := deg_lc_mul hF2 ih_mm1 (by norm_num) (expectedFLC_ne_zero (m - 1) hm1)
          have ht2 := deg_lc_mul ht2a hfm1_3 (mul_ne_zero (by norm_num) (expectedFLC_ne_zero (m - 1) hm1))
            (pow_ne_zero 3 (expectedFLC_ne_zero (m + 1) hmp1))
          have hd1 : expectedFDeg (m + 2) + 3 * expectedFDeg m = expectedFDeg N := by
            set j := m / 2
            rw [show m + 2 = 2 * (j + 1) + 1 by omega, show m = 2 * j + 1 by omega,
              show N = 2 * (2 * j + 1) + 1 by omega,
              expectedFDeg_odd, expectedFDeg_odd, expectedFDeg_odd]
            ring
          have hd2 : 6 + expectedFDeg (m - 1) + 3 * expectedFDeg (m + 1) = expectedFDeg N := by
            set j := m / 2
            have hj1 : 1 ≤ j := by omega
            have hjp : 1 ≤ j + 1 := by omega
            rw [show m - 1 = 2 * j by omega, show m + 1 = 2 * (j + 1) by omega,
              show N = 2 * (2 * j + 1) + 1 by omega,
              expectedFDeg_even j hj1, expectedFDeg_even (j + 1) hjp, expectedFDeg_odd]
            have h1 : 2 ≤ 2 * j ^ 2 := Nat.mul_le_mul_left 2 (Nat.one_le_pow 2 j hj1)
            have h2 : 2 ≤ 2 * (j + 1) ^ 2 := Nat.mul_le_mul_left 2 (Nat.one_le_pow 2 (j + 1) hjp)
            zify [h1, h2]; ring
          have hlc : expectedFLC (m + 2) * (expectedFLC m) ^ 3
              - 16 * expectedFLC (m - 1) * (expectedFLC (m + 1)) ^ 3 = expectedFLC N := by
            unfold expectedFLC
            have h1 : (m + 2) % 2 = 1 := by omega
            have h2 : (m - 1) % 2 = 0 := by omega
            have h3 : (m + 1) % 2 = 0 := by omega
            simp only [hmodd, h1, h2, h3, hodd, ite_true, show (0 : ℕ) ≠ 1 by decide, ite_false]
            set j := m / 2
            have hm_eq : m = 2 * j + 1 := by omega
            have hN_eq : N = 4 * j + 3 := by omega
            have hd_mm1 : (m - 1) / 2 = j := by omega
            have hd_mp1 : (m + 1) / 2 = j + 1 := by omega
            rw [hd_mm1, hd_mp1, hN_eq, hm_eq]
            push_cast
            ring
          have hne : expectedFLC (m + 2) * (expectedFLC m) ^ 3
              - 16 * expectedFLC (m - 1) * (expectedFLC (m + 1)) ^ 3 ≠ 0 := by
            rw [hlc]; exact expectedFLC_ne_zero N (by omega)
          have ht1c : (fPoly a b (m + 2) * (fPoly a b m) ^ 3).coeff (expectedFDeg N)
              = expectedFLC (m + 2) * (expectedFLC m) ^ 3 := by
            rw [← hd1, ← ht1.1]; exact ht1.2
          have ht2c : ((curveF a b) ^ 2 * fPoly a b (m - 1) * (fPoly a b (m + 1)) ^ 3).coeff (expectedFDeg N)
              = 16 * expectedFLC (m - 1) * (expectedFLC (m + 1)) ^ 3 := by
            rw [← hd2, ← ht2.1]; exact ht2.2
          have hres := sub_deg_lc' (le_of_eq (ht1.1.trans hd1)) (le_of_eq (ht2.1.trans hd2)) ht1c ht2c hne
          rw [hlc] at hres
          exact hres
      · -- Even `N = 2m` (`m ≥ 3`)
        have hN : N = 2 * m := by omega
        have hm2 : 1 ≤ m - 2 := by omega
        have ih_mm2 := ih (m - 2) (by omega) hm2
        have hdef : fPoly a b N =
            fPoly a b m * (fPoly a b (m + 2) * (fPoly a b (m - 1)) ^ 2
              - fPoly a b (m - 2) * (fPoly a b (m + 1)) ^ 2) := by
          change fPoly a b (k + 5) = _
          rw [fPoly_add5]
          dsimp only
          rw [if_neg hodd]
        rw [hdef]
        have hsq1 := deg_lc_pow 2 ih_mm1 (expectedFLC_ne_zero (m - 1) hm1)
        have hsq2 := deg_lc_pow 2 ih_mp1 (expectedFLC_ne_zero (m + 1) hmp1)
        have ht1 := deg_lc_mul ih_mp2 hsq1 (expectedFLC_ne_zero (m + 2) hmp2)
          (pow_ne_zero 2 (expectedFLC_ne_zero (m - 1) hm1))
        have ht2 := deg_lc_mul ih_mm2 hsq2 (expectedFLC_ne_zero (m - 2) hm2)
          (pow_ne_zero 2 (expectedFLC_ne_zero (m + 1) hmp1))
        by_cases hmev : m % 2 = 0
        · -- `m = 2j` (`j ≥ 2`): inner diff has deg `6j^2` and lc `2`
          set j := m / 2
          have hm_eq : m = 2 * j := by omega
          have hj2 : 2 ≤ j := by omega
          have hd1 : expectedFDeg (m + 2) + 2 * expectedFDeg (m - 1) = 6 * j ^ 2 := by
            have hj1 : 1 ≤ j := by omega
            have hjp : 1 ≤ j + 1 := by omega
            rw [show m + 2 = 2 * (j + 1) by omega, show m - 1 = 2 * j - 1 by omega,
              expectedFDeg_even (j + 1) hjp, expectedFDeg_odd_sub1 j hj1]
            have h1 : 2 ≤ 2 * (j + 1) ^ 2 := Nat.mul_le_mul_left 2 (Nat.one_le_pow 2 (j + 1) hjp)
            have h2 : 2 * j ≤ 2 * j ^ 2 := by
              rw [sq, ← mul_assoc]; exact Nat.le_mul_of_pos_right _ (by omega)
            zify [h1, h2]; ring
          have hd2 : expectedFDeg (m - 2) + 2 * expectedFDeg (m + 1) = 6 * j ^ 2 := by
            have hjm : 1 ≤ j - 1 := by omega
            rw [show m - 2 = 2 * (j - 1) by omega, show m + 1 = 2 * j + 1 by omega,
              expectedFDeg_even (j - 1) hjm, expectedFDeg_odd j]
            have hj1 : 1 ≤ j := by omega
            have h1 : 2 ≤ 2 * (j - 1) ^ 2 := Nat.mul_le_mul_left 2 (Nat.one_le_pow 2 (j - 1) hjm)
            zify [hj1, h1]; ring
          have hlc_in : expectedFLC (m + 2) * (expectedFLC (m - 1)) ^ 2
              - expectedFLC (m - 2) * (expectedFLC (m + 1)) ^ 2 = 2 := by
            unfold expectedFLC
            have h1 : (m + 2) % 2 = 0 := by omega
            have h2 : (m - 1) % 2 = 1 := by omega
            have h3 : (m - 2) % 2 = 0 := by omega
            have h4 : (m + 1) % 2 = 1 := by omega
            simp only [h1, h2, h3, h4, ite_true, show (0 : ℕ) ≠ 1 by decide, ite_false]
            have hd_p2 : (m + 2) / 2 = j + 1 := by omega
            have hd_m2 : (m - 2) / 2 = j - 1 := by omega
            have hmm1 : m - 1 = 2 * j - 1 := by omega
            have hmp1' : m + 1 = 2 * j + 1 := by omega
            rw [hd_p2, hd_m2, hmm1, hmp1']
            push_cast [show 1 ≤ j by omega, show 1 ≤ 2 * j by omega]
            ring
          have ht1c : (fPoly a b (m + 2) * (fPoly a b (m - 1)) ^ 2).coeff (6 * j ^ 2)
              = expectedFLC (m + 2) * (expectedFLC (m - 1)) ^ 2 := by
            rw [← hd1, ← ht1.1]; exact ht1.2
          have ht2c : (fPoly a b (m - 2) * (fPoly a b (m + 1)) ^ 2).coeff (6 * j ^ 2)
              = expectedFLC (m - 2) * (expectedFLC (m + 1)) ^ 2 := by
            rw [← hd2, ← ht2.1]; exact ht2.2
          have hdiff := sub_deg_lc' (le_of_eq (ht1.1.trans hd1)) (le_of_eq (ht2.1.trans hd2))
            ht1c ht2c (by rw [hlc_in]; norm_num)
          rw [hlc_in] at hdiff
          have hprod := deg_lc_mul ih_m hdiff (expectedFLC_ne_zero m hm0) (by norm_num)
          refine ⟨?_, ?_⟩
          · rw [hprod.1]
            have hj1 : 1 ≤ j := by omega
            have h2j : 1 ≤ 2 * j := by omega
            rw [show m = 2 * j by omega, show N = 2 * (2 * j) by omega,
              expectedFDeg_even j hj1, expectedFDeg_even (2 * j) h2j]
            have h1 : 2 ≤ 2 * j ^ 2 := Nat.mul_le_mul_left 2 (Nat.one_le_pow 2 j hj1)
            have h2 : 2 ≤ 2 * (2 * j) ^ 2 := Nat.mul_le_mul_left 2 (Nat.one_le_pow 2 (2 * j) h2j)
            zify [h1, h2]; ring
          · rw [hprod.2]; unfold expectedFLC
            simp only [hmev, hodd, show (0 : ℕ) ≠ 1 by decide, ite_false]
            have hd_N : N / 2 = 2 * j := by omega
            rw [hd_N]; push_cast; ring
        · -- `m = 2j + 1` (`j ≥ 1`): inner diff has deg `6j^2 + 6j` and lc `1`
          have hmodd : m % 2 = 1 := by omega
          set j := m / 2
          have hm_eq : m = 2 * j + 1 := by omega
          have hj1 : 1 ≤ j := by omega
          have hd1 : expectedFDeg (m + 2) + 2 * expectedFDeg (m - 1) = 6 * j ^ 2 + 6 * j := by
            rw [show m + 2 = 2 * (j + 1) + 1 by omega, show m - 1 = 2 * j by omega,
              expectedFDeg_odd, expectedFDeg_even j hj1]
            have h1 : 2 ≤ 2 * j ^ 2 := Nat.mul_le_mul_left 2 (Nat.one_le_pow 2 j hj1)
            zify [h1]; ring
          have hd2 : expectedFDeg (m - 2) + 2 * expectedFDeg (m + 1) = 6 * j ^ 2 + 6 * j := by
            have hjp : 1 ≤ j + 1 := by omega
            rw [show m - 2 = 2 * j - 1 by omega, show m + 1 = 2 * (j + 1) by omega,
              expectedFDeg_odd_sub1 j hj1, expectedFDeg_even (j + 1) hjp]
            have h1 : 2 * j ≤ 2 * j ^ 2 := by
              rw [sq, ← mul_assoc]; exact Nat.le_mul_of_pos_right _ (by omega)
            have h2 : 2 ≤ 2 * (j + 1) ^ 2 := Nat.mul_le_mul_left 2 (Nat.one_le_pow 2 (j + 1) hjp)
            zify [h1, h2]; ring
          have hlc_in : expectedFLC (m + 2) * (expectedFLC (m - 1)) ^ 2
              - expectedFLC (m - 2) * (expectedFLC (m + 1)) ^ 2 = 1 := by
            unfold expectedFLC
            have h1 : (m + 2) % 2 = 1 := by omega
            have h2 : (m - 1) % 2 = 0 := by omega
            have h3 : (m - 2) % 2 = 1 := by omega
            have h4 : (m + 1) % 2 = 0 := by omega
            simp only [h1, h2, h3, h4, ite_true, show (0 : ℕ) ≠ 1 by decide, ite_false]
            have hd_m1 : (m - 1) / 2 = j := by omega
            have hd_p1 : (m + 1) / 2 = j + 1 := by omega
            have hmm2 : m - 2 = 2 * j - 1 := by omega
            rw [hd_m1, hd_p1, hmm2, hm_eq]
            push_cast [show 1 ≤ 2 * j by omega]
            ring
          have ht1c : (fPoly a b (m + 2) * (fPoly a b (m - 1)) ^ 2).coeff (6 * j ^ 2 + 6 * j)
              = expectedFLC (m + 2) * (expectedFLC (m - 1)) ^ 2 := by
            rw [← hd1, ← ht1.1]; exact ht1.2
          have ht2c : (fPoly a b (m - 2) * (fPoly a b (m + 1)) ^ 2).coeff (6 * j ^ 2 + 6 * j)
              = expectedFLC (m - 2) * (expectedFLC (m + 1)) ^ 2 := by
            rw [← hd2, ← ht2.1]; exact ht2.2
          have hdiff := sub_deg_lc' (le_of_eq (ht1.1.trans hd1)) (le_of_eq (ht2.1.trans hd2))
            ht1c ht2c (by rw [hlc_in]; norm_num)
          rw [hlc_in] at hdiff
          have hprod := deg_lc_mul ih_m hdiff (expectedFLC_ne_zero m hm0) (by norm_num)
          refine ⟨?_, ?_⟩
          · rw [hprod.1]
            have h2j1 : 1 ≤ 2 * j + 1 := by omega
            rw [show m = 2 * j + 1 by omega, show N = 2 * (2 * j + 1) by omega,
              expectedFDeg_odd, expectedFDeg_even (2 * j + 1) h2j1]
            have h1 : 2 ≤ 2 * (2 * j + 1) ^ 2 := Nat.mul_le_mul_left 2 (Nat.one_le_pow 2 (2 * j + 1) h2j1)
            zify [h1]; ring
          · rw [hprod.2]; unfold expectedFLC
            simp only [hmodd, hodd, ite_true, ite_false]
            have hd_N : N / 2 = m := by omega
            rw [hd_N]; ring

/-- Closed-form degree of odd division polynomials: `deg_x(ψ_{2k+1}) = 2k(k+1)`. -/
theorem deg_psi_odd (a b : ℚ) (k : ℕ) :
    (fPoly a b (2 * k + 1)).natDegree = 2 * k * (k + 1) := by
  rw [(fPoly_deg_lc a b (2 * k + 1) (by omega)).1, expectedFDeg_odd]; ring

/-- Closed-form degree of reduced even division polynomials: `deg_x(ψ_{2k}/(2y)) = 2k^2 - 2` (`k ≥ 1`). -/
theorem deg_psi_even (a b : ℚ) (k : ℕ) (hk : 1 ≤ k) :
    (fPoly a b (2 * k)).natDegree = 2 * k ^ 2 - 2 := by
  rw [(fPoly_deg_lc a b (2 * k) (by omega)).1, expectedFDeg_even k hk]

/-- Univariate polynomial `ψ_n(x)^2 ∈ ℚ[X]`: `f_n^2` for odd `n` and `F(X) * f_n^2` for even `n`. -/
noncomputable def psiSqPoly (a b : ℚ) (n : ℕ) : Polynomial ℚ :=
  if n % 2 = 1 then (fPoly a b n) ^ 2 else curveF a b * (fPoly a b n) ^ 2

/-- Univariate product `ψ_{n-1}(x) * ψ_{n+1}(x) ∈ ℚ[X]`: `F(X) * f_{n-1} * f_{n+1}` for odd `n`
and `f_{n-1} * f_{n+1}` for even `n`. -/
noncomputable def psiAdjProd (a b : ℚ) (n : ℕ) : Polynomial ℚ :=
  if n % 2 = 1 then curveF a b * fPoly a b (n - 1) * fPoly a b (n + 1)
  else fPoly a b (n - 1) * fPoly a b (n + 1)

/-- Numerator `φ_n(x) = x * ψ_n(x)^2 - ψ_{n-1}(x) * ψ_{n+1}(x)` in `x([n]P) = φ_n(x)/ψ_n(x)^2`. -/
noncomputable def phiPoly (a b : ℚ) (n : ℕ) : Polynomial ℚ :=
  X * psiSqPoly a b n - psiAdjProd a b n

/-- Direct target-elimination polynomial `E_n(x; x_Q) = φ_n(x) - x_Q * ψ_n(x)^2`. -/
noncomputable def elimPoly (a b xQ : ℚ) (n : ℕ) : Polynomial ℚ :=
  phiPoly a b n - C xQ * psiSqPoly a b n

/-- Exact degree and leading coefficient of `ψ_n(x)^2`: `natDegree = n^2 - 1` and `leadingCoeff = n^2`. -/
theorem psiSqPoly_deg_lc (a b : ℚ) (n : ℕ) (hn : 1 ≤ n) :
    (psiSqPoly a b n).natDegree = n ^ 2 - 1 ∧ (psiSqPoly a b n).leadingCoeff = (n : ℚ) ^ 2 := by
  have hf := fPoly_deg_lc a b n hn
  have hsq := deg_lc_pow 2 hf (expectedFLC_ne_zero n hn)
  unfold psiSqPoly
  split_ifs with hodd
  · refine ⟨?_, ?_⟩
    · rw [hsq.1]
      set k := n / 2; have hn_eq : n = 2 * k + 1 := by omega
      rw [hn_eq, expectedFDeg_odd]
      zify [show 1 ≤ (2 * k + 1) ^ 2 by nlinarith]; ring
    · rw [hsq.2]; unfold expectedFLC; simp only [hodd, ite_true]
  · have hm := deg_lc_mul (curveF_deg_lc a b) hsq (by norm_num)
      (pow_ne_zero 2 (expectedFLC_ne_zero n hn))
    refine ⟨?_, ?_⟩
    · rw [hm.1]
      set k := n / 2
      have hn_eq : n = 2 * k := by omega
      have hk1 : 1 ≤ k := by omega
      rw [hn_eq, expectedFDeg_even k hk1]
      zify [show 2 ≤ 2 * k ^ 2 by nlinarith, show 1 ≤ (2 * k) ^ 2 by nlinarith]; ring
    · rw [hm.2]; unfold expectedFLC; simp only [hodd, ite_false]
      set k := n / 2; have hn_eq : n = 2 * k := by omega
      rw [hn_eq]; push_cast; ring

/-- Exact degree and leading coefficient of `φ_n(x)`: `natDegree = n^2` and `leadingCoeff = 1`. -/
theorem phiPoly_deg_lc (a b : ℚ) (n : ℕ) (hn : 1 ≤ n) :
    (phiPoly a b n).natDegree = n ^ 2 ∧ (phiPoly a b n).leadingCoeff = 1 := by
  have hpsi := psiSqPoly_deg_lc a b n hn
  have hX : (X : Polynomial ℚ).natDegree = 1 ∧ (X : Polynomial ℚ).leadingCoeff = 1 := by simp
  have hXpsi := deg_lc_mul hX hpsi (by norm_num) (pow_ne_zero 2 (by exact_mod_cast (by omega : n ≠ 0)))
  have hXdeg : (X * psiSqPoly a b n).natDegree = n ^ 2 := by
    rw [hXpsi.1]; have : 1 ≤ n ^ 2 := Nat.one_le_pow 2 n hn; omega
  have hXlc : (X * psiSqPoly a b n).leadingCoeff = (n : ℚ) ^ 2 := by
    rw [hXpsi.2]; ring
  by_cases hn1 : n = 1
  · subst hn1
    unfold phiPoly psiAdjProd
    simp only [Nat.sub_self, show (1 : ℕ) % 2 = 1 by decide, ite_true, fPoly, mul_zero, zero_mul, sub_zero]
    exact ⟨hXdeg, by simpa using hXlc⟩
  · have hn2 : 2 ≤ n := by omega
    have hfm := fPoly_deg_lc a b (n - 1) (by omega)
    have hfp := fPoly_deg_lc a b (n + 1) (by omega)
    have hadj : (psiAdjProd a b n).natDegree = n ^ 2 ∧
        (psiAdjProd a b n).leadingCoeff = (n : ℚ) ^ 2 - 1 := by
      unfold psiAdjProd
      split_ifs with hodd
      · have h1 := deg_lc_mul (curveF_deg_lc a b) hfm (by norm_num) (expectedFLC_ne_zero (n - 1) (by omega))
        have h2 := deg_lc_mul h1 hfp (mul_ne_zero (by norm_num) (expectedFLC_ne_zero (n - 1) (by omega)))
          (expectedFLC_ne_zero (n + 1) (by omega))
        refine ⟨?_, ?_⟩
        · rw [h2.1]
          set k := n / 2; have hk1 : 1 ≤ k := by omega
          rw [show n - 1 = 2 * k by omega, show n + 1 = 2 * (k + 1) by omega,
            show n = 2 * k + 1 by omega,
            expectedFDeg_even k hk1, expectedFDeg_even (k + 1) (by omega)]
          zify [show 2 ≤ 2 * k ^ 2 by nlinarith, show 2 ≤ 2 * (k + 1) ^ 2 by nlinarith]; ring
        · rw [h2.2]; unfold expectedFLC
          have he1 : (n - 1) % 2 = 0 := by omega
          have he2 : (n + 1) % 2 = 0 := by omega
          simp only [he1, he2, show (0 : ℕ) ≠ 1 by decide, ite_false]
          set k := n / 2; have hne : n = 2 * k + 1 := by omega
          have hd1 : (n - 1) / 2 = k := by omega
          have hd2 : (n + 1) / 2 = k + 1 := by omega
          rw [hd1, hd2, hne]; push_cast; ring
      · have h2 := deg_lc_mul hfm hfp (expectedFLC_ne_zero (n - 1) (by omega))
          (expectedFLC_ne_zero (n + 1) (by omega))
        refine ⟨?_, ?_⟩
        · rw [h2.1]
          set k := n / 2; have hk1 : 1 ≤ k := by omega
          rw [show n - 1 = 2 * k - 1 by omega, show n + 1 = 2 * k + 1 by omega,
            show n = 2 * k by omega,
            expectedFDeg_odd_sub1 k hk1, expectedFDeg_odd k]
          zify [show 2 * k ≤ 2 * k ^ 2 by nlinarith]; ring
        · rw [h2.2]; unfold expectedFLC
          have ho1 : (n - 1) % 2 = 1 := by omega
          have ho2 : (n + 1) % 2 = 1 := by omega
          simp only [ho1, ho2, ite_true]
          push_cast [show 1 ≤ n by omega]; ring
    have hc1 : (X * psiSqPoly a b n).coeff (n ^ 2) = (n : ℚ) ^ 2 := by
      rw [← hXdeg]; exact hXlc
    have hc2 : (psiAdjProd a b n).coeff (n ^ 2) = (n : ℚ) ^ 2 - 1 := by
      rw [← hadj.1]; exact hadj.2
    have hres := sub_deg_lc' (le_of_eq hXdeg) (le_of_eq hadj.1) hc1 hc2 (by norm_num)
    simpa [phiPoly] using hres

/-- Target-elimination degree barrier: for EVERY curve `(a, b)`, EVERY target x-coordinate `xQ`,
and EVERY `n ≥ 1`, `φ_n(x) - x_Q * ψ_n(x)^2` has exact degree `n^2` (no leading cancellation). -/
theorem elimPoly_deg_lc (a b xQ : ℚ) (n : ℕ) (hn : 1 ≤ n) :
    (elimPoly a b xQ n).natDegree = n ^ 2 ∧ (elimPoly a b xQ n).leadingCoeff = 1 := by
  have hphi := phiPoly_deg_lc a b n hn
  have hpsi := psiSqPoly_deg_lc a b n hn
  have hlt : (C xQ * psiSqPoly a b n).natDegree < (phiPoly a b n).natDegree := by
    have hle : (C xQ * psiSqPoly a b n).natDegree ≤ (C xQ).natDegree + (psiSqPoly a b n).natDegree :=
      natDegree_mul_le
    simp only [natDegree_C, zero_add, hpsi.1] at hle
    have : 1 ≤ n ^ 2 := Nat.one_le_pow 2 n hn
    rw [hphi.1]; omega
  unfold elimPoly
  rw [sub_eq_add_neg]
  exact add_deg_lc_left hphi (by norm_num) (by rw [natDegree_neg]; simpa [hphi.1] using hlt)

/-! ## Section 2: Ward's Bilinear EDS Recurrence & Exact Quasi-Periodicity Over Any Field `K` -/

/-- A normalized Elliptic Divisibility Sequence over a field `K` with rank of apparition `r ≥ 5`. -/
structure WardEDS (K : Type*) [Field K] (r : ℕ) where
  W : ℕ → K
  hr : 5 ≤ r
  h0 : W 0 = 0
  h1 : W 1 = 1
  hward : ∀ m n : ℕ, n ≤ m →
    W (m + n) * W (m - n) = W (m + 1) * W (m - 1) * (W n) ^ 2 - W (n + 1) * W (n - 1) * (W m) ^ 2
  hr0 : W r = 0
  hnz : ∀ k : ℕ, 1 ≤ k → k < r → W k ≠ 0
  hr1 : W (r + 1) ≠ 0

namespace WardEDS

variable {K : Type*} [Field K] {r : ℕ} (E : WardEDS K r)

/-- Mirror identity `(*)` at `m = r`: `W(r+k) * W(r-k) = W(r+1) * W(r-1) * W(k)^2`. -/
lemma ward_at_r (k : ℕ) (hk : k ≤ r) :
    E.W (r + k) * E.W (r - k) = E.W (r + 1) * E.W (r - 1) * (E.W k) ^ 2 := by
  have h := E.hward r k hk
  rw [E.hr0] at h
  simpa using h

/-- Shifted identity `(**)` at `m = r + 1`: `W(r+1+k) * W(r+1-k) = - W(k+1) * W(k-1) * W(r+1)^2`. -/
lemma ward_at_rp1 (k : ℕ) (hk : k ≤ r + 1) :
    E.W (r + 1 + k) * E.W (r + 1 - k) = -(E.W (k + 1) * E.W (k - 1) * (E.W (r + 1)) ^ 2) := by
  have h := E.hward (r + 1) k hk
  have hsub : r + 1 - 1 = r := by omega
  rw [hsub, E.hr0] at h
  simpa using h

/-- Shifted identity `(***)` at `m = r - 1`: `W(r-1+k) * W(r-1-k) = - W(k+1) * W(k-1) * W(r-1)^2`. -/
lemma ward_at_rm1 (k : ℕ) (hk : k ≤ r - 1) :
    E.W (r - 1 + k) * E.W (r - 1 - k) = -(E.W (k + 1) * E.W (k - 1) * (E.W (r - 1)) ^ 2) := by
  have h := E.hward (r - 1) k hk
  have hadd : r - 1 + 1 = r := by have := E.hr; omega
  rw [hadd, E.hr0] at h
  simpa using h

lemma W_rm1_ne : E.W (r - 1) ≠ 0 := E.hnz (r - 1) (by have := E.hr; omega) (by have := E.hr; omega)
lemma W_rm2_ne : E.W (r - 2) ≠ 0 := E.hnz (r - 2) (by have := E.hr; omega) (by have := E.hr; omega)
lemma W_2_ne : E.W 2 ≠ 0 := E.hnz 2 (by omega) (by have := E.hr; omega)
lemma W_3_ne : E.W 3 ≠ 0 := E.hnz 3 (by omega) (by have := E.hr; omega)

lemma W_rp2_ne : E.W (r + 2) ≠ 0 := by
  have h := E.ward_at_r 2 (by have := E.hr; omega)
  intro h0
  rw [h0, zero_mul] at h
  have hne : E.W (r + 1) * E.W (r - 1) * (E.W 2) ^ 2 ≠ 0 :=
    mul_ne_zero (mul_ne_zero E.hr1 E.W_rm1_ne) (pow_ne_zero 2 E.W_2_ne)
  exact hne h.symm

/-- Quasi-periodicity multiplier `α = W(r+2) / (W 2 * W(r+1))` (depends only on `(W 2, W(r+1), W(r+2))`). -/
def alpha : K := E.W (r + 2) / (E.W 2 * E.W (r + 1))

/-- Quasi-periodicity leading constant `c = W(r+1) / α`. -/
def constC : K := E.W (r + 1) / E.alpha

lemma alpha_ne : E.alpha ≠ 0 :=
  div_ne_zero E.W_rp2_ne (mul_ne_zero E.W_2_ne E.hr1)

lemma constC_ne : E.constC ≠ 0 :=
  div_ne_zero E.hr1 E.alpha_ne

lemma alpha_eq_rm : E.alpha = E.W (r - 1) * E.W 2 / E.W (r - 2) := by
  unfold alpha
  have h := E.ward_at_r 2 (by have := E.hr; omega)
  have h1 : E.W 2 * E.W (r + 1) ≠ 0 := mul_ne_zero E.W_2_ne E.hr1
  have h2 : E.W (r - 2) ≠ 0 := E.W_rm2_ne
  rw [div_eq_div_iff h1 h2]
  linear_combination h

/-- Key 4-line identity from `(r-2, 2)` and `(r-1, 2)`: `W(r-2)^2 * W(r+1) = - W(2)^2 * W(r-1)^3`. -/
lemma key_cube_identity :
    (E.W (r - 2)) ^ 2 * E.W (r + 1) = -((E.W 2) ^ 2 * (E.W (r - 1)) ^ 3) := by
  have hr := E.hr
  have hA := E.hward (r - 2) 2 (by omega)
  have hA1 : r - 2 + 2 = r := by omega
  have hA2 : r - 2 + 1 = r - 1 := by omega
  have hA3 : r - 2 - 1 = r - 3 := by omega
  rw [hA1, hA2, hA3, E.hr0, zero_mul, show (2 : ℕ) + 1 = 3 by rfl, show (2 : ℕ) - 1 = 1 by rfl,
    E.h1, mul_one] at hA
  -- hA : 0 = W(r-1) * W(r-3) * W(2)^2 - W(3) * W(r-2)^2
  have hB := E.ward_at_rm1 2 (by omega)
  have hB1 : r - 1 + 2 = r + 1 := by omega
  have hB2 : r - 1 - 2 = r - 3 := by omega
  rw [hB1, hB2, show (2 : ℕ) + 1 = 3 by rfl, show (2 : ℕ) - 1 = 1 by rfl, E.h1, mul_one] at hB
  -- hB : W(r+1) * W(r-3) = -(W(3) * W(r-1)^2)
  have hmul : E.W 3 * ((E.W (r - 2)) ^ 2 * E.W (r + 1)) =
      E.W 3 * (-((E.W 2) ^ 2 * (E.W (r - 1)) ^ 3)) := by
    linear_combination E.W (r + 1) * hA + E.W (r - 1) * (E.W 2) ^ 2 * hB
  exact mul_left_cancel₀ E.W_3_ne hmul

/-- `α^2 = - W(r+1) / W(r-1)`. -/
lemma alpha_sq : E.alpha ^ 2 = -(E.W (r + 1) / E.W (r - 1)) := by
  rw [E.alpha_eq_rm, div_pow, eq_neg_iff_add_eq_zero]
  have h1 : (E.W (r - 2)) ^ 2 ≠ 0 := pow_ne_zero 2 E.W_rm2_ne
  have h2 : E.W (r - 1) ≠ 0 := E.W_rm1_ne
  rw [div_add_div _ _ h1 h2, div_eq_zero_iff]
  left
  have hk := E.key_cube_identity
  linear_combination hk

lemma W_rp1_eq : E.W (r + 1) = E.constC * E.alpha := by
  unfold constC
  rw [div_mul_cancel₀ _ E.alpha_ne]

lemma W_rm1_eq : E.W (r - 1) = -E.constC * E.alpha⁻¹ := by
  have hsq := E.alpha_sq
  have h1 := E.W_rp1_eq
  have hα := E.alpha_ne
  have hrm1 := E.W_rm1_ne
  have hmul : E.alpha ^ 2 * E.W (r - 1) = -E.W (r + 1) := by
    rw [hsq, neg_mul, div_mul_cancel₀ _ hrm1]
  rw [h1] at hmul
  apply mul_left_cancel₀ (pow_ne_zero 2 hα)
  calc E.alpha ^ 2 * E.W (r - 1) = -(E.constC * E.alpha) := hmul
    _ = E.alpha ^ 2 * (-E.constC * E.alpha⁻¹) := by field_simp [hα]

lemma W_rp1_mul_rm1 : E.W (r + 1) * E.W (r - 1) = -(E.constC ^ 2) := by
  rw [E.W_rp1_eq, E.W_rm1_eq]
  have hα := E.alpha_ne
  field_simp [hα]

/-- Step 1: exact forward and backward quasi-periodicity on the full fundamental period `0 ≤ k ≤ r`. -/
lemma quasi_periodic_le_r :
    ∀ k : ℕ, k ≤ r →
      E.W (r + k) = E.constC * E.alpha ^ k * E.W k ∧
      E.W (r - k) = -E.constC * (E.alpha⁻¹) ^ k * E.W k := by
  intro k
  induction k using Nat.strong_induction_on with
  | ind k ih =>
    intro hk
    match k with
    | 0 =>
      simp [E.h0, E.hr0]
    | 1 =>
      simp only [E.h1, mul_one, pow_one]
      exact ⟨E.W_rp1_eq, E.W_rm1_eq⟩
    | 2 =>
      have hfwd : E.W (r + 2) = E.constC * E.alpha ^ 2 * E.W 2 := by
        have hα : E.alpha * (E.W 2 * E.W (r + 1)) = E.W (r + 2) := by
          unfold alpha; exact div_mul_cancel₀ _ (mul_ne_zero E.W_2_ne E.hr1)
        rw [E.W_rp1_eq] at hα
        linear_combination -hα
      have hbwd : E.W (r - 2) = -E.constC * (E.alpha⁻¹) ^ 2 * E.W 2 := by
        have h := E.ward_at_r 2 hk
        rw [hfwd, E.W_rp1_mul_rm1] at h
        have hne : E.constC * E.alpha ^ 2 * E.W 2 ≠ 0 :=
          mul_ne_zero (mul_ne_zero E.constC_ne (pow_ne_zero 2 E.alpha_ne)) E.W_2_ne
        apply mul_left_cancel₀ hne
        rw [h]
        have hα := E.alpha_ne
        field_simp [hα]
      exact ⟨hfwd, hbwd⟩
    | j + 3 =>
      -- Use (**) at index `j + 2` (since `j + 2 ≤ r`), invoking IH at `j + 1`.
      have hjp1 : j + 1 ≤ r := by omega
      have ih_bwd := (ih (j + 1) (by omega) hjp1).2
      have hstep := E.ward_at_rp1 (j + 2) (by omega)
      have ha1 : r + 1 + (j + 2) = r + (j + 3) := by omega
      have ha2 : r + 1 - (j + 2) = r - (j + 1) := by omega
      have ha3 : j + 2 + 1 = j + 3 := by omega
      have ha4 : j + 2 - 1 = j + 1 := by omega
      rw [ha1, ha2, ha3, ha4, ih_bwd, E.W_rp1_eq] at hstep
      have hne_jp1 : E.W (j + 1) ≠ 0 := E.hnz (j + 1) (by omega) (by omega)
      have hfac_ne : -E.constC * (E.alpha⁻¹) ^ (j + 1) * E.W (j + 1) ≠ 0 :=
        mul_ne_zero (mul_ne_zero (neg_ne_zero.mpr E.constC_ne)
          (pow_ne_zero _ (inv_ne_zero E.alpha_ne))) hne_jp1
      have hfwd : E.W (r + (j + 3)) = E.constC * E.alpha ^ (j + 3) * E.W (j + 3) := by
        apply mul_right_cancel₀ hfac_ne
        rw [hstep]
        have hα := E.alpha_ne
        rw [inv_pow]
        field_simp [hα]
        ring
      have hbwd : E.W (r - (j + 3)) = -E.constC * (E.alpha⁻¹) ^ (j + 3) * E.W (j + 3) := by
        by_cases hkr : j + 3 = r
        · rw [hkr, Nat.sub_self, E.h0, E.hr0, mul_zero]
        · have hne_k : E.W (j + 3) ≠ 0 := E.hnz (j + 3) (by omega) (by omega)
          have h := E.ward_at_r (j + 3) hk
          rw [hfwd, E.W_rp1_mul_rm1] at h
          have hne : E.constC * E.alpha ^ (j + 3) * E.W (j + 3) ≠ 0 :=
            mul_ne_zero (mul_ne_zero E.constC_ne (pow_ne_zero _ E.alpha_ne)) hne_k
          apply mul_left_cancel₀ hne
          rw [h]
          have hα := E.alpha_ne
          rw [inv_pow]
          field_simp [hα]
      exact ⟨hfwd, hbwd⟩

/-- Two-line identity from `Q(1)` and `Q(r - 1)`: `c^2 = α^r`. -/
lemma constC_sq_eq_alpha_pow_r : E.constC ^ 2 = E.alpha ^ r := by
  have hr := E.hr
  have h1 := (E.quasi_periodic_le_r 1 (by omega)).2
  have h2 := (E.quasi_periodic_le_r (r - 1) (by omega)).2
  have hsub : r - (r - 1) = 1 := by omega
  rw [hsub, E.h1] at h2
  rw [E.h1, mul_one, pow_one] at h1
  rw [h1] at h2
  have hα := E.alpha_ne
  have hmul : E.constC ^ 2 * (E.alpha⁻¹) ^ r = 1 := by
    have hpow : (E.alpha⁻¹) ^ (r - 1) * E.alpha⁻¹ = (E.alpha⁻¹) ^ r := by
      rw [← pow_succ, show r - 1 + 1 = r by omega]
    calc E.constC ^ 2 * (E.alpha⁻¹) ^ r
        = (-E.constC * (E.alpha⁻¹) ^ (r - 1)) * (-E.constC * E.alpha⁻¹) := by
            rw [← hpow]; ring
      _ = 1 := h2.symm
  have hαr : E.alpha ^ r ≠ 0 := pow_ne_zero r hα
  calc E.constC ^ 2 = E.constC ^ 2 * (E.alpha⁻¹) ^ r * E.alpha ^ r := by
        rw [mul_assoc, ← mul_pow, inv_mul_cancel₀ hα, one_pow, mul_one]
    _ = 1 * E.alpha ^ r := by rw [hmul]
    _ = E.alpha ^ r := one_mul _

lemma W_rm1_sq : (E.W (r - 1)) ^ 2 = E.alpha ^ (r - 2) := by
  have hr := E.hr
  rw [E.W_rm1_eq, mul_pow, neg_sq, E.constC_sq_eq_alpha_pow_r]
  have hα := E.alpha_ne
  have hsplit : E.alpha ^ r = E.alpha ^ (r - 2) * E.alpha ^ 2 := by
    rw [← pow_add, show r - 2 + 2 = r by omega]
  rw [hsplit]
  field_simp [hα]

lemma W_rp1_sq : (E.W (r + 1)) ^ 2 = E.alpha ^ (r + 2) := by
  rw [E.W_rp1_eq, mul_pow, E.constC_sq_eq_alpha_pow_r, ← pow_add]

/-- Main Theorem (Ward Quasi-Periodicity for ALL `n : ℕ`):
for every `n : ℕ`, `W(n + r) = c * α^n * W(n)` and `W(n) = 0 ↔ r ∣ n`. -/
theorem quasi_periodic_and_zero_iff :
    ∀ n : ℕ, E.W (n + r) = E.constC * E.alpha ^ n * E.W n ∧ (E.W n = 0 ↔ r ∣ n) := by
  intro n
  induction n using Nat.strong_induction_on with
  | ind n ih =>
    have hr := E.hr
    -- First establish `W n = 0 ↔ r ∣ n`.
    have hzero : E.W n = 0 ↔ r ∣ n := by
      by_cases hlt : n < r
      · by_cases hn0 : n = 0
        · subst hn0; simp [E.h0]
        · have hne := E.hnz n (by omega) hlt
          have hndvd : ¬ (r ∣ n) := Nat.not_dvd_of_pos_of_lt (by omega) hlt
          simp [hne, hndvd]
      · have hsub : n - r < n := by omega
        have ih_sub := ih (n - r) hsub
        have hadd : (n - r) + r = n := by omega
        rw [← hadd, ih_sub.1]
        have hca : E.constC * E.alpha ^ (n - r) ≠ 0 :=
          mul_ne_zero E.constC_ne (pow_ne_zero _ E.alpha_ne)
        rw [mul_eq_zero, or_iff_right_iff_imp.mpr (fun h => absurd h hca), ih_sub.2]
        exact (Nat.dvd_add_self_right (m := r) (n := n - r)).symm
    refine ⟨?_, hzero⟩
    by_cases hle : n ≤ r
    · rw [add_comm]
      exact (E.quasi_periodic_le_r n hle).1
    · -- `n ≥ r + 1`: use Ward at `(n + 1, r - 1)` when `¬ r ∣ (n + 2 - r)`,
      -- else Ward at `(n - 1, r + 1)` when `r ∣ (n + 2 - r)` (forces `n ≥ r + 2` and `¬ r ∣ (n - 2 - r)`).
      by_cases hdvd : r ∣ (n + 2 - r)
      · -- Since `r ≥ 5` and `r ∣ (n + 2 - r)` with `n ≥ r + 1`, we have `n + 2 - r ≥ r`, so `n ≥ 2r - 2 ≥ r + 3`.
        have hge2 : r ≤ n + 2 - r := Nat.le_of_dvd (by omega) hdvd
        have hn_big : r + 2 ≤ n := by omega
        have hndvd2 : ¬ (r ∣ (n - 2 - r)) := by
          intro h2
          have h4 : r ∣ ((n + 2 - r) - (n - 2 - r)) := Nat.dvd_sub h2 hdvd |> fun _ => Nat.dvd_sub hdvd h2
          have hdiff : (n + 2 - r) - (n - 2 - r) = 4 := by omega
          rw [hdiff] at h4
          have := Nat.le_of_dvd (by omega) h4
          omega
        have ih_k := ih (n - 2 - r) (by omega)
        have hWk_ne : E.W (n - 2 - r) ≠ 0 := fun h => hndvd2 (ih_k.2.mp h)
        have hward_step := E.hward (n - 1) (r + 1) (by omega)
        have s1 : n - 1 + (r + 1) = n + r := by omega
        have s2 : n - 1 - (r + 1) = n - 2 - r := by omega
        have s3 : n - 1 + 1 = n := by omega
        have s4 : n - 1 - 1 = (n - 2 - r) + r := by omega
        have s5 : r + 1 - 1 = r := by omega
        rw [s1, s2, s3, s4, s5, E.hr0, mul_zero, zero_mul, sub_zero, ih_k.1, E.W_rp1_sq] at hward_step
        apply mul_right_cancel₀ hWk_ne
        rw [hward_step]
        have hpow : E.alpha ^ (n - 2 - r) * E.alpha ^ (r + 2) = E.alpha ^ n := by
          rw [← pow_add, show n - 2 - r + (r + 2) = n by omega]
        calc E.W n * (E.constC * E.alpha ^ (n - 2 - r) * E.W (n - 2 - r)) * E.alpha ^ (r + 2)
            = E.constC * (E.alpha ^ (n - 2 - r) * E.alpha ^ (r + 2)) * E.W n * E.W (n - 2 - r) := by ring
          _ = E.constC * E.alpha ^ n * E.W n * E.W (n - 2 - r) := by rw [hpow]
      · -- Primary branch: `¬ r ∣ (n + 2 - r)`, use Ward at `(n + 1, r - 1)`.
        have ih_k := ih (n + 2 - r) (by omega)
        have hWk_ne : E.W (n + 2 - r) ≠ 0 := fun h => hdvd (ih_k.2.mp h)
        have hward_step := E.hward (n + 1) (r - 1) (by omega)
        have s1 : n + 1 + (r - 1) = n + r := by omega
        have s2 : n + 1 - (r - 1) = n + 2 - r := by omega
        have s3 : n + 1 + 1 = (n + 2 - r) + r := by omega
        have s4 : n + 1 - 1 = n := by omega
        have s5 : r - 1 + 1 = r := by omega
        rw [s1, s2, s3, s4, s5, E.hr0, zero_mul, zero_mul, sub_zero, ih_k.1, E.W_rm1_sq] at hward_step
        rw [Nat.add_sub_cancel] at hward_step
        apply mul_right_cancel₀ hWk_ne
        rw [hward_step]
        have hpow : E.alpha ^ (n + 2 - r) * E.alpha ^ (r - 2) = E.alpha ^ n := by
          rw [← pow_add, show n + 2 - r + (r - 2) = n by omega]
        calc E.constC * E.alpha ^ (n + 2 - r) * E.W (n + 2 - r) * E.W n * E.alpha ^ (r - 2)
            = E.constC * (E.alpha ^ (n + 2 - r) * E.alpha ^ (r - 2)) * E.W n * E.W (n + 2 - r) := by ring
          _ = E.constC * E.alpha ^ n * E.W n * E.W (n + 2 - r) := by rw [hpow]

/-- Exact quasi-periodicity `W(n + r) = c * α^n * W(n)` for every `n : ℕ`. -/
theorem ward_quasi_periodic (n : ℕ) :
    E.W (n + r) = E.constC * E.alpha ^ n * E.W n :=
  (E.quasi_periodic_and_zero_iff n).1

/-- Exact zero-set characterization: `W(n) = 0 ↔ r ∣ n`. -/
theorem ward_zero_iff_dvd (n : ℕ) : E.W n = 0 ↔ r ∣ n :=
  (E.quasi_periodic_and_zero_iff n).2

/-- Iterated `q`-period shift formula: `W(n + q * r) = c^q * α^(q * n + r * (q * (q - 1) / 2)) * W(n)`. -/
theorem ward_shift_mul (q n : ℕ) :
    E.W (n + q * r) = E.constC ^ q * E.alpha ^ (q * n + r * (q * (q - 1) / 2)) * E.W n := by
  induction q with
  | zero => simp
  | succ q ih =>
    have hadd : n + (q + 1) * r = (n + q * r) + r := by ring
    rw [hadd, E.ward_quasi_periodic, ih]
    have htri : (q + 1) * q / 2 = q * (q - 1) / 2 + q := by
      cases q with
      | zero => simp
      | succ m =>
        have h1 : (m + 2) * (m + 1) = (m + 1) * m + 2 * (m + 1) := by ring
        rw [show m + 1 + 1 = m + 2 by omega, show m + 1 - 1 = m by omega, h1]
        omega
    have hexp : (q + 1) * n + r * ((q + 1) * (q + 1 - 1) / 2) =
        (n + q * r) + (q * n + r * (q * (q - 1) / 2)) := by
      rw [show q + 1 - 1 = q by omega, htri]
      ring
    rw [hexp, pow_add, pow_succ]
    ring

end WardEDS

/-! ## Section 3: Algebraic Degree and Meet-in-the-Middle Cost Barriers -/

/-- Direct division-polynomial elimination at scalar `n` has exact degree `n^2 ≥ n`. -/
theorem direct_elim_quadratic_barrier (a b xQ : ℚ) (n : ℕ) (hn : 1 ≤ n) :
    (elimPoly a b xQ n).natDegree = n ^ 2 ∧ n ≤ (elimPoly a b xQ n).natDegree := by
  have h := (elimPoly_deg_lc a b xQ n hn).1
  exact ⟨h, by rw [h]; nlinarith⟩

/-- Any meet-in-the-middle EDS-BSGS split covering `r` scalars (`r ≤ m * k`) requires total
baby + giant steps `m + k` satisfying `4 * r ≤ (m + k)^2` (`m + k ≥ 2 * sqrt r`). -/
theorem mitm_eds_sqrt_barrier (r m k : ℕ) (hcov : r ≤ m * k) :
    4 * r ≤ (m + k) ^ 2 := by
  have hsq : 4 * (m * k) ≤ (m + k) ^ 2 := by
    zify
    nlinarith [sq_nonneg ((m : ℤ) - k)]
  omega

/-- Equivalent max-work form: `r ≤ m * k → r ≤ (max m k)^2`. -/
theorem mitm_eds_max_barrier (r m k : ℕ) (hcov : r ≤ m * k) :
    r ≤ (max m k) ^ 2 := by
  have h1 : m ≤ max m k := le_max_left m k
  have h2 : k ≤ max m k := le_max_right m k
  have hprod : m * k ≤ max m k * max m k := Nat.mul_le_mul h1 h2
  rw [sq]
  exact le_trans hcov hprod

end R23_EDS
