import Mathlib

/-!
# T-1163 (R16.1): Lean 4 Formalization of a = 0 u = x³ Division-Polynomial Sparsity,
# Eisenstein Norm Degree Collapse, and G₆ Elliptic-Net MITM Barrier on j = 0 CM Curves

This standalone Lean 4 file formalizes all three algebraic pillars of Reduction Branch R16
on j = 0 complex-multiplication elliptic curves `E : y² = x³ + b` (`a = 0`, `End(E) ≅ ℤ[ω]`):

1. **Exact `u = x³` Monomial Sparsity & Degree/Leading-Coefficient Growth (`a = 0`, `Polynomial ℚ`):**
   - Defines `Mod3Sparse p r`: every nonzero monomial `X^d` of `p` satisfies `d % 3 = r % 3`.
   - Proves closure under `0`, `C`, `C * X^k`, `+`, `-`, `*`, and `^`, plus the exact 3×
     compression bound `p.support.card ≤ p.natDegree / 3 + 1`.
   - Constructs the exact `a = 0` reduced division polynomials `fPoly0 b n`, `psiSqPoly0 b n`,
     and `phiPoly0 b n` in `ℚ[X]` and proves by strong induction:
     * `fPoly0_mod3Sparse`: `Mod3Sparse (fPoly0 b n) (expDeg n)` for all `n`,
     * `fPoly0_deg_lc`: exact `natDegree` (`2k(k+1)` for odd `2k+1`, `2k² - 2` for even `2k`)
       and exact `leadingCoeff` (`2k+1` resp. `k`),
     * `fPoly0_support_card_le`: `(fPoly0 b n).support.card ≤ expDeg n / 3 + 1`,
     * `psiSqPoly0_props`: `deg = n² - 1`, `lc = n²`, `Mod3Sparse ... (n² - 1)`,
       `support.card ≤ (n² - 1) / 3 + 1`,
     * `phiPoly0_props`: `deg = n²`, `lc = 1`, `Mod3Sparse ... (n²)`,
       `support.card ≤ n² / 3 + 1`.

2. **Eisenstein Norm `N(u + vω) = u² - uv + v²`, Lattice Counting Bound, and `Ω(r)` Direct Barrier:**
   - Proves `eisNorm_nonneg`, `eisNorm_eq_zero_iff`, `eisNorm_neg`, `eisNorm_mulOmega`, `eisNorm_mul`.
   - Constructs the exact finite ball `eisBall B : Finset (ℤ × ℤ)` capturing all `(u, v) ∈ ℤ²`
     with `eisNorm u v ≤ B` (`mem_eisBall`), and proves `(eisBall B).card ≤ 12 * B` for `B ≥ 1`.
   - Proves `direct_eisenstein_omega_r_barrier`: for any `r ≥ 25`, any `λ : ZMod r`, and any
     norm budget `B ≥ 1` with `24 * B ≤ r`, at least `r - 12 * B ≥ r / 2` scalars in `ZMod r`
     admit NO Eisenstein representation `u + vλ` of norm `≤ B`. Thus despite the CM degree
     collapse `Θ(r²) → Θ(r)`, direct Eisenstein elimination still requires `Ω(r)` degree.

3. **`G₆`-Quotient 2D Elliptic-Net MITM `Ω(√(r/6))` Barrier & Weighted Field-Op Invariance:**
   - Proves `g6_net_mitm_barrier` (`r ≤ 6*m*k → 2*r ≤ 3*(m + k)²`),
     `g6_weighted_mitm_barrier` (`r ≤ 6*m*k → 2*cb*cg*r ≤ 3*(cb*m + cg*k)²`), and
     `g6_memory_time_product` / `g6_balanced_memory_lb`.
-/

namespace R16_Eisenstein

open Polynomial

/-! ## Section 1: Exact Mod-3 Monomial Sparsity & `a = 0` Division Polynomials over `ℚ[X]` -/

/-- A polynomial `p ∈ ℚ[X]` is `Mod3Sparse r` if every nonzero monomial `X^d` satisfies `d ≡ r (mod 3)`. -/
def Mod3Sparse (p : Polynomial ℚ) (r : ℕ) : Prop :=
  ∀ d : ℕ, p.coeff d ≠ 0 → d % 3 = r % 3

theorem Mod3Sparse.zero (r : ℕ) : Mod3Sparse (0 : Polynomial ℚ) r := by
  intro d hd
  simp at hd

theorem Mod3Sparse.congr {p : Polynomial ℚ} {r₁ r₂ : ℕ}
    (hp : Mod3Sparse p r₁) (h : r₁ % 3 = r₂ % 3) : Mod3Sparse p r₂ := by
  intro d hd
  exact (hp d hd).trans h

theorem Mod3Sparse.const (c : ℚ) : Mod3Sparse (Polynomial.C c) 0 := by
  intro d hd
  cases d with
  | zero => rfl
  | succ k =>
    simp [coeff_C] at hd

theorem Mod3Sparse.C_mul_X_pow (c : ℚ) (k : ℕ) :
    Mod3Sparse (Polynomial.C c * X ^ k) k := by
  intro d hd
  rw [coeff_C_mul_X_pow] at hd
  by_cases hdk : d = k
  · subst hdk; rfl
  · simp [hdk] at hd

theorem Mod3Sparse.varX : Mod3Sparse (X : Polynomial ℚ) 1 := by
  have h : (X : Polynomial ℚ) = Polynomial.C 1 * X ^ 1 := by simp
  rw [h]
  exact Mod3Sparse.C_mul_X_pow 1 1

theorem Mod3Sparse.add {p q : Polynomial ℚ} {r : ℕ}
    (hp : Mod3Sparse p r) (hq : Mod3Sparse q r) : Mod3Sparse (p + q) r := by
  intro d hd
  rw [coeff_add] at hd
  by_cases hp0 : p.coeff d = 0
  · rw [hp0, zero_add] at hd
    exact hq d hd
  · exact hp d hp0

theorem Mod3Sparse.sub {p q : Polynomial ℚ} {r : ℕ}
    (hp : Mod3Sparse p r) (hq : Mod3Sparse q r) : Mod3Sparse (p - q) r := by
  intro d hd
  rw [coeff_sub] at hd
  by_cases hp0 : p.coeff d = 0
  · rw [hp0, zero_sub, neg_ne_zero] at hd
    exact hq d hd
  · exact hp d hp0

theorem Mod3Sparse.mul {p q : Polynomial ℚ} {r₁ r₂ : ℕ}
    (hp : Mod3Sparse p r₁) (hq : Mod3Sparse q r₂) : Mod3Sparse (p * q) (r₁ + r₂) := by
  intro d hd
  rw [coeff_mul] at hd
  obtain ⟨x, hx_mem, hx_ne⟩ := Finset.exists_ne_zero_of_sum_ne_zero hd
  have hsum : x.1 + x.2 = d := by simpa using hx_mem
  have hp_ne : p.coeff x.1 ≠ 0 := left_ne_zero_of_mul hx_ne
  have hq_ne : q.coeff x.2 ≠ 0 := right_ne_zero_of_mul hx_ne
  have h1 : x.1 % 3 = r₁ % 3 := hp x.1 hp_ne
  have h2 : x.2 % 3 = r₂ % 3 := hq x.2 hq_ne
  omega

theorem Mod3Sparse.pow {p : Polynomial ℚ} {r : ℕ}
    (hp : Mod3Sparse p r) (k : ℕ) : Mod3Sparse (p ^ k) (k * r) := by
  induction k with
  | zero =>
    have h1 : (p ^ 0 : Polynomial ℚ) = Polynomial.C 1 := by simp
    rw [h1, zero_mul]
    exact Mod3Sparse.const 1
  | succ m ih =>
    rw [pow_succ]
    have hmul := Mod3Sparse.mul ih hp
    refine hmul.congr ?_
    have : (m + 1) * r = m * r + r := by ring
    rw [this]

/-- Exact 3× monomial compression theorem: any `Mod3Sparse p r` polynomial has at most
    `p.natDegree / 3 + 1` nonzero monomials (compared to `p.natDegree + 1` for dense polynomials). -/
theorem Mod3Sparse.support_card_le {p : Polynomial ℚ} {r : ℕ} (hp : Mod3Sparse p r) :
    p.support.card ≤ p.natDegree / 3 + 1 := by
  have hsub : p.support ⊆ (Finset.range (p.natDegree / 3 + 1)).image (fun j => 3 * j + r % 3) := by
    intro d hd
    have hcoeff : p.coeff d ≠ 0 := mem_support_iff.mp hd
    have hdle : d ≤ p.natDegree := le_natDegree_of_ne_zero hcoeff
    have hmod : d % 3 = r % 3 := hp d hcoeff
    rw [Finset.mem_image]
    refine ⟨d / 3, Finset.mem_range.mpr ?_, ?_⟩
    · have : d / 3 ≤ p.natDegree / 3 := Nat.div_le_div_right hdle
      omega
    · omega
  calc
    p.support.card
        ≤ ((Finset.range (p.natDegree / 3 + 1)).image (fun j => 3 * j + r % 3)).card :=
          Finset.card_le_card hsub
    _ ≤ (Finset.range (p.natDegree / 3 + 1)).card := Finset.card_image_le
    _ = p.natDegree / 3 + 1 := Finset.card_range _

/-! ### Degree and leading-coefficient helper lemmas for `Polynomial ℚ` -/

theorem sub_deg_lc' {p q : Polynomial ℚ} (h : q.natDegree < p.natDegree) :
    (p - q).natDegree = p.natDegree ∧ (p - q).leadingCoeff = p.leadingCoeff := by
  have hdeg : q.degree < p.degree := by
    by_cases hq0 : q = 0
    · subst hq0
      have hp0 : p ≠ 0 := by intro hp0; subst hp0; simp at h
      rw [degree_zero]
      exact WithBot.bot_lt_iff_ne_bot.mpr (degree_ne_bot.mpr hp0)
    · have hp0 : p ≠ 0 := by intro hp0; subst hp0; simp at h
      rw [degree_eq_natDegree hq0, degree_eq_natDegree hp0]
      exact_mod_cast h
  have hnd : (p - q).natDegree = p.natDegree := by
    rw [sub_eq_add_neg]
    have hneg : (-q).natDegree < p.natDegree := by simpa using h
    exact natDegree_add_eq_left_of_natDegree_lt hneg
  have hlc : (p - q).leadingCoeff = p.leadingCoeff := by
    rw [sub_eq_add_neg]
    have hneg : (-q).degree < p.degree := by simpa using hdeg
    exact leadingCoeff_add_of_degree_lt' hneg
  exact ⟨hnd, hlc⟩

theorem add_deg_lc_left {p q : Polynomial ℚ} (h : q.natDegree < p.natDegree) :
    (p + q).natDegree = p.natDegree ∧ (p + q).leadingCoeff = p.leadingCoeff := by
  have hneg : (-q).natDegree < p.natDegree := by simpa using h
  have hsub := sub_deg_lc' (p := p) (q := -q) hneg
  simpa [sub_neg_eq_add] using hsub

theorem natDegree_C_mul_X_pow_le (c : ℚ) (n : ℕ) :
    (C c * X ^ n).natDegree ≤ n := by
  by_cases hc : c = 0
  · subst hc; simp
  · rw [natDegree_C_mul_X_pow n c hc]

theorem deg_lc_mul {p q : Polynomial ℚ} {dp dq : ℕ} {lp lq : ℚ}
    (hp : p.natDegree = dp ∧ p.leadingCoeff = lp)
    (hq : q.natDegree = dq ∧ q.leadingCoeff = lq)
    (hlp : lp ≠ 0) (hlq : lq ≠ 0) :
    (p * q).natDegree = dp + dq ∧ (p * q).leadingCoeff = lp * lq := by
  have hp0 : p ≠ 0 := by
    intro h0; subst h0; simp at hp; exact hlp hp.2.symm
  have hq0 : q ≠ 0 := by
    intro h0; subst h0; simp at hq; exact hlq hq.2.symm
  exact ⟨by rw [natDegree_mul hp0 hq0, hp.1, hq.1],
         by rw [leadingCoeff_mul, hp.2, hq.2]⟩

theorem deg_lc_pow {p : Polynomial ℚ} {dp : ℕ} {lp : ℚ}
    (hp : p.natDegree = dp ∧ p.leadingCoeff = lp) (k : ℕ) :
    (p ^ k).natDegree = k * dp ∧ (p ^ k).leadingCoeff = lp ^ k := by
  exact ⟨by rw [natDegree_pow, hp.1],
         by rw [leadingCoeff_pow, hp.2]⟩

/-! ### Exact `a = 0` (`j = 0`) curve polynomial `F₀(X) = 4(X³ + b)` and reduced division polynomials `fPoly0` -/

/-- `F₀(X) = 4 X³ + 4 b` for the `j = 0` curve `y² = x³ + b` (`a = 0`). -/
noncomputable def curveF0 (b : ℚ) : Polynomial ℚ :=
  C 4 * X ^ 3 + C (4 * b)

theorem curveF0_mod3Sparse (b : ℚ) : Mod3Sparse (curveF0 b) 0 := by
  unfold curveF0
  exact Mod3Sparse.add ((Mod3Sparse.C_mul_X_pow 4 3).congr (by decide)) (Mod3Sparse.const (4 * b))

theorem curveF0_deg_lc (b : ℚ) :
    (curveF0 b).natDegree = 3 ∧ (curveF0 b).leadingCoeff = 4 := by
  unfold curveF0
  have hlt : (C (4 * b)).natDegree < (C (4 : ℚ) * X ^ 3).natDegree := by
    rw [natDegree_C, natDegree_C_mul_X_pow 3 4 (by norm_num)]
    norm_num
  have h := add_deg_lc_left hlt
  rw [natDegree_C_mul_X_pow 3 4 (by norm_num), leadingCoeff_C_mul_X_pow] at h
  exact h

/-- Expected `natDegree` of `fPoly0 b n`: `2k(k+1)` for `n = 2k+1`, `2k² - 2` for `n = 2k`. -/
def expDeg (n : ℕ) : ℕ :=
  if n = 0 then 0
  else if n % 2 = 1 then
    let k := n / 2
    2 * k * (k + 1)
  else
    let k := n / 2
    2 * k * k - 2

/-- Expected `leadingCoeff` of `fPoly0 b n`: `2k+1` for `n = 2k+1`, `k` for `n = 2k`. -/
def expLC (n : ℕ) : ℚ :=
  if n = 0 then 0
  else if n % 2 = 1 then (n : ℚ)
  else ((n / 2 : ℕ) : ℚ)

theorem expDeg_odd (k : ℕ) : expDeg (2 * k + 1) = 2 * k * (k + 1) := by
  unfold expDeg
  have h1 : 2 * k + 1 ≠ 0 := by omega
  have h2 : (2 * k + 1) % 2 = 1 := by omega
  have h3 : (2 * k + 1) / 2 = k := by omega
  simp [h1, h2, h3]

theorem expDeg_even (k : ℕ) (hk : 1 ≤ k) : expDeg (2 * k) = 2 * k * k - 2 := by
  unfold expDeg
  have h1 : 2 * k ≠ 0 := by omega
  have h2 : (2 * k) % 2 ≠ 1 := by omega
  have h3 : (2 * k) / 2 = k := by omega
  simp [h1, h2, h3]

theorem expLC_ne_zero {n : ℕ} (hn : 1 ≤ n) : expLC n ≠ 0 := by
  unfold expLC
  have h0 : n ≠ 0 := by omega
  simp only [h0, ↓reduceIte]
  split_ifs with hodd
  · positivity
  · have hdiv : 1 ≤ n / 2 := by omega
    positivity

/-- Exact `a = 0` reduced univariate division polynomials `f_n(X) ∈ ℚ[X]` for `y² = x³ + b`. -/
noncomputable def fPoly0 (b : ℚ) : ℕ → Polynomial ℚ
  | 0 => 0
  | 1 => 1
  | 2 => 1
  | 3 => C 3 * X ^ 4 + C (12 * b) * X
  | 4 => C 2 * X ^ 6 + C (40 * b) * X ^ 3 -
      C (16 * b ^ 2)
  | n + 5 =>
    let m := n + 5
    if m % 2 = 1 then
      let k := m / 2
      if k % 2 = 1 then
        fPoly0 b (k + 2) * (fPoly0 b k) ^ 3 -
          (curveF0 b) ^ 2 * fPoly0 b (k - 1) * (fPoly0 b (k + 1)) ^ 3
      else
        (curveF0 b) ^ 2 * fPoly0 b (k + 2) * (fPoly0 b k) ^ 3 -
          fPoly0 b (k - 1) * (fPoly0 b (k + 1)) ^ 3
    else
      let k := m / 2
      fPoly0 b k * (fPoly0 b (k + 2) * (fPoly0 b (k - 1)) ^ 2 -
        fPoly0 b (k - 2) * (fPoly0 b (k + 1)) ^ 2)
termination_by n => n
decreasing_by all_goals omega

/-- Explicit one-step unfolding lemma for `fPoly0` (avoids heavy `simp` on well-founded recursion). -/
theorem fPoly0_add5 (b : ℚ) (n : ℕ) :
    fPoly0 b (n + 5) =
      let m := n + 5
      if m % 2 = 1 then
        let k := m / 2
        if k % 2 = 1 then
          fPoly0 b (k + 2) * (fPoly0 b k) ^ 3 -
            (curveF0 b) ^ 2 * fPoly0 b (k - 1) * (fPoly0 b (k + 1)) ^ 3
        else
          (curveF0 b) ^ 2 * fPoly0 b (k + 2) * (fPoly0 b k) ^ 3 -
            fPoly0 b (k - 1) * (fPoly0 b (k + 1)) ^ 3
      else
        let k := m / 2
        fPoly0 b k * (fPoly0 b (k + 2) * (fPoly0 b (k - 1)) ^ 2 -
          fPoly0 b (k - 2) * (fPoly0 b (k + 1)) ^ 2) := by
  rw [fPoly0]

/-- Mod-3 residue congruence for the odd-index recurrence branch. -/
theorem expDeg_odd_mod3 (k : ℕ) (hk : 2 ≤ k) :
    (expDeg (k + 2) + 3 * expDeg k) % 3 = expDeg (2 * k + 1) % 3 ∧
    (expDeg (k - 1) + 3 * expDeg (k + 1)) % 3 = expDeg (2 * k + 1) % 3 := by
  rcases Nat.even_or_odd k with ⟨m, rfl⟩ | ⟨m, rfl⟩
  · have hm : 1 ≤ m := by omega
    have h1 : m + m = 2 * m := by ring
    rw [h1]
    have h2 : 2 * m + 2 = 2 * (m + 1) := by ring
    have h3 : 2 * m - 1 = 2 * (m - 1) + 1 := by omega
    rw [h2, h3, expDeg_even (m + 1) (by omega), expDeg_odd (m - 1),
        expDeg_odd (2 * m)]
    have he1 : 2 * (m + 1) * (m + 1) - 2 = 2 * m * m + 4 * m := by
      have : 2 * (m + 1) * (m + 1) = (2 * m * m + 4 * m) + 2 := by ring
      omega
    have he2 : 2 * (m - 1) * (m - 1 + 1) = 2 * m * m - 2 * m := by
      rcases m with _ | j
      · omega
      · simp only [Nat.add_sub_cancel]
        have : 2 * (j + 1) * (j + 1) = 2 * j * (j + 1) + 2 * (j + 1) := by ring
        omega
    have he3 : 2 * (2 * m) * (2 * m + 1) = 4 * (2 * m * m) + 4 * m := by ring
    rw [he1, he2, he3]
    have hge : 2 * m ≤ 2 * m * m := by nlinarith
    omega
  · have hm : 1 ≤ m := by omega
    have h2 : 2 * m + 1 + 2 = 2 * (m + 1) + 1 := by ring
    have h3 : 2 * m + 1 - 1 = 2 * m := by omega
    rw [h2, h3, expDeg_odd (m + 1), expDeg_even m hm, expDeg_odd (2 * m + 1)]
    have he1 : 2 * (m + 1) * (m + 1 + 1) = 2 * m * m + 6 * m + 4 := by ring
    have he3 : 2 * (2 * m + 1) * (2 * m + 1 + 1) = 4 * (2 * m * m) + 12 * m + 4 := by ring
    rw [he1, he3]
    have hge : 2 ≤ 2 * m * m := by nlinarith
    omega

/-- Mod-3 residue congruence for the even-index recurrence branch. -/
theorem expDeg_even_mod3 (k : ℕ) (hk : 3 ≤ k) :
    (expDeg k + (expDeg (k + 2) + 2 * expDeg (k - 1))) % 3 =
      expDeg (2 * k) % 3 ∧
    (expDeg k + (expDeg (k - 2) + 2 * expDeg (k + 1))) % 3 =
      expDeg (2 * k) % 3 := by
  rcases Nat.even_or_odd k with ⟨m, rfl⟩ | ⟨m, rfl⟩
  · have hm : 2 ≤ m := by omega
    have h1 : m + m = 2 * m := by ring
    rw [h1]
    have h2 : 2 * m + 2 = 2 * (m + 1) := by ring
    have h3 : 2 * m - 2 = 2 * (m - 1) := by omega
    have h4 : 2 * m - 1 = 2 * (m - 1) + 1 := by omega
    have h5 : 2 * (2 * m) = 2 * (2 * m) := rfl
    rw [h2, h3, h4, expDeg_even m (by omega), expDeg_even (m + 1) (by omega),
        expDeg_even (m - 1) (by omega), expDeg_odd (m - 1),
        expDeg_odd m, expDeg_even (2 * m) (by omega)]
    rcases m with _ | j
    · omega
    · rcases j with _ | t
      · omega
      · -- m = t + 2
        have hsub : t + 2 - 1 = t + 1 := by omega
        rw [hsub]
        have eq1 : 2 * (t + 2) * (t + 2) - 2 = 2 * t * t + 8 * t + 6 := by
          have : 2 * (t + 2) * (t + 2) = (2 * t * t + 8 * t + 6) + 2 := by ring
          omega
        have eq2 : 2 * (t + 2 + 1) * (t + 2 + 1) - 2 = 2 * t * t + 12 * t + 16 := by
          have : 2 * (t + 2 + 1) * (t + 2 + 1) = (2 * t * t + 12 * t + 16) + 2 := by ring
          omega
        have eq3 : 2 * (t + 1) * (t + 1) - 2 = 2 * t * t + 4 * t := by
          have : 2 * (t + 1) * (t + 1) = (2 * t * t + 4 * t) + 2 := by ring
          omega
        have eq4 : 2 * (2 * (t + 2)) * (2 * (t + 2)) - 2 = 4 * (2 * t * t) + 32 * t + 30 := by
          have : 2 * (2 * (t + 2)) * (2 * (t + 2)) = (4 * (2 * t * t) + 32 * t + 30) + 2 := by ring
          omega
        rw [eq1, eq2, eq3, eq4]
        have eq5 : 2 * (t + 1) * (t + 1 + 1) = 2 * t * t + 6 * t + 4 := by ring
        have eq6 : 2 * (t + 2) * (t + 2 + 1) = 2 * t * t + 10 * t + 12 := by ring
        rw [eq5, eq6]
        omega
  · have hm : 1 ≤ m := by omega
    have h2 : 2 * m + 1 + 2 = 2 * (m + 1) + 1 := by ring
    have h3 : 2 * m + 1 - 2 = 2 * (m - 1) + 1 := by omega
    have h4 : 2 * m + 1 - 1 = 2 * m := by omega
    have h5 : 2 * m + 1 + 1 = 2 * (m + 1) := by ring
    rw [h2, h3, h4, h5, expDeg_odd m, expDeg_odd (m + 1),
        expDeg_odd (m - 1), expDeg_even m hm,
        expDeg_even (m + 1) (by omega), expDeg_even (2 * m + 1) (by omega)]
    rcases m with _ | j
    · omega
    · simp only [Nat.add_sub_cancel]
      have eq1 : 2 * (j + 1) * (j + 1) - 2 = 2 * j * j + 4 * j := by
        have : 2 * (j + 1) * (j + 1) = (2 * j * j + 4 * j) + 2 := by ring
        omega
      have eq2 : 2 * (j + 1 + 1) * (j + 1 + 1) - 2 = 2 * j * j + 8 * j + 6 := by
        have : 2 * (j + 1 + 1) * (j + 1 + 1) = (2 * j * j + 8 * j + 6) + 2 := by ring
        omega
      have eq3 : 2 * (2 * (j + 1) + 1) * (2 * (j + 1) + 1) - 2 = 4 * (2 * j * j) + 24 * j + 16 := by
        have : 2 * (2 * (j + 1) + 1) * (2 * (j + 1) + 1) = (4 * (2 * j * j) + 24 * j + 16) + 2 := by ring
        omega
      rw [eq1, eq2, eq3]
      have eq4 : 2 * (j + 1) * (j + 1 + 1) = 2 * j * j + 6 * j + 4 := by ring
      have eq5 : 2 * (j + 1 + 1) * (j + 1 + 1 + 1) = 2 * j * j + 10 * j + 12 := by ring
      have eq6 : 2 * j * (j + 1) = 2 * j * j + 2 * j := by ring
      rw [eq4, eq5, eq6]
      omega

/-- Exact `u = x³` monomial sparsity theorem for `a = 0` division polynomials:
    for EVERY `n : ℕ` and every `b : ℚ`, every nonzero monomial `X^d` of `fPoly0 b n` satisfies
    `d ≡ expDeg n (mod 3)`. -/
theorem fPoly0_mod3Sparse (b : ℚ) : ∀ n : ℕ, Mod3Sparse (fPoly0 b n) (expDeg n) := by
  intro n
  induction n using Nat.strong_induction_on with
  | ind n ih =>
    match n with
    | 0 =>
      simpa [fPoly0, expDeg] using Mod3Sparse.zero 0
    | 1 =>
      have h1 : fPoly0 b 1 = Polynomial.C 1 := by simp [fPoly0]
      rw [h1, show expDeg 1 = 0 by decide]
      exact Mod3Sparse.const 1
    | 2 =>
      have h2 : fPoly0 b 2 = Polynomial.C 1 := by simp [fPoly0]
      rw [h2, show expDeg 2 = 0 by decide]
      exact Mod3Sparse.const 1
    | 3 =>
      rw [fPoly0, show expDeg 3 = 4 by decide]
      have h1 : Mod3Sparse (Polynomial.C (3 : ℚ) * X ^ 4) 4 :=
        Mod3Sparse.C_mul_X_pow 3 4
      have h2 : Mod3Sparse (Polynomial.C (12 * b) * X) 4 := by
        have hX : Polynomial.C (12 * b) * X =
            Polynomial.C (12 * b) * X ^ 1 := by simp
        rw [hX]
        exact (Mod3Sparse.C_mul_X_pow (12 * b) 1).congr (by decide)
      exact Mod3Sparse.add h1 h2
    | 4 =>
      rw [fPoly0, show expDeg 4 = 6 by decide]
      have h1 : Mod3Sparse (Polynomial.C (2 : ℚ) * X ^ 6) 6 :=
        Mod3Sparse.C_mul_X_pow 2 6
      have h2 : Mod3Sparse (Polynomial.C (40 * b) * X ^ 3) 6 :=
        (Mod3Sparse.C_mul_X_pow (40 * b) 3).congr (by decide)
      have h3 : Mod3Sparse (Polynomial.C (16 * b ^ 2)) 6 :=
        (Mod3Sparse.const (16 * b ^ 2)).congr (by decide)
      exact Mod3Sparse.sub (Mod3Sparse.add h1 h2) h3
    | n + 5 =>
      rw [fPoly0_add5]
      dsimp only
      have hF2 : Mod3Sparse ((curveF0 b) ^ 2) 0 := by
        have := (curveF0_mod3Sparse b).pow 2
        simpa using this
      split_ifs with hodd hkodd
      · set k := (n + 5) / 2
        have hk2 : 2 ≤ k := by omega
        have hmeq : n + 5 = 2 * k + 1 := by omega
        have hmod := expDeg_odd_mod3 k hk2
        rw [← hmeq] at hmod
        have hs1 := (ih (k + 2) (by omega)).mul ((ih k (by omega)).pow 3)
        have hs2 := hF2.mul (ih (k - 1) (by omega))
        have hs2' := hs2.mul ((ih (k + 1) (by omega)).pow 3)
        exact Mod3Sparse.sub
          (hs1.congr hmod.1)
          (hs2'.congr (by simpa [zero_add] using hmod.2))
      · set k := (n + 5) / 2
        have hk2 : 2 ≤ k := by omega
        have hmeq : n + 5 = 2 * k + 1 := by omega
        have hmod := expDeg_odd_mod3 k hk2
        rw [← hmeq] at hmod
        have hs1 := (hF2.mul (ih (k + 2) (by omega))).mul ((ih k (by omega)).pow 3)
        have hs2 := (ih (k - 1) (by omega)).mul ((ih (k + 1) (by omega)).pow 3)
        exact Mod3Sparse.sub
          (hs1.congr (by simpa [zero_add] using hmod.1))
          (hs2.congr hmod.2)
      · set k := (n + 5) / 2
        have hk3 : 3 ≤ k := by omega
        have hmeq : n + 5 = 2 * k := by omega
        have hmod := expDeg_even_mod3 k hk3
        rw [← hmeq] at hmod
        have hdiff1 := (ih (k + 2) (by omega)).mul ((ih (k - 1) (by omega)).pow 2)
        have hdiff2 := (ih (k - 2) (by omega)).mul ((ih (k + 1) (by omega)).pow 2)
        have hsame : (expDeg (k + 2) + 2 * expDeg (k - 1)) % 3 =
            (expDeg (k - 2) + 2 * expDeg (k + 1)) % 3 := by omega
        have hdiff := Mod3Sparse.sub hdiff1 (hdiff2.congr hsame.symm)
        have hfull := (ih k (by omega)).mul hdiff
        exact hfull.congr hmod.1

theorem fPoly0_3_deg_lc (b : ℚ) :
    (fPoly0 b 3).natDegree = 4 ∧ (fPoly0 b 3).leadingCoeff = 3 := by
  rw [fPoly0]
  have hlt : (C (12 * b) * X).natDegree <
      (C (3 : ℚ) * X ^ 4).natDegree := by
    have h1 : (C (12 * b) * X).natDegree ≤ 1 := by
      simpa using natDegree_C_mul_X_pow_le (12 * b) 1
    rw [natDegree_C_mul_X_pow 4 3 (by norm_num)]
    omega
  have h := add_deg_lc_left hlt
  rw [natDegree_C_mul_X_pow 4 3 (by norm_num), leadingCoeff_C_mul_X_pow] at h
  exact h

theorem fPoly0_4_deg_lc (b : ℚ) :
    (fPoly0 b 4).natDegree = 6 ∧ (fPoly0 b 4).leadingCoeff = 2 := by
  rw [fPoly0]
  have hlt1 : (C (40 * b) * X ^ 3).natDegree <
      (C (2 : ℚ) * X ^ 6).natDegree := by
    have h1 := natDegree_C_mul_X_pow_le (40 * b) 3
    rw [natDegree_C_mul_X_pow 6 2 (by norm_num)]
    omega
  have hadd := add_deg_lc_left hlt1
  rw [natDegree_C_mul_X_pow 6 2 (by norm_num),
      leadingCoeff_C_mul_X_pow] at hadd
  have hlt2 : (C (16 * b ^ 2)).natDegree <
      (C (2 : ℚ) * X ^ 6 +
        C (40 * b) * X ^ 3).natDegree := by
    rw [natDegree_C, hadd.1]
    norm_num
  have hsub := sub_deg_lc' hlt2
  rw [hadd.1, hadd.2] at hsub
  exact hsub

/-- Exact `natDegree` and `leadingCoeff` of `fPoly0 b n` for all `n ≥ 1`. -/
theorem fPoly0_deg_lc (b : ℚ) :
    ∀ n : ℕ, 1 ≤ n →
      (fPoly0 b n).natDegree = expDeg n ∧ (fPoly0 b n).leadingCoeff = expLC n := by
  intro n
  induction n using Nat.strong_induction_on with
  | ind n ih =>
    intro hn
    match n with
    | 0 => omega
    | 1 =>
      simp [fPoly0, expDeg, expLC]
    | 2 =>
      simp [fPoly0, expDeg, expLC]
    | 3 =>
      simpa [expDeg, expLC] using fPoly0_3_deg_lc b
    | 4 =>
      simpa [expDeg, expLC] using fPoly0_4_deg_lc b
    | n + 5 =>
      rw [fPoly0_add5]
      dsimp only
      have hF2 : ((curveF0 b) ^ 2).natDegree = 6 ∧ ((curveF0 b) ^ 2).leadingCoeff = 16 := by
        have h := deg_lc_pow (curveF0_deg_lc b) 2
        exact ⟨by rw [h.1], by rw [h.2]; norm_num⟩
      split_ifs with hodd hkodd
      · -- Odd `m = 2k + 1`, odd `k = 2j + 1` (`k ≥ 3`, `j ≥ 1`)
        set k := (n + 5) / 2
        have hmeq : n + 5 = 2 * k + 1 := by omega
        set j := k / 2
        have hkeq : k = 2 * j + 1 := by omega
        have hj1 : 1 ≤ j := by omega
        have hkp2 := ih (k + 2) (by omega) (by omega)
        have hk0 := ih k (by omega) (by omega)
        have hkm1 := ih (k - 1) (by omega) (by omega)
        have hkp1 := ih (k + 1) (by omega) (by omega)
        have ht1 := deg_lc_mul hkp2 (deg_lc_pow hk0 3)
          (expLC_ne_zero (by omega)) (pow_ne_zero 3 (expLC_ne_zero (by omega)))
        have ht2a := deg_lc_mul hF2 hkm1 (by norm_num) (expLC_ne_zero (by omega))
        have ht2 := deg_lc_mul ht2a (deg_lc_pow hkp1 3)
          (mul_ne_zero (by norm_num) (expLC_ne_zero (by omega)))
          (pow_ne_zero 3 (expLC_ne_zero (by omega)))
        have hd_k : expDeg k = 2 * j * (j + 1) := by rw [hkeq]; exact expDeg_odd j
        have hd_kp2 : expDeg (k + 2) = 2 * (j + 1) * (j + 2) := by
          have : k + 2 = 2 * (j + 1) + 1 := by omega
          rw [this, expDeg_odd]
        have hd_km1 : expDeg (k - 1) = 2 * j * j - 2 := by
          have : k - 1 = 2 * j := by omega
          rw [this, expDeg_even j hj1]
        have hd_kp1 : expDeg (k + 1) = 2 * (j + 1) * (j + 1) - 2 := by
          have : k + 1 = 2 * (j + 1) := by omega
          rw [this, expDeg_even (j + 1) (by omega)]
        have hd_t1 : expDeg (k + 2) + 3 * expDeg k = 8 * j * j + 12 * j + 4 := by
          rw [hd_kp2, hd_k]; ring
        have hd_t2 : 6 + expDeg (k - 1) + 3 * expDeg (k + 1) = 8 * j * j + 12 * j + 4 := by
          rw [hd_km1, hd_kp1]
          have hsq1 : 2 ≤ 2 * j * j := by
            have h1 : 1 ≤ j * j := Nat.mul_le_mul hj1 hj1
            have h2 : 2 * j * j = 2 * (j * j) := by ring
            omega
          have hsq2 : 2 ≤ 2 * (j + 1) * (j + 1) := by
            have h1 : 1 ≤ (j + 1) * (j + 1) := Nat.mul_le_mul (by omega : 1 ≤ j + 1) (by omega : 1 ≤ j + 1)
            have h2 : 2 * (j + 1) * (j + 1) = 2 * ((j + 1) * (j + 1)) := by ring
            omega
          have hlin : 2 * (j + 1) * (j + 1) = 2 * j * j + 4 * j + 2 := by ring
          have h8 : 8 * j * j = 4 * (2 * j * j) := by ring
          omega
        have hd_eq : (fPoly0 b (k + 2) * (fPoly0 b k) ^ 3).natDegree =
            ((curveF0 b) ^ 2 * fPoly0 b (k - 1) * (fPoly0 b (k + 1)) ^ 3).natDegree := by
          rw [ht1.1, ht2.1, hd_t1, hd_t2]
        have hlc_k : expLC k = (2 * j + 1 : ℚ) := by
          unfold expLC; simp [show k ≠ 0 by omega, hkodd, hkeq]
        have hlc_kp2 : expLC (k + 2) = (2 * j + 3 : ℚ) := by
          unfold expLC
          have : (k + 2) % 2 = 1 := by omega
          simp [show k + 2 ≠ 0 by omega, this, hkeq]; ring
        have hlc_km1 : expLC (k - 1) = (j : ℚ) := by
          unfold expLC
          have hne : k - 1 ≠ 0 := by omega
          have hev : (k - 1) % 2 ≠ 1 := by omega
          have hdv : (k - 1) / 2 = j := by omega
          simp [hne, hev, hdv]
        have hlc_kp1 : expLC (k + 1) = (j + 1 : ℚ) := by
          unfold expLC
          have hne : k + 1 ≠ 0 := by omega
          have hev : (k + 1) % 2 ≠ 1 := by omega
          have hdv : (k + 1) / 2 = j + 1 := by omega
          simp [hne, hev, hdv]
        have hlc_diff :
            (fPoly0 b (k + 2) * (fPoly0 b k) ^ 3).leadingCoeff -
              ((curveF0 b) ^ 2 * fPoly0 b (k - 1) * (fPoly0 b (k + 1)) ^ 3).leadingCoeff =
              (4 * j + 3 : ℚ) := by
          rw [ht1.2, ht2.2, hlc_kp2, hlc_k, hlc_km1, hlc_kp1]
          ring
        have hlc_ne : (fPoly0 b (k + 2) * (fPoly0 b k) ^ 3).leadingCoeff -
            ((curveF0 b) ^ 2 * fPoly0 b (k - 1) * (fPoly0 b (k + 1)) ^ 3).leadingCoeff ≠ 0 := by
          rw [hlc_diff]; positivity
        set P := fPoly0 b (k + 2) * (fPoly0 b k) ^ 3
        set Q := (curveF0 b) ^ 2 * fPoly0 b (k - 1) * (fPoly0 b (k + 1)) ^ 3
        have hcoeff_ne : (P - Q).coeff P.natDegree ≠ 0 := by
          rw [coeff_sub, coeff_natDegree, hd_eq, coeff_natDegree]
          exact hlc_ne
        have hdeg_le : (P - Q).natDegree ≤ P.natDegree := by
          rw [sub_eq_add_neg]
          exact le_trans (natDegree_add_le P (-Q)) (by simp [hd_eq])
        have hdeg_ge : P.natDegree ≤ (P - Q).natDegree :=
          le_natDegree_of_ne_zero hcoeff_ne
        have hdeg_sub : (P - Q).natDegree = P.natDegree := le_antisymm hdeg_le hdeg_ge
        have hlc_sub : (P - Q).leadingCoeff = P.leadingCoeff - Q.leadingCoeff := by
          rw [leadingCoeff, hdeg_sub, coeff_sub,
              coeff_natDegree, hd_eq, coeff_natDegree]
        have hexp_deg : expDeg (n + 5) = 8 * j * j + 12 * j + 4 := by
          rw [hmeq, expDeg_odd k, hkeq]; ring
        have hexp_lc : expLC (n + 5) = (4 * j + 3 : ℚ) := by
          unfold expLC
          simp only [show n + 5 ≠ 0 by omega, hodd, ↓reduceIte]
          have : (n + 5 : ℕ) = 4 * j + 3 := by omega
          rw [this]; push_cast; ring
        exact ⟨by rw [hdeg_sub, ht1.1, hd_t1, hexp_deg],
               by rw [hlc_sub, hlc_diff, hexp_lc]⟩
      · -- Odd `m = 2k + 1`, even `k = 2j` (`k ≥ 2`, `j ≥ 1`)
        set k := (n + 5) / 2
        have hmeq : n + 5 = 2 * k + 1 := by omega
        set j := k / 2
        have hkeq : k = 2 * j := by omega
        have hj1 : 1 ≤ j := by omega
        have hkp2 := ih (k + 2) (by omega) (by omega)
        have hk0 := ih k (by omega) (by omega)
        have hkm1 := ih (k - 1) (by omega) (by omega)
        have hkp1 := ih (k + 1) (by omega) (by omega)
        have ht1a := deg_lc_mul hF2 hkp2 (by norm_num) (expLC_ne_zero (by omega))
        have ht1 := deg_lc_mul ht1a (deg_lc_pow hk0 3)
          (mul_ne_zero (by norm_num) (expLC_ne_zero (by omega)))
          (pow_ne_zero 3 (expLC_ne_zero (by omega)))
        have ht2 := deg_lc_mul hkm1 (deg_lc_pow hkp1 3)
          (expLC_ne_zero (by omega)) (pow_ne_zero 3 (expLC_ne_zero (by omega)))
        have hd_k : expDeg k = 2 * j * j - 2 := by rw [hkeq]; exact expDeg_even j hj1
        have hd_kp2 : expDeg (k + 2) = 2 * (j + 1) * (j + 1) - 2 := by
          have : k + 2 = 2 * (j + 1) := by omega
          rw [this, expDeg_even (j + 1) (by omega)]
        have hd_km1 : expDeg (k - 1) = 2 * (j - 1) * j := by
          have : k - 1 = 2 * (j - 1) + 1 := by omega
          rw [this, expDeg_odd (j - 1)]
          have : j - 1 + 1 = j := by omega
          rw [this]
        have hd_kp1 : expDeg (k + 1) = 2 * j * (j + 1) := by
          have : k + 1 = 2 * j + 1 := by omega
          rw [this, expDeg_odd j]
        have hd_t1 : 6 + expDeg (k + 2) + 3 * expDeg k = 8 * j * j + 4 * j := by
          rw [hd_kp2, hd_k]
          have hsq1 : 2 ≤ 2 * j * j := by
            have h1 : 1 ≤ j * j := Nat.mul_le_mul hj1 hj1
            have h2 : 2 * j * j = 2 * (j * j) := by ring
            omega
          have hsq2 : 2 ≤ 2 * (j + 1) * (j + 1) := by
            have h1 : 1 ≤ (j + 1) * (j + 1) := Nat.mul_le_mul (by omega : 1 ≤ j + 1) (by omega : 1 ≤ j + 1)
            have h2 : 2 * (j + 1) * (j + 1) = 2 * ((j + 1) * (j + 1)) := by ring
            omega
          have hlin : 2 * (j + 1) * (j + 1) = 2 * j * j + 4 * j + 2 := by ring
          have h8 : 8 * j * j = 4 * (2 * j * j) := by ring
          omega
        have hd_t2 : expDeg (k - 1) + 3 * expDeg (k + 1) = 8 * j * j + 4 * j := by
          rw [hd_km1, hd_kp1]
          rcases j with _ | t
          · omega
          · simp only [Nat.add_sub_cancel]; ring
        have hd_eq : ((curveF0 b) ^ 2 * fPoly0 b (k + 2) * (fPoly0 b k) ^ 3).natDegree =
            (fPoly0 b (k - 1) * (fPoly0 b (k + 1)) ^ 3).natDegree := by
          rw [ht1.1, ht2.1, hd_t1, hd_t2]
        have hlc_k : expLC k = (j : ℚ) := by
          rw [expLC, if_neg (by omega), if_neg (by omega)]
        have hlc_kp2 : expLC (k + 2) = (j + 1 : ℚ) := by
          rw [expLC, if_neg (by omega), if_neg (by omega)]
          have hdv : (k + 2) / 2 = j + 1 := by omega
          rw [hdv]; push_cast; ring
        have hlc_km1 : expLC (k - 1) = (2 * j - 1 : ℚ) := by
          unfold expLC
          have hne : k - 1 ≠ 0 := by omega
          have ho : (k - 1) % 2 = 1 := by omega
          simp only [hne, ho, ↓reduceIte]
          have : (k - 1 : ℕ) + 1 = 2 * j := by omega
          have hcast : ((k - 1 : ℕ) : ℚ) + 1 = 2 * (j : ℚ) := by exact_mod_cast this
          linarith
        have hlc_kp1 : expLC (k + 1) = (2 * j + 1 : ℚ) := by
          unfold expLC
          have ho : (k + 1) % 2 = 1 := by omega
          simp [show k + 1 ≠ 0 by omega, ho, hkeq]
        have hlc_diff :
            ((curveF0 b) ^ 2 * fPoly0 b (k + 2) * (fPoly0 b k) ^ 3).leadingCoeff -
              (fPoly0 b (k - 1) * (fPoly0 b (k + 1)) ^ 3).leadingCoeff =
              (4 * j + 1 : ℚ) := by
          rw [ht1.2, ht2.2, hlc_kp2, hlc_k, hlc_km1, hlc_kp1]
          ring
        have hlc_ne :
            ((curveF0 b) ^ 2 * fPoly0 b (k + 2) * (fPoly0 b k) ^ 3).leadingCoeff -
              (fPoly0 b (k - 1) * (fPoly0 b (k + 1)) ^ 3).leadingCoeff ≠ 0 := by
          rw [hlc_diff]; positivity
        set P := (curveF0 b) ^ 2 * fPoly0 b (k + 2) * (fPoly0 b k) ^ 3
        set Q := fPoly0 b (k - 1) * (fPoly0 b (k + 1)) ^ 3
        have hcoeff_ne : (P - Q).coeff P.natDegree ≠ 0 := by
          rw [coeff_sub, coeff_natDegree, hd_eq, coeff_natDegree]
          exact hlc_ne
        have hdeg_le : (P - Q).natDegree ≤ P.natDegree := by
          rw [sub_eq_add_neg]
          exact le_trans (natDegree_add_le P (-Q)) (by simp [hd_eq])
        have hdeg_ge : P.natDegree ≤ (P - Q).natDegree :=
          le_natDegree_of_ne_zero hcoeff_ne
        have hdeg_sub : (P - Q).natDegree = P.natDegree := le_antisymm hdeg_le hdeg_ge
        have hlc_sub : (P - Q).leadingCoeff = P.leadingCoeff - Q.leadingCoeff := by
          rw [leadingCoeff, hdeg_sub, coeff_sub,
              coeff_natDegree, hd_eq, coeff_natDegree]
        have hexp_deg : expDeg (n + 5) = 8 * j * j + 4 * j := by
          rw [hmeq, expDeg_odd k, hkeq]; ring
        have hexp_lc : expLC (n + 5) = (4 * j + 1 : ℚ) := by
          unfold expLC
          simp only [show n + 5 ≠ 0 by omega, hodd, ↓reduceIte]
          have : (n + 5 : ℕ) = 4 * j + 1 := by omega
          rw [this]; push_cast; ring
        exact ⟨by rw [hdeg_sub, ht1.1, hd_t1, hexp_deg],
               by rw [hlc_sub, hlc_diff, hexp_lc]⟩
      · -- Even `m = 2k` (`k ≥ 3`)
        set k := (n + 5) / 2
        have hmeq : n + 5 = 2 * k := by omega
        have hk3 : 3 ≤ k := by omega
        have hk0 := ih k (by omega) (by omega)
        have hkp2 := ih (k + 2) (by omega) (by omega)
        have hkm1 := ih (k - 1) (by omega) (by omega)
        have hkm2 := ih (k - 2) (by omega) (by omega)
        have hkp1 := ih (k + 1) (by omega) (by omega)
        have ht1 := deg_lc_mul hkp2 (deg_lc_pow hkm1 2)
          (expLC_ne_zero (by omega)) (pow_ne_zero 2 (expLC_ne_zero (by omega)))
        have ht2 := deg_lc_mul hkm2 (deg_lc_pow hkp1 2)
          (expLC_ne_zero (by omega)) (pow_ne_zero 2 (expLC_ne_zero (by omega)))
        -- Handle parity of k to compute exact degrees & leading coeffs of P - Q
        have hPQ :
            (fPoly0 b (k + 2) * (fPoly0 b (k - 1)) ^ 2 -
              fPoly0 b (k - 2) * (fPoly0 b (k + 1)) ^ 2).natDegree =
              expDeg (2 * k) - expDeg k ∧
            (fPoly0 b (k + 2) * (fPoly0 b (k - 1)) ^ 2 -
              fPoly0 b (k - 2) * (fPoly0 b (k + 1)) ^ 2).leadingCoeff * expLC k = (k : ℚ) ∧
            expDeg k ≤ expDeg (2 * k) := by
          rcases Nat.even_or_odd k with ⟨j, hkj⟩ | ⟨j, hkj⟩
          · -- k = 2j, j ≥ 2
            have hkeq : k = 2 * j := by omega
            have hj2 : 2 ≤ j := by omega
            have hd_k : expDeg k = 2 * j * j - 2 := by
              rw [hkeq, expDeg_even j (by omega)]
            have hd_kp2 : expDeg (k + 2) = 2 * (j + 1) * (j + 1) - 2 := by
              have : k + 2 = 2 * (j + 1) := by omega
              rw [this, expDeg_even (j + 1) (by omega)]
            have hd_km2 : expDeg (k - 2) = 2 * (j - 1) * (j - 1) - 2 := by
              have : k - 2 = 2 * (j - 1) := by omega
              rw [this, expDeg_even (j - 1) (by omega)]
            have hd_km1 : expDeg (k - 1) = 2 * (j - 1) * j := by
              have : k - 1 = 2 * (j - 1) + 1 := by omega
              rw [this, expDeg_odd (j - 1)]
              have : j - 1 + 1 = j := by omega
              rw [this]
            have hd_kp1 : expDeg (k + 1) = 2 * j * (j + 1) := by
              have : k + 1 = 2 * j + 1 := by omega
              rw [this, expDeg_odd j]
            have hd_2k : expDeg (2 * k) = 8 * j * j - 2 := by
              rw [expDeg_even k (by omega), hkeq]
              have : 2 * (2 * j) * (2 * j) = 8 * j * j := by ring
              rw [this]
            rcases j with _ | _ | t
            · omega
            · omega
            · -- j = t + 2
              have hsub : t + 2 - 1 = t + 1 := by omega
              have hdt1 : expDeg (k + 2) + 2 * expDeg (k - 1) = 6 * t * t + 24 * t + 24 := by
                rw [hd_kp2, hd_km1, hsub]
                have e1 : 2 * (t + 2 + 1) * (t + 2 + 1) - 2 = 2 * t * t + 12 * t + 16 := by
                  have : 2 * (t + 2 + 1) * (t + 2 + 1) = (2 * t * t + 12 * t + 16) + 2 := by ring
                  omega
                have e2 : 2 * (t + 1) * (t + 2) = 2 * t * t + 6 * t + 4 := by ring
                rw [e1, e2]; ring
              have hdt2 : expDeg (k - 2) + 2 * expDeg (k + 1) = 6 * t * t + 24 * t + 24 := by
                rw [hd_km2, hd_kp1, hsub]
                have e1 : 2 * (t + 1) * (t + 1) - 2 = 2 * t * t + 4 * t := by
                  have : 2 * (t + 1) * (t + 1) = (2 * t * t + 4 * t) + 2 := by ring
                  omega
                have e2 : 2 * (t + 2) * (t + 2 + 1) = 2 * t * t + 10 * t + 12 := by ring
                rw [e1, e2]; ring
              have hdk_val : expDeg k = 2 * t * t + 8 * t + 6 := by
                rw [hd_k]
                have : 2 * (t + 1 + 1) * (t + 1 + 1) = (2 * t * t + 8 * t + 6) + 2 := by ring
                omega
              have hd2k_val : expDeg (2 * k) = 8 * t * t + 32 * t + 30 := by
                rw [hd_2k]
                have : 8 * (t + 1 + 1) * (t + 1 + 1) = (8 * t * t + 32 * t + 30) + 2 := by ring
                omega
              have hlc_k : expLC k = ((t + 2 : ℕ) : ℚ) := by
                rw [expLC, if_neg (by omega), if_neg (by omega)]
                exact_mod_cast (show k / 2 = t + 2 by omega)
              have hlc_kp2 : expLC (k + 2) = ((t + 3 : ℕ) : ℚ) := by
                rw [expLC, if_neg (by omega), if_neg (by omega)]
                exact_mod_cast (show (k + 2) / 2 = t + 3 by omega)
              have hlc_km2 : expLC (k - 2) = ((t + 1 : ℕ) : ℚ) := by
                unfold expLC
                simp [show k - 2 ≠ 0 by omega, show (k - 2) % 2 ≠ 1 by omega,
                      show (k - 2) / 2 = t + 1 by omega]
              have hlc_km1 : expLC (k - 1) = (2 * t + 3 : ℚ) := by
                unfold expLC
                simp only [show k - 1 ≠ 0 by omega, show (k - 1) % 2 = 1 by omega, ↓reduceIte]
                have : k - 1 = 2 * t + 3 := by omega
                rw [this]; push_cast; ring
              have hlc_kp1 : expLC (k + 1) = (2 * t + 5 : ℚ) := by
                unfold expLC
                simp only [show k + 1 ≠ 0 by omega, show (k + 1) % 2 = 1 by omega, ↓reduceIte]
                have : k + 1 = 2 * t + 5 := by omega
                rw [this]; push_cast; ring
              set P := fPoly0 b (k + 2) * (fPoly0 b (k - 1)) ^ 2
              set Q := fPoly0 b (k - 2) * (fPoly0 b (k + 1)) ^ 2
              have hdeq : P.natDegree = Q.natDegree := by rw [ht1.1, ht2.1, hdt1, hdt2]
              have hdiff_lc : P.leadingCoeff - Q.leadingCoeff = 2 := by
                rw [ht1.2, ht2.2, hlc_kp2, hlc_km1, hlc_km2, hlc_kp1]
                push_cast; ring
              have hcoeff_ne : (P - Q).coeff P.natDegree ≠ 0 := by
                rw [coeff_sub, coeff_natDegree, hdeq,
                    coeff_natDegree, hdiff_lc]
                norm_num
              have hdeg_sub : (P - Q).natDegree = P.natDegree :=
                le_antisymm
                  (by rw [sub_eq_add_neg]; exact le_trans (natDegree_add_le P (-Q)) (by simp [hdeq]))
                  (le_natDegree_of_ne_zero hcoeff_ne)
              have hlc_sub : (P - Q).leadingCoeff = 2 := by
                rw [leadingCoeff, hdeg_sub, coeff_sub,
                    coeff_natDegree, hdeq, coeff_natDegree, hdiff_lc]
              refine ⟨?_, ?_, ?_⟩
              · rw [hdeg_sub, ht1.1, hdt1, hd2k_val, hdk_val]
                have h6 : 6 * t * t = 3 * (2 * t * t) := by ring
                have h8 : 8 * t * t = 4 * (2 * t * t) := by ring
                omega
              · rw [hlc_sub, hlc_k, hkeq]
                push_cast; ring
              · rw [hdk_val, hd2k_val]
                have h8 : 8 * t * t = 4 * (2 * t * t) := by ring
                omega
          · -- k = 2j + 1, j ≥ 1
            have hkeq : k = 2 * j + 1 := by omega
            have hj1 : 1 ≤ j := by omega
            have hd_k : expDeg k = 2 * j * (j + 1) := by rw [hkeq, expDeg_odd j]
            have hd_kp2 : expDeg (k + 2) = 2 * (j + 1) * (j + 2) := by
              have : k + 2 = 2 * (j + 1) + 1 := by omega
              rw [this, expDeg_odd]
            have hd_km2 : expDeg (k - 2) = 2 * (j - 1) * j := by
              have : k - 2 = 2 * (j - 1) + 1 := by omega
              rw [this, expDeg_odd (j - 1)]
              have : j - 1 + 1 = j := by omega
              rw [this]
            have hd_km1 : expDeg (k - 1) = 2 * j * j - 2 := by
              have : k - 1 = 2 * j := by omega
              rw [this, expDeg_even j hj1]
            have hd_kp1 : expDeg (k + 1) = 2 * (j + 1) * (j + 1) - 2 := by
              have : k + 1 = 2 * (j + 1) := by omega
              rw [this, expDeg_even (j + 1) (by omega)]
            have hd_2k : expDeg (2 * k) = 2 * (2 * j + 1) * (2 * j + 1) - 2 := by
              rw [expDeg_even k (by omega), hkeq]
            rcases j with _ | t
            · omega
            · -- j = t + 1
              have hsub : t + 1 - 1 = t := by omega
              have hdt1 : expDeg (k + 2) + 2 * expDeg (k - 1) = 6 * t * t + 18 * t + 12 := by
                rw [hd_kp2, hd_km1]
                have e1 : 2 * (t + 1) * (t + 1) - 2 = 2 * t * t + 4 * t := by
                  have : 2 * (t + 1) * (t + 1) = (2 * t * t + 4 * t) + 2 := by ring
                  omega
                rw [e1]; ring
              have hdt2 : expDeg (k - 2) + 2 * expDeg (k + 1) = 6 * t * t + 18 * t + 12 := by
                rw [hd_km2, hd_kp1, hsub]
                have e1 : 2 * (t + 1 + 1) * (t + 1 + 1) - 2 = 2 * t * t + 8 * t + 6 := by
                  have : 2 * (t + 1 + 1) * (t + 1 + 1) = (2 * t * t + 8 * t + 6) + 2 := by ring
                  omega
                rw [e1]; ring
              have hdk_val : expDeg k = 2 * t * t + 6 * t + 4 := by rw [hd_k]; ring
              have hd2k_val : expDeg (2 * k) = 8 * t * t + 24 * t + 16 := by
                rw [hd_2k]
                have : 2 * (2 * (t + 1) + 1) * (2 * (t + 1) + 1) = (8 * t * t + 24 * t + 16) + 2 := by ring
                omega
              have hlc_k : expLC k = (2 * t + 3 : ℚ) := by
                unfold expLC
                simp only [show k ≠ 0 by omega, show k % 2 = 1 by omega, ↓reduceIte]
                have : k = 2 * t + 3 := by omega
                rw [this]; push_cast; ring
              have hlc_kp2 : expLC (k + 2) = (2 * t + 5 : ℚ) := by
                unfold expLC
                simp only [show k + 2 ≠ 0 by omega, show (k + 2) % 2 = 1 by omega, ↓reduceIte]
                have : k + 2 = 2 * t + 5 := by omega
                rw [this]; push_cast; ring
              have hlc_km2 : expLC (k - 2) = (2 * t + 1 : ℚ) := by
                unfold expLC
                simp only [show k - 2 ≠ 0 by omega, show (k - 2) % 2 = 1 by omega, ↓reduceIte]
                have : k - 2 = 2 * t + 1 := by omega
                rw [this]; push_cast; ring
              have hlc_km1 : expLC (k - 1) = ((t + 1 : ℕ) : ℚ) := by
                unfold expLC
                simp [show k - 1 ≠ 0 by omega, show (k - 1) % 2 ≠ 1 by omega,
                      show (k - 1) / 2 = t + 1 by omega]
              have hlc_kp1 : expLC (k + 1) = ((t + 2 : ℕ) : ℚ) := by
                unfold expLC
                simp [show k + 1 ≠ 0 by omega, show (k + 1) % 2 ≠ 1 by omega,
                      show (k + 1) / 2 = t + 2 by omega]
              set P := fPoly0 b (k + 2) * (fPoly0 b (k - 1)) ^ 2
              set Q := fPoly0 b (k - 2) * (fPoly0 b (k + 1)) ^ 2
              have hdeq : P.natDegree = Q.natDegree := by rw [ht1.1, ht2.1, hdt1, hdt2]
              have hdiff_lc : P.leadingCoeff - Q.leadingCoeff = 1 := by
                rw [ht1.2, ht2.2, hlc_kp2, hlc_km1, hlc_km2, hlc_kp1]
                push_cast; ring
              have hcoeff_ne : (P - Q).coeff P.natDegree ≠ 0 := by
                rw [coeff_sub, coeff_natDegree, hdeq,
                    coeff_natDegree, hdiff_lc]
                norm_num
              have hdeg_sub : (P - Q).natDegree = P.natDegree :=
                le_antisymm
                  (by rw [sub_eq_add_neg]; exact le_trans (natDegree_add_le P (-Q)) (by simp [hdeq]))
                  (le_natDegree_of_ne_zero hcoeff_ne)
              have hlc_sub : (P - Q).leadingCoeff = 1 := by
                rw [leadingCoeff, hdeg_sub, coeff_sub,
                    coeff_natDegree, hdeq, coeff_natDegree, hdiff_lc]
              refine ⟨?_, ?_, ?_⟩
              · rw [hdeg_sub, ht1.1, hdt1, hd2k_val, hdk_val]
                have h6 : 6 * t * t = 3 * (2 * t * t) := by ring
                have h8 : 8 * t * t = 4 * (2 * t * t) := by ring
                omega
              · rw [hlc_sub, hlc_k, hkeq]
                push_cast; ring
              · rw [hdk_val, hd2k_val]
                have h8 : 8 * t * t = 4 * (2 * t * t) := by ring
                omega
        set D := fPoly0 b (k + 2) * (fPoly0 b (k - 1)) ^ 2 -
          fPoly0 b (k - 2) * (fPoly0 b (k + 1)) ^ 2
        have hD_lc_ne : D.leadingCoeff ≠ 0 := by
          intro h0
          have := hPQ.2.1
          rw [h0, zero_mul] at this
          have hkpos : (0 : ℚ) < (k : ℚ) := by positivity
          linarith
        have hprod := deg_lc_mul hk0 ⟨hPQ.1, rfl⟩ (expLC_ne_zero (by omega)) hD_lc_ne
        have hexp_lc : expLC (n + 5) = (k : ℚ) := by
          unfold expLC
          simp [show n + 5 ≠ 0 by omega, hodd, show (n + 5) / 2 = k by omega]
        refine ⟨?_, ?_⟩
        · rw [hprod.1, hmeq]
          have := hPQ.2.2
          omega
        · rw [hprod.2, mul_comm, hPQ.2.1, hexp_lc]

/-- Exact 3× monomial compression for `fPoly0 b n`: at most `expDeg n / 3 + 1` nonzero terms. -/
theorem fPoly0_support_card_le (b : ℚ) {n : ℕ} (hn : 1 ≤ n) :
    (fPoly0 b n).support.card ≤ expDeg n / 3 + 1 := by
  have hsp := (fPoly0_mod3Sparse b n).support_card_le
  rw [(fPoly0_deg_lc b n hn).1] at hsp
  exact hsp

/-- Squared division polynomial `ψ_n²(X) ∈ ℚ[X]` for `y² = x³ + b`. -/
noncomputable def psiSqPoly0 (b : ℚ) (n : ℕ) : Polynomial ℚ :=
  if n % 2 = 1 then (fPoly0 b n) ^ 2 else curveF0 b * (fPoly0 b n) ^ 2

/-- Numerator `φ_n(X) = X * ψ_n²(X) - ψ_{n-1}(X) ψ_{n+1}(X)` for `y² = x³ + b`. -/
noncomputable def phiPoly0 (b : ℚ) (n : ℕ) : Polynomial ℚ :=
  X * psiSqPoly0 b n -
    (if n % 2 = 1 then curveF0 b * fPoly0 b (n - 1) * fPoly0 b (n + 1)
     else fPoly0 b (n - 1) * fPoly0 b (n + 1))

/-- Exact `natDegree`, `leadingCoeff`, `Mod3Sparse`, and 3× compression for `ψ_n²(X)` (`a = 0`). -/
theorem psiSqPoly0_props (b : ℚ) {n : ℕ} (hn : 1 ≤ n) :
    (psiSqPoly0 b n).natDegree = n ^ 2 - 1 ∧
    (psiSqPoly0 b n).leadingCoeff = (n : ℚ) ^ 2 ∧
    Mod3Sparse (psiSqPoly0 b n) (n ^ 2 - 1) ∧
    (psiSqPoly0 b n).support.card ≤ (n ^ 2 - 1) / 3 + 1 := by
  unfold psiSqPoly0
  have hfn := fPoly0_deg_lc b n hn
  have hsq := deg_lc_pow hfn 2
  have hsp_sq := (fPoly0_mod3Sparse b n).pow 2
  split_ifs with hodd
  · set k := n / 2
    have hneq : n = 2 * k + 1 := by omega
    have hdeg : 2 * expDeg n = n ^ 2 - 1 := by
      rw [hneq, expDeg_odd k]
      have : (2 * k + 1) ^ 2 = 2 * (2 * k * (k + 1)) + 1 := by ring
      omega
    have hlc : (expLC n) ^ 2 = (n : ℚ) ^ 2 := by
      unfold expLC; simp [show n ≠ 0 by omega, hodd]
    have hsp : Mod3Sparse ((fPoly0 b n) ^ 2) (n ^ 2 - 1) := hsp_sq.congr (by rw [hdeg])
    have hnd : ((fPoly0 b n) ^ 2).natDegree = n ^ 2 - 1 := by rw [hsq.1, hdeg]
    refine ⟨hnd, by rw [hsq.2, hlc], hsp, ?_⟩
    have hc := hsp.support_card_le
    rw [hnd] at hc
    exact hc
  · set k := n / 2
    have hneq : n = 2 * k := by omega
    have hk1 : 1 ≤ k := by omega
    have hprod := deg_lc_mul (curveF0_deg_lc b) hsq (by norm_num)
      (pow_ne_zero 2 (expLC_ne_zero hn))
    have hdeg : 3 + 2 * expDeg n = n ^ 2 - 1 := by
      rw [hneq, expDeg_even k hk1]
      have hsqk : 2 ≤ 2 * k * k := by
        have h1 : 1 ≤ k * k := Nat.mul_le_mul hk1 hk1
        have h2 : 2 * k * k = 2 * (k * k) := by ring
        omega
      have h4 : (2 * k) ^ 2 = 2 * (2 * k * k) := by ring
      omega
    have hlc : (4 : ℚ) * (expLC n) ^ 2 = (n : ℚ) ^ 2 := by
      unfold expLC
      simp only [show n ≠ 0 by omega, hodd, ↓reduceIte]
      have : n = 2 * (n / 2) := by omega
      have hc : (n : ℚ) = 2 * ((n / 2 : ℕ) : ℚ) := by exact_mod_cast this
      rw [hc]; ring
    have hsp : Mod3Sparse (curveF0 b * (fPoly0 b n) ^ 2) (n ^ 2 - 1) := by
      have hm := (curveF0_mod3Sparse b).mul hsp_sq
      refine hm.congr ?_
      have : 0 + 2 * expDeg n = 2 * expDeg n := zero_add _
      rw [this]
      omega
    have hnd : (curveF0 b * (fPoly0 b n) ^ 2).natDegree = n ^ 2 - 1 := by rw [hprod.1, hdeg]
    refine ⟨hnd, by rw [hprod.2, hlc], hsp, ?_⟩
    have hc := hsp.support_card_le
    rw [hnd] at hc
    exact hc

/-- Exact `natDegree`, `leadingCoeff`, `Mod3Sparse`, and 3× compression for `φ_n(X)` (`a = 0`). -/
theorem phiPoly0_props (b : ℚ) {n : ℕ} (hn : 1 ≤ n) :
    (phiPoly0 b n).natDegree = n ^ 2 ∧
    (phiPoly0 b n).leadingCoeff = 1 ∧
    Mod3Sparse (phiPoly0 b n) (n ^ 2) ∧
    (phiPoly0 b n).support.card ≤ n ^ 2 / 3 + 1 := by
  unfold phiPoly0
  have hpsi := psiSqPoly0_props b hn
  have hX : (X : Polynomial ℚ).natDegree = 1 ∧
      (X : Polynomial ℚ).leadingCoeff = 1 :=
    ⟨natDegree_X, leadingCoeff_X⟩
  have hXpsi := deg_lc_mul hX ⟨hpsi.1, hpsi.2.1⟩ (by norm_num) (by positivity)
  have hXpsi_deg : (X * psiSqPoly0 b n).natDegree = n ^ 2 := by
    rw [hXpsi.1]
    have : 1 ≤ n ^ 2 := by nlinarith
    omega
  have hXpsi_sp : Mod3Sparse (X * psiSqPoly0 b n) (n ^ 2) := by
    have hm := Mod3Sparse.varX.mul hpsi.2.2.1
    refine hm.congr ?_
    have : 1 ≤ n ^ 2 := by nlinarith
    omega
  by_cases hn1 : n = 1
  · subst hn1
    have h0 : fPoly0 b 0 = 0 := by rw [fPoly0]
    simp only [Nat.sub_self, h0, mul_zero, zero_mul, ↓reduceIte, sub_zero, one_pow]
    have hnd : (X * psiSqPoly0 b 1).natDegree = 1 := by simpa using hXpsi_deg
    have hlc : (X * psiSqPoly0 b 1).leadingCoeff = 1 := by
      rw [hXpsi.2]; norm_num
    refine ⟨hnd, hlc, by simpa using hXpsi_sp, ?_⟩
    have hc := hXpsi_sp.support_card_le
    rw [hnd] at hc
    simpa using hc
  · have hn2 : 2 ≤ n := by omega
    have hfm := fPoly0_deg_lc b (n - 1) (by omega)
    have hfp := fPoly0_deg_lc b (n + 1) (by omega)
    split_ifs with hodd
    · -- n = 2k + 1, k ≥ 1
      set k := n / 2
      have hneq : n = 2 * k + 1 := by omega
      have hk1 : 1 ≤ k := by omega
      have ht2a := deg_lc_mul (curveF0_deg_lc b) hfm (by norm_num) (expLC_ne_zero (by omega))
      have ht2 := deg_lc_mul ht2a hfp
        (mul_ne_zero (by norm_num) (expLC_ne_zero (by omega)))
        (expLC_ne_zero (by omega))
      have hd_m : expDeg (n - 1) = 2 * k * k - 2 := by
        have : n - 1 = 2 * k := by omega
        rw [this, expDeg_even k hk1]
      have hd_p : expDeg (n + 1) = 2 * (k + 1) * (k + 1) - 2 := by
        have : n + 1 = 2 * (k + 1) := by omega
        rw [this, expDeg_even (k + 1) (by omega)]
      have hdt2 : 3 + expDeg (n - 1) + expDeg (n + 1) = n ^ 2 := by
        rw [hd_m, hd_p, hneq]
        have hsq1 : 2 ≤ 2 * k * k := by
          have h1 : 1 ≤ k * k := Nat.mul_le_mul hk1 hk1
          have h2 : 2 * k * k = 2 * (k * k) := by ring
          omega
        have hsq2 : 2 ≤ 2 * (k + 1) * (k + 1) := by
          have h1 : 1 ≤ (k + 1) * (k + 1) := Nat.mul_le_mul (by omega : 1 ≤ k + 1) (by omega : 1 ≤ k + 1)
          have h2 : 2 * (k + 1) * (k + 1) = 2 * ((k + 1) * (k + 1)) := by ring
          omega
        have hlin1 : 2 * (k + 1) * (k + 1) = 2 * k * k + 4 * k + 2 := by ring
        have hlin2 : (2 * k + 1) ^ 2 = 2 * (2 * k * k) + 4 * k + 1 := by ring
        omega
      have hlc_m : expLC (n - 1) = (k : ℚ) := by
        unfold expLC
        simp [show n - 1 ≠ 0 by omega, show (n - 1) % 2 ≠ 1 by omega, show (n - 1) / 2 = k by omega]
      have hlc_p : expLC (n + 1) = (k + 1 : ℚ) := by
        unfold expLC
        simp [show n + 1 ≠ 0 by omega, show (n + 1) % 2 ≠ 1 by omega,
              show (n + 1) / 2 = k + 1 by omega]
      set P := X * psiSqPoly0 b n
      set Q := curveF0 b * fPoly0 b (n - 1) * fPoly0 b (n + 1)
      have hdeq : P.natDegree = Q.natDegree := by rw [hXpsi_deg, ht2.1, hdt2]
      have hdiff_lc : P.leadingCoeff - Q.leadingCoeff = 1 := by
        rw [hXpsi.2, ht2.2, hlc_m, hlc_p, hneq]
        push_cast; ring
      have hcoeff_ne : (P - Q).coeff P.natDegree ≠ 0 := by
        rw [coeff_sub, coeff_natDegree, hdeq,
            coeff_natDegree, hdiff_lc]
        norm_num
      have hdeg_sub : (P - Q).natDegree = n ^ 2 := by
        have h := le_antisymm
          (by rw [sub_eq_add_neg]; exact le_trans (natDegree_add_le P (-Q)) (by simp [hdeq]))
          (le_natDegree_of_ne_zero hcoeff_ne)
        rw [h, hXpsi_deg]
      have hlc_sub : (P - Q).leadingCoeff = 1 := by
        rw [leadingCoeff, hdeg_sub, ← hXpsi_deg, coeff_sub,
            coeff_natDegree, hdeq, coeff_natDegree, hdiff_lc]
      have hQ_sp : Mod3Sparse Q (n ^ 2) := by
        have hm := ((curveF0_mod3Sparse b).mul (fPoly0_mod3Sparse b (n - 1))).mul
          (fPoly0_mod3Sparse b (n + 1))
        refine hm.congr ?_
        have : 0 + expDeg (n - 1) + expDeg (n + 1) =
            expDeg (n - 1) + expDeg (n + 1) := by ring
        rw [this]
        omega
      have hsp := Mod3Sparse.sub hXpsi_sp hQ_sp
      have hc := hsp.support_card_le
      rw [hdeg_sub] at hc
      exact ⟨hdeg_sub, hlc_sub, hsp, hc⟩
    · -- n = 2k, k ≥ 1
      set k := n / 2
      have hneq : n = 2 * k := by omega
      have hk1 : 1 ≤ k := by omega
      have ht2 := deg_lc_mul hfm hfp
        (expLC_ne_zero (by omega)) (expLC_ne_zero (by omega))
      have hd_m : expDeg (n - 1) = 2 * (k - 1) * k := by
        have : n - 1 = 2 * (k - 1) + 1 := by omega
        rw [this, expDeg_odd (k - 1)]
        have : k - 1 + 1 = k := by omega
        rw [this]
      have hd_p : expDeg (n + 1) = 2 * k * (k + 1) := by
        have : n + 1 = 2 * k + 1 := by omega
        rw [this, expDeg_odd k]
      have hdt2 : expDeg (n - 1) + expDeg (n + 1) = n ^ 2 := by
        rw [hd_m, hd_p, hneq]
        rcases k with _ | t
        · omega
        · simp only [Nat.add_sub_cancel]; ring
      have hlc_m : expLC (n - 1) = (2 * k - 1 : ℚ) := by
        unfold expLC
        simp only [show n - 1 ≠ 0 by omega, show (n - 1) % 2 = 1 by omega, ↓reduceIte]
        have : (n - 1 : ℕ) + 1 = 2 * k := by omega
        have hc : ((n - 1 : ℕ) : ℚ) + 1 = 2 * (k : ℚ) := by exact_mod_cast this
        linarith
      have hlc_p : expLC (n + 1) = (2 * k + 1 : ℚ) := by
        unfold expLC
        simp only [show n + 1 ≠ 0 by omega, show (n + 1) % 2 = 1 by omega, ↓reduceIte]
        rw [hneq]; push_cast; ring
      set P := X * psiSqPoly0 b n
      set Q := fPoly0 b (n - 1) * fPoly0 b (n + 1)
      have hdeq : P.natDegree = Q.natDegree := by rw [hXpsi_deg, ht2.1, hdt2]
      have hdiff_lc : P.leadingCoeff - Q.leadingCoeff = 1 := by
        rw [hXpsi.2, ht2.2, hlc_m, hlc_p, hneq]
        push_cast; ring
      have hcoeff_ne : (P - Q).coeff P.natDegree ≠ 0 := by
        rw [coeff_sub, coeff_natDegree, hdeq,
            coeff_natDegree, hdiff_lc]
        norm_num
      have hdeg_sub : (P - Q).natDegree = n ^ 2 := by
        have h := le_antisymm
          (by rw [sub_eq_add_neg]; exact le_trans (natDegree_add_le P (-Q)) (by simp [hdeq]))
          (le_natDegree_of_ne_zero hcoeff_ne)
        rw [h, hXpsi_deg]
      have hlc_sub : (P - Q).leadingCoeff = 1 := by
        rw [leadingCoeff, hdeg_sub, ← hXpsi_deg, coeff_sub,
            coeff_natDegree, hdeq, coeff_natDegree, hdiff_lc]
      have hQ_sp : Mod3Sparse Q (n ^ 2) :=
        ((fPoly0_mod3Sparse b (n - 1)).mul (fPoly0_mod3Sparse b (n + 1))).congr (by rw [hdt2])
      have hsp := Mod3Sparse.sub hXpsi_sp hQ_sp
      have hc := hsp.support_card_le
      rw [hdeg_sub] at hc
      exact ⟨hdeg_sub, hlc_sub, hsp, hc⟩

/-! ## Section 2: Eisenstein Norm, Lattice Counting Bound, and Direct `Ω(r)` Elimination Barrier -/

/-- Eisenstein integer norm `N(u + vω) = u² - uv + v²` on `ℤ[ω]` (`ω² + ω + 1 = 0`). -/
def eisNorm (u v : ℤ) : ℤ := u ^ 2 - u * v + v ^ 2

/-- Multiplication by the order-3 unit `ω` on `ℤ[ω]`. -/
def mulOmega (u v : ℤ) : ℤ × ℤ := (-v, u - v)

/-- Multiplication in `ℤ[ω]`. -/
def eisMul (u1 v1 u2 v2 : ℤ) : ℤ × ℤ :=
  (u1 * u2 - v1 * v2, u1 * v2 + v1 * u2 - v1 * v2)

theorem eisNorm_nonneg (u v : ℤ) : 0 ≤ eisNorm u v := by
  unfold eisNorm
  have h : 4 * (u ^ 2 - u * v + v ^ 2) = (2 * u - v) ^ 2 + 3 * v ^ 2 := by ring
  nlinarith [sq_nonneg (2 * u - v), sq_nonneg v]

theorem eisNorm_eq_zero_iff (u v : ℤ) : eisNorm u v = 0 ↔ u = 0 ∧ v = 0 := by
  constructor
  · intro h
    unfold eisNorm at h
    have h4 : (2 * u - v) ^ 2 + 3 * v ^ 2 = 0 := by linarith [show 4 * (u ^ 2 - u * v + v ^ 2) = (2 * u - v) ^ 2 + 3 * v ^ 2 by ring]
    have hv0 : v = 0 := by nlinarith [sq_nonneg (2 * u - v), sq_nonneg v]
    subst hv0
    have hu0 : u = 0 := by nlinarith [sq_nonneg u]
    exact ⟨hu0, rfl⟩
  · rintro ⟨rfl, rfl⟩
    simp [eisNorm]

theorem eisNorm_neg (u v : ℤ) : eisNorm (-u) (-v) = eisNorm u v := by
  unfold eisNorm; ring

theorem eisNorm_mulOmega (u v : ℤ) :
    eisNorm (mulOmega u v).1 (mulOmega u v).2 = eisNorm u v := by
  unfold eisNorm mulOmega; ring

theorem eisNorm_mul (u1 v1 u2 v2 : ℤ) :
    eisNorm (eisMul u1 v1 u2 v2).1 (eisMul u1 v1 u2 v2).2 =
      eisNorm u1 v1 * eisNorm u2 v2 := by
  unfold eisNorm eisMul; ring

/-- Coordinate bound from `eisNorm u v ≤ B`: both `3u² ≤ 4B` and `3v² ≤ 4B`. -/
theorem eisNorm_coord_sq_le {u v : ℤ} {B : ℕ} (h : eisNorm u v ≤ (B : ℤ)) :
    3 * u ^ 2 ≤ 4 * (B : ℤ) ∧ 3 * v ^ 2 ≤ 4 * (B : ℤ) := by
  unfold eisNorm at h
  have h1 : 4 * (u ^ 2 - u * v + v ^ 2) = (2 * u - v) ^ 2 + 3 * v ^ 2 := by ring
  have h2 : 4 * (u ^ 2 - u * v + v ^ 2) = (2 * v - u) ^ 2 + 3 * u ^ 2 := by ring
  exact ⟨by nlinarith [sq_nonneg (2 * v - u)], by nlinarith [sq_nonneg (2 * u - v)]⟩

/-- Bounding radius `s(B) = ⌊√(4B / 3)⌋` for all Eisenstein integers of norm `≤ B`. -/
def eisRadius (B : ℕ) : ℕ := Nat.sqrt (4 * B / 3)

theorem eisRadius_sq_bound (B : ℕ) :
    3 * (eisRadius B) ^ 2 ≤ 4 * B ∧ 4 * B < 3 * (eisRadius B + 1) ^ 2 := by
  unfold eisRadius
  have h1 : Nat.sqrt (4 * B / 3) * Nat.sqrt (4 * B / 3) ≤ 4 * B / 3 := Nat.sqrt_le (4 * B / 3)
  have h2 : 4 * B / 3 < (Nat.sqrt (4 * B / 3) + 1) * (Nat.sqrt (4 * B / 3) + 1) :=
    Nat.lt_succ_sqrt (4 * B / 3)
  have hsq1 : (Nat.sqrt (4 * B / 3)) ^ 2 = Nat.sqrt (4 * B / 3) * Nat.sqrt (4 * B / 3) := sq _
  have hsq2 : (Nat.sqrt (4 * B / 3) + 1) ^ 2 =
      (Nat.sqrt (4 * B / 3) + 1) * (Nat.sqrt (4 * B / 3) + 1) := sq _
  rw [hsq1, hsq2]
  omega

/-- Exact finite set of ALL Eisenstein integers `(u, v) ∈ ℤ²` with `N(u + vω) ≤ B`. -/
def eisBall (B : ℕ) : Finset (ℤ × ℤ) :=
  let s : ℤ := (eisRadius B : ℤ)
  (Finset.Icc (-s) s ×ˢ Finset.Icc (-s) s).filter (fun p => eisNorm p.1 p.2 ≤ (B : ℤ))

/-- Completeness of `eisBall B`: `p ∈ eisBall B ↔ eisNorm p.1 p.2 ≤ B`. -/
theorem mem_eisBall (B : ℕ) (p : ℤ × ℤ) :
    p ∈ eisBall B ↔ eisNorm p.1 p.2 ≤ (B : ℤ) := by
  unfold eisBall
  simp only [Finset.mem_filter, Finset.mem_product, Finset.mem_Icc]
  constructor
  · exact fun h => h.2
  · intro hle
    refine ⟨?_, hle⟩
    have hsq := eisNorm_coord_sq_le hle
    have hrad := (eisRadius_sq_bound B).2
    have hradZ : (4 * (B : ℤ)) < 3 * ((eisRadius B : ℤ) + 1) ^ 2 := by exact_mod_cast hrad
    have hu_sq : p.1 ^ 2 < ((eisRadius B : ℤ) + 1) ^ 2 := by nlinarith
    have hv_sq : p.2 ^ 2 < ((eisRadius B : ℤ) + 1) ^ 2 := by nlinarith
    have hpos : (0 : ℤ) ≤ (eisRadius B : ℤ) + 1 := by positivity
    have hu_abs : -(eisRadius B : ℤ) ≤ p.1 ∧ p.1 ≤ (eisRadius B : ℤ) := by
      constructor <;> nlinarith
    have hv_abs : -(eisRadius B : ℤ) ≤ p.2 ∧ p.2 ≤ (eisRadius B : ℤ) := by
      constructor <;> nlinarith
    exact ⟨hu_abs, hv_abs⟩

/-- Explicit cardinality upper bound: for every `B ≥ 1`, `# {α ∈ ℤ[ω] : N(α) ≤ B} ≤ 12 * B`. -/
theorem eisBall_card_le (B : ℕ) (hB : 1 ≤ B) : (eisBall B).card ≤ 12 * B := by
  unfold eisBall
  dsimp only
  set s : ℕ := eisRadius B
  have hs1 : 1 ≤ s := by
    have h : 1 ≤ 4 * B / 3 := by omega
    exact Nat.le_sqrt.mpr (by omega)
  have hsq : 3 * s ^ 2 ≤ 4 * B := (eisRadius_sq_bound B).1
  have hIcc : (Finset.Icc (-(s : ℤ)) (s : ℤ)).card = 2 * s + 1 := by
    rw [Int.card_Icc]
    omega
  have hbox : (Finset.Icc (-(s : ℤ)) (s : ℤ) ×ˢ Finset.Icc (-(s : ℤ)) (s : ℤ)).card =
      (2 * s + 1) ^ 2 := by
    rw [Finset.card_product, hIcc, sq]
  have hfilt : ((Finset.Icc (-(s : ℤ)) (s : ℤ) ×ˢ Finset.Icc (-(s : ℤ)) (s : ℤ)).filter
      (fun p => eisNorm p.1 p.2 ≤ (B : ℤ))).card ≤ (2 * s + 1) ^ 2 := by
    rw [← hbox]
    exact Finset.card_filter_le _ _
  have h9 : (2 * s + 1) ^ 2 ≤ 9 * s ^ 2 := by nlinarith
  omega

/-- **Direct Eisenstein Elimination `Ω(r)` Barrier:**
    Even after the quadratic CM degree collapse `Θ(r²) → Θ(r)` from integer division polynomials
    `ψ_n` to Eisenstein division polynomials `ψ_α` (`α = u + vω`), for any group order `r ≥ 25`,
    any endomorphism eigenvalue `λ : ZMod r`, and any degree budget `B ≥ 1` with `24 * B ≤ r`,
    at least `r - 12 * B ≥ r / 2` scalars in `ZMod r` have NO Eisenstein representation of
    norm `≤ B`. Hence direct Eisenstein elimination has unavoidable `Ω(r)` degree. -/
theorem direct_eisenstein_omega_r_barrier (r : ℕ) [NeZero r] (lam : ZMod r)
    (B : ℕ) (hB : 1 ≤ B) (hBr : 24 * B ≤ r) :
    let covered : Finset (ZMod r) :=
      (eisBall B).image (fun p => (p.1 : ZMod r) + (p.2 : ZMod r) * lam)
    r / 2 ≤ (Finset.univ \ covered).card := by
  intro covered
  have hcov_le : covered.card ≤ 12 * B :=
    le_trans Finset.card_image_le (eisBall_card_le B hB)
  have huniv : (Finset.univ : Finset (ZMod r)).card = r := ZMod.card r
  have hsdiff : (Finset.univ \ covered).card = r - covered.card := by
    rw [Finset.card_sdiff, Finset.inter_univ, huniv]
  omega

/-! ## Section 3: `G₆`-Quotient 2D Elliptic-Net MITM `Ω(√(r/6))` Barrier & Weighted Cost Invariance -/

/-- `G₆`-quotient MITM barrier: any meet-in-the-middle split using the order-6 automorphism
    group `G₆ = ⟨-1, φ⟩` (`r ≤ 6 * m * k`) obeys `2 * r ≤ 3 * (m + k)²` (`m + k ≥ 2√(r/6)`). -/
theorem g6_net_mitm_barrier (r m k : ℕ) (hcov : r ≤ 6 * m * k) :
    2 * r ≤ 3 * (m + k) ^ 2 := by
  have h1 : 2 * r ≤ 12 * (m * k) := by
    have := Nat.mul_le_mul_left 2 hcov
    linarith
  have h2 : 4 * (m * k) ≤ (m + k) ^ 2 := by
    zify
    nlinarith [sq_nonneg ((m : ℤ) - (k : ℤ))]
  linarith

/-- Weighted field-operation MITM invariance under `G₆`:
    for ANY positive per-step constants `c_b, c_g` (e.g., `a = 0` Ward/net baby steps vs.
    Jacobian baby steps) and ANY `(m, k)` covering `r ≤ 6 * m * k`,
    total field work satisfies `2 * c_b * c_g * r ≤ 3 * (c_b * m + c_g * k)² = Ω(r)`. -/
theorem g6_weighted_mitm_barrier (r m k cb cg : ℕ) (hcov : r ≤ 6 * m * k) :
    2 * cb * cg * r ≤ 3 * (cb * m + cg * k) ^ 2 := by
  have h1 : 2 * cb * cg * r ≤ 2 * cb * cg * (6 * m * k) :=
    Nat.mul_le_mul_left (2 * cb * cg) hcov
  have h2 : 4 * cb * cg * (m * k) ≤ (cb * m + cg * k) ^ 2 := by
    zify
    nlinarith [sq_nonneg ((cb : ℤ) * m - (cg : ℤ) * k)]
  have h3 : 2 * cb * cg * (6 * m * k) = 3 * (4 * cb * cg * (m * k)) := by ring
  linarith

/-- Memory–time product barrier for `G₆` elliptic-net BSGS: `m ≤ M` and `r ≤ 6*m*k` force `r ≤ 6*M*k`. -/
theorem g6_memory_time_product (r M m k : ℕ) (hmem : m ≤ M) (hcov : r ≤ 6 * m * k) :
    r ≤ 6 * M * k := by
  have h1 : 6 * m ≤ 6 * M := Nat.mul_le_mul_left 6 hmem
  have h2 : 6 * m * k ≤ 6 * M * k := Nat.mul_le_mul_right k h1
  exact le_trans hcov h2

/-- Balanced memory barrier for `G₆` BSGS: if both memory `m ≤ B` and giant steps `k ≤ B`,
    then `r ≤ 6 * B²` (`B ≥ √(r/6)` memory, unlike `O(1)`-memory `G₆` Pollard rho). -/
theorem g6_balanced_memory_lb (r B m k : ℕ)
    (hm : m ≤ B) (hk : k ≤ B) (hcov : r ≤ 6 * m * k) :
    r ≤ 6 * B ^ 2 := by
  have h1 : m * k ≤ B * B := Nat.mul_le_mul hm hk
  have h2 : 6 * m * k ≤ 6 * (B * B) := by linarith
  have h3 : 6 * (B * B) = 6 * B ^ 2 := by ring
  omega

end R16_Eisenstein
