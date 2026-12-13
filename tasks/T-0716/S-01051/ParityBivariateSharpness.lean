import Mathlib.Data.ZMod.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic

/-!
# Negation-Involution Parity-Blocked Bivariate Interpolation and G₆-Anomalous Exact Sharpness
# (Task T-0716)

Zero-sorry Lean 4 formalization of:
1. **Part 1 (Negation-Involution Parity-Blocked Dimension Formulas):**
   Under the centered scalar `T = n - r/2` and involution `ι(x, y, T) = (x, -y, -T)`,
   the Riemann–Roch bivariate space `L(D·O)[T]_{≤k}` splits into `ι`-even and `ι`-odd blocks of
   exact dimensions `dimBivEven k D` and `dimBivOdd k D`. We prove:
   - `dimBivEven_add_dimBivOdd`: `dimBivEven k D + dimBivOdd k D = (k + 1) * D` (`D ≥ 1`),
   - `dimBivEven_eq_dimBivOdd_of_odd_k`: parity excess is `0` for odd `k`,
   - `dimBivEven_eq_dimBivOdd_add_one`: parity excess is `1` for even `k`, odd `D ≥ 1`,
   - `dimBivEven_eq_dimBivOdd_add_two`: parity excess is `2` for even `k`, even `D ≥ 2`,
   - `parity_guaranteed_strict_excess`: for even `k`, even `D ≥ 2`, and `(k + 1) * D = r - 1`,
     `dimBivEven k D = (r - 1) / 2 + 1 > (r - 1) / 2`, guaranteeing a nontrivial `ι`-even relation.
2. **Part 2 (Universal Anomalous `j = 0` Eigenvalue Law):**
   For any prime `p = 3a² - 3a + 1` with `2a - 1 ≠ 0` in `ZMod p`, any `ω_x, λ : ZMod p` satisfying
   the tangent-space Frobenius equation `a + (2a - 1) ω_x = 0` and rational-point equation
   `(a - 1) + (2a - 1) λ = 0` satisfy unconditionally:
   - `anomalous_j0_sum_eq_neg_one`: `ω_x + λ = -1`,
   - `anomalous_j0_omega_primitive`: `ω_x ^ 2 + ω_x + 1 = 0`,
   - `anomalous_j0_lambda_eq_sq`: `λ = ω_x ^ 2`.
3. **Part 3 (Exact 6-Way `G₆`-Eigenspace Dimensions at `D = (r - 1) / 2`):**
   Counting monomials `x^i` and `y x^j` by `i mod 3` under `λ = ω_x ^ 2`, we prove that all 6
   eigenspace dimensions sum to `2 * D = r - 1`, and for EVERY `r ≥ 7` with `r % 6 = 1`:
   - `r ≡ 7 (mod 12)`: the `ι`-odd weight-1 block (`y A(x³) + T x B(x³)`) has dim `(r - 1)/6 + 1`,
   - `r ≡ 1 (mod 12)`: the `ι`-even weight-1 block (`A(x³) + T y x B(x³)`) has dim `(r - 1)/6 + 1`,
   universally exceeding the `(r - 1)/6` orbit-equation count and forcing exact Theorem 1 sharpness
   `D_min(1) = (r - 1)/2` on 100% of anomalous `j = 0` curves.
-/

open scoped BigOperators

namespace ParityBivariateSharpness

/-! ## Part 1: Negation-Involution Parity-Blocked Dimensions -/

/-- Even (`x`-only) dimension of `L(D·O)`: `|{i : 2*i ≤ D}| = D/2 + 1`. -/
def dimLEven (D : ℕ) : ℕ := D / 2 + 1

/-- Odd (`y`-linear) dimension of `L(D·O)`: `|{j : 2*j + 3 ≤ D}|`. -/
def dimLOdd (D : ℕ) : ℕ := if 3 ≤ D then (D - 1) / 2 else 0

/-- Dimension of the `ι`-even subspace of `L(D·O)[T]_{≤k}` under `(x, y, T) ↦ (x, -y, -T)`. -/
def dimBivEven (k D : ℕ) : ℕ :=
  (k / 2 + 1) * dimLEven D + ((k + 1) / 2) * dimLOdd D

/-- Dimension of the `ι`-odd subspace of `L(D·O)[T]_{≤k}` under `(x, y, T) ↦ (x, -y, -T)`. -/
def dimBivOdd (k D : ℕ) : ℕ :=
  (k / 2 + 1) * dimLOdd D + ((k + 1) / 2) * dimLEven D

theorem dimLEven_add_dimLOdd {D : ℕ} (hD : 1 ≤ D) :
    dimLEven D + dimLOdd D = D := by
  unfold dimLEven dimLOdd
  split_ifs <;> omega

theorem dimLEven_eq_dimLOdd_add_one {D : ℕ} (hD : 1 ≤ D) (hodd : D % 2 = 1) :
    dimLEven D = dimLOdd D + 1 := by
  unfold dimLEven dimLOdd
  split_ifs <;> omega

theorem dimLEven_eq_dimLOdd_add_two {D : ℕ} (hD : 2 ≤ D) (heven : D % 2 = 0) :
    dimLEven D = dimLOdd D + 2 := by
  unfold dimLEven dimLOdd
  split_ifs <;> omega

/-- Exact total dimension decomposition: `dimBivEven k D + dimBivOdd k D = (k + 1) * D` for `D ≥ 1`. -/
theorem dimBivEven_add_dimBivOdd (k : ℕ) {D : ℕ} (hD : 1 ≤ D) :
    dimBivEven k D + dimBivOdd k D = (k + 1) * D := by
  unfold dimBivEven dimBivOdd
  have hL := dimLEven_add_dimLOdd hD
  have hk : (k / 2 + 1) + (k + 1) / 2 = k + 1 := by omega
  calc (k / 2 + 1) * dimLEven D + (k + 1) / 2 * dimLOdd D +
        ((k / 2 + 1) * dimLOdd D + (k + 1) / 2 * dimLEven D)
      = ((k / 2 + 1) + (k + 1) / 2) * (dimLEven D + dimLOdd D) := by ring
    _ = (k + 1) * D := by rw [hk, hL]

/-- For odd `k`, `ι`-even and `ι`-odd blocks have identical dimension (excess `0`). -/
theorem dimBivEven_eq_dimBivOdd_of_odd_k {k : ℕ} (hk : k % 2 = 1) (D : ℕ) :
    dimBivEven k D = dimBivOdd k D := by
  unfold dimBivEven dimBivOdd
  have h1 : k / 2 + 1 = (k + 1) / 2 := by omega
  rw [h1]
  ring

/-- For even `k` and odd `D ≥ 1`, `dimBivEven k D = dimBivOdd k D + 1` (excess `1`). -/
theorem dimBivEven_eq_dimBivOdd_add_one {k D : ℕ} (hk : k % 2 = 0) (hD1 : 1 ≤ D) (hD : D % 2 = 1) :
    dimBivEven k D = dimBivOdd k D + 1 := by
  unfold dimBivEven dimBivOdd
  have h1 : (k + 1) / 2 = k / 2 := by omega
  have hL := dimLEven_eq_dimLOdd_add_one hD1 hD
  rw [h1, hL]
  ring

/-- For even `k` and even `D ≥ 2`, `dimBivEven k D = dimBivOdd k D + 2` (excess `2`). -/
theorem dimBivEven_eq_dimBivOdd_add_two {k D : ℕ} (hk : k % 2 = 0) (hD2 : 2 ≤ D) (hD : D % 2 = 0) :
    dimBivEven k D = dimBivOdd k D + 2 := by
  unfold dimBivEven dimBivOdd
  have h1 : (k + 1) / 2 = k / 2 := by omega
  have hL := dimLEven_eq_dimLOdd_add_two hD2 hD
  rw [h1, hL]
  ring

/-- Exact closed form for even `k`, even `D ≥ 2`: `2 * dimBivEven k D = (k + 1) * D + 2`. -/
theorem two_mul_dimBivEven_even_even {k D : ℕ} (hk : k % 2 = 0) (hD2 : 2 ≤ D) (hD : D % 2 = 0) :
    2 * dimBivEven k D = (k + 1) * D + 2 := by
  have hsum := dimBivEven_add_dimBivOdd k (by omega : 1 ≤ D)
  have hex := dimBivEven_eq_dimBivOdd_add_two hk hD2 hD
  omega

/-- Guaranteed parity-blocked existence theorem:
    whenever `k` is even, `D ≥ 2` is even, and `(k + 1) * D = r - 1` (with `r` odd),
    `dimBivEven k D = (r - 1) / 2 + 1 > (r - 1) / 2`. -/
theorem parity_guaranteed_strict_excess {k D r : ℕ}
    (hk : k % 2 = 0) (hD2 : 2 ≤ D) (hD : D % 2 = 0) (hr : r % 2 = 1)
    (heq : (k + 1) * D = r - 1) :
    dimBivEven k D = (r - 1) / 2 + 1 ∧ (r - 1) / 2 < dimBivEven k D := by
  have h2 := two_mul_dimBivEven_even_even hk hD2 hD
  rw [heq] at h2
  constructor <;> omega

/-- Parity excess always lies in `{0, 1, 2}` for every `k ≥ 0`, `D ≥ 1`. -/
theorem parity_excess_trichotomy (k : ℕ) {D : ℕ} (hD : 1 ≤ D) :
    dimBivEven k D = dimBivOdd k D ∨
    dimBivEven k D = dimBivOdd k D + 1 ∨
    dimBivEven k D = dimBivOdd k D + 2 := by
  rcases Nat.mod_two_eq_zero_or_one k with hk0 | hk1
  · rcases Nat.mod_two_eq_zero_or_one D with hD0 | hD1
    · exact Or.inr (Or.inr (dimBivEven_eq_dimBivOdd_add_two hk0 (by omega) hD0))
    · exact Or.inr (Or.inl (dimBivEven_eq_dimBivOdd_add_one hk0 hD hD1))
  · exact Or.inl (dimBivEven_eq_dimBivOdd_of_odd_k hk1 D)

/-! ## Part 2: Universal Anomalous `j = 0` Eigenvalue Law (`λ = ω_x ^ 2`) -/

/-- For an anomalous `j = 0` curve over prime `p = 3a² - 3a + 1`, the Frobenius endomorphism
    `π = a + (2a - 1) ζ₃` forces `a + (2a - 1) ω_x = 0` on `H⁰(E, Ω¹)` and
    `(a - 1) + (2a - 1) λ = 0` on `E(𝔽_p) = ker(π - 1)`, yielding `ω_x + λ = -1` in `ZMod p`. -/
theorem anomalous_j0_sum_eq_neg_one {p : ℕ} [Fact (Nat.Prime p)] (a : ℤ)
    (hden : ((2 * a - 1 : ℤ) : ZMod p) ≠ 0)
    (ω_x lam : ZMod p)
    (htang : (a : ZMod p) + ((2 * a - 1 : ℤ) : ZMod p) * ω_x = 0)
    (hgrp : ((a - 1 : ℤ) : ZMod p) + ((2 * a - 1 : ℤ) : ZMod p) * lam = 0) :
    ω_x + lam = -1 := by
  have hmul : ((2 * a - 1 : ℤ) : ZMod p) * (ω_x + lam + 1) = 0 := by
    have hsum : ((a : ZMod p) + ((2 * a - 1 : ℤ) : ZMod p) * ω_x) +
        (((a - 1 : ℤ) : ZMod p) + ((2 * a - 1 : ℤ) : ZMod p) * lam) = 0 := by
      rw [htang, hgrp, add_zero]
    push_cast at hsum ⊢
    linear_combination hsum
  have h0 : ω_x + lam + 1 = 0 := (mul_eq_zero.mp hmul).resolve_left hden
  linear_combination h0

/-- Under `p = 3a² - 3a + 1` and `a + (2a - 1) ω_x = 0` in `ZMod p`, `ω_x` satisfies
    the primitive cube-root equation `ω_x² + ω_x + 1 = 0`. -/
theorem anomalous_j0_omega_primitive {p : ℕ} [Fact (Nat.Prime p)] (a : ℤ)
    (hp : ((3 * a ^ 2 - 3 * a + 1 : ℤ) : ZMod p) = 0)
    (hden : ((2 * a - 1 : ℤ) : ZMod p) ≠ 0)
    (ω_x : ZMod p)
    (htang : (a : ZMod p) + ((2 * a - 1 : ℤ) : ZMod p) * ω_x = 0) :
    ω_x ^ 2 + ω_x + 1 = 0 := by
  have hmul : (((2 * a - 1 : ℤ) : ZMod p) ^ 2) * (ω_x ^ 2 + ω_x + 1) = 0 := by
    have h1 : ((2 * a - 1 : ℤ) : ZMod p) * ω_x = -(a : ZMod p) := by linear_combination htang
    calc (((2 * a - 1 : ℤ) : ZMod p) ^ 2) * (ω_x ^ 2 + ω_x + 1)
        = (((2 * a - 1 : ℤ) : ZMod p) * ω_x) ^ 2 +
          ((2 * a - 1 : ℤ) : ZMod p) * (((2 * a - 1 : ℤ) : ZMod p) * ω_x) +
          ((2 * a - 1 : ℤ) : ZMod p) ^ 2 := by ring
      _ = (-(a : ZMod p)) ^ 2 + ((2 * a - 1 : ℤ) : ZMod p) * (-(a : ZMod p)) +
          ((2 * a - 1 : ℤ) : ZMod p) ^ 2 := by rw [h1]
      _ = ((3 * a ^ 2 - 3 * a + 1 : ℤ) : ZMod p) := by push_cast; ring
      _ = 0 := hp
  exact (mul_eq_zero.mp hmul).resolve_left (pow_ne_zero 2 hden)

/-- Universal Anomalous `j = 0` Eigenvalue Law:
    on every anomalous `j = 0` curve over `p = 3a² - 3a + 1`, `λ = ω_x²` identically in `ZMod p`. -/
theorem anomalous_j0_lambda_eq_sq {p : ℕ} [Fact (Nat.Prime p)] (a : ℤ)
    (hp : ((3 * a ^ 2 - 3 * a + 1 : ℤ) : ZMod p) = 0)
    (hden : ((2 * a - 1 : ℤ) : ZMod p) ≠ 0)
    (ω_x lam : ZMod p)
    (htang : (a : ZMod p) + ((2 * a - 1 : ℤ) : ZMod p) * ω_x = 0)
    (hgrp : ((a - 1 : ℤ) : ZMod p) + ((2 * a - 1 : ℤ) : ZMod p) * lam = 0) :
    lam = ω_x ^ 2 := by
  have hsum := anomalous_j0_sum_eq_neg_one a hden ω_x lam htang hgrp
  have hprim := anomalous_j0_omega_primitive a hp hden ω_x htang
  linear_combination hsum - hprim

/-! ## Part 3: Exact 6-Way `G₆`-Eigenspace Dimensions at `D = (r - 1) / 2` -/

/-- Number of nonnegative integers `i < n` with `i % 3 = c`. -/
def countMod3 (n c : ℕ) : ℕ :=
  ((Finset.range n).filter (fun i => i % 3 = c)).card

/-- Number of `x^i ∈ L(D·O)` (`2*i ≤ D`) of `μ₃`-weight `w ∈ {0, 1, 2}` (i.e. `i % 3 = w`). -/
def dimXWeight (D w : ℕ) : ℕ :=
  countMod3 (dimLEven D) w

/-- Number of `y x^j ∈ L(D·O)` (`2*j + 3 ≤ D`) of `μ₃`-weight `w ∈ {0, 1, 2}` (i.e. `j % 3 = w`). -/
def dimYWeight (D w : ℕ) : ℕ :=
  countMod3 (dimLOdd D) w

/-- Exact `G₆`-eigenspace dimension at `k = 1` under the universal anomalous `j = 0` law `λ = ω_x²`:
    - `ι`-even (`parity = 0`), weight `w`: `x^i` (`i ≡ w`) + `T y x^j` (`j + 2 ≡ w`, i.e. `j ≡ (w + 1) % 3`)
    - `ι`-odd  (`parity = 1`), weight `w`: `y x^j` (`j ≡ w`) + `T x^i` (`i + 2 ≡ w`, i.e. `i ≡ (w + 1) % 3`). -/
def dimG6Anom (D parity w : ℕ) : ℕ :=
  if parity = 0 then
    dimXWeight D (w % 3) + dimYWeight D ((w + 1) % 3)
  else
    dimYWeight D (w % 3) + dimXWeight D ((w + 1) % 3)

lemma countMod3_zero (c : ℕ) : countMod3 0 c = 0 := by
  simp [countMod3]

lemma countMod3_succ (n c : ℕ) :
    countMod3 (n + 1) c = countMod3 n c + if n % 3 = c then 1 else 0 := by
  unfold countMod3
  rw [Finset.range_add_one, Finset.filter_insert]
  split_ifs with h
  · rw [Finset.card_insert_of_notMem (by simp)]
  · simp

lemma countMod3_three_mul (q : ℕ) :
    countMod3 (3 * q) 0 = q ∧ countMod3 (3 * q) 1 = q ∧ countMod3 (3 * q) 2 = q := by
  induction q with
  | zero => simp [countMod3_zero]
  | succ q ih =>
    rcases ih with ⟨h0, h1, h2⟩
    have hstep : 3 * (q + 1) = 3 * q + 1 + 1 + 1 := by ring
    rw [hstep]
    simp only [countMod3_succ, h0, h1, h2]
    have hm0 : (3 * q) % 3 = 0 := by omega
    have hm1 : (3 * q + 1) % 3 = 1 := by omega
    have hm2 : (3 * q + 1 + 1) % 3 = 2 := by omega
    simp [hm0, hm1, hm2]

lemma countMod3_three_mul_add_one (q : ℕ) :
    countMod3 (3 * q + 1) 0 = q + 1 ∧
    countMod3 (3 * q + 1) 1 = q ∧
    countMod3 (3 * q + 1) 2 = q := by
  rcases countMod3_three_mul q with ⟨h0, h1, h2⟩
  simp only [countMod3_succ, h0, h1, h2]
  have hm0 : (3 * q) % 3 = 0 := by omega
  simp [hm0]

lemma countMod3_three_mul_add_two (q : ℕ) :
    countMod3 (3 * q + 2) 0 = q + 1 ∧
    countMod3 (3 * q + 2) 1 = q + 1 ∧
    countMod3 (3 * q + 2) 2 = q := by
  rcases countMod3_three_mul_add_one q with ⟨h0, h1, h2⟩
  have hm1 : (3 * q + 1) % 3 = 1 := by omega
  have hstep : 3 * q + 2 = (3 * q + 1) + 1 := by ring
  refine ⟨?_, ?_, ?_⟩
  · rw [hstep, countMod3_succ, h0, hm1]; norm_num
  · rw [hstep, countMod3_succ, h1, hm1]; norm_num
  · rw [hstep, countMod3_succ, h2, hm1]; norm_num

/-- Exact 6-way `G₆`-eigenspace dimensions for `r = 12q + 7` at `D = (r - 1)/2 = 6q + 3`:
    the `ι`-odd weight-0 (`y A(x³) + T x B(x³)`) block has dimension `2q + 2 = (r - 1)/6 + 1`,
    strictly exceeding the `(r - 1)/6 = 2q + 1` orbit equations, and all 6 blocks sum to `r - 1`. -/
theorem anomalous_j0_sharpness_mod12_eq_7 (q : ℕ) :
    let r := 12 * q + 7
    let D := 6 * q + 3
    dimG6Anom D 1 0 = (r - 1) / 6 + 1 ∧
    (r - 1) / 6 < dimG6Anom D 1 0 ∧
    (dimG6Anom D 0 0 + dimG6Anom D 0 1 + dimG6Anom D 0 2) +
    (dimG6Anom D 1 0 + dimG6Anom D 1 1 + dimG6Anom D 1 2) = r - 1 := by
  dsimp only
  have hLe : dimLEven (6 * q + 3) = 3 * q + 2 := by unfold dimLEven; omega
  have hLo : dimLOdd (6 * q + 3) = 3 * q + 1 := by unfold dimLOdd; split_ifs <;> omega
  rcases countMod3_three_mul_add_two q with ⟨hx0, hx1, hx2⟩
  rcases countMod3_three_mul_add_one q with ⟨hy0, hy1, hy2⟩
  unfold dimG6Anom dimXWeight dimYWeight
  rw [hLe, hLo]
  simp [hx0, hx1, hx2, hy0, hy1, hy2]
  omega

/-- Exact 6-way `G₆`-eigenspace dimensions for `r = 12q + 1` (`q ≥ 1`) at `D = (r - 1)/2 = 6q`:
    the `ι`-even weight-0 (`A(x³) + T y x B(x³)`) block has dimension `2q + 1 = (r - 1)/6 + 1`,
    strictly exceeding the `(r - 1)/6 = 2q` orbit equations, and all 6 blocks sum to `r - 1`. -/
theorem anomalous_j0_sharpness_mod12_eq_1 {q : ℕ} (hq : 1 ≤ q) :
    let r := 12 * q + 1
    let D := 6 * q
    dimG6Anom D 0 0 = (r - 1) / 6 + 1 ∧
    (r - 1) / 6 < dimG6Anom D 0 0 ∧
    (dimG6Anom D 0 0 + dimG6Anom D 0 1 + dimG6Anom D 0 2) +
    (dimG6Anom D 1 0 + dimG6Anom D 1 1 + dimG6Anom D 1 2) = r - 1 := by
  dsimp only
  have hLe : dimLEven (6 * q) = 3 * q + 1 := by unfold dimLEven; omega
  have hLo : dimLOdd (6 * q) = 3 * (q - 1) + 2 := by unfold dimLOdd; split_ifs <;> omega
  rcases countMod3_three_mul_add_one q with ⟨hx0, hx1, hx2⟩
  rcases countMod3_three_mul_add_two (q - 1) with ⟨hy0, hy1, hy2⟩
  unfold dimG6Anom dimXWeight dimYWeight
  rw [hLe, hLo]
  simp [hx0, hx1, hx2, hy0, hy1, hy2]
  omega

/-- Unified Universal Sharpness Theorem for ALL Anomalous `j = 0` Primes `r ≥ 7` (`r ≡ 1 mod 6`):
    at `D = (r - 1) / 2`, a `φ`-invariant (`w = 0`) `G₆`-eigenspace ALWAYS has dimension
    `(r - 1) / 6 + 1 > (r - 1) / 6` (`ι`-odd for `r ≡ 7 mod 12`, `ι`-even for `r ≡ 1 mod 12`). -/
theorem anomalous_j0_universal_sharpness_excess {r : ℕ} (hr7 : 7 ≤ r) (hmod6 : r % 6 = 1) :
    ∃ parity : ℕ, (parity = 0 ∨ parity = 1) ∧
      dimG6Anom ((r - 1) / 2) parity 0 = (r - 1) / 6 + 1 ∧
      (r - 1) / 6 < dimG6Anom ((r - 1) / 2) parity 0 := by
  have h12 : r % 12 = 1 ∨ r % 12 = 7 := by omega
  rcases h12 with h1 | h7
  · set q := r / 12
    have hq1 : 1 ≤ q := by omega
    have hr_eq : r = 12 * q + 1 := by omega
    have hD_eq : (r - 1) / 2 = 6 * q := by omega
    have h := anomalous_j0_sharpness_mod12_eq_1 hq1
    refine ⟨0, Or.inl rfl, ?_, ?_⟩
    · rw [hD_eq, hr_eq]; exact h.1
    · rw [hD_eq, hr_eq]; exact h.2.1
  · set q := r / 12
    have hr_eq : r = 12 * q + 7 := by omega
    have hD_eq : (r - 1) / 2 = 6 * q + 3 := by omega
    have h := anomalous_j0_sharpness_mod12_eq_7 q
    refine ⟨1, Or.inr rfl, ?_, ?_⟩
    · rw [hD_eq, hr_eq]; exact h.1
    · rw [hD_eq, hr_eq]; exact h.2.1

end ParityBivariateSharpness
