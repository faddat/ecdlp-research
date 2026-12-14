import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic

/-!
# Frobenius–Lucas Trace Recurrence, All-Extensions Hasse Bound, Divisibility Tower,
# and Exact Quartic / Sextic Twist Factorizations for Elliptic Curves over `F_{p^n}`

Zero-sorry Lean 4 formalization proving purely algebraically over `ℤ` and `ℝ`:
1. **Lucas–Frobenius Coupled System & Discriminant Identity:**
   - `frobTrace p t n` (`t_0 = 2, t_1 = t, t_{n+2} = t * t_{n+1} - p * t_n`) and
     `frobU p t n` (`u_0 = 0, u_1 = 1, u_{n+2} = t * u_{n+1} - p * u_n`).
   - `lucas_step_system`: `2 * t_{n+1} = t * t_n + (t^2 - 4p) * u_n` and `2 * u_{n+1} = t_n + t * u_n`.
   - `lucas_discriminant_identity`: `t_n ^ 2 - (t ^ 2 - 4 * p) * u_n ^ 2 = 4 * p ^ n` for all `n`.
   - `lucas_add_formula`, `lucas_symmetric_recurrence`, and exact subsequence composition
     `frobTrace_mul_eq_compose`: `frobTrace p t (m * k) = frobTrace (p ^ m) (frobTrace p t m) k`.
2. **All-Extensions Hasse–Weil Bound (No Complex Roots Needed):**
   - `hasse_trace_sq_all_extensions`: `t^2 ≤ 4*p → (frobTrace p t n)^2 ≤ 4 * p^n` for every `n`.
   - `hasse_trace_abs_all_extensions`: `|(frobTrace p t n : ℝ)| ≤ 2 * √(p^n)`.
   - `hasse_extOrder_bounds`: `(√(p^n) - 1)^2 ≤ #E(F_{p^n}) ≤ (√(p^n) + 1)^2` and positivity
     `extOrder_pos_of_hasse` for all `p ≥ 2, n ≥ 1`.
3. **Exact Extension-Order Divisibility Tower (`#E(F_{p^m}) ∣ #E(F_{p^n})`):**
   - `extOrder_one_dvd_extOrder`: `extOrder p t 1 ∣ extOrder p t n` for all `n`.
   - `extOrder_dvd_extOrder_mul` & `extOrder_dvd_of_dvd`: `m ∣ n → extOrder p t m ∣ extOrder p t n`.
4. **Exact Twist Factorizations & Supersingular Periodicity:**
   - Quadratic twist duality: `curve_plus_quad_twist`, `extOrder_two_eq_curve_mul_twist`,
     `frobTrace_neg_trace`, and `extOrder_even_twist_eq` (`#E(F_{p^{2k}}) = #E^d(F_{p^{2k}})`).
   - `j = 1728` quartic-twist factorization (`p = a^2 + b^2`):
     `extOrder p (2*a) 4 = ∏_{s ∈ {±2a, ±2b}} extOrder p s 1`.
   - `j = 0` cubic- and sextic-twist factorizations (`4*p = A^2 + 3*B^2`):
     `extOrder p A 3` and `extOrder p A 6` split into the exact 3 cubic / 6 sextic twist orders.
   - Supersingular (`t = 0`) exact closed forms over odd and even extensions:
     `extOrder p 0 (2*k + 1) = p^(2*k + 1) + 1` and `extOrder p 0 (2*k) = (p^k - (-1)^k)^2`.
-/

namespace FrobeniusLucasTower

/-! ## Section 1: Frobenius–Lucas Sequences and Exact Algebraic Identities -/

/-- Frobenius trace sequence `t_n` over `F_{p^n}` defined by `t_0 = 2`, `t_1 = t`,
    `t_{n+2} = t * t_{n+1} - p * t_n`. -/
def frobTrace (p t : ℤ) : ℕ → ℤ
  | 0 => 2
  | 1 => t
  | n + 2 => t * frobTrace p t (n + 1) - p * frobTrace p t n

/-- Companion Lucas sequence `u_n` (`u_0 = 0`, `u_1 = 1`, `u_{n+2} = t * u_{n+1} - p * u_n`). -/
def frobU (p t : ℤ) : ℕ → ℤ
  | 0 => 0
  | 1 => 1
  | n + 2 => t * frobU p t (n + 1) - p * frobU p t n

/-- Elliptic-curve point count over `F_{p^n}`: `#E(F_{p^n}) = p^n + 1 - t_n`. -/
def extOrder (p t : ℤ) (n : ℕ) : ℤ :=
  p ^ n + 1 - frobTrace p t n

@[simp] lemma frobTrace_zero (p t : ℤ) : frobTrace p t 0 = 2 := rfl
@[simp] lemma frobTrace_one (p t : ℤ) : frobTrace p t 1 = t := rfl
lemma frobTrace_succ_succ (p t : ℤ) (n : ℕ) :
    frobTrace p t (n + 2) = t * frobTrace p t (n + 1) - p * frobTrace p t n := rfl

@[simp] lemma frobU_zero (p t : ℤ) : frobU p t 0 = 0 := rfl
@[simp] lemma frobU_one (p t : ℤ) : frobU p t 1 = 1 := rfl
lemma frobU_succ_succ (p t : ℤ) (n : ℕ) :
    frobU p t (n + 2) = t * frobU p t (n + 1) - p * frobU p t n := rfl

theorem frobTrace_two (p t : ℤ) : frobTrace p t 2 = t ^ 2 - 2 * p := by
  simp [frobTrace]; ring

theorem frobTrace_three (p t : ℤ) : frobTrace p t 3 = t ^ 3 - 3 * p * t := by
  simp [frobTrace]; ring

theorem frobTrace_four (p t : ℤ) : frobTrace p t 4 = t ^ 4 - 4 * p * t ^ 2 + 2 * p ^ 2 := by
  simp [frobTrace]; ring

theorem frobTrace_six (p t : ℤ) :
    frobTrace p t 6 = t ^ 6 - 6 * p * t ^ 4 + 9 * p ^ 2 * t ^ 2 - 2 * p ^ 3 := by
  simp [frobTrace]; ring

/-- Coupled first-order step system for `(frobTrace, frobU)`. -/
theorem lucas_step_system (p t : ℤ) (n : ℕ) :
    2 * frobTrace p t (n + 1) = t * frobTrace p t n + (t ^ 2 - 4 * p) * frobU p t n ∧
    2 * frobU p t (n + 1) = frobTrace p t n + t * frobU p t n := by
  induction n with
  | zero =>
    constructor
    · simp [frobTrace, frobU]; ring
    · simp [frobTrace, frobU]
  | succ k ih =>
    rcases ih with ⟨hT, hU⟩
    constructor
    · rw [frobTrace_succ_succ]
      have h2 : 2 * (2 * (t * frobTrace p t (k + 1) - p * frobTrace p t k)) =
          2 * (t * frobTrace p t (k + 1) + (t ^ 2 - 4 * p) * frobU p t (k + 1)) := by
        linear_combination t * hT - (t ^ 2 - 4 * p) * hU
      linarith
    · rw [frobU_succ_succ]
      have h2 : 2 * (2 * (t * frobU p t (k + 1) - p * frobU p t k)) =
          2 * (frobTrace p t (k + 1) + t * frobU p t (k + 1)) := by
        linear_combination t * hU - hT
      linarith

/-- Exact Lucas–Discriminant Identity: `t_n^2 - (t^2 - 4p) u_n^2 = 4 p^n` for all `n`. -/
theorem lucas_discriminant_identity (p t : ℤ) (n : ℕ) :
    frobTrace p t n ^ 2 - (t ^ 2 - 4 * p) * frobU p t n ^ 2 = 4 * p ^ n := by
  induction n with
  | zero => simp [frobTrace, frobU]
  | succ k ih =>
    rcases lucas_step_system p t k with ⟨hT, hU⟩
    have h4 : 4 * (frobTrace p t (k + 1) ^ 2 - (t ^ 2 - 4 * p) * frobU p t (k + 1) ^ 2) =
        4 * (4 * p ^ (k + 1)) := by
      have hmul : (2 * frobTrace p t (k + 1)) ^ 2 - (t ^ 2 - 4 * p) * (2 * frobU p t (k + 1)) ^ 2 =
          4 * p * (frobTrace p t k ^ 2 - (t ^ 2 - 4 * p) * frobU p t k ^ 2) := by
        rw [hT, hU]
        ring
      rw [ih] at hmul
      linarith [pow_succ p k]
    linarith

/-- Exact addition formulas for `(frobTrace, frobU)` at `m + k`. -/
theorem lucas_add_formula (p t : ℤ) (m k : ℕ) :
    2 * frobTrace p t (m + k) =
      frobTrace p t m * frobTrace p t k + (t ^ 2 - 4 * p) * frobU p t m * frobU p t k ∧
    2 * frobU p t (m + k) =
      frobTrace p t m * frobU p t k + frobU p t m * frobTrace p t k := by
  induction k using Nat.strong_induction_on with
  | ind k ih =>
    match k with
    | 0 =>
      constructor
      · simp [frobTrace, frobU]; ring
      · simp [frobTrace, frobU]; ring
    | 1 =>
      rcases lucas_step_system p t m with ⟨h1, h2⟩
      constructor
      · simp only [frobTrace_one, frobU_one]; linarith
      · simp only [frobTrace_one, frobU_one]; linarith
    | n + 2 =>
      have ih1 := ih (n + 1) (by omega)
      have ih0 := ih n (by omega)
      have hidx : m + (n + 2) = (m + n) + 2 := by omega
      have hidx1 : m + (n + 1) = (m + n) + 1 := by omega
      constructor
      · rw [hidx, frobTrace_succ_succ, ← hidx1, frobTrace_succ_succ, frobU_succ_succ]
        linear_combination t * ih1.1 - p * ih0.1
      · rw [hidx, frobU_succ_succ, ← hidx1, frobTrace_succ_succ, frobU_succ_succ]
        linear_combination t * ih1.2 - p * ih0.2

/-- Exact `m`-step symmetric recurrence: `t_{a + 2m} = t_m * t_{a + m} - p^m * t_a`. -/
theorem lucas_symmetric_recurrence (p t : ℤ) (m a : ℕ) :
    frobTrace p t (a + 2 * m) =
      frobTrace p t m * frobTrace p t (a + m) - p ^ m * frobTrace p t a := by
  have h1 := lucas_add_formula p t a m
  have h2 := lucas_add_formula p t (a + m) m
  have hdisc := lucas_discriminant_identity p t m
  have hidx : a + 2 * m = (a + m) + m := by omega
  rw [hidx]
  have h4 : 4 * frobTrace p t ((a + m) + m) =
      4 * (frobTrace p t m * frobTrace p t (a + m) - p ^ m * frobTrace p t a) := by
    have ha := h2.1
    have hb := h1.1
    have hc := h1.2
    linear_combination 2 * ha - frobTrace p t m * hb + (t ^ 2 - 4 * p) * frobU p t m * hc -
      frobTrace p t a * hdisc
  linarith

/-- **Exact Subsequence Composition Theorem:**
    Stepping `frobTrace p t` by `m` reproduces `frobTrace (p^m) (frobTrace p t m)`. -/
theorem frobTrace_mul_eq_compose (p t : ℤ) (m k : ℕ) :
    frobTrace p t (m * k) = frobTrace (p ^ m) (frobTrace p t m) k := by
  induction k using Nat.strong_induction_on with
  | ind k ih =>
    match k with
    | 0 => simp [frobTrace]
    | 1 => simp [frobTrace]
    | n + 2 =>
      have ih1 := ih (n + 1) (by omega)
      have ih0 := ih n (by omega)
      have hidx : m * (n + 2) = m * n + 2 * m := by ring
      have hidx1 : m * (n + 1) = m * n + m := by ring
      rw [hidx, lucas_symmetric_recurrence p t m (m * n), ← hidx1, ih1, ih0, frobTrace_succ_succ]

/-! ## Section 2: All-Extensions Hasse–Weil Bound -/

/-- **All-Extensions Hasse Trace-Square Bound:**
    If `t^2 ≤ 4 * p`, then `(frobTrace p t n)^2 ≤ 4 * p^n` for EVERY `n : ℕ`. -/
theorem hasse_trace_sq_all_extensions {p t : ℤ} (hhasse : t ^ 2 ≤ 4 * p) (n : ℕ) :
    frobTrace p t n ^ 2 ≤ 4 * p ^ n := by
  have hdisc := lucas_discriminant_identity p t n
  have hnonpos : (t ^ 2 - 4 * p) * frobU p t n ^ 2 ≤ 0 :=
    mul_nonpos_of_nonpos_of_nonneg (by linarith) (sq_nonneg _)
  linarith

/-- Real absolute-value Hasse bound over `F_{p^n}`: `|t_n| ≤ 2 * √(p^n)`. -/
theorem hasse_trace_abs_all_extensions {p t : ℤ} (hp : 0 ≤ p) (hhasse : t ^ 2 ≤ 4 * p) (n : ℕ) :
    |(frobTrace p t n : ℝ)| ≤ 2 * Real.sqrt ((p : ℝ) ^ n) := by
  have hsq_int : frobTrace p t n ^ 2 ≤ 4 * p ^ n := hasse_trace_sq_all_extensions hhasse n
  have hsq : (frobTrace p t n : ℝ) ^ 2 ≤ (2 * Real.sqrt ((p : ℝ) ^ n)) ^ 2 := by
    have hpn : (0 : ℝ) ≤ (p : ℝ) ^ n := pow_nonneg (by exact_mod_cast hp) n
    have hcast : (frobTrace p t n : ℝ) ^ 2 ≤ 4 * (p : ℝ) ^ n := by exact_mod_cast hsq_int
    rw [mul_pow, Real.sq_sqrt hpn]
    linarith
  have hrhs : 0 ≤ 2 * Real.sqrt ((p : ℝ) ^ n) := by positivity
  exact abs_le_of_sq_le_sq hsq hrhs

/-- Exact Hasse interval bounds on `#E(F_{p^n})` for every extension degree `n`:
    `(√(p^n) - 1)^2 ≤ #E(F_{p^n}) ≤ (√(p^n) + 1)^2`. -/
theorem hasse_extOrder_bounds {p t : ℤ} (hp : 0 ≤ p) (hhasse : t ^ 2 ≤ 4 * p) (n : ℕ) :
    (Real.sqrt ((p : ℝ) ^ n) - 1) ^ 2 ≤ (extOrder p t n : ℝ) ∧
    (extOrder p t n : ℝ) ≤ (Real.sqrt ((p : ℝ) ^ n) + 1) ^ 2 := by
  have habs := hasse_trace_abs_all_extensions hp hhasse n
  have hle := abs_le.mp habs
  have hpn : (0 : ℝ) ≤ (p : ℝ) ^ n := pow_nonneg (by exact_mod_cast hp) n
  have hsq : Real.sqrt ((p : ℝ) ^ n) ^ 2 = (p : ℝ) ^ n := Real.sq_sqrt hpn
  have heq : (extOrder p t n : ℝ) = (p : ℝ) ^ n + 1 - (frobTrace p t n : ℝ) := by
    unfold extOrder
    push_cast
    ring
  constructor <;> nlinarith

/-- Strict positivity of `#E(F_{p^n})` for every `p ≥ 2`, `t^2 ≤ 4*p`, and `n ≥ 1`. -/
theorem extOrder_pos_of_hasse {p t : ℤ} (hp : 2 ≤ p) (hhasse : t ^ 2 ≤ 4 * p)
    {n : ℕ} (hn : 1 ≤ n) :
    0 < extOrder p t n := by
  have hsq := hasse_trace_sq_all_extensions hhasse n
  have hpn : 2 ≤ p ^ n := by
    have h1 : (2 : ℤ) ^ 1 ≤ p ^ 1 := by simpa using hp
    calc (2 : ℤ) = 2 ^ 1 := by norm_num
      _ ≤ p ^ 1 := h1
      _ ≤ p ^ n := pow_le_pow_right₀ (by omega) hn
  unfold extOrder
  -- If p^n + 1 <= t_n then (p^n + 1)^2 <= t_n^2 <= 4 * p^n, so (p^n - 1)^2 <= 0, contradicting p^n >= 2!
  by_contra hle
  push_neg at hle
  have hle' : p ^ n + 1 ≤ frobTrace p t n := by linarith
  have hsq2 : (p ^ n + 1) ^ 2 ≤ frobTrace p t n ^ 2 := by nlinarith
  nlinarith

/-! ## Section 3: Exact Extension-Order Divisibility Tower -/

/-- Base divisibility: `#E(F_p) ∣ #E(F_{p^n})` for EVERY `n : ℕ`. -/
theorem extOrder_one_dvd_extOrder (p t : ℤ) (n : ℕ) :
    extOrder p t 1 ∣ extOrder p t n := by
  induction n using Nat.strong_induction_on with
  | ind n ih =>
    match n with
    | 0 =>
      simp [extOrder, frobTrace]
    | 1 =>
      exact dvd_refl _
    | k + 2 =>
      have hd1 := ih (k + 1) (by omega)
      have hd0 := ih k (by omega)
      rcases hd1 with ⟨q1, hq1⟩
      rcases hd0 with ⟨q0, hq0⟩
      refine ⟨t * q1 - p * q0 + p ^ (k + 1) + 1, ?_⟩
      -- Pure ring identity using extOrder p t 1 = p + 1 - t!
      have h1 : extOrder p t 1 = p + 1 - t := by simp [extOrder, frobTrace]
      have h2 : extOrder p t (k + 2) = p ^ (k + 2) + 1 - (t * frobTrace p t (k + 1) - p * frobTrace p t k) := rfl
      have h3 : extOrder p t (k + 1) = p ^ (k + 1) + 1 - frobTrace p t (k + 1) := rfl
      have h4 : extOrder p t k = p ^ k + 1 - frobTrace p t k := rfl
      rw [h3, h1] at hq1
      rw [h4, h1] at hq0
      rw [h2, h1]
      have hpow2 : p ^ (k + 2) = p * p ^ (k + 1) := by ring
      have hpow1 : p ^ (k + 1) = p * p ^ k := by ring
      linear_combination t * hq1 - p * hq0 + hpow2 - p * hpow1 + p * hpow1

/-- Multiplicative divisibility tower: `#E(F_{p^m}) ∣ #E(F_{p^{m*k}})` for ALL `m, k : ℕ`. -/
theorem extOrder_dvd_extOrder_mul (p t : ℤ) (m k : ℕ) :
    extOrder p t m ∣ extOrder p t (m * k) := by
  have h1 : extOrder p t m = extOrder (p ^ m) (frobTrace p t m) 1 := by
    simp [extOrder, frobTrace]
  have h2 : extOrder p t (m * k) = extOrder (p ^ m) (frobTrace p t m) k := by
    unfold extOrder
    rw [pow_mul, frobTrace_mul_eq_compose]
  rw [h1, h2]
  exact extOrder_one_dvd_extOrder (p ^ m) (frobTrace p t m) k

/-- General divisibility tower: if `m ∣ n`, then `#E(F_{p^m}) ∣ #E(F_{p^n})`. -/
theorem extOrder_dvd_of_dvd (p t : ℤ) {m n : ℕ} (hmn : m ∣ n) :
    extOrder p t m ∣ extOrder p t n := by
  rcases hmn with ⟨k, rfl⟩
  exact extOrder_dvd_extOrder_mul p t m k

/-! ## Section 4: Exact Twist Factorizations and Supersingular Periodicity -/

/-- Quadratic-twist sum law: `#E(F_p) + #E^d(F_p) = 2 * (p + 1)`. -/
theorem curve_plus_quad_twist (p t : ℤ) :
    extOrder p t 1 + extOrder p (-t) 1 = 2 * (p + 1) := by
  simp [extOrder, frobTrace]
  ring

/-- Quadratic extension factorization: `#E(F_{p^2}) = #E(F_p) * #E^d(F_p)`. -/
theorem extOrder_two_eq_curve_mul_twist (p t : ℤ) :
    extOrder p t 2 = extOrder p t 1 * extOrder p (-t) 1 := by
  simp [extOrder, frobTrace_two]
  ring

/-- Trace sign symmetry under quadratic twist: `t_n(-t) = (-1)^n * t_n(t)`. -/
theorem frobTrace_neg_trace (p t : ℤ) (n : ℕ) :
    frobTrace p (-t) n = (-1 : ℤ) ^ n * frobTrace p t n := by
  induction n using Nat.strong_induction_on with
  | ind n ih =>
    match n with
    | 0 => simp [frobTrace]
    | 1 => simp [frobTrace]
    | k + 2 =>
      have ih1 := ih (k + 1) (by omega)
      have ih0 := ih k (by omega)
      rw [frobTrace_succ_succ, frobTrace_succ_succ, ih1, ih0]
      have hpow2 : (-1 : ℤ) ^ (k + 2) = (-1 : ℤ) ^ k := by ring
      have hpow1 : (-1 : ℤ) ^ (k + 1) = -((-1 : ℤ) ^ k) := by ring
      rw [hpow2, hpow1]
      ring

/-- Every curve and its quadratic twist have IDENTICAL order over every even extension `F_{p^{2k}}`. -/
theorem extOrder_even_twist_eq (p t : ℤ) (k : ℕ) :
    extOrder p (-t) (2 * k) = extOrder p t (2 * k) := by
  unfold extOrder
  rw [frobTrace_neg_trace]
  have h1 : (-1 : ℤ) ^ (2 * k) = 1 := by
    rw [pow_mul]
    norm_num
  rw [h1, one_mul]

/-- Exact cubic extension factorization for any curve:
    `#E(F_{p^3}) = #E(F_p) * ((p + 1)^2 + (p + 1)*t + t^2 - 3*p)`. -/
theorem extOrder_three_factorization (p t : ℤ) :
    extOrder p t 3 = extOrder p t 1 * ((p + 1) ^ 2 + (p + 1) * t + t ^ 2 - 3 * p) := by
  simp [extOrder, frobTrace_three]
  ring

/-- **`j = 1728` Quartic-Twist Factorization (`p = a^2 + b^2`, trace `t = 2a`):**
    `#E(F_{p^4})` equals the exact product of all four quartic-twist orders over `F_p`. -/
theorem j1728_quartic_twist_factorization {p a b : ℤ} (hp : p = a ^ 2 + b ^ 2) :
    extOrder p (2 * a) 4 =
      extOrder p (2 * a) 1 * extOrder p (-(2 * a)) 1 *
      extOrder p (2 * b) 1 * extOrder p (-(2 * b)) 1 := by
  simp only [extOrder, frobTrace_four, frobTrace_one]
  subst hp
  ring

/-- **`j = 0` Cubic-Twist Factorization (`4*p = A^2 + 3*B^2`):**
    Writing `2 * t₁ = A + 3*B` and `2 * t₂ = A - 3*B`, `#E(F_{p^3})` splits into the exact
    product of the three cubic-twist orders over `F_p`. -/
theorem j0_cubic_twist_factorization {p A B t₁ t₂ : ℤ}
    (hp : 4 * p = A ^ 2 + 3 * B ^ 2)
    (ht₁ : 2 * t₁ = A + 3 * B) (ht₂ : 2 * t₂ = A - 3 * B) :
    extOrder p A 3 =
      extOrder p A 1 * extOrder p (-t₁) 1 * extOrder p (-t₂) 1 := by
  simp only [extOrder, frobTrace_three, frobTrace_one]
  have hsum : t₁ + t₂ = A := by linarith
  have hprod : 4 * (t₁ * t₂) = 4 * A ^ 2 - 12 * p := by
    have h1 : (2 * t₁) * (2 * t₂) = (A + 3 * B) * (A - 3 * B) := by rw [ht₁, ht₂]
    nlinarith
  have hprod' : t₁ * t₂ = A ^ 2 - 3 * p := by linarith
  have hgoal : p ^ 3 + 1 - (A ^ 3 - 3 * p * A) =
      (p + 1 - A) * ((p + 1) ^ 2 + (p + 1) * (t₁ + t₂) + t₁ * t₂) := by
    rw [hsum, hprod']
    ring
  rw [hgoal]
  ring

/-- **`j = 0` Sextic-Twist Factorization (`4*p = A^2 + 3*B^2`):**
    `#E(F_{p^6})` equals the exact product of all SIX sextic-twist orders over `F_p`. -/
theorem j0_sextic_twist_factorization {p A B t₁ t₂ : ℤ}
    (hp : 4 * p = A ^ 2 + 3 * B ^ 2)
    (ht₁ : 2 * t₁ = A + 3 * B) (ht₂ : 2 * t₂ = A - 3 * B) :
    extOrder p A 6 =
      extOrder p A 1 * extOrder p (-A) 1 *
      extOrder p t₁ 1 * extOrder p (-t₁) 1 *
      extOrder p t₂ 1 * extOrder p (-t₂) 1 := by
  have h6 : extOrder p A 6 = extOrder (p ^ 3) (frobTrace p A 3) 2 := by
    unfold extOrder
    have hmul : (6 : ℕ) = 3 * 2 := by norm_num
    rw [hmul, pow_mul, frobTrace_mul_eq_compose]
  rw [h6, extOrder_two_eq_curve_mul_twist]
  have hc1 : extOrder (p ^ 3) (frobTrace p A 3) 1 = extOrder p A 3 := by
    simp [extOrder, frobTrace]
  have hc2 : extOrder (p ^ 3) (-frobTrace p A 3) 1 = extOrder p (-A) 3 := by
    simp only [extOrder, frobTrace_one]
    have hneg := frobTrace_neg_trace p A 3
    have hm1 : (-1 : ℤ) ^ 3 = -1 := by norm_num
    rw [hm1] at hneg
    linarith
  rw [hc1, hc2]
  have hpos := j0_cubic_twist_factorization hp ht₁ ht₂
  have hp_neg : 4 * p = (-A) ^ 2 + 3 * (-B) ^ 2 := by linarith
  have ht₁_neg : 2 * (-t₁) = (-A) + 3 * (-B) := by linarith
  have ht₂_neg : 2 * (-t₂) = (-A) - 3 * (-B) := by linarith
  have hneg := j0_cubic_twist_factorization hp_neg ht₁_neg ht₂_neg
  rw [hpos, hneg]
  simp only [neg_neg]
  ring

/-- Supersingular (`t = 0`) odd-extension trace vanishes identically: `t_{2k+1} = 0`. -/
theorem supersingular_trace_odd (p : ℤ) (k : ℕ) :
    frobTrace p 0 (2 * k + 1) = 0 := by
  induction k with
  | zero => simp [frobTrace]
  | succ m ih =>
    have hidx : 2 * (m + 1) + 1 = (2 * m + 1) + 2 := by omega
    rw [hidx, frobTrace_succ_succ, ih]
    ring

/-- Supersingular (`t = 0`) even-extension trace closed form: `t_{2k} = 2 * (-p)^k`. -/
theorem supersingular_trace_even (p : ℤ) (k : ℕ) :
    frobTrace p 0 (2 * k) = 2 * (-p) ^ k := by
  induction k with
  | zero => simp [frobTrace]
  | succ m ih =>
    have hidx : 2 * (m + 1) = (2 * m) + 2 := by omega
    rw [hidx, frobTrace_succ_succ, ih, pow_succ]
    ring

/-- Supersingular (`t = 0`) exact extension-order closed forms:
    `#E(F_{p^{2k+1}}) = p^{2k+1} + 1` and `#E(F_{p^{2k}}) = (p^k - (-1)^k)^2`. -/
theorem supersingular_extOrder_closed_form (p : ℤ) (k : ℕ) :
    extOrder p 0 (2 * k + 1) = p ^ (2 * k + 1) + 1 ∧
    extOrder p 0 (2 * k) = (p ^ k - (-1 : ℤ) ^ k) ^ 2 := by
  constructor
  · simp [extOrder, supersingular_trace_odd]
  · unfold extOrder
    rw [supersingular_trace_even]
    have h1 : p ^ (2 * k) = (p ^ k) ^ 2 := by rw [mul_comm, pow_mul]
    have h2 : (-p) ^ k = (-1 : ℤ) ^ k * p ^ k := by rw [← mul_pow]; ring_nf
    have h3 : ((-1 : ℤ) ^ k) ^ 2 = 1 := by rw [← pow_mul, mul_comm, pow_mul]; norm_num
    rw [h1, h2]
    linear_combination -h3

end FrobeniusLucasTower
