import Mathlib.Data.ZMod.Basic
import Mathlib.Data.Nat.Log
import Mathlib.FieldTheory.Finite.Basic
import Mathlib.GroupTheory.OrderOfElement
import Mathlib.Tactic

/-!
# Miller's Algorithm, Explicit Short-Weierstrass Chord/Tangent Divisor Identities,
# BKLS Even-Embedding-Degree Denominator Elimination, and MOV/Tate Pairing Transfer

Self-contained, zero-`sorry` Lean 4 formalization of the algebraic foundations of
pairing computation (Miller's algorithm) and pairing-based ECDLP reductions (MOV / Frey–Rück):

1. **Short-Weierstrass Chord & Tangent Line Functions and Exact Cubic Divisor Factorizations:**
   - `onCurve a b x y`, `slopeAdd`, `slopeDbl`, `lineEval`, `vertEval`.
   - `lineEval_vanishes_at_P`, `lineEval_vanishes_at_Q`, `lineEval_vanishes_at_neg_sum`.
   - `weierstrass_chord_cubic_factor`: for distinct on-curve `P = (x₁, y₁)`, `Q = (x₂, y₂)`
     with `x₁ ≠ x₂`, `λ = (y₂ - y₁) / (x₂ - x₁)`, and `x₃ = λ² - x₁ - x₂`,
     `(y₁ + λ * (x - x₁))² - (x³ + a * x + b) = -(x - x₁) * (x - x₂) * (x - x₃)` identically.
   - `weierstrass_tangent_cubic_factor`: for on-curve `P = (x₁, y₁)` with `2 * y₁ ≠ 0`,
     `λ = (3 * x₁² + a) / (2 * y₁)`, and `x₃ = λ² - 2 * x₁`,
     `(y₁ + λ * (x - x₁))² - (x³ + a * x + b) = -(x - x₁)² * (x - x₃)` identically.
   - `chord_sum_onCurve` & `tangent_dbl_onCurve`: `(x₃, y₃)` lies on `E`.
   - `chord_line_conj_product` & `tangent_line_conj_product`: for any `S = (x, y)` on `E`,
     `lineEval(x, y) * lineEval(x, -y)` equals `-(x - x₁)(x - x₂)(x - x₃)` (chord) and
     `-(x - x₁)²(x - x₃)` (tangent).

2. **Miller's Algorithm Cocycle Recurrence, Binary Double-and-Add Loop & `O(log n)` Bound:**
   - `MillerCocycle`: abstract Miller function family `f : ℕ → K` satisfying `f 1 = 1` and
     `f (m + n) = f m * f n * g (m • P) (n • P)`.
   - `miller_double_step`, `miller_add_step`, `miller_double_and_add_step`.
   - Executable binary MSB-to-LSB `millerLoop` and `millerDoublings`:
     * `millerLoop_correct`: for all `n ≥ 1`, `millerLoop g P n = f n`.
     * `millerDoublings_le_log2`: exact complexity bound `millerDoublings n ≤ Nat.log 2 n`.

3. **Tate Final Exponentiation & BKLS Even-Embedding-Degree Denominator Elimination:**
   - `finalExp_in_mu_r`: in any finite field `F` with `Fintype.card F = q ^ k` and `r ∣ (q ^ k - 1)`,
     `(x ^ ((q ^ k - 1) / r)) ^ r = 1` for all `x ≠ 0`.
   - `finalExp_kills_rth_powers`: `((y ^ r) ^ ((q ^ k - 1) / r)) = 1` for all `y ≠ 0`
     (well-definedness of the reduced Tate pairing modulo `r`-th powers).
   - `bkls_denominator_elimination`: when `k = 2 * d` is even and `r ∣ (q ^ d + 1)`, every
     subfield element `z` with `z ^ (q ^ d - 1) = 1` satisfies `z ^ ((q ^ (2 * d) - 1) / r) = 1`;
     hence dividing a Miller accumulator by any vertical line `v ∈ F_{q^d}ˣ` leaves the
     final-exponentiated pairing identically unchanged (`bkls_vertical_drop_invariant`).

4. **Even-Embedding-Degree Half-Splitting, Alternating Weil Identities & MOV Transfer:**
   - `even_embedding_degree_half_split`: if `r` is prime (`r ≠ 2`) and `orderOf (q : ZMod r) = 2 * d`,
     then `(q : ZMod r) ^ d = -1` (hence `r ∣ (q ^ d + 1)`, feeding directly into BKLS!).
   - `alternating_pairing_antisymm` & `alternating_pairing_self_mul`: for any bilinear pairing
     with `e P P = 1`, `e P Q * e Q P = 1` and `e P (a • P) = 1`.
   - `mov_nondegenerate_dlp_transfer`: if `orderOf (e P S) = r` and `Q = k • P`, then
     `e Q S = (e P S) ^ k` and `k % r` is uniquely determined by `e Q S`.

All proofs use standard Lean 4 / Mathlib axioms only (`propext`, `Classical.choice`, `Quot.sound`),
with zero `sorry`, zero `axiom`, and zero `native_decide`.
-/

namespace MillerPairingAlgebra

/-! ## Section 1: Short-Weierstrass Chord & Tangent Line Functions and Divisor Factorizations -/

section LineFunctions

variable {F : Type*} [Field F]

/-- Short-Weierstrass curve equation `y² = x³ + a*x + b`. -/
def onCurve (a b x y : F) : Prop :=
  y ^ 2 = x ^ 3 + a * x + b

/-- Chord slope `(y₂ - y₁) / (x₂ - x₁)`. -/
def slopeAdd (x₁ y₁ x₂ y₂ : F) : F :=
  (y₂ - y₁) / (x₂ - x₁)

/-- Tangent slope `(3*x₁² + a) / (2*y₁)`. -/
def slopeDbl (a x₁ y₁ : F) : F :=
  (3 * x₁ ^ 2 + a) / (2 * y₁)

/-- Line function `ℓ(x, y) = y - y₁ - λ * (x - x₁)` through `(x₁, y₁)` of slope `λ`. -/
def lineEval (x₁ y₁ lam x y : F) : F :=
  y - y₁ - lam * (x - x₁)

/-- Vertical line function `v(x) = x - x₃`. -/
def vertEval (x₃ x : F) : F :=
  x - x₃

/-- The line through `(x₁, y₁)` vanishes at `(x₁, y₁)`. -/
theorem lineEval_vanishes_at_P (x₁ y₁ lam : F) :
    lineEval x₁ y₁ lam x₁ y₁ = 0 := by
  unfold lineEval
  ring

/-- The chord line through `(x₁, y₁)` and `(x₂, y₂)` vanishes at `(x₂, y₂)`. -/
theorem lineEval_vanishes_at_Q (x₁ y₁ x₂ y₂ : F) (hne : x₂ - x₁ ≠ 0) :
    lineEval x₁ y₁ (slopeAdd x₁ y₁ x₂ y₂) x₂ y₂ = 0 := by
  unfold lineEval slopeAdd
  field_simp [hne]
  ring

/-- The line of slope `λ` through `(x₁, y₁)` vanishes at the negated third intersection
`(x₃, -y₃)` where `y₃ = λ * (x₁ - x₃) - y₁`. -/
theorem lineEval_vanishes_at_neg_sum (x₁ y₁ lam x₃ : F) :
    let y₃ := lam * (x₁ - x₃) - y₁
    lineEval x₁ y₁ lam x₃ (-y₃) = 0 := by
  dsimp only [lineEval]
  ring

/-- **Exact Chord Cubic Factorization (Divisor of Chord Line `ℓ_{P,Q}`):**
For distinct on-curve points `P = (x₁, y₁)` and `Q = (x₂, y₂)` (`x₁ ≠ x₂`), with chord slope
`λ = (y₂ - y₁)/(x₂ - x₁)` and `x₃ = λ² - x₁ - x₂`, the restriction of `y² - (x³ + a*x + b)`
to the line `y = y₁ + λ*(x - x₁)` factors identically as `-(x - x₁)*(x - x₂)*(x - x₃)`. -/
theorem weierstrass_chord_cubic_factor (a b x₁ y₁ x₂ y₂ x : F)
    (hP : onCurve a b x₁ y₁) (hQ : onCurve a b x₂ y₂) (hne : x₂ - x₁ ≠ 0) :
    let lam := slopeAdd x₁ y₁ x₂ y₂
    let x₃ := lam ^ 2 - x₁ - x₂
    (y₁ + lam * (x - x₁)) ^ 2 - (x ^ 3 + a * x + b) =
      -(x - x₁) * (x - x₂) * (x - x₃) := by
  dsimp only [onCurve] at hP hQ
  dsimp only [slopeAdd]
  set lam := (y₂ - y₁) / (x₂ - x₁)
  have hlam : lam * (x₂ - x₁) = y₂ - y₁ := div_mul_cancel₀ (y₂ - y₁) hne
  -- Key slope identity: lam^2 * (x₂ - x₁) = (x₂^2 + x₂*x₁ + x₁^2 + a) ? No:
  -- (y₂ - y₁)*(y₂ + y₁) = y₂^2 - y₁^2 = (x₂ - x₁)*(x₂^2 + x₂*x₁ + x₁^2 + a),
  -- so lam*(y₂ + y₁) = x₂^2 + x₂*x₁ + x₁^2 + a, i.e., 2*y₁*lam + lam^2*(x₂ - x₁) = x₂^2 + x₂*x₁ + x₁^2 + a.
  have hdiff : (x₂ - x₁) * (2 * y₁ * lam + lam ^ 2 * (x₂ - x₁) - (x₂ ^ 2 + x₂ * x₁ + x₁ ^ 2 + a)) = 0 := by
    have h1 : (x₂ - x₁) * (2 * y₁ * lam + lam ^ 2 * (x₂ - x₁)) = y₂ ^ 2 - y₁ ^ 2 := by
      calc (x₂ - x₁) * (2 * y₁ * lam + lam ^ 2 * (x₂ - x₁))
          = (lam * (x₂ - x₁)) * (2 * y₁ + lam * (x₂ - x₁)) := by ring
        _ = (y₂ - y₁) * (2 * y₁ + (y₂ - y₁)) := by rw [hlam]
        _ = y₂ ^ 2 - y₁ ^ 2 := by ring
    calc (x₂ - x₁) * (2 * y₁ * lam + lam ^ 2 * (x₂ - x₁) - (x₂ ^ 2 + x₂ * x₁ + x₁ ^ 2 + a))
        = (x₂ - x₁) * (2 * y₁ * lam + lam ^ 2 * (x₂ - x₁)) - (x₂ - x₁) * (x₂ ^ 2 + x₂ * x₁ + x₁ ^ 2 + a) := by ring
      _ = (y₂ ^ 2 - y₁ ^ 2) - (x₂ - x₁) * (x₂ ^ 2 + x₂ * x₁ + x₁ ^ 2 + a) := by rw [h1]
      _ = (x₂ ^ 3 + a * x₂ + b - (x₁ ^ 3 + a * x₁ + b)) - (x₂ - x₁) * (x₂ ^ 2 + x₂ * x₁ + x₁ ^ 2 + a) := by rw [hP, hQ]
      _ = 0 := by ring
  have hcoeff : 2 * y₁ * lam + lam ^ 2 * (x₂ - x₁) = x₂ ^ 2 + x₂ * x₁ + x₁ ^ 2 + a := by
    have h0 := (mul_eq_zero.mp hdiff).resolve_left hne
    linear_combination h0
  linear_combination hP + (x - x₁) * hcoeff

/-- **Exact Tangent Cubic Factorization (Divisor of Tangent Line `ℓ_{P,P}`):**
For an on-curve point `P = (x₁, y₁)` with `2 * y₁ ≠ 0`, tangent slope
`λ = (3*x₁² + a)/(2*y₁)`, and `x₃ = λ² - 2*x₁`, the restriction of `y² - (x³ + a*x + b)`
to the tangent line factors identically as `-(x - x₁)² * (x - x₃)`. -/
theorem weierstrass_tangent_cubic_factor (a b x₁ y₁ x : F)
    (hP : onCurve a b x₁ y₁) (hy : 2 * y₁ ≠ 0) :
    let lam := slopeDbl a x₁ y₁
    let x₃ := lam ^ 2 - 2 * x₁
    (y₁ + lam * (x - x₁)) ^ 2 - (x ^ 3 + a * x + b) =
      -(x - x₁) ^ 2 * (x - x₃) := by
  dsimp only [onCurve] at hP
  dsimp only [slopeDbl]
  set lam := (3 * x₁ ^ 2 + a) / (2 * y₁)
  have hlam : 2 * y₁ * lam = 3 * x₁ ^ 2 + a := by
    rw [mul_comm]
    exact div_mul_cancel₀ (3 * x₁ ^ 2 + a) hy
  linear_combination hP + (x - x₁) * hlam

/-- **Closure of Chord Addition:** `(x₃, y₃)` lies on `E`. -/
theorem chord_sum_onCurve (a b x₁ y₁ x₂ y₂ : F)
    (hP : onCurve a b x₁ y₁) (hQ : onCurve a b x₂ y₂) (hne : x₂ - x₁ ≠ 0) :
    let lam := slopeAdd x₁ y₁ x₂ y₂
    let x₃ := lam ^ 2 - x₁ - x₂
    let y₃ := lam * (x₁ - x₃) - y₁
    onCurve a b x₃ y₃ := by
  dsimp only [onCurve]
  set lam := slopeAdd x₁ y₁ x₂ y₂
  set x₃ := lam ^ 2 - x₁ - x₂
  have hfac := weierstrass_chord_cubic_factor a b x₁ y₁ x₂ y₂ x₃ hP hQ hne
  dsimp only at hfac
  have hzero : (y₁ + lam * (x₃ - x₁)) ^ 2 - (x₃ ^ 3 + a * x₃ + b) = 0 := by
    rw [hfac]
    ring
  have hsq : (lam * (x₁ - x₃) - y₁) ^ 2 = (y₁ + lam * (x₃ - x₁)) ^ 2 := by ring
  linear_combination hsq + hzero

/-- **Closure of Tangent Doubling:** `(x₃, y₃)` lies on `E`. -/
theorem tangent_dbl_onCurve (a b x₁ y₁ : F)
    (hP : onCurve a b x₁ y₁) (hy : 2 * y₁ ≠ 0) :
    let lam := slopeDbl a x₁ y₁
    let x₃ := lam ^ 2 - 2 * x₁
    let y₃ := lam * (x₁ - x₃) - y₁
    onCurve a b x₃ y₃ := by
  dsimp only [onCurve]
  set lam := slopeDbl a x₁ y₁
  set x₃ := lam ^ 2 - 2 * x₁
  have hfac := weierstrass_tangent_cubic_factor a b x₁ y₁ x₃ hP hy
  dsimp only at hfac
  have hzero : (y₁ + lam * (x₃ - x₁)) ^ 2 - (x₃ ^ 3 + a * x₃ + b) = 0 := by
    rw [hfac]
    ring
  have hsq : (lam * (x₁ - x₃) - y₁) ^ 2 = (y₁ + lam * (x₃ - x₁)) ^ 2 := by ring
  linear_combination hsq + hzero

/-- **Chord Line Conjugate Product Identity:**
For any on-curve point `S = (x, y)`, the product `ℓ_{P,Q}(S) * ℓ_{P,Q}(-S)` equals
`-(x - x₁) * (x - x₂) * (x - x₃)` (a pure product of three vertical lines). -/
theorem chord_line_conj_product (a b x₁ y₁ x₂ y₂ x y : F)
    (hP : onCurve a b x₁ y₁) (hQ : onCurve a b x₂ y₂) (hS : onCurve a b x y)
    (hne : x₂ - x₁ ≠ 0) :
    let lam := slopeAdd x₁ y₁ x₂ y₂
    let x₃ := lam ^ 2 - x₁ - x₂
    lineEval x₁ y₁ lam x y * lineEval x₁ y₁ lam x (-y) =
      -(x - x₁) * (x - x₂) * (x - x₃) := by
  dsimp only [lineEval]
  have hfac := weierstrass_chord_cubic_factor a b x₁ y₁ x₂ y₂ x hP hQ hne
  dsimp only [onCurve] at hS
  dsimp only at hfac
  linear_combination hfac - hS

/-- **Tangent Line Conjugate Product Identity:**
For any on-curve point `S = (x, y)`, `ℓ_{P,P}(S) * ℓ_{P,P}(-S) = -(x - x₁)² * (x - x₃)`. -/
theorem tangent_line_conj_product (a b x₁ y₁ x y : F)
    (hP : onCurve a b x₁ y₁) (hS : onCurve a b x y) (hy : 2 * y₁ ≠ 0) :
    let lam := slopeDbl a x₁ y₁
    let x₃ := lam ^ 2 - 2 * x₁
    lineEval x₁ y₁ lam x y * lineEval x₁ y₁ lam x (-y) =
      -(x - x₁) ^ 2 * (x - x₃) := by
  dsimp only [lineEval]
  have hfac := weierstrass_tangent_cubic_factor a b x₁ y₁ x hP hy
  dsimp only [onCurve] at hS
  dsimp only at hfac
  linear_combination hfac - hS

end LineFunctions

/-! ## Section 2: Miller's Algorithm Cocycle Recurrence, Binary Loop & `O(log n)` Complexity -/

section MillerAlgorithm

/-- Abstract Miller function family `f : ℕ → K` attached to a base point `P : G` and
line/vertical ratio evaluator `g : G → G → K`, satisfying `f 1 = 1` and the fundamental
Miller cocycle identity `f (m + n) = f m * f n * g (m • P) (n • P)`. -/
structure MillerCocycle {G K : Type*} [AddCommGroup G] [CommMonoid K]
    (P : G) (g : G → G → K) where
  f : ℕ → K
  f_one : f 1 = 1
  cocycle : ∀ m n : ℕ, 0 < m → 0 < n → f (m + n) = f m * f n * g (m • P) (n • P)

variable {G K : Type*} [AddCommGroup G] [CommMonoid K]

/-- **Miller Doubling Step:** `f (2 * m) = (f m) ^ 2 * g (m • P) (m • P)`. -/
theorem miller_double_step {P : G} {g : G → G → K} (M : MillerCocycle P g)
    {m : ℕ} (hm : 0 < m) :
    M.f (2 * m) = M.f m ^ 2 * g (m • P) (m • P) := by
  rw [two_mul, M.cocycle m m hm hm, sq]

/-- **Miller Addition Step:** `f (m + 1) = f m * g (m • P) P`. -/
theorem miller_add_step {P : G} {g : G → G → K} (M : MillerCocycle P g)
    {m : ℕ} (hm : 0 < m) :
    M.f (m + 1) = M.f m * g (m • P) P := by
  rw [M.cocycle m 1 hm Nat.one_pos, M.f_one, mul_one, one_nsmul]

/-- **Miller Combined Double-and-Add Step:**
`f (2 * m + 1) = (f m) ^ 2 * g (m • P) (m • P) * g ((2 * m) • P) P`. -/
theorem miller_double_and_add_step {P : G} {g : G → G → K} (M : MillerCocycle P g)
    {m : ℕ} (hm : 0 < m) :
    M.f (2 * m + 1) = M.f m ^ 2 * g (m • P) (m • P) * g ((2 * m) • P) P := by
  have h2m : 0 < 2 * m := by omega
  rw [miller_add_step M h2m, miller_double_step M hm]

/-- Executable MSB-to-LSB binary Miller double-and-add algorithm returning `(T, f_n)`. -/
def millerLoop (g : G → G → K) (P : G) : ℕ → G × K
  | 0 => (0, 1)
  | 1 => (P, 1)
  | n + 2 =>
    let half := (n + 2) / 2
    have hlt : half < n + 2 := Nat.div_lt_self (by omega) (by norm_num)
    let (T, f) := millerLoop g P half
    let T2 := T + T
    let f2 := f ^ 2 * g T T
    if (n + 2) % 2 = 0 then
      (T2, f2)
    else
      (T2 + P, f2 * g T2 P)

/-- Exact number of doubling iterations executed by `millerLoop`. -/
def millerDoublings : ℕ → ℕ
  | 0 => 0
  | 1 => 0
  | n + 2 =>
    have hlt : (n + 2) / 2 < n + 2 := Nat.div_lt_self (by omega) (by norm_num)
    1 + millerDoublings ((n + 2) / 2)

/-- **Full Correctness of Binary Miller's Algorithm:**
For every `n ≥ 1`, `millerLoop g P n = (n • P, M.f n)`. -/
theorem millerLoop_correct {P : G} {g : G → G → K} (M : MillerCocycle P g) :
    ∀ n : ℕ, 0 < n → millerLoop g P n = (n • P, M.f n) := by
  intro n
  induction n using Nat.strong_induction_on with
  | ind n ih =>
    intro hn
    match n with
    | 0 => omega
    | 1 =>
      simp [millerLoop, M.f_one]
    | m + 2 =>
      set k := m + 2
      have hk_ge2 : 2 ≤ k := by omega
      have hhalf_pos : 0 < k / 2 := Nat.div_pos hk_ge2 (by norm_num)
      have hhalf_lt : k / 2 < k := Nat.div_lt_self (by omega) (by norm_num)
      have hrec : millerLoop g P (k / 2) = ((k / 2) • P, M.f (k / 2)) :=
        ih (k / 2) hhalf_lt hhalf_pos
      unfold millerLoop
      change (let (T, f) := millerLoop g P (k / 2)
        let T2 := T + T
        let f2 := f ^ 2 * g T T
        if k % 2 = 0 then (T2, f2) else (T2 + P, f2 * g T2 P)) = (k • P, M.f k)
      rw [hrec]
      dsimp only
      have hT2 : (k / 2) • P + (k / 2) • P = (2 * (k / 2)) • P := by
        rw [two_mul, add_nsmul]
      by_cases heven : k % 2 = 0
      · rw [if_pos heven]
        have hk_eq : k = 2 * (k / 2) := by omega
        apply Prod.ext
        · rw [hT2, ← hk_eq]
        · rw [← miller_double_step M hhalf_pos, ← hk_eq]
      · rw [if_neg heven]
        have hk_eq : k = 2 * (k / 2) + 1 := by omega
        apply Prod.ext
        · rw [hT2, ← succ_nsmul, ← hk_eq]
        · rw [hT2, ← miller_double_and_add_step M hhalf_pos, ← hk_eq]

/-- **Exact Logarithmic Complexity of Miller's Loop:**
`millerDoublings n = Nat.log 2 n` for all `n ≥ 1`. -/
theorem millerDoublings_eq_log2 :
    ∀ n : ℕ, 0 < n → millerDoublings n = Nat.log 2 n := by
  intro n
  induction n using Nat.strong_induction_on with
  | ind n ih =>
    intro hn
    match n with
    | 0 => omega
    | 1 => simp [millerDoublings]
    | m + 2 =>
      set k := m + 2
      have hk_ge2 : 2 ≤ k := by omega
      have hhalf_pos : 0 < k / 2 := Nat.div_pos hk_ge2 (by norm_num)
      have hhalf_lt : k / 2 < k := Nat.div_lt_self (by omega) (by norm_num)
      unfold millerDoublings
      change 1 + millerDoublings (k / 2) = Nat.log 2 k
      rw [ih (k / 2) hhalf_lt hhalf_pos, Nat.log_of_one_lt_of_le (by norm_num) hk_ge2]
      ring

end MillerAlgorithm

/-! ## Section 3: Tate Final Exponentiation & BKLS Denominator Elimination -/

section FinalExponentiation

variable {F : Type*} [Field F] [Fintype F]

/-- **Tate Final Exponentiation Lands in `μ_r`:**
If `Fintype.card F = q ^ k` and `r ∣ (q ^ k - 1)`, then every `x ≠ 0` satisfies
`(x ^ ((q ^ k - 1) / r)) ^ r = 1`. -/
theorem finalExp_in_mu_r (q k r : ℕ) (hcard : Fintype.card F = q ^ k)
    (hdvd : r ∣ q ^ k - 1) {x : F} (hx : x ≠ 0) :
    (x ^ ((q ^ k - 1) / r)) ^ r = 1 := by
  rw [← pow_mul, Nat.div_mul_cancel hdvd, ← hcard]
  exact FiniteField.pow_card_sub_one_eq_one x hx

/-- **Tate Final Exponentiation Kills All `r`-th Powers:**
For any `y ≠ 0`, `(y ^ r) ^ ((q ^ k - 1) / r) = 1`, proving well-definedness of the
reduced Tate pairing on `Fˣ / (Fˣ)^r`. -/
theorem finalExp_kills_rth_powers (q k r : ℕ) (hcard : Fintype.card F = q ^ k)
    (hdvd : r ∣ q ^ k - 1) {y : F} (hy : y ≠ 0) :
    (y ^ r) ^ ((q ^ k - 1) / r) = 1 := by
  rw [← pow_mul, Nat.mul_div_cancel' hdvd, ← hcard]
  exact FiniteField.pow_card_sub_one_eq_one y hy

/-- **BKLS Even-Embedding-Degree Denominator Elimination:**
Suppose `k = 2 * d` is even (`q ^ d ≥ 1`) and `r ∣ (q ^ d + 1)`. Then `(q ^ d - 1)` divides
`(q ^ (2 * d) - 1) / r`, so EVERY half-extension subfield element `z` (`z ^ (q ^ d - 1) = 1`)
is annihilated by the final exponentiation: `z ^ ((q ^ (2 * d) - 1) / r) = 1`. -/
theorem bkls_denominator_elimination {K : Type*} [CommMonoid K] (q d r : ℕ)
    (hq : 1 ≤ q ^ d) (hr : r ∣ q ^ d + 1) {z : K} (hz : z ^ (q ^ d - 1) = 1) :
    z ^ ((q ^ (2 * d) - 1) / r) = 1 := by
  obtain ⟨m, hm⟩ := hr
  have hdiff : q ^ (2 * d) - 1 = (q ^ d - 1) * (q ^ d + 1) := by
    have hsq : q ^ (2 * d) = q ^ d * q ^ d := by rw [two_mul, pow_add]
    rw [hsq]
    zify [hq, Nat.one_le_iff_ne_zero.mpr (mul_ne_zero (by omega : q ^ d ≠ 0) (by omega : q ^ d ≠ 0))]
    ring
  by_cases hr0 : r = 0
  · subst hr0
    simp
  · have hdiv : (q ^ (2 * d) - 1) / r = (q ^ d - 1) * m := by
      rw [hdiff, hm]
      have hassoc : (q ^ d - 1) * (r * m) = r * ((q ^ d - 1) * m) := by ring
      rw [hassoc, Nat.mul_div_cancel_left _ (Nat.pos_of_ne_zero hr0)]
    rw [hdiv, pow_mul, hz, one_pow]

/-- **Invariance of Final-Exponentiated Pairing Under Vertical-Line Dropping:**
If `z ∈ F_{q^d}ˣ` (`z ^ (q ^ d - 1) = 1`, e.g. any vertical line `x_Q - x_T` when `x_Q ∈ F_{q^d}`),
then `(f / z) ^ ((q ^ (2 * d) - 1) / r) = f ^ ((q ^ (2 * d) - 1) / r)`. -/
theorem bkls_vertical_drop_invariant {K : Type*} [Field K] (q d r : ℕ)
    (hq : 1 ≤ q ^ d) (hr : r ∣ q ^ d + 1) (f z : K) (hz : z ^ (q ^ d - 1) = 1) :
    (f / z) ^ ((q ^ (2 * d) - 1) / r) = f ^ ((q ^ (2 * d) - 1) / r) := by
  rw [div_pow, bkls_denominator_elimination q d r hq hr hz, div_one]

end FinalExponentiation

/-! ## Section 4: Even-Embedding-Degree Half-Splitting, Weil Identities & MOV Transfer -/

section EmbeddingDegreeAndMOV

/-- **Even-Embedding-Degree Half-Splitting Theorem:**
If `r` is prime, `d > 0`, and `q` has exact multiplicative order `2 * d` in `ZMod r`, then
`(q : ZMod r) ^ d = -1` and hence `r ∣ (q ^ d + 1)`. This feeds directly into
`bkls_denominator_elimination` above. -/
theorem even_embedding_degree_half_split (q d r : ℕ) [Fact (Nat.Prime r)]
    (hd : 0 < d) (hord : orderOf (q : ZMod r) = 2 * d) :
    (q : ZMod r) ^ d = -1 ∧ r ∣ q ^ d + 1 := by
  have h2d : (q : ZMod r) ^ (2 * d) = 1 := by
    rw [← hord]
    exact pow_orderOf_eq_one _
  have hsq : ((q : ZMod r) ^ d) ^ 2 = 1 := by
    rw [← pow_mul, mul_comm d 2, h2d]
  have hfac : ((q : ZMod r) ^ d - 1) * ((q : ZMod r) ^ d + 1) = 0 := by
    linear_combination hsq
  have hne1 : (q : ZMod r) ^ d ≠ 1 := by
    intro h1
    have hdvd : orderOf (q : ZMod r) ∣ d := orderOf_dvd_of_pow_eq_one h1
    rw [hord] at hdvd
    have hle : 2 * d ≤ d := Nat.le_of_dvd hd hdvd
    omega
  have hplus0 : (q : ZMod r) ^ d + 1 = 0 := by
    rcases mul_eq_zero.mp hfac with hsub | hadd
    · exfalso
      apply hne1
      linear_combination hsub
    · exact hadd
  refine ⟨by linear_combination hplus0, ?_⟩
  have hcast : ((q ^ d + 1 : ℕ) : ZMod r) = 0 := by
    push_cast
    exact hplus0
  exact (ZMod.natCast_eq_zero_iff (q ^ d + 1) r).mp hcast

/-- **Capstone: Even-Embedding-Degree BKLS Vertical-Line Elimination:**
Whenever `r` is prime and the embedding degree `k = 2 * d` (`d > 0`) is even
(`orderOf (q : ZMod r) = 2 * d`), any vertical-line denominator `z` lying in `F_{q^d}ˣ`
(`z ^ (q ^ d - 1) = 1`) drops out identically after the Tate final exponentiation. -/
theorem even_embedding_degree_bkls_corollary {K : Type*} [Field K]
    (q d r : ℕ) [Fact (Nat.Prime r)]
    (hq : 1 ≤ q ^ d) (hd : 0 < d) (hord : orderOf (q : ZMod r) = 2 * d)
    (f z : K) (hz : z ^ (q ^ d - 1) = 1) :
    (f / z) ^ ((q ^ (2 * d) - 1) / r) = f ^ ((q ^ (2 * d) - 1) / r) := by
  have hr : r ∣ q ^ d + 1 := (even_embedding_degree_half_split q d r hd hord).2
  exact bkls_vertical_drop_invariant q d r hq hr f z hz

/-- **Alternating Bilinear Pairing Antisymmetry & Self-Multiple Annihilation:**
For any bilinear map `e : G → G → M` satisfying `e P P = 1` for all `P`,
we have `e P Q * e Q P = 1` and `e P (a • P) = 1`. -/
theorem alternating_pairing_antisymm {G M : Type*} [AddCommGroup G] [CommGroup M]
    (e : G → G → M)
    (hadd_left : ∀ P₁ P₂ Q, e (P₁ + P₂) Q = e P₁ Q * e P₂ Q)
    (hadd_right : ∀ P Q₁ Q₂, e P (Q₁ + Q₂) = e P Q₁ * e P Q₂)
    (halt : ∀ P, e P P = 1) (P Q : G) :
    e P Q * e Q P = 1 := by
  have h := halt (P + Q)
  rw [hadd_left, hadd_right, hadd_right, halt P, halt Q, one_mul, mul_one] at h
  exact h

/-- **Alternating Pairing Kills Scalar Multiples (`e(P, a • P) = 1`):** -/
theorem alternating_pairing_self_mul {G M : Type*} [AddCommGroup G] [CommGroup M]
    (e : G → G → M)
    (hadd_right : ∀ P Q₁ Q₂, e P (Q₁ + Q₂) = e P Q₁ * e P Q₂)
    (hzero_right : ∀ P, e P 0 = 1)
    (halt : ∀ P, e P P = 1) (P : G) (a : ℕ) :
    e P (a • P) = 1 := by
  induction a with
  | zero =>
    rw [zero_nsmul, hzero_right]
  | succ n ih =>
    rw [succ_nsmul, hadd_right, ih, halt P, mul_one]

/-- **Non-Degenerate MOV / Tate Pairing DLP Transfer:**
If `e` is linear in its first argument (`e (k • P) S = (e P S) ^ k`) and `S` is a
non-degeneracy witness with `orderOf (e P S) = r`, then `Q = k • P` transfers the ECDLP
faithfully to the multiplicative DLP `e Q S = (e P S) ^ k` with unique solution `k % r`. -/
theorem mov_nondegenerate_dlp_transfer {G M : Type*} [AddCommGroup G] [CommGroup M]
    (e : G → G → M) (P Q S : G) (r k k' : ℕ)
    (hlin : ∀ n : ℕ, e (n • P) S = (e P S) ^ n)
    (hnondeg : orderOf (e P S) = r)
    (hQ : Q = k • P) (hmatch : (e P S) ^ k' = e Q S) :
    e Q S = (e P S) ^ k ∧ k' ≡ k [MOD r] := by
  have heQ : e Q S = (e P S) ^ k := by rw [hQ, hlin]
  refine ⟨heQ, ?_⟩
  rw [heQ] at hmatch
  have hmod : k' ≡ k [MOD orderOf (e P S)] := pow_eq_pow_iff_modEq.mp hmatch
  rwa [hnondeg] at hmod

end EmbeddingDegreeAndMOV

end MillerPairingAlgebra
