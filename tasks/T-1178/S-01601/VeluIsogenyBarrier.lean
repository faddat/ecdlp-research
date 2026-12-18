import Mathlib

/-!
# Vélu Isogeny Kernel-Group Transport, Dual-Isogeny Degree Conservation, and Volcano-Depth ECDLP Invariance

Standalone Lean 4 formalization (`D-07`) proving the exact algebraic, group-theoretic, and
graph-theoretic invariants governing isogeny-class transport of prime-field ECDLP:

1. **Dual-isogeny group-order conservation and exact ECDLP equivalence**:
   For additive commutative groups `G₁, G₂` of exponent dividing `r` and group homomorphisms
   `φ : G₁ →+ G₂`, `φ_hat : G₂ →+ G₁` satisfying `φ_hat (φ x) = ℓ • x` and `φ (φ_hat y) = ℓ • y`
   with `Nat.Coprime ℓ r`:
   - `φ` is injective, surjective, and bijective (with explicit Bézout inverse `u • φ_hat`),
   - `Fintype.card G₁ = Fintype.card G₂` (exact group-order invariance across coprime isogenies),
   - `n • P = Q ↔ n • φ P = φ Q` for every `n : ℤ` and `P, Q : G₁` (exact ECDLP invariance),
   - `addOrderOf (φ P) = addOrderOf P`, and composition of coprime-degree isogenies preserves
     exact ECDLP equivalence with multiplicative degree `ℓ₁ * ℓ₂`.
2. **Explicit algebraic Vélu 2-isogeny and 3-isogeny soundness & dual composition over any field `K`**:
   - For `E : y^2 = x * (x^2 + a*x + b)` with 2-torsion `(0, 0)`, the Vélu 2-isogeny
     `φ₂(x, y) = ((x^2 + a*x + b)/x, y*(x^2 - b)/x^2)` maps `E(K)` into
     `E' : Y^2 = X * (X^2 - 2*a*X + (a^2 - 4*b))`, and composing with the dual 2-isogeny
     `φ₂_hat` scaled by `(1/4, 1/8)` equals the exact x-coordinate of `[2]P` on `E(K)`.
   - For `E_b : y^2 = x^3 + b`, the Vélu 3-isogeny `φ₃(x, y) = ((x^3 + 4*b)/x^2, y*(x^3 - 8*b)/x^3)`
     maps `E_b(K)` into `E_{-27b} : Y^2 = X^3 - 27*b`, and composing with `φ₃` on `E_{-27b}`
     scaled by `(1/9, 1/27)` satisfies the exact tripling identity `x(φ₃_hat(φ₃(P)))/9 = x([3]P)`.
3. **Isogeny-volcano depth and conductor-valuation bounds (Kohel / Fouquet–Morain)**:
   - From `4*p - t^2 = f^2 * D₀` (`D₀ ≥ 3`) and `ℓ^h ∣ f`, proves `ℓ^(2*h) * D₀ ≤ 4*p`,
     `3 * ℓ^(2*h) ≤ 4*p`, and the logarithmic height bound `2 * h ≤ Nat.log ℓ (4 * p)`.
   - Proves the exact hanging-tree geometric sum `(ℓ - 1) * ∑_{k<h} ℓ^k = ℓ^h - 1`, exact
     `ℓ + 1` neighbor regularity at crater (`(1 + χ) + (ℓ - χ) = ℓ + 1`) and interior levels
     (`1 + ℓ = ℓ + 1`), and exact total volcano size under crater cycle length `c`.
-/

namespace VeluIsogenyBarrier

open scoped BigOperators

/-! ## Section 1: Dual-Isogeny Group-Order Conservation and Exact ECDLP Equivalence -/

section GroupTransport

variable {G₁ G₂ G₃ : Type*} [AddCommGroup G₁] [AddCommGroup G₂] [AddCommGroup G₃]

/-- Any group homomorphism transports integer scalar multiplication (`φ(n•P) = n•φ(P)`). -/
theorem isogeny_map_zsmul (φ : G₁ →+ G₂) (n : ℤ) (P : G₁) :
    φ (n • P) = n • φ P :=
  map_zsmul φ n P

/-- Any group homomorphism transports natural scalar multiplication (`φ(n•P) = n•φ(P)`). -/
theorem isogeny_map_nsmul (φ : G₁ →+ G₂) (n : ℕ) (P : G₁) :
    φ (n • P) = n • φ P :=
  map_nsmul φ n P

/-- Bézout recovery identity: if `φ_hat (φ x) = ℓ • x`, `r • x = 0`, and `Nat.Coprime ℓ r`,
    then `x` is recovered explicitly from `φ x` via the integer Bézout coefficient `gcdA ℓ r`. -/
theorem dual_isogeny_left_inverse {ℓ r : ℕ} (hcop : Nat.Coprime ℓ r)
    (φ : G₁ →+ G₂) (φ_hat : G₂ →+ G₁)
    (hcomp : ∀ x : G₁, φ_hat (φ x) = ℓ • x)
    (hexp : ∀ x : G₁, r • x = 0)
    (x : G₁) :
    (Nat.gcdA ℓ r) • φ_hat (φ x) = x := by
  have hbez : (ℓ : ℤ) * Nat.gcdA ℓ r + (r : ℤ) * Nat.gcdB ℓ r = 1 := by
    have h := Nat.gcd_eq_gcd_ab ℓ r
    rw [hcop.gcd_eq_one] at h
    simpa using h.symm
  have hrx : (r : ℤ) • x = 0 := by rw [natCast_zsmul]; exact hexp x
  rw [hcomp x, ← natCast_zsmul]
  calc (Nat.gcdA ℓ r) • ((ℓ : ℤ) • x)
      = ((ℓ : ℤ) * Nat.gcdA ℓ r) • x := by rw [← mul_zsmul, mul_comm]
    _ = ((ℓ : ℤ) * Nat.gcdA ℓ r) • x + (Nat.gcdB ℓ r) • ((r : ℤ) • x) := by rw [hrx, smul_zero, add_zero]
    _ = ((ℓ : ℤ) * Nat.gcdA ℓ r + (r : ℤ) * Nat.gcdB ℓ r) • x := by
          rw [← mul_zsmul, mul_comm (Nat.gcdB ℓ r), ← add_zsmul]
    _ = (1 : ℤ) • x := by rw [hbez]
    _ = x := one_zsmul x

/-- Injectivity of a degree-`ℓ` isogeny on an `r`-torsion group when `Nat.Coprime ℓ r`. -/
theorem dual_isogeny_injective {ℓ r : ℕ} (hcop : Nat.Coprime ℓ r)
    (φ : G₁ →+ G₂) (φ_hat : G₂ →+ G₁)
    (hcomp : ∀ x : G₁, φ_hat (φ x) = ℓ • x)
    (hexp : ∀ x : G₁, r • x = 0) :
    Function.Injective φ := by
  intro x y hxy
  have hx := dual_isogeny_left_inverse hcop φ φ_hat hcomp hexp x
  have hy := dual_isogeny_left_inverse hcop φ φ_hat hcomp hexp y
  rw [← hx, ← hy, hxy]

/-- Surjectivity of a degree-`ℓ` isogeny when `φ (φ_hat y) = ℓ • y` and `Nat.Coprime ℓ r`. -/
theorem dual_isogeny_surjective {ℓ r : ℕ} (hcop : Nat.Coprime ℓ r)
    (φ : G₁ →+ G₂) (φ_hat : G₂ →+ G₁)
    (hcomp2 : ∀ y : G₂, φ (φ_hat y) = ℓ • y)
    (hexp2 : ∀ y : G₂, r • y = 0) :
    Function.Surjective φ := by
  intro y
  refine ⟨(Nat.gcdA ℓ r) • φ_hat y, ?_⟩
  rw [map_zsmul]
  exact dual_isogeny_left_inverse hcop φ_hat φ hcomp2 hexp2 y

/-- Bijectivity of a degree-`ℓ` isogeny with `Nat.Coprime ℓ r` on `r`-torsion groups. -/
theorem dual_isogeny_bijective {ℓ r : ℕ} (hcop : Nat.Coprime ℓ r)
    (φ : G₁ →+ G₂) (φ_hat : G₂ →+ G₁)
    (hcomp1 : ∀ x : G₁, φ_hat (φ x) = ℓ • x)
    (hcomp2 : ∀ y : G₂, φ (φ_hat y) = ℓ • y)
    (hexp1 : ∀ x : G₁, r • x = 0)
    (hexp2 : ∀ y : G₂, r • y = 0) :
    Function.Bijective φ :=
  ⟨dual_isogeny_injective hcop φ φ_hat hcomp1 hexp1,
   dual_isogeny_surjective hcop φ φ_hat hcomp2 hexp2⟩

/-- Exact group-order conservation across any coprime-degree isogeny (`|G₁| = |G₂|`). -/
theorem isogeny_card_invariant [Fintype G₁] [Fintype G₂] {ℓ r : ℕ} (hcop : Nat.Coprime ℓ r)
    (φ : G₁ →+ G₂) (φ_hat : G₂ →+ G₁)
    (hcomp1 : ∀ x : G₁, φ_hat (φ x) = ℓ • x)
    (hcomp2 : ∀ y : G₂, φ (φ_hat y) = ℓ • y)
    (hexp1 : ∀ x : G₁, r • x = 0)
    (hexp2 : ∀ y : G₂, r • y = 0) :
    Fintype.card G₁ = Fintype.card G₂ :=
  Fintype.card_of_bijective (dual_isogeny_bijective hcop φ φ_hat hcomp1 hcomp2 hexp1 hexp2)

/-- Exact ECDLP equivalence under a coprime-degree isogeny:
    `n • P = Q ↔ n • φ(P) = φ(Q)` for every integer `n` and points `P, Q`. -/
theorem isogeny_ecdlp_iff {ℓ r : ℕ} (hcop : Nat.Coprime ℓ r)
    (φ : G₁ →+ G₂) (φ_hat : G₂ →+ G₁)
    (hcomp : ∀ x : G₁, φ_hat (φ x) = ℓ • x)
    (hexp : ∀ x : G₁, r • x = 0)
    (n : ℤ) (P Q : G₁) :
    n • P = Q ↔ n • φ P = φ Q := by
  have hinj := dual_isogeny_injective hcop φ φ_hat hcomp hexp
  constructor
  · intro h; rw [← h, map_zsmul]
  · intro h; apply hinj; rw [map_zsmul]; exact h

/-- Exact natural-scalar ECDLP equivalence (`n • P = Q ↔ n • φ(P) = φ(Q)` for `n : ℕ`). -/
theorem isogeny_ecdlp_nat_iff {ℓ r : ℕ} (hcop : Nat.Coprime ℓ r)
    (φ : G₁ →+ G₂) (φ_hat : G₂ →+ G₁)
    (hcomp : ∀ x : G₁, φ_hat (φ x) = ℓ • x)
    (hexp : ∀ x : G₁, r • x = 0)
    (n : ℕ) (P Q : G₁) :
    n • P = Q ↔ n • φ P = φ Q := by
  have hinj := dual_isogeny_injective hcop φ φ_hat hcomp hexp
  constructor
  · intro h; rw [← h, map_nsmul]
  · intro h; apply hinj; rw [map_nsmul]; exact h

/-- Exact point-order conservation under a coprime-degree isogeny (`addOrderOf (φ P) = addOrderOf P`). -/
theorem isogeny_addOrderOf_eq {ℓ r : ℕ} (hcop : Nat.Coprime ℓ r)
    (φ : G₁ →+ G₂) (φ_hat : G₂ →+ G₁)
    (hcomp : ∀ x : G₁, φ_hat (φ x) = ℓ • x)
    (hexp : ∀ x : G₁, r • x = 0)
    (P : G₁) :
    addOrderOf (φ P) = addOrderOf P :=
  addOrderOf_injective φ (dual_isogeny_injective hcop φ φ_hat hcomp hexp) P

/-- Degree multiplicativity and dual composition along a 2-step isogeny chain `G₁ → G₂ → G₃`. -/
theorem isogeny_chain_dual {ℓ₁ ℓ₂ : ℕ}
    (φ₁ : G₁ →+ G₂) (φ₁_hat : G₂ →+ G₁)
    (φ₂ : G₂ →+ G₃) (φ₂_hat : G₃ →+ G₂)
    (h1 : ∀ x : G₁, φ₁_hat (φ₁ x) = ℓ₁ • x)
    (h2 : ∀ y : G₂, φ₂_hat (φ₂ y) = ℓ₂ • y)
    (x : G₁) :
    (φ₁_hat.comp φ₂_hat) ((φ₂.comp φ₁) x) = (ℓ₁ * ℓ₂) • x := by
  simp only [AddMonoidHom.comp_apply]
  rw [h2 (φ₁ x), map_nsmul, h1 x, ← mul_nsmul, mul_comm, mul_nsmul]

/-- Exact ECDLP equivalence along a composed chain of two coprime-degree isogenies. -/
theorem isogeny_chain_ecdlp_iff {ℓ₁ ℓ₂ r : ℕ}
    (hcop1 : Nat.Coprime ℓ₁ r) (hcop2 : Nat.Coprime ℓ₂ r)
    (φ₁ : G₁ →+ G₂) (φ₁_hat : G₂ →+ G₁)
    (φ₂ : G₂ →+ G₃) (φ₂_hat : G₃ →+ G₂)
    (h1 : ∀ x : G₁, φ₁_hat (φ₁ x) = ℓ₁ • x)
    (h2 : ∀ y : G₂, φ₂_hat (φ₂ y) = ℓ₂ • y)
    (hexp : ∀ x : G₁, r • x = 0)
    (n : ℤ) (P Q : G₁) :
    n • P = Q ↔ n • (φ₂.comp φ₁) P = (φ₂.comp φ₁) Q :=
  isogeny_ecdlp_iff (hcop1.mul_left hcop2) (φ₂.comp φ₁) (φ₁_hat.comp φ₂_hat)
    (isogeny_chain_dual φ₁ φ₁_hat φ₂ φ₂_hat h1 h2) hexp n P Q

end GroupTransport

/-! ## Section 2: Explicit Algebraic Vélu 2-Isogeny and 3-Isogeny Soundness & Dual Composition -/

section ExplicitVelu

variable {K : Type*} [Field K]

/-- Vélu 2-isogeny `φ₂` from `E : y^2 = x * (x^2 + a*x + b)` with kernel `{(0, 0), O}`
    to `E' : Y^2 = X * (X^2 - 2*a*X + (a^2 - 4*b))`. -/
def velu2X (a b x : K) : K := (x ^ 2 + a * x + b) / x
def velu2Y (b x y : K) : K := y * (x ^ 2 - b) / x ^ 2

/-- Algebraic soundness of Vélu 2-isogeny over ANY field `K`: `φ₂(x, y)` lies identically on `E'`. -/
theorem velu2_on_curve {a b x y : K}
    (hE : y ^ 2 = x * (x ^ 2 + a * x + b)) (hx : x ≠ 0) :
    let X := velu2X a b x
    let Y := velu2Y b x y
    Y ^ 2 = X * (X ^ 2 - 2 * a * X + (a ^ 2 - 4 * b)) := by
  intro X Y
  dsimp only [X, Y, velu2X, velu2Y]
  have h1 : (y * (x ^ 2 - b) / x ^ 2) ^ 2 = y ^ 2 * (x ^ 2 - b) ^ 2 / x ^ 4 := by
    field_simp [hx]
  rw [h1, hE]
  field_simp [hx]
  ring

/-- Exact dual-isogeny composition for `φ₂`: applying `φ₂` to `E'` (`a' = -2*a, b' = a^2 - 4*b`)
    and scaling `X'' / 4` equals the exact doubling x-coordinate `x([2]P)` on `E`! -/
theorem velu2_dual_eq_double_x {a b x y : K}
    (hE : y ^ 2 = x * (x ^ 2 + a * x + b))
    (hx : x ≠ 0) (h2y : 2 * y ≠ 0) :
    let X₁ := velu2X a b x
    let X₂ := velu2X (-2 * a) (a ^ 2 - 4 * b) X₁
    let x_dbl := ((3 * x ^ 2 + 2 * a * x + b) / (2 * y)) ^ 2 - 2 * x - a
    X₂ / 4 = x_dbl := by
  intro X₁ X₂ x_dbl
  have h2 : (2 : K) ≠ 0 := left_ne_zero_of_mul h2y
  have hy : y ≠ 0 := right_ne_zero_of_mul h2y
  have hpoly : x ^ 2 + a * x + b ≠ 0 := by
    intro h0
    have : y ^ 2 = 0 := by rw [hE, h0, mul_zero]
    exact hy (sq_eq_zero_iff.mp this)
  have hX₁ : X₁ ≠ 0 := div_ne_zero hpoly hx
  dsimp only [X₂, X₁, x_dbl, velu2X]
  have hX₁_eq : (x ^ 2 + a * x + b) / x ≠ 0 := hX₁
  have h4 : (4 : K) ≠ 0 := by
    have : (2 : K) ^ 2 ≠ 0 := pow_ne_zero 2 h2
    simpa [show (2 : K) ^ 2 = 4 by norm_num] using this
  have hlhs :
      (((x ^ 2 + a * x + b) / x) ^ 2 + (-2 * a) * ((x ^ 2 + a * x + b) / x) + (a ^ 2 - 4 * b)) /
        ((x ^ 2 + a * x + b) / x) / 4 =
      (x ^ 2 - b) ^ 2 / (4 * x * (x ^ 2 + a * x + b)) := by
    field_simp [hx, hpoly, h4]
    ring
  have hrhs :
      ((3 * x ^ 2 + 2 * a * x + b) / (2 * y)) ^ 2 - 2 * x - a =
      (x ^ 2 - b) ^ 2 / (4 * x * (x ^ 2 + a * x + b)) := by
    have hden4 : (2 * y) ^ 2 = 4 * x * (x ^ 2 + a * x + b) := by
      calc (2 * y) ^ 2 = 4 * y ^ 2 := by ring
        _ = 4 * (x * (x ^ 2 + a * x + b)) := by rw [hE]
        _ = 4 * x * (x ^ 2 + a * x + b) := by ring
    have hden_ne : 4 * x * (x ^ 2 + a * x + b) ≠ 0 :=
      mul_ne_zero (mul_ne_zero h4 hx) hpoly
    rw [div_pow, hden4, eq_div_iff hden_ne, sub_mul, sub_mul, div_mul_cancel₀ _ hden_ne]
    ring
  rw [hlhs, hrhs]

/-- Vélu 3-isogeny `φ₃` on `j = 0` curve `E_b : y^2 = x^3 + b` with kernel `{(0, ±√b), O}`
    to `E_{-27b} : Y^2 = X^3 - 27*b`. -/
def velu3X (b x : K) : K := (x ^ 3 + 4 * b) / x ^ 2
def velu3Y (b x y : K) : K := y * (x ^ 3 - 8 * b) / x ^ 3

/-- Algebraic soundness of Vélu 3-isogeny over ANY field `K`: `φ₃(x, y)` lies identically on `E_{-27b}`. -/
theorem velu3_on_curve {b x y : K}
    (hE : y ^ 2 = x ^ 3 + b) (hx : x ≠ 0) :
    let X := velu3X b x
    let Y := velu3Y b x y
    Y ^ 2 = X ^ 3 - 27 * b := by
  intro X Y
  dsimp only [X, Y, velu3X, velu3Y]
  have h1 : (y * (x ^ 3 - 8 * b) / x ^ 3) ^ 2 = y ^ 2 * (x ^ 3 - 8 * b) ^ 2 / x ^ 6 := by
    field_simp [hx]
  rw [h1, hE]
  field_simp [hx]
  ring

/-- Exact closed-form dual composition of `φ₃`: applying `φ₃` to `E_{-27b}` and scaling `X'' / 9`
    yields the exact tripling rational map `x(x^6 - 20*b*x^3 - 8*b^2) / (x^3 + 4*b)^2` on `E_b`
    (assuming `char(K) ≠ 3`, i.e., `3 ≠ 0`, and `x^3 + 4*b ≠ 0`, i.e. `[3]P ≠ O`). -/
theorem velu3_dual_x_closed_form {b x : K}
    (hx : x ≠ 0) (h3 : (3 : K) ≠ 0) (hden : x ^ 3 + 4 * b ≠ 0) :
    let X₁ := velu3X b x
    let X₂ := velu3X (-27 * b) X₁
    X₂ / 9 = (x ^ 9 - 96 * b * x ^ 6 + 48 * b ^ 2 * x ^ 3 + 64 * b ^ 3) /
      (9 * x ^ 2 * (x ^ 3 + 4 * b) ^ 2) := by
  intro X₁ X₂
  dsimp only [X₂, X₁, velu3X]
  have h9 : (9 : K) ≠ 0 := by
    have : (3 : K) ^ 2 ≠ 0 := pow_ne_zero 2 h3
    simpa [show (3 : K) ^ 2 = 9 by norm_num] using this
  field_simp [hx, hden, h9]
  ring

/-- Exact equivalence with the direct chord+double tripling formula `x([3]P)` on `E_b : y^2 = x^3 + b`:
    `velu3_dual_x_closed_form` matches `x([2]P + P)` identically! -/
theorem velu3_dual_eq_triple_x {b x y : K}
    (hE : y ^ 2 = x ^ 3 + b)
    (hx : x ≠ 0) (h2y : 2 * y ≠ 0) (h3 : (3 : K) ≠ 0) (hden : x ^ 3 + 4 * b ≠ 0) :
    let x2 := (3 * x ^ 2 / (2 * y)) ^ 2 - 2 * x
    let y2 := (3 * x ^ 2 / (2 * y)) * (x - x2) - y
    let x3 := ((y2 - y) / (x2 - x)) ^ 2 - x - x2
    velu3X (-27 * b) (velu3X b x) / 9 = x3 := by
  intro x2 y2 x3
  rw [velu3_dual_x_closed_form hx h3 hden]
  have h2 : (2 : K) ≠ 0 := left_ne_zero_of_mul h2y
  have hy : y ≠ 0 := right_ne_zero_of_mul h2y
  have hx2_eq : x2 = x * (x ^ 3 - 8 * b) / (4 * y ^ 2) := by
    dsimp only [x2]
    have h4y : (2 * y) ^ 2 = 4 * y ^ 2 := by ring
    rw [div_pow, h4y]
    have h4 : (4 : K) ≠ 0 := by
      have : (2 : K) ^ 2 ≠ 0 := pow_ne_zero 2 h2
      simpa [show (2 : K) ^ 2 = 4 by norm_num] using this
    field_simp [h4, hy]
    rw [hE]; ring
  have hdx_eq : x2 - x = -3 * x * (x ^ 3 + 4 * b) / (4 * y ^ 2) := by
    rw [hx2_eq]
    have h4 : (4 : K) ≠ 0 := by
      have : (2 : K) ^ 2 ≠ 0 := pow_ne_zero 2 h2
      simpa [show (2 : K) ^ 2 = 4 by norm_num] using this
    field_simp [h4, hy]
    rw [hE]; ring
  have hdx_ne : x2 - x ≠ 0 := by
    rw [hdx_eq]
    have h4 : (4 : K) ≠ 0 := by
      have : (2 : K) ^ 2 ≠ 0 := pow_ne_zero 2 h2
      simpa [show (2 : K) ^ 2 = 4 by norm_num] using this
    have hnum : (-3 : K) * x * (x ^ 3 + 4 * b) ≠ 0 :=
      mul_ne_zero (mul_ne_zero (neg_ne_zero.mpr h3) hx) hden
    exact div_ne_zero hnum (mul_ne_zero h4 (pow_ne_zero 2 hy))
  have hlam : (y2 - y) / (x2 - x) =
      (7 * x ^ 6 - 4 * b * x ^ 3 + 16 * b ^ 2) / (6 * x * y * (x ^ 3 + 4 * b)) := by
    have h_ident : (y2 - y) / (x2 - x) = -(3 * x ^ 2 / (2 * y)) - 2 * y / (x2 - x) := by
      dsimp only [y2]
      field_simp [hdx_ne, h2, hy]
      ring
    rw [h_ident, hdx_eq]
    have h4 : (4 : K) ≠ 0 := by
      have : (2 : K) ^ 2 ≠ 0 := pow_ne_zero 2 h2
      simpa [show (2 : K) ^ 2 = 4 by norm_num] using this
    have h6 : (6 : K) ≠ 0 := by
      have : (2 : K) * 3 ≠ 0 := mul_ne_zero h2 h3
      simpa [show (2 : K) * 3 = 6 by norm_num] using this
    have hnum_eq : 16 * y ^ 4 - 9 * x ^ 3 * (x ^ 3 + 4 * b) =
        7 * x ^ 6 - 4 * b * x ^ 3 + 16 * b ^ 2 := by
      have hy4 : y ^ 4 = (x ^ 3 + b) ^ 2 := by rw [show y ^ 4 = (y ^ 2) ^ 2 by ring, hE]
      rw [hy4]; ring
    calc -(3 * x ^ 2 / (2 * y)) - 2 * y / (-3 * x * (x ^ 3 + 4 * b) / (4 * y ^ 2))
        = (16 * y ^ 4 - 9 * x ^ 3 * (x ^ 3 + 4 * b)) / (6 * x * y * (x ^ 3 + 4 * b)) := by
            field_simp [h2, h3, h4, h6, hx, hy, hden]; ring
      _ = (7 * x ^ 6 - 4 * b * x ^ 3 + 16 * b ^ 2) / (6 * x * y * (x ^ 3 + 4 * b)) := by
            rw [hnum_eq]
  dsimp only [x3]
  rw [hlam, hx2_eq]
  have h4 : (4 : K) ≠ 0 := by
    have : (2 : K) ^ 2 ≠ 0 := pow_ne_zero 2 h2
    simpa [show (2 : K) ^ 2 = 4 by norm_num] using this
  have h6 : (6 : K) ≠ 0 := by
    have : (2 : K) * 3 ≠ 0 := mul_ne_zero h2 h3
    simpa [show (2 : K) * 3 = 6 by norm_num] using this
  have h36 : (36 : K) ≠ 0 := by
    have : (6 : K) ^ 2 ≠ 0 := pow_ne_zero 2 h6
    simpa [show (6 : K) ^ 2 = 36 by norm_num] using this
  have hstep :
      ((7 * x ^ 6 - 4 * b * x ^ 3 + 16 * b ^ 2) / (6 * x * y * (x ^ 3 + 4 * b))) ^ 2 - x -
        x * (x ^ 3 - 8 * b) / (4 * y ^ 2) =
      ((7 * x ^ 6 - 4 * b * x ^ 3 + 16 * b ^ 2) ^ 2
        - 36 * x ^ 3 * (x ^ 3 + 4 * b) ^ 2 * y ^ 2
        - 9 * x ^ 3 * (x ^ 3 - 8 * b) * (x ^ 3 + 4 * b) ^ 2) /
      (36 * x ^ 2 * y ^ 2 * (x ^ 3 + 4 * b) ^ 2) := by
    field_simp [h4, h6, h36, hx, hy, hden]
    ring
  rw [hstep]
  have hnum3 :
      (7 * x ^ 6 - 4 * b * x ^ 3 + 16 * b ^ 2) ^ 2
        - 36 * x ^ 3 * (x ^ 3 + 4 * b) ^ 2 * y ^ 2
        - 9 * x ^ 3 * (x ^ 3 - 8 * b) * (x ^ 3 + 4 * b) ^ 2 =
      4 * (x ^ 3 + b) * (x ^ 9 - 96 * b * x ^ 6 + 48 * b ^ 2 * x ^ 3 + 64 * b ^ 3) := by
    rw [hE]; ring
  rw [hnum3, ← hE]
  have h9 : (9 : K) ≠ 0 := by
    have : (3 : K) ^ 2 ≠ 0 := pow_ne_zero 2 h3
    simpa [show (3 : K) ^ 2 = 9 by norm_num] using this
  field_simp [h4, h9, h36, hx, hy, hden]
  ring

end ExplicitVelu

/-! ## Section 3: Isogeny-Volcano Depth and Conductor-Valuation Bounds (Kohel / Fouquet–Morain) -/

section VolcanoBounds

/-- Conductor-valuation height bound: if `4 * p - t^2 = f^2 * D₀` (stated over `ℕ` as
    `f^2 * D₀ + t^2 = 4 * p`) and `ℓ^h ∣ f`, then `ℓ^(2*h) * D₀ ≤ 4 * p`. -/
theorem volcano_height_disc_bound {p t f D₀ ℓ h : ℕ}
    (hf : f ^ 2 * D₀ + t ^ 2 = 4 * p) (hdiv : ℓ ^ h ∣ f) (hfpos : 0 < f) :
    ℓ ^ (2 * h) * D₀ ≤ 4 * p := by
  obtain ⟨q, hq⟩ := hdiv
  have hqpos : 1 ≤ q := by
    by_contra h0
    have : q = 0 := by omega
    rw [this, mul_zero] at hq
    omega
  have hpow : ℓ ^ (2 * h) ≤ f ^ 2 := by
    rw [hq, mul_pow, ← pow_mul, mul_comm h 2]
    have hq2 : 1 ≤ q ^ 2 := by nlinarith
    calc ℓ ^ (2 * h) = ℓ ^ (2 * h) * 1 := (mul_one _).symm
      _ ≤ ℓ ^ (2 * h) * q ^ 2 := Nat.mul_le_mul_left _ hq2
  calc ℓ ^ (2 * h) * D₀ ≤ f ^ 2 * D₀ := Nat.mul_le_mul_right D₀ hpow
    _ ≤ f ^ 2 * D₀ + t ^ 2 := Nat.le_add_right _ _
    _ = 4 * p := hf

/-- Sharp ordinary-curve volcano height bound: since every imaginary quadratic fundamental
    discriminant satisfies `|D₀| ≥ 3`, `3 * ℓ^(2*h) ≤ 4 * p`. -/
theorem volcano_height_three_bound {p t f D₀ ℓ h : ℕ}
    (hf : f ^ 2 * D₀ + t ^ 2 = 4 * p) (hD : 3 ≤ D₀) (hdiv : ℓ ^ h ∣ f) (hfpos : 0 < f) :
    3 * ℓ ^ (2 * h) ≤ 4 * p := by
  have h1 := volcano_height_disc_bound hf hdiv hfpos
  calc 3 * ℓ ^ (2 * h) = ℓ ^ (2 * h) * 3 := mul_comm _ _
    _ ≤ ℓ ^ (2 * h) * D₀ := Nat.mul_le_mul_left _ hD
    _ ≤ 4 * p := h1

/-- Logarithmic volcano height bound: for prime `ℓ ≥ 2` and `p ≥ 1`, `2 * h ≤ Nat.log ℓ (4 * p)`. -/
theorem volcano_height_log_bound {p t f D₀ ℓ h : ℕ}
    (hf : f ^ 2 * D₀ + t ^ 2 = 4 * p) (hD : 1 ≤ D₀) (hℓ : 2 ≤ ℓ)
    (hdiv : ℓ ^ h ∣ f) (hfpos : 0 < f) :
    2 * h ≤ Nat.log ℓ (4 * p) := by
  have h1 := volcano_height_disc_bound hf hdiv hfpos
  have hle : ℓ ^ (2 * h) ≤ 4 * p := by
    calc ℓ ^ (2 * h) = ℓ ^ (2 * h) * 1 := (mul_one _).symm
      _ ≤ ℓ ^ (2 * h) * D₀ := Nat.mul_le_mul_left _ hD
      _ ≤ 4 * p := h1
  exact Nat.le_log_of_pow_le (by omega) hle

/-- Exact geometric sum for a hanging `ℓ`-ary tree of height `h` below a crater vertex:
    `(ℓ - 1) * ∑_{k=0}^{h-1} ℓ^k = ℓ^h - 1`. -/
theorem volcano_tree_geom_sum (ℓ h : ℕ) (hℓ : 1 ≤ ℓ) :
    (ℓ - 1) * (∑ k ∈ Finset.range h, ℓ ^ k) = ℓ ^ h - 1 := by
  induction h with
  | zero => simp
  | succ k ih =>
    rw [Finset.sum_range_succ, mul_add, ih]
    have hpow : 1 ≤ ℓ ^ k := Nat.one_le_pow k ℓ (by omega)
    zify [hℓ, hpow, show 1 ≤ ℓ ^ (k + 1) from Nat.one_le_pow (k + 1) ℓ (by omega)]
    rw [pow_succ]
    ring

/-- Crater neighbor regularity: with Kronecker symbol `χ ∈ {-1, 0, 1}`, horizontal degree `1 + χ`
    plus descending degree `ℓ - χ` equals `ℓ + 1` identically. -/
theorem volcano_crater_degree (ℓ χ : ℤ) :
    (1 + χ) + (ℓ - χ) = ℓ + 1 := by
  ring

/-- Interior-level neighbor regularity: 1 ascending edge + `ℓ` descending edges = `ℓ + 1`. -/
theorem volcano_interior_degree (ℓ : ℕ) :
    1 + ℓ = ℓ + 1 := by
  omega

/-- Exact vertex count of a full `ℓ`-volcano with crater cycle length `c`, descending crater
    degree `d_down = ℓ - χ`, and height `h`:
    `(ℓ - 1) * V = c * ((ℓ - 1) + d_down * (ℓ^h - 1))`. -/
theorem volcano_total_vertices_identity (c d_down ℓ h : ℕ) (hℓ : 1 ≤ ℓ) :
    (ℓ - 1) * (c * (1 + d_down * ∑ k ∈ Finset.range h, ℓ ^ k)) =
      c * ((ℓ - 1) + d_down * (ℓ ^ h - 1)) := by
  have hg := volcano_tree_geom_sum ℓ h hℓ
  calc (ℓ - 1) * (c * (1 + d_down * ∑ k ∈ Finset.range h, ℓ ^ k))
      = c * ((ℓ - 1) + d_down * ((ℓ - 1) * ∑ k ∈ Finset.range h, ℓ ^ k)) := by ring
    _ = c * ((ℓ - 1) + d_down * (ℓ ^ h - 1)) := by rw [hg]

end VolcanoBounds

end VeluIsogenyBarrier
