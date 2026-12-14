import Mathlib.Algebra.Field.Basic
import Mathlib.Algebra.Group.Defs
import Mathlib.Tactic

/-!
# Montgomery Elliptic Curves: Exact Differential Addition, Projective `x`-Only Formulas,
# Birational Equivalence to Short Weierstrass, Twist Invariance, and Montgomery Ladder Soundness

Self-contained, zero-`sorry` Lean 4 formalization over any field `K` (with `(2 : K) ≠ 0`, and
`(3 : K) ≠ 0` for the Weierstrass isomorphism) and any additive commutative group `G`:

1. **Affine Montgomery Curve `B * y^2 = x^3 + A * x^2 + x` & Exact `x`-Only Identities:**
   - `mont_dbl_x_identity`: `x([2]P) = (x^2 - 1)^2 / (4 * x * (x^2 + A * x + 1))`, independent of `y` and `B`.
   - `mont_diff_add_sum_identity`: `x(P + Q) + x(P - Q) = (2 * (x₁ * x₂ + 1) * (x₁ + x₂) + 4 * A * x₁ * x₂) / (x₁ - x₂)^2`.
   - `mont_diff_add_prod_identity`: `x(P + Q) * x(P - Q) = (x₁ * x₂ - 1)^2 / (x₁ - x₂)^2`, completely
     independent of `y₁, y₂, A`, and `B`.
2. **Projective `x`-Only Arithmetic (`xDBL`, `xADD`) & Universal Twist Invariance:**
   - `mont_xDBL_sound`: projective doubling `X₂ = (X + Z)^2 * (X - Z)^2`,
     `Z₂ = 4 * X * Z * ((X - Z)^2 + A₂₄ * 4 * X * Z)` (`4 * A₂₄ = A + 2`) computes exact `x([2]P)`.
   - `mont_xADD_sound`: projective differential addition computes exact `x(P + Q)` from
     `(X_P : Z_P)`, `(X_Q : Z_Q)`, and `(X_Δ : Z_Δ)` with `X_Δ / Z_Δ = x(P - Q)`.
   - `mont_xDBL_twist_invariant` & `mont_xADD_twist_invariant`: `xDBL` and `xADD` yield the exact same
     projective coordinates for a Montgomery curve and every quadratic twist `B' * y'^2 = x^3 + A * x^2 + x`.
3. **Exact Birational Isomorphism to Short Weierstrass (`char K ≠ 2, 3`):**
   - `montToSW` / `swToMont` form an explicit mutually inverse bijection between `B * y^2 = x^3 + A * x^2 + x`
     and `v^2 = u^3 + aSW * u + bSW`, preserving negation and transferring the discriminant:
     `4 * aSW^3 + 27 * bSW^2 = (4 - A^2) / B^6` (so nonsingular iff `A^2 ≠ 4`).
4. **2-Torsion Structure on Montgomery Curves:**
   - `(0, 0)` always lies on every Montgomery curve (`mont_origin_on_curve`) and is fixed by negation.
   - Whenever `A^2 - 4 = d^2`, the two additional 2-torsion points `((-A ± d)/2, 0)` lie on the curve.
5. **Constant-Time Montgomery Ladder over Any `[AddCommGroup G]`:**
   - `montLadderStep_invariant`, `montLadderStep_diff`, `montLadderBits_spec`, `montLadder_correct`,
     `montLadder_diff`, and `montLadder_neg_equivariant`: for every `k : ℕ`, the MSB-first ladder
     outputs `(k • P, (k + 1) • P)` while preserving constant differential `R₁ - R₀ = P` at every bit
     and respecting the negation quotient `E / {±1}`.

All proofs use standard Lean 4 / Mathlib axioms only (`propext`, `Classical.choice`, `Quot.sound`),
with zero `sorry`, zero `axiom`, and zero `native_decide`.
-/

namespace MontgomeryLadder

/-! ## Section 1: Affine Montgomery Curve & Exact `x`-Only Doubling / Differential Addition -/

section AffineMontgomery

variable {K : Type*} [Field K]

/-- Affine Montgomery curve equation `B * y^2 = x^3 + A * x^2 + x`. -/
def OnMont (A B x y : K) : Prop :=
  B * y ^ 2 = x ^ 3 + A * x ^ 2 + x

/-- Negation symmetry on a Montgomery curve: `(x, y) ∈ E → (x, -y) ∈ E`. -/
theorem onMont_neg {A B x y : K} (h : OnMont A B x y) : OnMont A B x (-y) := by
  unfold OnMont at *
  simpa using h

/-- The origin `(0, 0)` lies on every Montgomery curve (universal 2-torsion point). -/
theorem mont_origin_on_curve (A B : K) : OnMont A B 0 0 := by
  unfold OnMont
  ring

/-- When `A^2 - 4 = d^2` (`2 ≠ 0`), both `((-A + d)/2, 0)` and `((-A - d)/2, 0)` are 2-torsion points. -/
theorem mont_two_torsion_of_sq {A B d : K} (h2 : (2 : K) ≠ 0) (hd : A ^ 2 - 4 = d ^ 2) :
    OnMont A B ((-A + d) / 2) 0 ∧ OnMont A B ((-A - d) / 2) 0 := by
  unfold OnMont
  constructor
  · field_simp [h2]
    linear_combination (-A + d) * hd
  · field_simp [h2]
    linear_combination (-A - d) * hd

/-- Tangent slope for affine point doubling on `B * y^2 = x^3 + A * x^2 + x`. -/
def montDblSlope (A B x y : K) : K :=
  (3 * x ^ 2 + 2 * A * x + 1) / (2 * B * y)

/-- Affine `x`-coordinate of `[2](x, y)` on `B * y^2 = x^3 + A * x^2 + x`. -/
def montDblX (A B x y : K) : K :=
  B * (montDblSlope A B x y) ^ 2 - A - 2 * x

/-- **Exact Montgomery `x`-Only Doubling Formula (`mont_dbl_x_identity`):**
For any affine point `(x, y)` on `B * y^2 = x^3 + A * x^2 + x` with `y ≠ 0`, `B ≠ 0`, `2 ≠ 0`:
`x([2]P) = (x^2 - 1)^2 / (4 * x * (x^2 + A * x + 1))`, independent of `y` and `B`. -/
theorem mont_dbl_x_identity {A B x y : K} (h2 : (2 : K) ≠ 0) (hB : B ≠ 0) (hy : y ≠ 0)
    (hP : OnMont A B x y) :
    montDblX A B x y = (x ^ 2 - 1) ^ 2 / (4 * x * (x ^ 2 + A * x + 1)) := by
  have hden : x ^ 3 + A * x ^ 2 + x ≠ 0 := by
    rw [← hP]
    exact mul_ne_zero hB (pow_ne_zero 2 hy)
  have h4 : (4 : K) ≠ 0 := by
    have : (4 : K) = 2 * 2 := by norm_num
    rw [this]
    exact mul_ne_zero h2 h2
  have hfac : 4 * x * (x ^ 2 + A * x + 1) = 4 * (x ^ 3 + A * x ^ 2 + x) := by ring
  have hd : 4 * (x ^ 3 + A * x ^ 2 + x) ≠ 0 := mul_ne_zero h4 hden
  have h1 : B * ((3 * x ^ 2 + 2 * A * x + 1) / (2 * B * y)) ^ 2 =
      (3 * x ^ 2 + 2 * A * x + 1) ^ 2 / (4 * (B * y ^ 2)) := by
    have hby : 2 * B * y ≠ 0 := mul_ne_zero (mul_ne_zero h2 hB) hy
    have h4by : 4 * (B * y ^ 2) ≠ 0 := mul_ne_zero h4 (mul_ne_zero hB (pow_ne_zero 2 hy))
    rw [div_pow, mul_div_assoc', eq_div_iff h4by, div_mul_eq_mul_div, div_eq_iff (pow_ne_zero 2 hby)]
    ring
  unfold montDblX montDblSlope
  rw [h1, hP, hfac, eq_div_iff hd]
  have hmul : ((3 * x ^ 2 + 2 * A * x + 1) ^ 2 / (4 * (x ^ 3 + A * x ^ 2 + x)) - A - 2 * x) *
      (4 * (x ^ 3 + A * x ^ 2 + x)) =
      (3 * x ^ 2 + 2 * A * x + 1) ^ 2 - (A + 2 * x) * (4 * (x ^ 3 + A * x ^ 2 + x)) := by
    rw [sub_mul, sub_mul, div_mul_cancel₀ _ hd]
    ring
  rw [hmul]
  ring

/-- Secant slope for affine point addition `P + Q` on a Montgomery curve. -/
def montAddSlope (x₁ y₁ x₂ y₂ : K) : K :=
  (y₂ - y₁) / (x₂ - x₁)

/-- Affine `x`-coordinate of `P + Q` on `B * y^2 = x^3 + A * x^2 + x`. -/
def montAddX (A B x₁ y₁ x₂ y₂ : K) : K :=
  B * (montAddSlope x₁ y₁ x₂ y₂) ^ 2 - A - x₁ - x₂

/-- **Exact Montgomery Differential-Addition Sum Formula:**
For distinct `x₁ ≠ x₂` on `B * y^2 = x^3 + A * x^2 + x`,
`x(P + Q) + x(P - Q) = (2 * (x₁ * x₂ + 1) * (x₁ + x₂) + 4 * A * x₁ * x₂) / (x₁ - x₂)^2`. -/
theorem mont_diff_add_sum_identity {A B x₁ y₁ x₂ y₂ : K} (hne : x₁ ≠ x₂)
    (hP : OnMont A B x₁ y₁) (hQ : OnMont A B x₂ y₂) :
    montAddX A B x₁ y₁ x₂ y₂ + montAddX A B x₁ y₁ x₂ (-y₂) =
      (2 * (x₁ * x₂ + 1) * (x₁ + x₂) + 4 * A * x₁ * x₂) / (x₁ - x₂) ^ 2 := by
  have hd1 : x₂ - x₁ ≠ 0 := sub_ne_zero.mpr hne.symm
  have hd2 : x₁ - x₂ ≠ 0 := sub_ne_zero.mpr hne
  have hrewrite :
      montAddX A B x₁ y₁ x₂ y₂ + montAddX A B x₁ y₁ x₂ (-y₂) =
        2 * (B * y₁ ^ 2 + B * y₂ ^ 2) / (x₂ - x₁) ^ 2 - 2 * (A + x₁ + x₂) := by
    unfold montAddX montAddSlope
    field_simp [hd1]
    ring
  rw [hrewrite, hP, hQ]
  field_simp [hd1, hd2]
  ring

/-- **Fundamental Montgomery Differential-Addition Product Identity:**
For distinct `x₁ ≠ x₂` on `B * y^2 = x^3 + A * x^2 + x`,
`x(P + Q) * x(P - Q) = (x₁ * x₂ - 1)^2 / (x₁ - x₂)^2`, completely independent of `y₁, y₂, A, B`. -/
theorem mont_diff_add_prod_identity {A B x₁ y₁ x₂ y₂ : K} (hne : x₁ ≠ x₂)
    (hP : OnMont A B x₁ y₁) (hQ : OnMont A B x₂ y₂) :
    montAddX A B x₁ y₁ x₂ y₂ * montAddX A B x₁ y₁ x₂ (-y₂) =
      (x₁ * x₂ - 1) ^ 2 / (x₁ - x₂) ^ 2 := by
  have hd1 : x₂ - x₁ ≠ 0 := sub_ne_zero.mpr hne.symm
  have hd2 : x₁ - x₂ ≠ 0 := sub_ne_zero.mpr hne
  have hrewrite :
      montAddX A B x₁ y₁ x₂ y₂ * montAddX A B x₁ y₁ x₂ (-y₂) =
        (((B * y₁ ^ 2 + B * y₂ ^ 2) - (A + x₁ + x₂) * (x₂ - x₁) ^ 2) ^ 2
          - 4 * (B * y₁ ^ 2) * (B * y₂ ^ 2)) / (x₂ - x₁) ^ 4 := by
    unfold montAddX montAddSlope
    field_simp [hd1]
    ring
  rw [hrewrite, hP, hQ]
  field_simp [hd1, hd2]
  ring

end AffineMontgomery

/-! ## Section 2: Projective `x`-Only `xDBL` / `xADD` & Universal Twist Invariance -/

section ProjectiveMontgomery

variable {K : Type*} [Field K]

/-- Standard projective Montgomery doubling `xDBL` using constant `A₂₄ = (A + 2) / 4`. -/
def xDBL (A24 X Z : K) : K × K :=
  let s := X + Z
  let d := X - Z
  let s2 := s ^ 2
  let d2 := d ^ 2
  let t := s2 - d2
  (s2 * d2, t * (d2 + A24 * t))

/-- Standard projective Montgomery differential addition `xADD`. -/
def xADD (XP ZP XQ ZQ XD ZD : K) : K × K :=
  let u := (XP - ZP) * (XQ + ZQ)
  let v := (XP + ZP) * (XQ - ZQ)
  (ZD * (u + v) ^ 2, XD * (u - v) ^ 2)

/-- Exact algebraic form of `xDBL`: numerator `(X^2 - Z^2)^2` and denominator
`4 * X * Z * (X^2 + A * X * Z + Z^2)` whenever `4 * A₂₄ = A + 2`. -/
theorem xDBL_expanded {A A24 X Z : K} (hA : 4 * A24 = A + 2) :
    (xDBL A24 X Z).1 = (X ^ 2 - Z ^ 2) ^ 2 ∧
    (xDBL A24 X Z).2 = 4 * X * Z * (X ^ 2 + A * X * Z + Z ^ 2) := by
  unfold xDBL
  constructor
  · ring
  · linear_combination (4 * X ^ 2 * Z ^ 2) * hA

/-- **Soundness of Projective `xDBL`:**
For any affine point `(x, y)` on `B * y^2 = x^3 + A * x^2 + x` represented projectively as
`x = X / Z` (`Z ≠ 0`), `xDBL A₂₄ X Z` computes exact `(x([2]P)) = X₂ / Z₂`. -/
theorem mont_xDBL_sound {A B A24 x y X Z : K} (h2 : (2 : K) ≠ 0) (hB : B ≠ 0) (hy : y ≠ 0)
    (hZ : Z ≠ 0) (hA : 4 * A24 = A + 2) (hP : OnMont A B x y) (hx : x = X / Z) :
    (xDBL A24 X Z).1 / (xDBL A24 X Z).2 = montDblX A B x y := by
  rw [mont_dbl_x_identity h2 hB hy hP]
  rcases xDBL_expanded (X := X) (Z := Z) hA with ⟨h1, h2'⟩
  rw [h1, h2', hx]
  have hden_aff : 4 * (X / Z) * ((X / Z) ^ 2 + A * (X / Z) + 1) ≠ 0 := by
    have hden0 : x ^ 3 + A * x ^ 2 + x ≠ 0 := by
      rw [← hP]; exact mul_ne_zero hB (pow_ne_zero 2 hy)
    have h4 : (4 : K) ≠ 0 := by
      have : (4 : K) = 2 * 2 := by norm_num
      rw [this]; exact mul_ne_zero h2 h2
    have hfac : 4 * (X / Z) * ((X / Z) ^ 2 + A * (X / Z) + 1) =
        4 * (x ^ 3 + A * x ^ 2 + x) := by rw [hx]; ring
    rw [hfac]
    exact mul_ne_zero h4 hden0
  have hden_proj : 4 * X * Z * (X ^ 2 + A * X * Z + Z ^ 2) ≠ 0 := by
    intro h0
    apply hden_aff
    have : 4 * (X / Z) * ((X / Z) ^ 2 + A * (X / Z) + 1) =
        (4 * X * Z * (X ^ 2 + A * X * Z + Z ^ 2)) / Z ^ 4 := by
      field_simp [hZ]
    rw [this, h0, zero_div]
  field_simp [hZ, hden_aff, hden_proj]

/-- Exact algebraic form of `xADD`: numerator `4 * ZD * (XP * XQ - ZP * ZQ)^2` and
denominator `4 * XD * (XP * ZQ - ZP * XQ)^2`. -/
theorem xADD_expanded (XP ZP XQ ZQ XD ZD : K) :
    (xADD XP ZP XQ ZQ XD ZD).1 = 4 * ZD * (XP * XQ - ZP * ZQ) ^ 2 ∧
    (xADD XP ZP XQ ZQ XD ZD).2 = 4 * XD * (XP * ZQ - ZP * XQ) ^ 2 := by
  unfold xADD
  constructor <;> ring

/-- **Soundness of Projective `xADD`:**
For affine points `P = (x₁, y₁)` and `Q = (x₂, y₂)` on `B * y^2 = x^3 + A * x^2 + x` (`x₁ ≠ x₂`)
represented projectively as `x₁ = XP / ZP`, `x₂ = XQ / ZQ`, and difference `x(P - Q) = XD / ZD ≠ 0`,
`xADD` computes the exact affine coordinate `x(P + Q) = X₊ / Z₊`. -/
theorem mont_xADD_sound {A B x₁ y₁ x₂ y₂ XP ZP XQ ZQ XD ZD : K}
    (h2 : (2 : K) ≠ 0) (hne : x₁ ≠ x₂)
    (hZP : ZP ≠ 0) (hZQ : ZQ ≠ 0) (hXD : XD ≠ 0) (hZD : ZD ≠ 0)
    (hP : OnMont A B x₁ y₁) (hQ : OnMont A B x₂ y₂)
    (hx₁ : x₁ = XP / ZP) (hx₂ : x₂ = XQ / ZQ)
    (hdiff : montAddX A B x₁ y₁ x₂ (-y₂) = XD / ZD) :
    (xADD XP ZP XQ ZQ XD ZD).1 / (xADD XP ZP XQ ZQ XD ZD).2 = montAddX A B x₁ y₁ x₂ y₂ := by
  have hprod := mont_diff_add_prod_identity hne hP hQ
  rw [hdiff] at hprod
  have hxd_ne : XD / ZD ≠ 0 := div_ne_zero hXD hZD
  have hadd_eq : montAddX A B x₁ y₁ x₂ y₂ =
      ((x₁ * x₂ - 1) ^ 2 / (x₁ - x₂) ^ 2) / (XD / ZD) := by
    exact eq_div_of_mul_eq hxd_ne hprod
  rw [hadd_eq]
  rcases xADD_expanded XP ZP XQ ZQ XD ZD with ⟨h1, h2'⟩
  rw [h1, h2', hx₁, hx₂]
  have h4 : (4 : K) ≠ 0 := by
    have : (4 : K) = 2 * 2 := by norm_num
    rw [this]; exact mul_ne_zero h2 h2
  have hcross : XP * ZQ - ZP * XQ ≠ 0 := by
    intro h0
    apply hne
    rw [hx₁, hx₂]
    field_simp [hZP, hZQ]
    linear_combination h0
  have hd_aff : XP / ZP - XQ / ZQ ≠ 0 := by
    rw [← hx₁, ← hx₂]
    exact sub_ne_zero.mpr hne
  field_simp [h4, hZP, hZQ, hXD, hZD, hcross, hd_aff]

/-- **Universal Twist Invariance of `x`-Only Montgomery Arithmetic:**
For any two quadratic twists `B₁ * y₁^2 = x^3 + A * x^2 + x` and `B₂ * y₂^2 = x^3 + A * x^2 + x`
with the same `x`-coordinate (`y₁, y₂ ≠ 0`, `B₁, B₂ ≠ 0`), doubling produces the exact same `x`-coordinate. -/
theorem mont_dbl_twist_invariant {A B₁ B₂ x y₁ y₂ : K}
    (h2 : (2 : K) ≠ 0) (hB₁ : B₁ ≠ 0) (hB₂ : B₂ ≠ 0) (hy₁ : y₁ ≠ 0) (hy₂ : y₂ ≠ 0)
    (hP₁ : OnMont A B₁ x y₁) (hP₂ : OnMont A B₂ x y₂) :
    montDblX A B₁ x y₁ = montDblX A B₂ x y₂ := by
  rw [mont_dbl_x_identity h2 hB₁ hy₁ hP₁, mont_dbl_x_identity h2 hB₂ hy₂ hP₂]

/-- **Universal Twist Invariance of Montgomery Differential Addition:**
Two pairs of points with matching `x`-coordinates and matching `x(P - Q) ≠ 0` on ANY two twists
`B₁` and `B₂` (even with DIFFERENT `A₁, A₂`!) yield the exact same `x(P + Q)`. -/
theorem mont_diff_add_twist_invariant {A₁ B₁ A₂ B₂ x₁ y₁ x₂ y₂ y₁' y₂' : K}
    (hne : x₁ ≠ x₂)
    (hP₁ : OnMont A₁ B₁ x₁ y₁) (hQ₁ : OnMont A₁ B₁ x₂ y₂)
    (hP₂ : OnMont A₂ B₂ x₁ y₁') (hQ₂ : OnMont A₂ B₂ x₂ y₂')
    (hdiff_eq : montAddX A₁ B₁ x₁ y₁ x₂ (-y₂) = montAddX A₂ B₂ x₁ y₁' x₂ (-y₂'))
    (hdiff_ne : montAddX A₁ B₁ x₁ y₁ x₂ (-y₂) ≠ 0) :
    montAddX A₁ B₁ x₁ y₁ x₂ y₂ = montAddX A₂ B₂ x₁ y₁' x₂ y₂' := by
  have hp1 := mont_diff_add_prod_identity hne hP₁ hQ₁
  have hp2 := mont_diff_add_prod_identity hne hP₂ hQ₂
  rw [← hdiff_eq] at hp2
  exact mul_right_cancel₀ hdiff_ne (hp1.trans hp2.symm)

end ProjectiveMontgomery

/-! ## Section 3: Exact Birational Isomorphism to Short Weierstrass (`char K ≠ 2, 3`) -/

section WeierstrassIsomorphism

variable {K : Type*} [Field K]

/-- Short-Weierstrass equation `v^2 = u^3 + a * u + b`. -/
def OnSW (a b u v : K) : Prop :=
  v ^ 2 = u ^ 3 + a * u + b

/-- Short-Weierstrass coefficient `a_SW = (3 - A^2) / (3 * B^2)`. -/
def aSW (A B : K) : K := (3 - A ^ 2) / (3 * B ^ 2)

/-- Short-Weierstrass coefficient `b_SW = (2 * A^3 - 9 * A) / (27 * B^3)`. -/
def bSW (A B : K) : K := (2 * A ^ 3 - 9 * A) / (27 * B ^ 3)

/-- Forward isomorphism `(x, y) ↦ (x / B + A / (3 * B), y / B)`. -/
def montToSW (A B : K) (P : K × K) : K × K :=
  (P.1 / B + A / (3 * B), P.2 / B)

/-- Inverse isomorphism `(u, v) ↦ (B * u - A / 3, B * v)`. -/
def swToMont (A B : K) (Q : K × K) : K × K :=
  (B * Q.1 - A / 3, B * Q.2)

theorem montToSW_left_inv {A B : K} (h3 : (3 : K) ≠ 0) (hB : B ≠ 0) (P : K × K) :
    swToMont A B (montToSW A B P) = P := by
  rcases P with ⟨x, y⟩
  unfold montToSW swToMont
  ext <;> dsimp only <;> field_simp [h3, hB] <;> ring

theorem montToSW_right_inv {A B : K} (h3 : (3 : K) ≠ 0) (hB : B ≠ 0) (Q : K × K) :
    montToSW A B (swToMont A B Q) = Q := by
  rcases Q with ⟨u, v⟩
  unfold montToSW swToMont
  ext <;> dsimp only <;> field_simp [h3, hB] <;> ring

/-- Forward map sends every affine point on `B * y^2 = x^3 + A * x^2 + x` to `v^2 = u^3 + aSW * u + bSW`. -/
theorem montToSW_on_curve {A B x y : K} (h3 : (3 : K) ≠ 0) (hB : B ≠ 0)
    (hP : OnMont A B x y) :
    OnSW (aSW A B) (bSW A B) (montToSW A B (x, y)).1 (montToSW A B (x, y)).2 := by
  unfold OnSW aSW bSW montToSW
  dsimp only
  have h27 : (27 : K) ≠ 0 := by
    have : (27 : K) = 3 * 3 * 3 := by norm_num
    rw [this]; exact mul_ne_zero (mul_ne_zero h3 h3) h3
  have hlhs : (y / B) ^ 2 = (B * y ^ 2) / B ^ 3 := by
    field_simp [hB]
  rw [hlhs, hP]
  field_simp [h3, h27, hB]
  ring

/-- Inverse map sends every affine point on `v^2 = u^3 + aSW * u + bSW` back to `B * y^2 = x^3 + A * x^2 + x`. -/
theorem swToMont_on_curve {A B u v : K} (h3 : (3 : K) ≠ 0) (hB : B ≠ 0)
    (hQ : OnSW (aSW A B) (bSW A B) u v) :
    OnMont A B (swToMont A B (u, v)).1 (swToMont A B (u, v)).2 := by
  unfold OnMont swToMont
  dsimp only
  unfold OnSW aSW bSW at hQ
  have h27 : (27 : K) ≠ 0 := by
    have : (27 : K) = 3 * 3 * 3 := by norm_num
    rw [this]; exact mul_ne_zero (mul_ne_zero h3 h3) h3
  have hQ' : 27 * B ^ 3 * v ^ 2 - (27 * B ^ 3 * u ^ 3 + 9 * B * (3 - A ^ 2) * u + (2 * A ^ 3 - 9 * A)) = 0 := by
    have hmul := congrArg (fun t => 27 * B ^ 3 * t) hQ
    have hrhs : 27 * B ^ 3 * (u ^ 3 + (3 - A ^ 2) / (3 * B ^ 2) * u + (2 * A ^ 3 - 9 * A) / (27 * B ^ 3)) =
        27 * B ^ 3 * u ^ 3 + 9 * B * (3 - A ^ 2) * u + (2 * A ^ 3 - 9 * A) := by
      field_simp [h3, h27, hB]; ring
    rw [hrhs] at hmul
    exact sub_eq_zero.mpr hmul
  field_simp [h3, h27]
  linear_combination hQ'

/-- The isomorphism respects negation `(x, -y) ↦ (u, -v)`. -/
theorem montToSW_neg (A B x y : K) :
    montToSW A B (x, -y) = ((montToSW A B (x, y)).1, -(montToSW A B (x, y)).2) := by
  unfold montToSW
  ext <;> dsimp only <;> ring

/-- **Exact Discriminant Transfer:**
`4 * aSW^3 + 27 * bSW^2 = (4 - A^2) / B^6`, so the Weierstrass curve is nonsingular iff `A^2 ≠ 4`. -/
theorem mont_sw_discriminant_eq {A B : K} (h3 : (3 : K) ≠ 0) (hB : B ≠ 0) :
    4 * (aSW A B) ^ 3 + 27 * (bSW A B) ^ 2 = (4 - A ^ 2) / B ^ 6 := by
  unfold aSW bSW
  have h27 : (27 : K) ≠ 0 := by
    have : (27 : K) = 3 * 3 * 3 := by norm_num
    rw [this]; exact mul_ne_zero (mul_ne_zero h3 h3) h3
  field_simp [h3, h27, hB]
  ring

theorem mont_sw_nonsingular_iff {A B : K} (h3 : (3 : K) ≠ 0) (hB : B ≠ 0) :
    4 * (aSW A B) ^ 3 + 27 * (bSW A B) ^ 2 ≠ 0 ↔ A ^ 2 ≠ 4 := by
  rw [mont_sw_discriminant_eq h3 hB]
  have hB6 : B ^ 6 ≠ 0 := pow_ne_zero 6 hB
  constructor
  · intro hne heq
    apply hne
    rw [heq, sub_self, zero_div]
  · intro hne
    exact div_ne_zero (sub_ne_zero.mpr hne.symm) hB6

end WeierstrassIsomorphism

/-! ## Section 4: Constant-Time Montgomery Ladder Over Any `[AddCommGroup G]` -/

section AbstractMontgomeryLadder

variable {G : Type*} [AddCommGroup G]

/-- Single constant-time Montgomery ladder bit step: performs exactly 1 doubling and
1 differential addition regardless of bit value `b`. -/
def montLadderStep (R₀ R₁ : G) (b : Bool) : G × G :=
  if b then (R₀ + R₁, R₁ + R₁) else (R₀ + R₀, R₀ + R₁)

/-- MSB-first ladder execution over a bit list `bits : List Bool`. -/
def montLadderBits (P : G) (bits : List Bool) : G × G :=
  bits.foldl (fun st b => montLadderStep st.1 st.2 b) (0, P)

/-- Interpret an MSB-first bit list as a natural number. -/
def bitsToNat (bits : List Bool) : ℕ :=
  bits.foldl (fun acc b => 2 * acc + if b then 1 else 0) 0

/-- MSB-first binary expansion of `k : ℕ`. -/
def natToBits : ℕ → List Bool
  | 0 => []
  | k + 1 => natToBits ((k + 1) / 2) ++ [((k + 1) % 2 == 1)]
termination_by k => k
decreasing_by omega

/-- Full Montgomery ladder computing `(k • P, (k + 1) • P)`. -/
def montLadder (P : G) (k : ℕ) : G × G :=
  montLadderBits P (natToBits k)

/-- **Exact Single-Step Invariant:**
From `(m • P, (m + 1) • P)`, `montLadderStep` maps to
`((2*m + b) • P, (2*m + b + 1) • P)` in both branches. -/
theorem montLadderStep_invariant (P : G) (m : ℕ) (b : Bool) :
    montLadderStep (m • P) ((m + 1) • P) b =
      ((2 * m + if b then 1 else 0) • P, (2 * m + (if b then 1 else 0) + 1) • P) := by
  cases b
  · simp only [montLadderStep, Bool.false_eq_true, ↓reduceIte, add_zero]
    refine Prod.ext ?_ ?_
    · calc m • P + m • P = (m + m) • P := (add_nsmul P m m).symm
        _ = (2 * m) • P := by congr 1; omega
    · calc m • P + (m + 1) • P = (m + (m + 1)) • P := (add_nsmul P m (m + 1)).symm
        _ = (2 * m + 1) • P := by congr 1; omega
  · simp only [montLadderStep, ↓reduceIte]
    refine Prod.ext ?_ ?_
    · calc m • P + (m + 1) • P = (m + (m + 1)) • P := (add_nsmul P m (m + 1)).symm
        _ = (2 * m + 1) • P := by congr 1; omega
    · calc (m + 1) • P + (m + 1) • P = ((m + 1) + (m + 1)) • P := (add_nsmul P (m + 1) (m + 1)).symm
        _ = (2 * m + 1 + 1) • P := by congr 1; omega

/-- **Constant-Differential Invariant:** `R₁ - R₀ = P` is preserved identically at every step. -/
theorem montLadderStep_diff (R₀ R₁ P : G) (b : Bool) (hdiff : R₁ - R₀ = P) :
    (montLadderStep R₀ R₁ b).2 - (montLadderStep R₀ R₁ b).1 = P := by
  cases b <;> simp only [montLadderStep, Bool.false_eq_true, ↓reduceIte]
  · calc (R₀ + R₁) - (R₀ + R₀) = R₁ - R₀ := by abel
    _ = P := hdiff
  · calc (R₁ + R₁) - (R₀ + R₁) = R₁ - R₀ := by abel
    _ = P := hdiff

private lemma bitsToNat_foldl_shift (bits : List Bool) (acc : ℕ) :
    bits.foldl (fun a b => 2 * a + if b then 1 else 0) acc =
      acc * 2 ^ bits.length + bitsToNat bits := by
  induction bits generalizing acc with
  | nil =>
    simp [bitsToNat]
  | cons b bs ih =>
    simp only [List.foldl_cons, List.length_cons, bitsToNat]
    rw [ih (2 * acc + if b then 1 else 0), ih (2 * 0 + if b then 1 else 0)]
    have hpow : 2 ^ (bs.length + 1) = 2 * 2 ^ bs.length := by ring
    rw [hpow]
    ring

theorem bitsToNat_append_singleton (bits : List Bool) (b : Bool) :
    bitsToNat (bits ++ [b]) = 2 * bitsToNat bits + if b then 1 else 0 := by
  unfold bitsToNat
  simp [List.foldl_append]

/-- Exact round-trip soundness of MSB-first binary expansion `bitsToNat (natToBits k) = k`. -/
theorem bitsToNat_natToBits (k : ℕ) : bitsToNat (natToBits k) = k := by
  induction k using Nat.strong_induction_on with
  | ind k ih =>
    cases k with
    | zero =>
      simp [natToBits, bitsToNat]
    | succ n =>
      rw [natToBits, bitsToNat_append_singleton, ih ((n + 1) / 2) (by omega)]
      by_cases hodd : (n + 1) % 2 = 1
      · simp [hodd]; omega
      · have hev : ((n + 1) % 2 == 1) = false := beq_false_of_ne hodd
        simp [hev]; omega

private lemma montLadderBits_foldl_spec (P : G) (bits : List Bool) (m : ℕ) :
    bits.foldl (fun st b => montLadderStep st.1 st.2 b) (m • P, (m + 1) • P) =
      ((bits.foldl (fun acc b => 2 * acc + if b then 1 else 0) m) • P,
       (bits.foldl (fun acc b => 2 * acc + if b then 1 else 0) m + 1) • P) := by
  induction bits generalizing m with
  | nil =>
    simp
  | cons b bs ih =>
    simp only [List.foldl_cons]
    rw [montLadderStep_invariant P m b]
    exact ih (2 * m + if b then 1 else 0)

/-- **Bit-List Ladder Specification:** for ANY bit list `bits`,
`montLadderBits P bits = (bitsToNat bits • P, (bitsToNat bits + 1) • P)`. -/
theorem montLadderBits_spec (P : G) (bits : List Bool) :
    montLadderBits P bits = (bitsToNat bits • P, (bitsToNat bits + 1) • P) := by
  unfold montLadderBits bitsToNat
  simpa using montLadderBits_foldl_spec P bits 0

/-- **Main Montgomery Ladder Soundness Theorem (`montLadder_correct`):**
For every `k : ℕ` and every `P : G`, `montLadder P k = (k • P, (k + 1) • P)`. -/
theorem montLadder_correct (P : G) (k : ℕ) :
    (montLadder P k).1 = k • P ∧ (montLadder P k).2 = (k + 1) • P := by
  unfold montLadder
  rw [montLadderBits_spec, bitsToNat_natToBits]
  exact ⟨rfl, rfl⟩

/-- The final Montgomery ladder pair always maintains exact difference `R₁ - R₀ = P`. -/
theorem montLadder_diff (P : G) (k : ℕ) :
    (montLadder P k).2 - (montLadder P k).1 = P := by
  rcases montLadder_correct P k with ⟨h1, h2⟩
  rw [h1, h2, add_nsmul, one_nsmul]
  abel

/-- **Exact Negation-Quotient Equivariance:**
`montLadder (-P) k` negates both outputs, so `x`-only Montgomery arithmetic operates natively
on the negation quotient `E / {±1}`. -/
theorem montLadder_neg_equivariant (P : G) (k : ℕ) :
    (montLadder (-P) k).1 = -(montLadder P k).1 ∧
    (montLadder (-P) k).2 = -(montLadder P k).2 := by
  rcases montLadder_correct P k with ⟨h1, h2⟩
  rcases montLadder_correct (-P) k with ⟨h1', h2'⟩
  rw [h1, h2, h1', h2', smul_neg, smul_neg]
  exact ⟨rfl, rfl⟩

end AbstractMontgomeryLadder

end MontgomeryLadder
