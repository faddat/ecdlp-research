import Mathlib.Algebra.Field.Basic
import Mathlib.Tactic

/-!
# Explicit Vélu 2- and 3-Isogenies, Exact Dual-Isogeny Composition, Discriminant Transport,
# and the Classical Level-2 Modular Polynomial `Φ₂(j(E), j(E')) = 0`

Self-contained, zero-`sorry` Lean 4 formalization over any field `K` (`(2 : K) ≠ 0`, `(3 : K) ≠ 0`):

1. **General Vélu 2-Isogeny (`velu2Map`) on Any Short-Weierstrass Curve with a 2-Torsion Point `(r, 0)`:**
   - Given `E : y^2 = x^3 + A*x + B` with `r^3 + A*r + B = 0` and `t = 3*r^2 + A`, the codomain
     `E' : Y^2 = X^3 + A'*X + B'` (`A' = A - 5*t`, `B' = B - 7*r*t`) receives `velu2Map r A (x, y) =
     (x + t/(x - r), y*(1 - t/(x - r)^2))`.
   - Proves `velu2_on_curve`, `velu2_neg`, `velu2_dual_torsion_on_curve` (`(-2*r, 0) ∈ E'`),
     `velu2_double_codomain` (`A'' = 16*A`, `B'' = 64*B`), `velu2Dual_on_curve`, and the exact
     dual-isogeny composition identity **`velu2_dual_comp_eq_dbl`**: `velu2Dual (velu2Map P) = [2]P`
     in BOTH `x` and `y` coordinates!
2. **Exact Discriminant Factorizations & Level-2 Modular Polynomial `Φ₂(j(E), j(E')) = 0`:**
   - `sw_disc_factor_of_two_torsion`: `4*A^3 + 27*B^2 = (3*r^2 + A)^2 * (4*A + 3*r^2)`.
   - `velu2_codomain_disc_factor`: `4*A'^3 + 27*B'^2 = -16 * (3*r^2 + A) * (4*A + 3*r^2)^2`.
   - `velu2_nonsingular_iff`: `E'` is nonsingular iff `E` is nonsingular.
   - `velu2_jInv_weber_param`: with Weber parameter `u = (4*A + 3*r^2)/(3*r^2 + A)`,
     `j(E) = 256 * (u - 1)^3 / u` and `j(E') = 16 * (16 - u)^3 / u^2`.
   - **`velu2_satisfies_Phi2`**: for EVERY nonsingular short-Weierstrass curve `E` with a
     2-torsion point `(r, 0)`, its Vélu 2-isogenous curve `E'` satisfies the classical level-2
     modular polynomial `Φ₂(j(E), j(E')) = 0` identically!
3. **Explicit Vélu 3-Isogeny, Dual 3-Isogeny, and `√(-3)` CM Endomorphism on `j = 0` Curves `y^2 = x^3 + B`:**
   - `velu3_on_curve`: `ψ(x, y) = ((x^3 + 4*B)/x^2, y*(x^3 - 8*B)/x^3)` maps `E_B` onto `E_{-27B}`.
   - `velu3_neg`: negation equivariance.
   - `velu3Dual_on_curve`: `ψ̂(X, Y) = ((X^3 - 108*B)/(9*X^2), Y*(X^3 + 216*B)/(27*X^3))` maps
     `E_{-27B}` back onto `E_B`.
   - **`velu3_dual_comp_x_eq_tripling`**: `(ψ̂(ψ(x, y))).1 = φ₃(x) / ψ₃(x)^2`, matching the exact
     `x`-tripling rational function on `y^2 = x^3 + B`.
   - **`j0_sqrt_neg3_endomorphism`**: when `δ^2 = -3` in `K`, the rescaled map
     `((x^3 + 4*B)/(-3*x^2), y*(x^3 - 8*B)/(-3*δ*x^3))` is a self-endomorphism of `E_B`
     whose square has `x`-coordinate equal to `x([3]P)`.

All proofs use standard Lean 4 / Mathlib axioms only (`propext`, `Classical.choice`, `Quot.sound`),
with zero `sorry`, zero `axiom`, and zero `native_decide`.
-/

namespace VeluIsogeny

/-! ## Section 1: Short-Weierstrass Curves & General Vélu 2-Isogeny -/

section Velu2

variable {K : Type*} [Field K]

/-- Short-Weierstrass curve equation `y^2 = x^3 + A*x + B`. -/
def OnSW (A B x y : K) : Prop :=
  y ^ 2 = x ^ 3 + A * x + B

/-- Affine doubling `[2](x, y)` on `y^2 = x^3 + A*x + B`. -/
def swDbl (A : K) (P : K × K) : K × K :=
  let lam := (3 * P.1 ^ 2 + A) / (2 * P.2)
  let x2 := lam ^ 2 - 2 * P.1
  (x2, lam * (P.1 - x2) - P.2)

/-- Vélu 2-isogeny slope parameter `t = 3*r^2 + A` for 2-torsion point `(r, 0)`. -/
def velu2T (r A : K) : K := 3 * r ^ 2 + A

/-- Vélu 2-isogeny codomain coefficient `A' = A - 5*t`. -/
def velu2A (r A : K) : K := A - 5 * velu2T r A

/-- Vélu 2-isogeny codomain coefficient `B' = B - 7*r*t`. -/
def velu2B (r A B : K) : K := B - 7 * r * velu2T r A

/-- Explicit Vélu 2-isogeny map `φ : E → E'` with kernel `{O, (r, 0)}`. -/
def velu2Map (r A : K) (P : K × K) : K × K :=
  let t := velu2T r A
  (P.1 + t / (P.1 - r), P.2 * (1 - t / (P.1 - r) ^ 2))

/-- Explicit dual 2-isogeny `φ̂ : E' → E` (composed with `[2]`-rescaling `(X/4, Y/8)`). -/
def velu2Dual (r A : K) (Q : K × K) : K × K :=
  let tp := -4 * A - 3 * r ^ 2
  ((Q.1 + tp / (Q.1 + 2 * r)) / 4, Q.2 * (1 - tp / (Q.1 + 2 * r) ^ 2) / 8)

/-- Negation equivariance of `velu2Map`. -/
theorem velu2_neg (r A x y : K) :
    velu2Map r A (x, -y) = ((velu2Map r A (x, y)).1, -(velu2Map r A (x, y)).2) := by
  unfold velu2Map
  refine Prod.ext rfl ?_
  dsimp only
  ring

/-- **Vélu 2-Isogeny Curve Preservation (`velu2_on_curve`):**
If `(r, 0) ∈ E` and `(x, y) ∈ E` with `x ≠ r`, then `velu2Map r A (x, y) ∈ E'`. -/
theorem velu2_on_curve {r A B x y : K} (hT : OnSW A B r 0) (hP : OnSW A B x y)
    (hne : x - r ≠ 0) :
    OnSW (velu2A r A) (velu2B r A B) (velu2Map r A (x, y)).1 (velu2Map r A (x, y)).2 := by
  unfold OnSW at hT hP
  have hB : B = -(r ^ 3 + A * r) := by linear_combination -hT
  unfold OnSW velu2A velu2B velu2Map velu2T
  dsimp only
  have hmul : (y * (1 - (3 * r ^ 2 + A) / (x - r) ^ 2)) ^ 2 =
      y ^ 2 * (1 - (3 * r ^ 2 + A) / (x - r) ^ 2) ^ 2 := by ring
  rw [hmul, hP, hB]
  field_simp [hne]
  ring

/-- The dual 2-torsion point `(-2*r, 0)` always lies on the codomain curve `E'`. -/
theorem velu2_dual_torsion_on_curve {r A B : K} (hT : OnSW A B r 0) :
    OnSW (velu2A r A) (velu2B r A B) (-2 * r) 0 := by
  unfold OnSW at hT
  unfold OnSW velu2A velu2B velu2T
  linear_combination hT

/-- Applying Vélu's 2-isogeny a second time at `(-2*r, 0)` yields the `[2]`-scaled curve
`(16*A, 64*B) = (2^4*A, 2^6*B)`. -/
theorem velu2_double_codomain {r A B : K} (hT : OnSW A B r 0) :
    velu2A (-2 * r) (velu2A r A) = 16 * A ∧
    velu2B (-2 * r) (velu2A r A) (velu2B r A B) = 64 * B := by
  unfold OnSW at hT
  unfold velu2A velu2B velu2T
  constructor
  · ring
  · linear_combination 63 * hT

/-- **Dual 2-Isogeny Curve Preservation (`velu2Dual_on_curve`):**
For `(X, Y) ∈ E'` with `X + 2*r ≠ 0` and `(2 : K) ≠ 0`, `velu2Dual r A (X, Y) ∈ E`. -/
theorem velu2Dual_on_curve {r A B X Y : K} (h2 : (2 : K) ≠ 0)
    (hT : OnSW A B r 0) (hQ : OnSW (velu2A r A) (velu2B r A B) X Y)
    (hne : X + 2 * r ≠ 0) :
    OnSW A B (velu2Dual r A (X, Y)).1 (velu2Dual r A (X, Y)).2 := by
  have hT' : OnSW (velu2A r A) (velu2B r A B) (-2 * r) 0 := velu2_dual_torsion_on_curve hT
  have hne' : X - (-2 * r) ≠ 0 := by
    have : X - (-2 * r) = X + 2 * r := by ring
    rwa [this]
  have h2step := velu2_on_curve hT' hQ hne'
  rcases velu2_double_codomain hT with ⟨hA'', hB''⟩
  rw [hA'', hB''] at h2step
  unfold OnSW at h2step
  unfold OnSW velu2Dual
  dsimp only
  have htp_eq : velu2T (-2 * r) (velu2A r A) = -4 * A - 3 * r ^ 2 := by
    simp only [velu2T, velu2A]; ring
  have hsub_eq : X - (-2 * r) = X + 2 * r := by ring
  unfold velu2Map at h2step
  dsimp only at h2step
  rw [htp_eq, hsub_eq] at h2step
  have h64 : (64 : K) ≠ 0 := by
    have : (64 : K) = 2 * 2 * 2 * 2 * 2 * 2 := by norm_num
    rw [this]; exact mul_ne_zero (mul_ne_zero (mul_ne_zero (mul_ne_zero (mul_ne_zero h2 h2) h2) h2) h2) h2
  have h8 : (8 : K) ≠ 0 := by
    have : (8 : K) = 2 * 2 * 2 := by norm_num
    rw [this]; exact mul_ne_zero (mul_ne_zero h2 h2) h2
  have h4 : (4 : K) ≠ 0 := by
    have : (4 : K) = 2 * 2 := by norm_num
    rw [this]; exact mul_ne_zero h2 h2
  have hscaled := congrArg (fun z => z / 64) h2step
  have hl : (Y * (1 - (-4 * A - 3 * r ^ 2) / (X + 2 * r) ^ 2)) ^ 2 / 64 =
      (Y * (1 - (-4 * A - 3 * r ^ 2) / (X + 2 * r) ^ 2) / 8) ^ 2 := by
    field_simp [h8, h64]; ring
  have hr : ((X + (-4 * A - 3 * r ^ 2) / (X + 2 * r)) ^ 3 +
      16 * A * (X + (-4 * A - 3 * r ^ 2) / (X + 2 * r)) + 64 * B) / 64 =
      ((X + (-4 * A - 3 * r ^ 2) / (X + 2 * r)) / 4) ^ 3 +
      A * ((X + (-4 * A - 3 * r ^ 2) / (X + 2 * r)) / 4) + B := by
    field_simp [h4, h64]; ring
  rw [hl, hr] at hscaled
  exact hscaled

/-- **Exact Dual 2-Isogeny Composition Theorem (`velu2_dual_comp_eq_dbl`):**
For every `(x, y) ∈ E` with `x ≠ r`, `y ≠ 0`, and `(2 : K) ≠ 0`,
`velu2Dual r A (velu2Map r A (x, y)) = swDbl A (x, y)` in BOTH `x` and `y` coordinates! -/
theorem velu2_dual_comp_eq_dbl {r A B x y : K} (h2 : (2 : K) ≠ 0)
    (hT : OnSW A B r 0) (hP : OnSW A B x y) (hne : x - r ≠ 0) (hy : y ≠ 0) :
    velu2Dual r A (velu2Map r A (x, y)) = swDbl A (x, y) := by
  unfold OnSW at hT hP
  have hB : B = -(r ^ 3 + A * r) := by linear_combination -hT
  have hy2 : y ^ 2 = (x - r) * ((x - r) ^ 2 + 3 * r * (x - r) + (3 * r ^ 2 + A)) := by
    rw [hP, hB]; ring
  have hshift : (x + (3 * r ^ 2 + A) / (x - r)) + 2 * r = y ^ 2 / (x - r) ^ 2 := by
    rw [hy2]
    field_simp [hne]
    ring
  have hshift_ne : (x + (3 * r ^ 2 + A) / (x - r)) + 2 * r ≠ 0 := by
    rw [hshift]
    exact div_ne_zero (pow_ne_zero 2 hy) (pow_ne_zero 2 hne)
  have h4 : (4 : K) ≠ 0 := by
    have : (4 : K) = 2 * 2 := by norm_num
    rw [this]; exact mul_ne_zero h2 h2
  have h8 : (8 : K) ≠ 0 := by
    have : (8 : K) = 2 * 2 * 2 := by norm_num
    rw [this]; exact mul_ne_zero (mul_ne_zero h2 h2) h2
  unfold velu2Dual velu2Map velu2T swDbl
  refine Prod.ext ?_ ?_
  · dsimp only
    rw [hshift]
    have hdiv : (-4 * A - 3 * r ^ 2) / (y ^ 2 / (x - r) ^ 2) =
        (-4 * A - 3 * r ^ 2) * (x - r) ^ 2 / y ^ 2 := by
      field_simp [hne, hy]
    rw [hdiv]
    have hy2_ne : y ^ 2 ≠ 0 := pow_ne_zero 2 hy
    field_simp [h2, h4, hne, hy, hy2_ne]
    rw [hP, hB]
    ring
  · dsimp only
    rw [hshift]
    have hdiv2 : (-4 * A - 3 * r ^ 2) / (y ^ 2 / (x - r) ^ 2) ^ 2 =
        (-4 * A - 3 * r ^ 2) * (x - r) ^ 4 / y ^ 4 := by
      field_simp [hne, hy]
    rw [hdiv2]
    have hy4_ne : y ^ 4 ≠ 0 := pow_ne_zero 4 hy
    have hmul_y :
        (y * (1 - (3 * r ^ 2 + A) / (x - r) ^ 2) *
          (1 - (-4 * A - 3 * r ^ 2) * (x - r) ^ 4 / y ^ 4)) / 8 =
        (y * ((x - r) ^ 2 - (3 * r ^ 2 + A)) * (y ^ 4 - (-4 * A - 3 * r ^ 2) * (x - r) ^ 4)) /
          (8 * (x - r) ^ 2 * y ^ 4) := by
      field_simp [h8, hne, hy, hy4_ne]
    have hmul_rhs :
        (3 * x ^ 2 + A) / (2 * y) * (x - (((3 * x ^ 2 + A) / (2 * y)) ^ 2 - 2 * x)) - y =
        (y * (4 * (3 * x ^ 2 + A) * (3 * x * y ^ 2) - (3 * x ^ 2 + A) ^ 3 - 8 * y ^ 4)) /
          (8 * y ^ 4) := by
      field_simp [h2, h8, hy, hy4_ne]
      ring
    rw [hmul_y, hmul_rhs]
    have hden1 : 8 * (x - r) ^ 2 * y ^ 4 ≠ 0 :=
      mul_ne_zero (mul_ne_zero h8 (pow_ne_zero 2 hne)) hy4_ne
    have hden2 : 8 * y ^ 4 ≠ 0 := mul_ne_zero h8 hy4_ne
    rw [div_eq_div_iff hden1 hden2]
    -- Reduce y^4 and y^2 via hP and hB so ring closes identically
    have hy4 : y ^ 4 = (y ^ 2) ^ 2 := by ring
    rw [hy4, hP, hB]
    ring

end Velu2

/-! ## Section 2: Discriminant Transport & Classical Level-2 Modular Polynomial `Φ₂(j, j') = 0` -/

section ModularPhi2

variable {K : Type*} [Field K]

/-- Discriminant polynomial `D(A, B) = 4*A^3 + 27*B^2` (with `Δ = -16 * D(A, B)`). -/
def swDisc (A B : K) : K := 4 * A ^ 3 + 27 * B ^ 2

/-- Elliptic-curve `j`-invariant `j(A, B) = 1728 * 4 * A^3 / (4*A^3 + 27*B^2)`. -/
def jInv (A B : K) : K := 1728 * 4 * A ^ 3 / swDisc A B

/-- Classical symmetric level-2 modular polynomial `Φ₂(X, Y)`. -/
def Phi2 (X Y : K) : K :=
  X ^ 3 + Y ^ 3 - X ^ 2 * Y ^ 2
  + 1488 * X * Y * (X + Y)
  - 162000 * (X ^ 2 + Y ^ 2)
  + 40773375 * X * Y
  + 8748000000 * (X + Y)
  - 157464000000000

/-- **Exact Discriminant Factorization at a 2-Torsion Point:**
If `r^3 + A*r + B = 0`, then `4*A^3 + 27*B^2 = (3*r^2 + A)^2 * (4*A + 3*r^2)`. -/
theorem sw_disc_factor_of_two_torsion {r A B : K} (hT : OnSW A B r 0) :
    swDisc A B = (velu2T r A) ^ 2 * (4 * A + 3 * r ^ 2) := by
  unfold OnSW at hT
  have hB : B = -(r ^ 3 + A * r) := by linear_combination -hT
  unfold swDisc velu2T
  rw [hB]
  ring

/-- **Exact Codomain Discriminant Factorization:**
`4*A'^3 + 27*B'^2 = -16 * (3*r^2 + A) * (4*A + 3*r^2)^2`. -/
theorem velu2_codomain_disc_factor {r A B : K} (hT : OnSW A B r 0) :
    swDisc (velu2A r A) (velu2B r A B) = -16 * velu2T r A * (4 * A + 3 * r ^ 2) ^ 2 := by
  unfold OnSW at hT
  have hB : B = -(r ^ 3 + A * r) := by linear_combination -hT
  unfold swDisc velu2A velu2B velu2T
  rw [hB]
  ring

/-- **Nonsingularity Preservation Under Vélu 2-Isogeny:**
For `(2 : K) ≠ 0`, `E'` is nonsingular iff `E` is nonsingular. -/
theorem velu2_nonsingular_iff {r A B : K} (h2 : (2 : K) ≠ 0) (hT : OnSW A B r 0) :
    swDisc (velu2A r A) (velu2B r A B) ≠ 0 ↔ swDisc A B ≠ 0 := by
  rw [sw_disc_factor_of_two_torsion hT, velu2_codomain_disc_factor hT]
  have hm16 : (-16 : K) ≠ 0 := by
    have : (-16 : K) = -(2 * 2 * 2 * 2) := by norm_num
    rw [this]; exact neg_ne_zero.mpr (mul_ne_zero (mul_ne_zero (mul_ne_zero h2 h2) h2) h2)
  constructor
  · intro hne h0
    rcases mul_eq_zero.mp h0 with ht2 | hs
    · have ht : velu2T r A = 0 := sq_eq_zero_iff.mp ht2
      exact hne (by rw [ht]; ring)
    · exact hne (by rw [hs]; ring)
  · intro hne
    have ht : velu2T r A ≠ 0 := fun h0 => hne (by rw [h0]; ring)
    have hs : 4 * A + 3 * r ^ 2 ≠ 0 := fun h0 => hne (by rw [h0]; ring)
    exact mul_ne_zero (mul_ne_zero hm16 ht) (pow_ne_zero 2 hs)

/-- **Weber Rational Parameterization of 2-Isogenous `j`-Invariants:**
With `u = (4*A + 3*r^2) / (3*r^2 + A)`, `j(E) = 256*(u - 1)^3 / u` and
`j(E') = 16*(16 - u)^3 / u^2`. -/
theorem velu2_jInv_weber_param {r A B : K} (h2 : (2 : K) ≠ 0) (h3 : (3 : K) ≠ 0)
    (hT : OnSW A B r 0) (hns : swDisc A B ≠ 0) :
    let u := (4 * A + 3 * r ^ 2) / velu2T r A
    jInv A B = 256 * (u - 1) ^ 3 / u ∧
    jInv (velu2A r A) (velu2B r A B) = 16 * (16 - u) ^ 3 / u ^ 2 := by
  have hfac := sw_disc_factor_of_two_torsion hT
  set t := velu2T r A
  set s := 4 * A + 3 * r ^ 2
  have ht : t ≠ 0 := fun h0 => hns (by rw [hfac, h0]; ring)
  have hs : s ≠ 0 := fun h0 => hns (by rw [hfac, h0]; ring)
  have hu : s / t ≠ 0 := div_ne_zero hs ht
  have h16 : (16 : K) ≠ 0 := by
    have : (16 : K) = 2 * 2 * 2 * 2 := by norm_num
    rw [this]; exact mul_ne_zero (mul_ne_zero (mul_ne_zero h2 h2) h2) h2
  have hm16 : (-16 : K) ≠ 0 := neg_ne_zero.mpr h16
  have h27 : (27 : K) ≠ 0 := by
    have : (27 : K) = 3 * 3 * 3 := by norm_num
    rw [this]; exact mul_ne_zero (mul_ne_zero h3 h3) h3
  have h3A : 3 * A = s - t := by simp only [s, t, velu2T]; ring
  have h3Ap : 3 * velu2A r A = s - 16 * t := by simp only [s, t, velu2A, velu2T]; ring
  dsimp only
  constructor
  · unfold jInv
    rw [hfac]
    have hA_eq : A = (s - t) / 3 := eq_div_of_mul_eq h3 (by linear_combination h3A)
    rw [hA_eq]
    field_simp [h3, h27, ht, hs, hu]
    ring
  · unfold jInv
    rw [velu2_codomain_disc_factor hT]
    have hAp_eq : velu2A r A = (s - 16 * t) / 3 :=
      eq_div_of_mul_eq h3 (by linear_combination h3Ap)
    rw [hAp_eq]
    have hd_lhs : -16 * t * s ^ 2 ≠ 0 := mul_ne_zero (mul_ne_zero hm16 ht) (pow_ne_zero 2 hs)
    have hd_rhs : (s / t) ^ 2 ≠ 0 := pow_ne_zero 2 hu
    rw [div_eq_div_iff hd_lhs hd_rhs]
    field_simp [h3, h27, ht]
    ring

/-- **Classical Level-2 Modular Polynomial Identity (`velu2_satisfies_Phi2`):**
For ANY nonsingular short-Weierstrass curve `E` with a 2-torsion point `(r, 0)` over ANY field `K`
(`char K ≠ 2, 3`), its Vélu 2-isogenous codomain `E'` satisfies `Φ₂(j(E), j(E')) = 0` identically! -/
theorem velu2_satisfies_Phi2 {r A B : K} (h2 : (2 : K) ≠ 0) (h3 : (3 : K) ≠ 0)
    (hT : OnSW A B r 0) (hns : swDisc A B ≠ 0) :
    Phi2 (jInv A B) (jInv (velu2A r A) (velu2B r A B)) = 0 := by
  have hfac := sw_disc_factor_of_two_torsion hT
  have ht : velu2T r A ≠ 0 := fun h0 => hns (by rw [hfac, h0]; ring)
  have hs : 4 * A + 3 * r ^ 2 ≠ 0 := fun h0 => hns (by rw [hfac, h0]; ring)
  set u := (4 * A + 3 * r ^ 2) / velu2T r A
  have hu : u ≠ 0 := div_ne_zero hs ht
  rcases velu2_jInv_weber_param h2 h3 hT hns with ⟨hj1, hj2⟩
  rw [hj1, hj2]
  unfold Phi2
  field_simp [hu]
  ring

end ModularPhi2

/-! ## Section 3: Explicit Vélu 3-Isogeny, Dual 3-Isogeny, and `√(-3)` Endomorphism on `j = 0` Curves -/

section Velu3J0

variable {K : Type*} [Field K]

/-- Explicit Vélu 3-isogeny `ψ : E_B → E_{-27B}` on `j = 0` curves `y^2 = x^3 + B`. -/
def velu3Map (B : K) (P : K × K) : K × K :=
  ((P.1 ^ 3 + 4 * B) / P.1 ^ 2, P.2 * (P.1 ^ 3 - 8 * B) / P.1 ^ 3)

/-- Explicit dual 3-isogeny `ψ̂ : E_{-27B} → E_B` on `j = 0` curves. -/
def velu3Dual (B : K) (Q : K × K) : K × K :=
  ((Q.1 ^ 3 - 108 * B) / (9 * Q.1 ^ 2), Q.2 * (Q.1 ^ 3 + 216 * B) / (27 * Q.1 ^ 3))

/-- Exact `x`-coordinate of `[3](x, y)` on `y^2 = x^3 + B` (`φ₃(x) / ψ₃(x)^2`). -/
def j0TripX (B x : K) : K :=
  let psi3 := 3 * x ^ 4 + 12 * B * x
  let phi3 := x * psi3 ^ 2 - 4 * (x ^ 3 + B) * (2 * x ^ 6 + 40 * B * x ^ 3 - 16 * B ^ 2)
  phi3 / psi3 ^ 2

/-- Negation equivariance of `velu3Map`. -/
theorem velu3_neg (B x y : K) :
    velu3Map B (x, -y) = ((velu3Map B (x, y)).1, -(velu3Map B (x, y)).2) := by
  unfold velu3Map
  refine Prod.ext rfl ?_
  dsimp only
  ring

/-- **Vélu 3-Isogeny Curve Preservation (`velu3_on_curve`):**
`velu3Map B` maps `y^2 = x^3 + B` (`x ≠ 0`) onto `Y^2 = X^3 - 27*B`. -/
theorem velu3_on_curve {B x y : K} (hx : x ≠ 0) (hP : OnSW 0 B x y) :
    OnSW 0 (-27 * B) (velu3Map B (x, y)).1 (velu3Map B (x, y)).2 := by
  unfold OnSW at hP
  unfold OnSW velu3Map
  dsimp only
  have hl : (y * (x ^ 3 - 8 * B) / x ^ 3) ^ 2 = y ^ 2 * (x ^ 3 - 8 * B) ^ 2 / x ^ 6 := by
    field_simp [hx]
  rw [hl, hP]
  field_simp [hx]
  ring

/-- **Dual 3-Isogeny Curve Preservation (`velu3Dual_on_curve`):**
`velu3Dual B` maps `Y^2 = X^3 - 27*B` (`X ≠ 0`, `3 ≠ 0`) back onto `y^2 = x^3 + B`. -/
theorem velu3Dual_on_curve {B X Y : K} (h3 : (3 : K) ≠ 0) (hX : X ≠ 0)
    (hQ : OnSW 0 (-27 * B) X Y) :
    OnSW 0 B (velu3Dual B (X, Y)).1 (velu3Dual B (X, Y)).2 := by
  have h9 : (9 : K) ≠ 0 := by
    have : (9 : K) = 3 * 3 := by norm_num
    rw [this]; exact mul_ne_zero h3 h3
  have h27 : (27 : K) ≠ 0 := by
    have : (27 : K) = 3 * 3 * 3 := by norm_num
    rw [this]; exact mul_ne_zero (mul_ne_zero h3 h3) h3
  have h729 : (729 : K) ≠ 0 := by
    have : (729 : K) = 27 * 27 := by norm_num
    rw [this]; exact mul_ne_zero h27 h27
  unfold OnSW at hQ
  unfold OnSW velu3Dual
  dsimp only
  have hl : (Y * (X ^ 3 + 216 * B) / (27 * X ^ 3)) ^ 2 =
      Y ^ 2 * (X ^ 3 + 216 * B) ^ 2 / (729 * X ^ 6) := by
    field_simp [h3, h27, h729, hX]
    ring
  rw [hl, hQ]
  field_simp [h3, h9, h27, h729, hX]
  ring

/-- **Exact Dual 3-Isogeny Composition Theorem (`velu3_dual_comp_x_eq_tripling`):**
For every `x ≠ 0` with `x^3 + 4*B ≠ 0` and `(3 : K) ≠ 0`,
`(velu3Dual B (velu3Map B (x, y))).1 = j0TripX B x = φ₃(x) / ψ₃(x)^2`. -/
theorem velu3_dual_comp_x_eq_tripling {B x y : K} (h3 : (3 : K) ≠ 0)
    (hx : x ≠ 0) (hpsi : x ^ 3 + 4 * B ≠ 0) :
    (velu3Dual B (velu3Map B (x, y))).1 = j0TripX B x := by
  have h9 : (9 : K) ≠ 0 := by
    have : (9 : K) = 3 * 3 := by norm_num
    rw [this]; exact mul_ne_zero h3 h3
  have hpsi3 : 3 * x ^ 4 + 12 * B * x ≠ 0 := by
    have : 3 * x ^ 4 + 12 * B * x = 3 * x * (x ^ 3 + 4 * B) := by ring
    rw [this]; exact mul_ne_zero (mul_ne_zero h3 hx) hpsi
  have hX : (x ^ 3 + 4 * B) / x ^ 2 ≠ 0 := div_ne_zero hpsi (pow_ne_zero 2 hx)
  unfold velu3Dual velu3Map j0TripX
  dsimp only
  have hd1 : 9 * ((x ^ 3 + 4 * B) / x ^ 2) ^ 2 ≠ 0 := mul_ne_zero h9 (pow_ne_zero 2 hX)
  have hd2 : 9 * x ^ 2 * (x ^ 3 + 4 * B) ^ 2 ≠ 0 :=
    mul_ne_zero (mul_ne_zero h9 (pow_ne_zero 2 hx)) (pow_ne_zero 2 hpsi)
  have h1 : (((x ^ 3 + 4 * B) / x ^ 2) ^ 3 - 108 * B) / (9 * ((x ^ 3 + 4 * B) / x ^ 2) ^ 2) =
      ((x ^ 3 + 4 * B) ^ 3 - 108 * B * x ^ 6) / (9 * x ^ 2 * (x ^ 3 + 4 * B) ^ 2) := by
    rw [div_eq_div_iff hd1 hd2]
    field_simp [hx]
  rw [h1, div_eq_div_iff hd2 (pow_ne_zero 2 hpsi3)]
  ring

/-- **CM `√(-3)` Endomorphism on `j = 0` Curves:**
When `δ^2 = -3` in `K` (e.g. `δ = ω - ω^2` for a primitive cube root of unity `ω`),
`cmSqrtNeg3 B δ (x, y) = ((x^3 + 4*B)/(-3*x^2), y*(x^3 - 8*B)/(-3*δ*x^3))` is a
self-endomorphism of `E_B : y^2 = x^3 + B` whose square has `x`-coordinate `x([3]P)`. -/
def cmSqrtNeg3 (B δ : K) (P : K × K) : K × K :=
  ((P.1 ^ 3 + 4 * B) / (-3 * P.1 ^ 2), P.2 * (P.1 ^ 3 - 8 * B) / (-3 * δ * P.1 ^ 3))

theorem j0_cm_sqrt_neg3_on_curve {B δ x y : K} (h3 : (3 : K) ≠ 0) (hδ : δ ^ 2 = -3)
    (hx : x ≠ 0) (hP : OnSW 0 B x y) :
    OnSW 0 B (cmSqrtNeg3 B δ (x, y)).1 (cmSqrtNeg3 B δ (x, y)).2 := by
  have hδne : δ ≠ 0 := by
    intro h0; rw [h0] at hδ; norm_num at hδ; exact h3 (by linear_combination hδ)
  have hm3 : (-3 : K) ≠ 0 := neg_ne_zero.mpr h3
  have h9 : (9 : K) ≠ 0 := by
    have : (9 : K) = 3 * 3 := by norm_num
    rw [this]; exact mul_ne_zero h3 h3
  have h27 : (-27 : K) ≠ 0 := by
    have : (-27 : K) = -(3 * 3 * 3) := by norm_num
    rw [this]; exact neg_ne_zero.mpr (mul_ne_zero (mul_ne_zero h3 h3) h3)
  unfold OnSW at hP
  unfold OnSW cmSqrtNeg3
  dsimp only
  have hl : (y * (x ^ 3 - 8 * B) / (-3 * δ * x ^ 3)) ^ 2 =
      y ^ 2 * (x ^ 3 - 8 * B) ^ 2 / (9 * δ ^ 2 * x ^ 6) := by
    field_simp [h3, hm3, h9, hδne, hx]
    ring
  rw [hl, hδ, hP]
  field_simp [h3, hm3, h9, h27, hx]
  ring

theorem j0_cm_sqrt_neg3_sq_x_eq_tripling {B δ x y : K} (h3 : (3 : K) ≠ 0)
    (hx : x ≠ 0) (hpsi : x ^ 3 + 4 * B ≠ 0) :
    (cmSqrtNeg3 B δ (cmSqrtNeg3 B δ (x, y))).1 = j0TripX B x := by
  have hm3 : (-3 : K) ≠ 0 := neg_ne_zero.mpr h3
  have hpsi3 : 3 * x ^ 4 + 12 * B * x ≠ 0 := by
    have : 3 * x ^ 4 + 12 * B * x = 3 * x * (x ^ 3 + 4 * B) := by ring
    rw [this]; exact mul_ne_zero (mul_ne_zero h3 hx) hpsi
  have h9 : (9 : K) ≠ 0 := by
    have : (9 : K) = 3 * 3 := by norm_num
    rw [this]; exact mul_ne_zero h3 h3
  have hX : (x ^ 3 + 4 * B) / (-3 * x ^ 2) ≠ 0 :=
    div_ne_zero hpsi (mul_ne_zero hm3 (pow_ne_zero 2 hx))
  unfold cmSqrtNeg3 j0TripX
  dsimp only
  have hd1 : -3 * ((x ^ 3 + 4 * B) / (-3 * x ^ 2)) ^ 2 ≠ 0 :=
    mul_ne_zero hm3 (pow_ne_zero 2 hX)
  have hd2 : 9 * x ^ 2 * (x ^ 3 + 4 * B) ^ 2 ≠ 0 :=
    mul_ne_zero (mul_ne_zero h9 (pow_ne_zero 2 hx)) (pow_ne_zero 2 hpsi)
  have h1 : (((x ^ 3 + 4 * B) / (-3 * x ^ 2)) ^ 3 + 4 * B) / (-3 * ((x ^ 3 + 4 * B) / (-3 * x ^ 2)) ^ 2) =
      ((x ^ 3 + 4 * B) ^ 3 - 108 * B * x ^ 6) / (9 * x ^ 2 * (x ^ 3 + 4 * B) ^ 2) := by
    rw [div_eq_div_iff hd1 hd2]
    field_simp [h3, hm3, hx]
    ring
  rw [h1, div_eq_div_iff hd2 (pow_ne_zero 2 hpsi3)]
  ring

end Velu3J0

end VeluIsogeny
