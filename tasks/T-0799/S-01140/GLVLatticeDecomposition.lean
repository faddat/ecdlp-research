import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.Floor.Ring
import Mathlib.Tactic

/-!
# GLV Endomorphism Scalar Decomposition, Babai Rounding Bounds, Lagrange-Gauss 2D Lattice
# Reduction (Exact Hermite Constant `γ₂² = 4/3`), and Eisenstein Ring `ℤ[ω]` Rigidity

Self-contained, zero-`sorry` Lean 4 formalization over `ℤ`, `ℝ`, and any `[AddCommGroup G]`:

1. **GLV Kernel Lattice & Scalar Decomposition Soundness:**
   - `glv_decomp_congruent`: for any basis `(a₁, b₁), (a₂, b₂)` in the GLV kernel lattice
     `L_{λ,r} = {(u, v) ∈ ℤ² : r ∣ u + v*λ}` and any integers `k, c₁, c₂`, the decomposed
     pair `(k₁, k₂) = (k - c₁*a₁ - c₂*a₂, -c₁*b₁ - c₂*b₂)` satisfies `r ∣ (k₁ + k₂*λ) - k`.
   - `glv_decomp_group_sound`: in any `[AddCommGroup G]` with `r • P = 0` and endomorphism
     `φ(P) = λ • P`, `k₁ • P + k₂ • φ(P) = k • P`.
2. **Constructive Babai Rounding & Exact Error Bounds:**
   - `roundHalf_dist_le`: `c = ⌊t + 1/2⌋` satisfies `|t - c| ≤ 1/2`.
   - `babai_residual_exact`, `babai_linf_bound`, `babai_l2_sq_bound`: for any invertible basis
     (`Δ = a₁*b₂ - a₂*b₁ ≠ 0`), Babai rounding achieves `|k₁| ≤ (|a₁| + |a₂|)/2`,
     `|k₂| ≤ (|b₁| + |b₂|)/2`, and `k₁^2 + k₂^2 ≤ (‖v₁‖² + ‖v₂‖²)/2`.
3. **Lagrange-Gauss 2D Lattice Reduction & Exact Optimality:**
   - `lagrange_identity_2d`: `‖v₁‖² * ‖v₂‖² = Δ² + ⟨v₁, v₂⟩²`.
   - `gauss_reduced_det_bounds`: `3 * ‖v₁‖² * ‖v₂‖² ≤ 4 * Δ²` and `Δ² ≤ ‖v₁‖² * ‖v₂‖²`.
   - `gauss_reduced_hermite_bound`: `3 * ‖v₁‖⁴ ≤ 4 * Δ²` (exact 2D Hermite constant `γ₂² = 4/3`).
   - `gauss_reduced_shortest_vector`: `v₁` attains the exact first successive minimum `λ₁(L)`.
   - `gauss_reduced_second_minima`: `v₂` attains the exact second successive minimum `λ₂(L)`
     over all lattice vectors with `y ≠ 0`.
4. **Exact Eisenstein Ring `ℤ[ω]` Rigidity Barrier on `j = 0` GLV Lattices:**
   - `eisNorm_mul`, `eisNorm_rot`, `eisNorm_pos_of_ne_zero`, `eisenstein_euclidean_bounds`.
   - `eisenstein_three_rotation_identity`: `‖ρ‖² + ‖ω*ρ‖² + ‖ω²*ρ‖² = 4 * N(ρ)`.
   - `eisenstein_glv_ideal_norm_dvd`: whenever `r ∣ λ² + λ + 1` and `(u, v) ∈ L_{λ,r}`,
     `r ∣ u² - u*v + v²`.
   - **`eisenstein_glv_rigidity_barrier`**: for every positive `r` with `r ∣ λ² + λ + 1` and
     every nonzero `(u, v) ∈ L_{λ,r}`, `r ≤ u² - u*v + v²` and `2 * r ≤ 3 * (u² + v²)`
     (unconditional `Ω(√r)` GLV short-vector lower bound).

All proofs use standard Lean 4 / Mathlib axioms only (`propext`, `Classical.choice`, `Quot.sound`),
with zero `sorry`, zero `axiom`, and zero `native_decide`.
-/

namespace GLVLattice

/-! ## Section 1: GLV Kernel Lattice & Scalar Decomposition Soundness -/

section GLVDecomposition

/-- Membership in the 2D GLV kernel lattice `L_{λ, r} = {(u, v) ∈ ℤ² : r ∣ u + v*λ}`. -/
def InGLVKernel (r lam u v : ℤ) : Prop :=
  r ∣ (u + v * lam)

/-- Decomposed scalar pair `(k₁, k₂)` from integer rounding `(c₁, c₂)` of basis `(a₁, b₁), (a₂, b₂)`. -/
def glvDecomp (a₁ b₁ a₂ b₂ k c₁ c₂ : ℤ) : ℤ × ℤ :=
  (k - c₁ * a₁ - c₂ * a₂, -c₁ * b₁ - c₂ * b₂)

/-- **Exact Congruence of GLV Scalar Decomposition:**
For any `(a₁, b₁), (a₂, b₂) ∈ L_{λ,r}` and any integers `k, c₁, c₂`,
`r ∣ (k₁ + k₂ * λ) - k`. -/
theorem glv_decomp_congruent {r lam a₁ b₁ a₂ b₂ : ℤ}
    (hv1 : InGLVKernel r lam a₁ b₁) (hv2 : InGLVKernel r lam a₂ b₂)
    (k c₁ c₂ : ℤ) :
    let res := glvDecomp a₁ b₁ a₂ b₂ k c₁ c₂
    r ∣ (res.1 + res.2 * lam - k) := by
  unfold InGLVKernel at hv1 hv2
  dsimp only [glvDecomp]
  have hlin : (k - c₁ * a₁ - c₂ * a₂) + (-c₁ * b₁ - c₂ * b₂) * lam - k =
      -(c₁ * (a₁ + b₁ * lam) + c₂ * (a₂ + b₂ * lam)) := by ring
  rw [hlin]
  exact dvd_neg.mpr (dvd_add (dvd_mul_of_dvd_right hv1 c₁) (dvd_mul_of_dvd_right hv2 c₂))

/-- **Endomorphism Group-Law Soundness of GLV Decomposition:**
In any `[AddCommGroup G]`, if `r • P = 0` and `φ P = lam • P`, then
`k₁ • P + k₂ • φ P = k • P` identically. -/
theorem glv_decomp_group_sound {G : Type*} [AddCommGroup G]
    {r lam a₁ b₁ a₂ b₂ : ℤ} {P : G} {φ : G → G}
    (hord : r • P = 0) (heig : φ P = lam • P)
    (hv1 : InGLVKernel r lam a₁ b₁) (hv2 : InGLVKernel r lam a₂ b₂)
    (k c₁ c₂ : ℤ) :
    let res := glvDecomp a₁ b₁ a₂ b₂ k c₁ c₂
    res.1 • P + res.2 • φ P = k • P := by
  obtain ⟨q, hq⟩ := glv_decomp_congruent hv1 hv2 k c₁ c₂
  dsimp only [glvDecomp] at hq ⊢
  have hsum : (k - c₁ * a₁ - c₂ * a₂) + (-c₁ * b₁ - c₂ * b₂) * lam = k + q * r := by
    linear_combination hq
  calc
    (k - c₁ * a₁ - c₂ * a₂) • P + (-c₁ * b₁ - c₂ * b₂) • φ P
        = (k - c₁ * a₁ - c₂ * a₂) • P + (-c₁ * b₁ - c₂ * b₂) • (lam • P) := by rw [heig]
    _ = (k - c₁ * a₁ - c₂ * a₂) • P + ((-c₁ * b₁ - c₂ * b₂) * lam) • P := by rw [mul_zsmul]
    _ = ((k - c₁ * a₁ - c₂ * a₂) + (-c₁ * b₁ - c₂ * b₂) * lam) • P := (add_zsmul P _ _).symm
    _ = (k + q * r) • P := by rw [hsum]
    _ = k • P + (q * r) • P := add_zsmul P k (q * r)
    _ = k • P + q • (r • P) := by rw [mul_zsmul]
    _ = k • P := by rw [hord, smul_zero, add_zero]

end GLVDecomposition

/-! ## Section 2: Constructive Babai Rounding & Exact Error Bounds -/

section BabaiRounding

/-- Nearest-integer rounding `roundHalf t = ⌊t + 1/2⌋`. -/
noncomputable def roundHalf (t : ℝ) : ℤ := ⌊t + (1 : ℝ) / 2⌋

/-- Constructive rounding error bound: `|t - roundHalf t| ≤ 1/2` for every `t : ℝ`. -/
theorem roundHalf_dist_le (t : ℝ) : |t - (roundHalf t : ℝ)| ≤ (1 : ℝ) / 2 := by
  unfold roundHalf
  have h1 : (⌊t + (1 : ℝ) / 2⌋ : ℝ) ≤ t + (1 : ℝ) / 2 := Int.floor_le (t + 1 / 2)
  have h2 : t + (1 : ℝ) / 2 < (⌊t + (1 : ℝ) / 2⌋ : ℝ) + 1 := Int.lt_floor_add_one (t + 1 / 2)
  exact abs_le.mpr ⟨by linarith, by linarith⟩

/-- **Exact Babai Residual Representation:**
If `Δ = a₁*b₂ - a₂*b₁ ≠ 0`, `t₁ = b₂*k / Δ`, `t₂ = -b₁*k / Δ`, then for any integers `c₁, c₂`,
`(k₁, k₂) = (t₁ - c₁) * (a₁, b₁) + (t₂ - c₂) * (a₂, b₂)` in `ℝ²`. -/
theorem babai_residual_exact {a₁ b₁ a₂ b₂ k c₁ c₂ : ℤ}
    (hΔ : ((a₁ * b₂ - a₂ * b₁ : ℤ) : ℝ) ≠ 0) :
    let Δ : ℝ := ((a₁ * b₂ - a₂ * b₁ : ℤ) : ℝ)
    let t₁ : ℝ := (b₂ : ℝ) * (k : ℝ) / Δ
    let t₂ : ℝ := -(b₁ : ℝ) * (k : ℝ) / Δ
    let res := glvDecomp a₁ b₁ a₂ b₂ k c₁ c₂
    (res.1 : ℝ) = (t₁ - (c₁ : ℝ)) * (a₁ : ℝ) + (t₂ - (c₂ : ℝ)) * (a₂ : ℝ) ∧
    (res.2 : ℝ) = (t₁ - (c₁ : ℝ)) * (b₁ : ℝ) + (t₂ - (c₂ : ℝ)) * (b₂ : ℝ) := by
  dsimp only [glvDecomp]
  have hΔ' : (a₁ : ℝ) * (b₂ : ℝ) - (a₂ : ℝ) * (b₁ : ℝ) ≠ 0 := by
    simpa [Int.cast_sub, Int.cast_mul] using hΔ
  push_cast
  constructor <;> field_simp [hΔ'] <;> ring

/-- **Babai `ℓ_∞` Coordinate Bound:**
When `|t₁ - c₁| ≤ 1/2` and `|t₂ - c₂| ≤ 1/2`, `|k₁| ≤ (|a₁| + |a₂|)/2` and `|k₂| ≤ (|b₁| + |b₂|)/2`. -/
theorem babai_linf_bound {a₁ b₁ a₂ b₂ k c₁ c₂ : ℤ}
    (hΔ : ((a₁ * b₂ - a₂ * b₁ : ℤ) : ℝ) ≠ 0)
    (h1 : |(b₂ : ℝ) * (k : ℝ) / ((a₁ * b₂ - a₂ * b₁ : ℤ) : ℝ) - (c₁ : ℝ)| ≤ (1 : ℝ) / 2)
    (h2 : |-(b₁ : ℝ) * (k : ℝ) / ((a₁ * b₂ - a₂ * b₁ : ℤ) : ℝ) - (c₂ : ℝ)| ≤ (1 : ℝ) / 2) :
    let res := glvDecomp a₁ b₁ a₂ b₂ k c₁ c₂
    |(res.1 : ℝ)| ≤ (|(a₁ : ℝ)| + |(a₂ : ℝ)|) / 2 ∧
    |(res.2 : ℝ)| ≤ (|(b₁ : ℝ)| + |(b₂ : ℝ)|) / 2 := by
  rcases babai_residual_exact (k := k) (c₁ := c₁) (c₂ := c₂) hΔ with ⟨hr1, hr2⟩
  dsimp only at hr1 hr2 ⊢
  constructor
  · rw [hr1]
    calc
      |((b₂ : ℝ) * (k : ℝ) / ((a₁ * b₂ - a₂ * b₁ : ℤ) : ℝ) - (c₁ : ℝ)) * (a₁ : ℝ) +
        (-(b₁ : ℝ) * (k : ℝ) / ((a₁ * b₂ - a₂ * b₁ : ℤ) : ℝ) - (c₂ : ℝ)) * (a₂ : ℝ)|
          ≤ |((b₂ : ℝ) * (k : ℝ) / ((a₁ * b₂ - a₂ * b₁ : ℤ) : ℝ) - (c₁ : ℝ)) * (a₁ : ℝ)| +
            |(-(b₁ : ℝ) * (k : ℝ) / ((a₁ * b₂ - a₂ * b₁ : ℤ) : ℝ) - (c₂ : ℝ)) * (a₂ : ℝ)| :=
            abs_add_le _ _
      _ = |(b₂ : ℝ) * (k : ℝ) / ((a₁ * b₂ - a₂ * b₁ : ℤ) : ℝ) - (c₁ : ℝ)| * |(a₁ : ℝ)| +
          |-(b₁ : ℝ) * (k : ℝ) / ((a₁ * b₂ - a₂ * b₁ : ℤ) : ℝ) - (c₂ : ℝ)| * |(a₂ : ℝ)| := by
            rw [abs_mul, abs_mul]
      _ ≤ ((1 : ℝ) / 2) * |(a₁ : ℝ)| + ((1 : ℝ) / 2) * |(a₂ : ℝ)| := by
            have ha1 : 0 ≤ |(a₁ : ℝ)| := abs_nonneg _
            have ha2 : 0 ≤ |(a₂ : ℝ)| := abs_nonneg _
            nlinarith
      _ = (|(a₁ : ℝ)| + |(a₂ : ℝ)|) / 2 := by ring
  · rw [hr2]
    calc
      |((b₂ : ℝ) * (k : ℝ) / ((a₁ * b₂ - a₂ * b₁ : ℤ) : ℝ) - (c₁ : ℝ)) * (b₁ : ℝ) +
        (-(b₁ : ℝ) * (k : ℝ) / ((a₁ * b₂ - a₂ * b₁ : ℤ) : ℝ) - (c₂ : ℝ)) * (b₂ : ℝ)|
          ≤ |((b₂ : ℝ) * (k : ℝ) / ((a₁ * b₂ - a₂ * b₁ : ℤ) : ℝ) - (c₁ : ℝ)) * (b₁ : ℝ)| +
            |(-(b₁ : ℝ) * (k : ℝ) / ((a₁ * b₂ - a₂ * b₁ : ℤ) : ℝ) - (c₂ : ℝ)) * (b₂ : ℝ)| :=
            abs_add_le _ _
      _ = |(b₂ : ℝ) * (k : ℝ) / ((a₁ * b₂ - a₂ * b₁ : ℤ) : ℝ) - (c₁ : ℝ)| * |(b₁ : ℝ)| +
          |-(b₁ : ℝ) * (k : ℝ) / ((a₁ * b₂ - a₂ * b₁ : ℤ) : ℝ) - (c₂ : ℝ)| * |(b₂ : ℝ)| := by
            rw [abs_mul, abs_mul]
      _ ≤ ((1 : ℝ) / 2) * |(b₁ : ℝ)| + ((1 : ℝ) / 2) * |(b₂ : ℝ)| := by
            have hb1 : 0 ≤ |(b₁ : ℝ)| := abs_nonneg _
            have hb2 : 0 ≤ |(b₂ : ℝ)| := abs_nonneg _
            nlinarith
      _ = (|(b₁ : ℝ)| + |(b₂ : ℝ)|) / 2 := by ring

/-- **Babai `ℓ₂` Squared-Norm Bound:**
Under nearest-integer Babai rounding, `k₁^2 + k₂^2 ≤ (‖v₁‖² + ‖v₂‖²) / 2`. -/
theorem babai_l2_sq_bound {a₁ b₁ a₂ b₂ k c₁ c₂ : ℤ}
    (hΔ : ((a₁ * b₂ - a₂ * b₁ : ℤ) : ℝ) ≠ 0)
    (h1 : |(b₂ : ℝ) * (k : ℝ) / ((a₁ * b₂ - a₂ * b₁ : ℤ) : ℝ) - (c₁ : ℝ)| ≤ (1 : ℝ) / 2)
    (h2 : |-(b₁ : ℝ) * (k : ℝ) / ((a₁ * b₂ - a₂ * b₁ : ℤ) : ℝ) - (c₂ : ℝ)| ≤ (1 : ℝ) / 2) :
    let res := glvDecomp a₁ b₁ a₂ b₂ k c₁ c₂
    (res.1 : ℝ) ^ 2 + (res.2 : ℝ) ^ 2 ≤
      (((a₁ : ℝ) ^ 2 + (b₁ : ℝ) ^ 2) + ((a₂ : ℝ) ^ 2 + (b₂ : ℝ) ^ 2)) / 2 := by
  rcases babai_residual_exact (k := k) (c₁ := c₁) (c₂ := c₂) hΔ with ⟨hr1, hr2⟩
  set δ₁ := (b₂ : ℝ) * (k : ℝ) / ((a₁ * b₂ - a₂ * b₁ : ℤ) : ℝ) - (c₁ : ℝ)
  set δ₂ := -(b₁ : ℝ) * (k : ℝ) / ((a₁ * b₂ - a₂ * b₁ : ℤ) : ℝ) - (c₂ : ℝ)
  have hδ1 : δ₁ ^ 2 ≤ (1 : ℝ) / 4 := by
    have := abs_le.mp h1
    nlinarith
  have hδ2 : δ₂ ^ 2 ≤ (1 : ℝ) / 4 := by
    have := abs_le.mp h2
    nlinarith
  dsimp only at hr1 hr2 ⊢
  rw [hr1, hr2]
  have hn1 : 0 ≤ (a₁ : ℝ) ^ 2 + (b₁ : ℝ) ^ 2 := by positivity
  have hn2 : 0 ≤ (a₂ : ℝ) ^ 2 + (b₂ : ℝ) ^ 2 := by positivity
  have hcs : (δ₁ * (a₁ : ℝ) + δ₂ * (a₂ : ℝ)) ^ 2 + (δ₁ * (b₁ : ℝ) + δ₂ * (b₂ : ℝ)) ^ 2 ≤
      2 * (δ₁ ^ 2 * ((a₁ : ℝ) ^ 2 + (b₁ : ℝ) ^ 2) + δ₂ ^ 2 * ((a₂ : ℝ) ^ 2 + (b₂ : ℝ) ^ 2)) := by
    have hsq1 : 0 ≤ (δ₁ * (a₁ : ℝ) - δ₂ * (a₂ : ℝ)) ^ 2 := sq_nonneg _
    have hsq2 : 0 ≤ (δ₁ * (b₁ : ℝ) - δ₂ * (b₂ : ℝ)) ^ 2 := sq_nonneg _
    linarith
  nlinarith

/-- Constructive existence of Babai-rounded GLV decomposition satisfying both `ℓ_∞` and `ℓ₂` bounds. -/
theorem babai_exists_short_decomp {r lam a₁ b₁ a₂ b₂ : ℤ}
    (hv1 : InGLVKernel r lam a₁ b₁) (hv2 : InGLVKernel r lam a₂ b₂)
    (hΔ : ((a₁ * b₂ - a₂ * b₁ : ℤ) : ℝ) ≠ 0) (k : ℤ) :
    ∃ c₁ c₂ : ℤ,
      let res := glvDecomp a₁ b₁ a₂ b₂ k c₁ c₂
      r ∣ (res.1 + res.2 * lam - k) ∧
      (res.1 : ℝ) ^ 2 + (res.2 : ℝ) ^ 2 ≤
        (((a₁ : ℝ) ^ 2 + (b₁ : ℝ) ^ 2) + ((a₂ : ℝ) ^ 2 + (b₂ : ℝ) ^ 2)) / 2 := by
  set Δ : ℝ := ((a₁ * b₂ - a₂ * b₁ : ℤ) : ℝ)
  refine ⟨roundHalf ((b₂ : ℝ) * (k : ℝ) / Δ), roundHalf (-(b₁ : ℝ) * (k : ℝ) / Δ), ?_, ?_⟩
  · exact glv_decomp_congruent hv1 hv2 k _ _
  · exact babai_l2_sq_bound hΔ (roundHalf_dist_le _) (roundHalf_dist_le _)

end BabaiRounding

/-! ## Section 3: Lagrange-Gauss 2D Lattice Reduction & Exact Hermite Constant `γ₂² = 4/3` -/

section LagrangeGauss

/-- Euclidean squared norm `a^2 + b^2` on `ℤ²`. -/
def normSq (a b : ℤ) : ℤ := a ^ 2 + b ^ 2

/-- Inner product `a₁*a₂ + b₁*b₂` on `ℤ²`. -/
def dot2 (a₁ b₁ a₂ b₂ : ℤ) : ℤ := a₁ * a₂ + b₁ * b₂

/-- Determinant `a₁*b₂ - a₂*b₁` of a 2D lattice basis. -/
def det2 (a₁ b₁ a₂ b₂ : ℤ) : ℤ := a₁ * b₂ - a₂ * b₁

/-- A 2D basis `(v₁, v₂)` is Lagrange-Gauss reduced iff `‖v₁‖² ≤ ‖v₂‖²` and `2*|⟨v₁, v₂⟩| ≤ ‖v₁‖²`. -/
def IsGaussReduced (a₁ b₁ a₂ b₂ : ℤ) : Prop :=
  normSq a₁ b₁ ≤ normSq a₂ b₂ ∧ 2 * |dot2 a₁ b₁ a₂ b₂| ≤ normSq a₁ b₁

/-- **Lagrange's 2D Identity:** `‖v₁‖² * ‖v₂‖² = Δ² + ⟨v₁, v₂⟩²`. -/
theorem lagrange_identity_2d (a₁ b₁ a₂ b₂ : ℤ) :
    normSq a₁ b₁ * normSq a₂ b₂ = (det2 a₁ b₁ a₂ b₂) ^ 2 + (dot2 a₁ b₁ a₂ b₂) ^ 2 := by
  unfold normSq det2 dot2
  ring

/-- **Determinant Bounds for Any Lagrange-Gauss Reduced Basis:**
`3 * ‖v₁‖² * ‖v₂‖² ≤ 4 * Δ²` and `Δ² ≤ ‖v₁‖² * ‖v₂‖²`. -/
theorem gauss_reduced_det_bounds {a₁ b₁ a₂ b₂ : ℤ} (hred : IsGaussReduced a₁ b₁ a₂ b₂) :
    3 * (normSq a₁ b₁ * normSq a₂ b₂) ≤ 4 * (det2 a₁ b₁ a₂ b₂) ^ 2 ∧
    (det2 a₁ b₁ a₂ b₂) ^ 2 ≤ normSq a₁ b₁ * normSq a₂ b₂ := by
  rcases hred with ⟨hle, hdot⟩
  have hlag := lagrange_identity_2d a₁ b₁ a₂ b₂
  have hn1 : 0 ≤ normSq a₁ b₁ := by unfold normSq; positivity
  have hd_sq : 4 * (dot2 a₁ b₁ a₂ b₂) ^ 2 ≤ (normSq a₁ b₁) ^ 2 := by
    have habs : 4 * |dot2 a₁ b₁ a₂ b₂| ^ 2 ≤ (normSq a₁ b₁) ^ 2 := by nlinarith [abs_nonneg (dot2 a₁ b₁ a₂ b₂)]
    rwa [sq_abs] at habs
  have hd_prod : 4 * (dot2 a₁ b₁ a₂ b₂) ^ 2 ≤ normSq a₁ b₁ * normSq a₂ b₂ := by
    nlinarith
  constructor
  · linarith
  · have : 0 ≤ (dot2 a₁ b₁ a₂ b₂) ^ 2 := sq_nonneg _
    linarith

/-- **Exact 2D Hermite Constant (`γ₂² = 4/3`):**
For every Lagrange-Gauss reduced basis, `3 * ‖v₁‖⁴ ≤ 4 * Δ²`. -/
theorem gauss_reduced_hermite_bound {a₁ b₁ a₂ b₂ : ℤ} (hred : IsGaussReduced a₁ b₁ a₂ b₂) :
    3 * (normSq a₁ b₁) ^ 2 ≤ 4 * (det2 a₁ b₁ a₂ b₂) ^ 2 := by
  have hdet := (gauss_reduced_det_bounds hred).1
  have hn1 : 0 ≤ normSq a₁ b₁ := by unfold normSq; positivity
  have hle := hred.1
  nlinarith

/-- **Exact First Successive Minimum (`λ₁`) Optimality of Lagrange-Gauss:**
For any nonzero integer combination `(x, y) ≠ (0, 0)`, `‖x*v₁ + y*v₂‖² ≥ ‖v₁‖²`. -/
theorem gauss_reduced_shortest_vector {a₁ b₁ a₂ b₂ : ℤ}
    (hred : IsGaussReduced a₁ b₁ a₂ b₂) {x y : ℤ} (hne : x ≠ 0 ∨ y ≠ 0) :
    normSq a₁ b₁ ≤ normSq (x * a₁ + y * a₂) (x * b₁ + y * b₂) := by
  rcases hred with ⟨hle, hdot⟩
  have hexp : normSq (x * a₁ + y * a₂) (x * b₁ + y * b₂) =
      x ^ 2 * normSq a₁ b₁ + 2 * x * y * dot2 a₁ b₁ a₂ b₂ + y ^ 2 * normSq a₂ b₂ := by
    unfold normSq dot2; ring
  rw [hexp]
  have hn1 : 0 ≤ normSq a₁ b₁ := by unfold normSq; positivity
  have hxy_dot : -(|x| * |y| * normSq a₁ b₁) ≤ 2 * x * y * dot2 a₁ b₁ a₂ b₂ := by
    have h1 : |2 * x * y * dot2 a₁ b₁ a₂ b₂| = |x| * |y| * (2 * |dot2 a₁ b₁ a₂ b₂|) := by
      rw [abs_mul, abs_mul, abs_mul]
      have h2 : |(2 : ℤ)| = 2 := by decide
      rw [h2]; ring
    have h2 : |2 * x * y * dot2 a₁ b₁ a₂ b₂| ≤ |x| * |y| * normSq a₁ b₁ := by
      rw [h1]
      exact mul_le_mul_of_nonneg_left hdot (mul_nonneg (abs_nonneg x) (abs_nonneg y))
    exact (abs_le.mp h2).1
  have hcomb : (|x| ^ 2 - |x| * |y| + |y| ^ 2) * normSq a₁ b₁ ≤
      x ^ 2 * normSq a₁ b₁ + 2 * x * y * dot2 a₁ b₁ a₂ b₂ + y ^ 2 * normSq a₂ b₂ := by
    have hx2 : |x| ^ 2 = x ^ 2 := sq_abs x
    have hy2 : |y| ^ 2 = y ^ 2 := sq_abs y
    rw [hx2, hy2]
    nlinarith [sq_nonneg y]
  have hform : 1 ≤ |x| ^ 2 - |x| * |y| + |y| ^ 2 := by
    rcases hne with hx | hy
    · have hx1 : 1 ≤ |x| := Int.one_le_abs hx
      have hy0 : 0 ≤ |y| := abs_nonneg y
      nlinarith [sq_nonneg (|x| - |y|)]
    · have hy1 : 1 ≤ |y| := Int.one_le_abs hy
      have hx0 : 0 ≤ |x| := abs_nonneg x
      nlinarith [sq_nonneg (|x| - |y|)]
  nlinarith

/-- **Exact Second Successive Minimum (`λ₂`) Optimality of Lagrange-Gauss:**
For every `(x, y) ∈ ℤ²` with `y ≠ 0`, `‖x*v₁ + y*v₂‖² ≥ ‖v₂‖²`. -/
theorem gauss_reduced_second_minima {a₁ b₁ a₂ b₂ : ℤ}
    (hred : IsGaussReduced a₁ b₁ a₂ b₂) {x y : ℤ} (hy : y ≠ 0) :
    normSq a₂ b₂ ≤ normSq (x * a₁ + y * a₂) (x * b₁ + y * b₂) := by
  rcases hred with ⟨hle, hdot⟩
  have hexp : normSq (x * a₁ + y * a₂) (x * b₁ + y * b₂) =
      x ^ 2 * normSq a₁ b₁ + 2 * x * y * dot2 a₁ b₁ a₂ b₂ + y ^ 2 * normSq a₂ b₂ := by
    unfold normSq dot2; ring
  rw [hexp]
  have hn1 : 0 ≤ normSq a₁ b₁ := by unfold normSq; positivity
  have hxy_dot : -(|x| * |y| * normSq a₁ b₁) ≤ 2 * x * y * dot2 a₁ b₁ a₂ b₂ := by
    have h1 : |2 * x * y * dot2 a₁ b₁ a₂ b₂| = |x| * |y| * (2 * |dot2 a₁ b₁ a₂ b₂|) := by
      rw [abs_mul, abs_mul, abs_mul]
      have h2 : |(2 : ℤ)| = 2 := by decide
      rw [h2]; ring
    have h2 : |2 * x * y * dot2 a₁ b₁ a₂ b₂| ≤ |x| * |y| * normSq a₁ b₁ := by
      rw [h1]
      exact mul_le_mul_of_nonneg_left hdot (mul_nonneg (abs_nonneg x) (abs_nonneg y))
    exact (abs_le.mp h2).1
  have hy1 : 1 ≤ |y| := Int.one_le_abs hy
  have hx0 : 0 ≤ |x| := abs_nonneg x
  have hy2_ge : 1 ≤ y ^ 2 := by
    have : 1 ≤ |y| ^ 2 := by nlinarith
    rwa [sq_abs] at this
  have hform : 0 ≤ |x| ^ 2 - |x| * |y| + |y| ^ 2 - 1 := by
    by_cases hx : x = 0
    · rw [hx, abs_zero]; nlinarith
    · have hx1 : 1 ≤ |x| := Int.one_le_abs hx
      nlinarith [sq_nonneg (|x| - |y|)]
  have hx2 : |x| ^ 2 = x ^ 2 := sq_abs x
  have hy2 : |y| ^ 2 = y ^ 2 := sq_abs y
  nlinarith

end LagrangeGauss

/-! ## Section 4: Exact Eisenstein Ring `ℤ[ω]` Rigidity Barrier on `j = 0` GLV Lattices -/

section EisensteinRigidity

/-- Eisenstein norm `N(a + b*ω) = a^2 - a*b + b^2` (`ω^2 + ω + 1 = 0`). -/
def eisNorm (a b : ℤ) : ℤ := a ^ 2 - a * b + b ^ 2

/-- Multiplication in `ℤ[ω]` with `ω^2 = -1 - ω`. -/
def eisMul (a₁ b₁ a₂ b₂ : ℤ) : ℤ × ℤ :=
  (a₁ * a₂ - b₁ * b₂, a₁ * b₂ + b₁ * a₂ - b₁ * b₂)

/-- Multiplicativity of the Eisenstein norm: `N(α * β) = N(α) * N(β)`. -/
theorem eisNorm_mul (a₁ b₁ a₂ b₂ : ℤ) :
    eisNorm (eisMul a₁ b₁ a₂ b₂).1 (eisMul a₁ b₁ a₂ b₂).2 =
      eisNorm a₁ b₁ * eisNorm a₂ b₂ := by
  unfold eisNorm eisMul
  dsimp only
  ring

/-- Invariance of the Eisenstein norm under `ω`-rotation `(a, b) ↦ (-b, a - b)`. -/
theorem eisNorm_rot (a b : ℤ) : eisNorm (-b) (a - b) = eisNorm a b := by
  unfold eisNorm
  ring

/-- Non-negativity and strict positivity of the Eisenstein norm for nonzero elements. -/
theorem eisNorm_pos_of_ne_zero {a b : ℤ} (hne : a ≠ 0 ∨ b ≠ 0) : 1 ≤ eisNorm a b := by
  unfold eisNorm
  have h2 : 2 * (a ^ 2 - a * b + b ^ 2) = a ^ 2 + b ^ 2 + (a - b) ^ 2 := by ring
  rcases hne with ha | hb
  · have : 1 ≤ a ^ 2 := by
      have h1 : 1 ≤ |a| := Int.one_le_abs ha
      have hsq : 1 ≤ |a| ^ 2 := by nlinarith
      rwa [sq_abs] at hsq
    nlinarith [sq_nonneg b, sq_nonneg (a - b)]
  · have : 1 ≤ b ^ 2 := by
      have h1 : 1 ≤ |b| := Int.one_le_abs hb
      have hsq : 1 ≤ |b| ^ 2 := by nlinarith
      rwa [sq_abs] at hsq
    nlinarith [sq_nonneg a, sq_nonneg (a - b)]

/-- Exact Euclidean-to-Eisenstein norm equivalence: `2 * N(a, b) ≤ 3 * (a^2 + b^2)` and
`a^2 + b^2 ≤ 2 * N(a, b)`. -/
theorem eisenstein_euclidean_bounds (a b : ℤ) :
    2 * eisNorm a b ≤ 3 * normSq a b ∧ normSq a b ≤ 2 * eisNorm a b := by
  unfold eisNorm normSq
  constructor
  · nlinarith [sq_nonneg (a + b)]
  · nlinarith [sq_nonneg (a - b)]

/-- **Exact 3-Rotation Identity on `ℤ[ω]`:**
`‖ρ‖₂² + ‖ω*ρ‖₂² + ‖ω²*ρ‖₂² = 4 * N(ρ)`. -/
theorem eisenstein_three_rotation_identity (a b : ℤ) :
    normSq a b + normSq (-b) (a - b) + normSq (b - a) (-a) = 4 * eisNorm a b := by
  unfold normSq eisNorm
  ring

/-- **Eisenstein Ideal Norm Divisibility:**
Whenever `r ∣ λ^2 + λ + 1` and `(u, v) ∈ L_{λ, r}` (`r ∣ u + v*λ`), `r ∣ u^2 - u*v + v^2`. -/
theorem eisenstein_glv_ideal_norm_dvd {r lam u v : ℤ}
    (hlam : r ∣ (lam ^ 2 + lam + 1)) (hmem : InGLVKernel r lam u v) :
    r ∣ eisNorm u v := by
  unfold InGLVKernel at hmem
  unfold eisNorm
  have hid : u ^ 2 - u * v + v ^ 2 =
      (u + v * lam) * (u - v * (lam + 1)) + v ^ 2 * (lam ^ 2 + lam + 1) := by ring
  rw [hid]
  exact dvd_add (dvd_mul_of_dvd_left hmem _) (dvd_mul_of_dvd_right hlam _)

/-- **Unconditional `j = 0` GLV Eisenstein Rigidity Barrier (`eisenstein_glv_rigidity_barrier`):**
For any `r > 0` with `r ∣ λ^2 + λ + 1` and ANY nonzero vector `(u, v) ∈ L_{λ, r}`:
1. `r ≤ u^2 - u*v + v^2` (exact minimum Eisenstein norm `≥ r`), and
2. `2 * r ≤ 3 * (u^2 + v^2)` (exact Euclidean short-vector lower bound `‖(u, v)‖₂ ≥ √(2r/3)`). -/
theorem eisenstein_glv_rigidity_barrier {r lam u v : ℤ}
    (hr : 0 < r) (hlam : r ∣ (lam ^ 2 + lam + 1))
    (hmem : InGLVKernel r lam u v) (hne : u ≠ 0 ∨ v ≠ 0) :
    r ≤ eisNorm u v ∧ 2 * r ≤ 3 * normSq u v := by
  have hdvd : r ∣ eisNorm u v := eisenstein_glv_ideal_norm_dvd hlam hmem
  have hpos : 0 < eisNorm u v := lt_of_lt_of_le (by norm_num) (eisNorm_pos_of_ne_zero hne)
  have hge : r ≤ eisNorm u v := Int.le_of_dvd hpos hdvd
  have heuc := (eisenstein_euclidean_bounds u v).1
  exact ⟨hge, by linarith⟩

end EisensteinRigidity

end GLVLattice
