import Mathlib

/-!
# T-1164 (R16.2): Lean 4 Formalization of Eisenstein Multiplication Eigen-Sparsity
# and 2D G₆-Equivariant Elliptic-Net Quasi-Periodicity

This standalone Lean 4 file formalizes the algebraic laws verified across 6 certified
pseudo-Mersenne `j = 0` curves (`10`–`18` bits, including the Mersenne prime `2^17 - 1`) in
`verify_t1164.py`:

1. **Primitive Cube Root Eigenfunction Sparsity (`eigenpoly_mod3_sparse`):**
   Over any field `K` containing a primitive cube root of unity `β` (`β ≠ 1, β^3 = 1`),
   any polynomial `P ∈ K[X]` satisfying the `φ`-equivariance identity `P(β X) = β^r P(X)`
   (such as EVERY Eisenstein multiplication polynomial `φ_α(X)` and `ψ_α²(X)` for
   `α = u + vω ∈ ℤ[ω]` on `y² = x³ + b`) has nonzero coefficients ONLY at degrees `d ≡ r (mod 3)`.

2. **2D `G₆`-Equivariant Elliptic-Net Quasi-Periodicity (`EisensteinNet2D`):**
   For any odd, `ω`-equivariant 2D elliptic net `Ψ : ℤ → ℤ → K` (`Ψ(-u, -v) = -Ψ(u, v)`,
   `Ψ(-v, u - v) = β * Ψ(u, v)`) that is quasi-periodic along a GLV kernel-lattice vector
   `v₁ = (a₁, b₁)` with invariants `(c₁, A₁, B₁)`:
   - `qp_along_rotated_basis`: `Ψ` is automatically quasi-periodic along the rotated basis
     vector `v₂ = ω v₁ = (-b₁, a₁ - b₁)` with exact transformed invariants
     `(c₂, A₂, B₂) = (c₁, (A₁ * B₁)⁻¹, A₁)`.
   - `qp_const_sq_identity`: whenever `Ψ` is not identically zero, `c₁ ^ 2 = A₁ ^ a₁ * B₁ ^ b₁`.
   - `qp_shift_nat`: explicit multi-step shift formula along `q * v₁` for all `q : ℕ`.
   - `g6_zero_iff_omega` & `qp_zero_iff_shift`: exact `G₆`-invariance and `L_GLV`-periodicity
     of the kernel zero-set `{(u, v) : Ψ(u, v) = 0}`.
-/

namespace R16_Net2D

/-! ## Section 1: Primitive Cube Root `β` & `Mod3Sparse` for All Eisenstein Polynomials -/

section PrimitiveCubeRoot

variable {K : Type*} [Field K] {β : K}

theorem beta_ne_zero (hβ3 : β ^ 3 = 1) : β ≠ 0 := by
  intro h0
  subst h0
  norm_num at hβ3

theorem beta_sq_ne_one (hβ1 : β ≠ 1) (hβ3 : β ^ 3 = 1) : β ^ 2 ≠ 1 := by
  intro h2
  have h : β = 1 := by
    calc
      β = β * 1 := (mul_one β).symm
      _ = β * β ^ 2 := by rw [h2]
      _ = β ^ 3 := by ring
      _ = 1 := hβ3
  exact hβ1 h

theorem beta_pow_mod3 (hβ3 : β ^ 3 = 1) (d : ℕ) : β ^ d = β ^ (d % 3) := by
  have hdiv : d = 3 * (d / 3) + d % 3 := (Nat.div_add_mod d 3).symm
  conv_lhs => rw [hdiv, pow_add, pow_mul, hβ3, one_pow, one_mul]

theorem beta_pow_eq_iff (hβ1 : β ≠ 1) (hβ3 : β ^ 3 = 1) (d₁ d₂ : ℕ) :
    β ^ d₁ = β ^ d₂ ↔ d₁ % 3 = d₂ % 3 := by
  rw [beta_pow_mod3 hβ3 d₁, beta_pow_mod3 hβ3 d₂]
  have h1 : d₁ % 3 < 3 := Nat.mod_lt d₁ (by norm_num)
  have h2 : d₂ % 3 < 3 := Nat.mod_lt d₂ (by norm_num)
  have hβ2 : β ^ 2 ≠ 1 := beta_sq_ne_one hβ1 hβ3
  have hβ0 : β ≠ 0 := beta_ne_zero hβ3
  have hβ12 : β ≠ β ^ 2 := by
    intro heq
    have : β ^ 2 = β * β := sq β
    have hmul : β * 1 = β * β := by simpa [this] using heq
    exact hβ1 (mul_left_cancel₀ hβ0 hmul).symm
  constructor
  · intro heq
    interval_cases h₁ : d₁ % 3 <;> interval_cases h₂ : d₂ % 3 <;>
      simp_all [hβ1, hβ1.symm, hβ2, hβ2.symm, hβ12, hβ12.symm]
  · intro hmod
    rw [hmod]

/-- **Eisenstein `φ`-Equivariance Sparsity Theorem:**
    Over any field `K` with a primitive cube root of unity `β`, any polynomial `P ∈ K[X]`
    whose coefficients satisfy `P.coeff d * β ^ d = β ^ r * P.coeff d` (i.e. `P(β X) = β^r P(X)`)
    has nonzero monomials ONLY at degrees `d ≡ r (mod 3)`. -/
theorem eigenpoly_mod3_sparse (hβ1 : β ≠ 1) (hβ3 : β ^ 3 = 1)
    (P : Polynomial K) (r : ℕ)
    (heigen : ∀ d : ℕ, P.coeff d * β ^ d = β ^ r * P.coeff d) :
    ∀ d : ℕ, P.coeff d ≠ 0 → d % 3 = r % 3 := by
  intro d hne
  have h := heigen d
  have hpow : β ^ d = β ^ r := by
    apply mul_left_cancel₀ hne
    calc
      P.coeff d * β ^ d = β ^ r * P.coeff d := h
      _ = P.coeff d * β ^ r := mul_comm _ _
  exact (beta_pow_eq_iff hβ1 hβ3 d r).mp hpow

/-- Exact 3× monomial compression for any `φ`-equivariant Eisenstein polynomial `P ∈ K[X]`. -/
theorem eigenpoly_support_card_le (hβ1 : β ≠ 1) (hβ3 : β ^ 3 = 1)
    (P : Polynomial K) (r : ℕ)
    (heigen : ∀ d : ℕ, P.coeff d * β ^ d = β ^ r * P.coeff d) :
    P.support.card ≤ P.natDegree / 3 + 1 := by
  have hsp := eigenpoly_mod3_sparse hβ1 hβ3 P r heigen
  have hsub : P.support ⊆ (Finset.range (P.natDegree / 3 + 1)).image (fun j => 3 * j + r % 3) := by
    intro d hd
    have hcoeff : P.coeff d ≠ 0 := Polynomial.mem_support_iff.mp hd
    have hdle : d ≤ P.natDegree := Polynomial.le_natDegree_of_ne_zero hcoeff
    have hmod : d % 3 = r % 3 := hsp d hcoeff
    rw [Finset.mem_image]
    refine ⟨d / 3, Finset.mem_range.mpr ?_, ?_⟩
    · have : d / 3 ≤ P.natDegree / 3 := Nat.div_le_div_right hdle
      omega
    · omega
  calc
    P.support.card
        ≤ ((Finset.range (P.natDegree / 3 + 1)).image (fun j => 3 * j + r % 3)).card :=
          Finset.card_le_card hsub
    _ ≤ (Finset.range (P.natDegree / 3 + 1)).card := Finset.card_image_le
    _ = P.natDegree / 3 + 1 := Finset.card_range _

end PrimitiveCubeRoot

/-! ## Section 2: 2D `G₆`-Equivariant Elliptic-Net Quasi-Periodicity -/

/-- A 2D `G₆`-equivariant elliptic net `Ψ : ℤ → ℤ → K` quasi-periodic along `v₁ = (a₁, b₁)`. -/
structure EisensteinNet2D (K : Type*) [Field K] (a₁ b₁ : ℤ) where
  Ψ : ℤ → ℤ → K
  β : K
  c₁ : K
  A₁ : K
  B₁ : K
  hβ : β ≠ 0
  hβ3 : β ^ 3 = 1
  hc₁ : c₁ ≠ 0
  hA₁ : A₁ ≠ 0
  hB₁ : B₁ ≠ 0
  hodd : ∀ u v : ℤ, Ψ (-u) (-v) = -Ψ u v
  homega : ∀ u v : ℤ, Ψ (-v) (u - v) = β * Ψ u v
  hqp1 : ∀ u v : ℤ, Ψ (u + a₁) (v + b₁) = c₁ * A₁ ^ u * B₁ ^ v * Ψ u v

namespace EisensteinNet2D

variable {K : Type*} [Field K] {a₁ b₁ : ℤ} (N : EisensteinNet2D K a₁ b₁)

/-- Action of `ω² = ω⁻¹` on `ℤ²`: `ω⁻¹(u, v) = (v - u, -u)` scales `Ψ` by `β²`. -/
theorem omega_inv_eq (u v : ℤ) : N.Ψ (v - u) (-u) = N.β ^ 2 * N.Ψ u v := by
  have h1 := N.homega u v
  have h2 := N.homega (-v) (u - v)
  have hx : -(u - v) = v - u := by ring
  have hy : -v - (u - v) = -u := by ring
  rw [hx, hy, h1] at h2
  calc
    N.Ψ (v - u) (-u) = N.β * (N.β * N.Ψ u v) := h2
    _ = N.β ^ 2 * N.Ψ u v := by ring

/-- Exact `G₆`-invariance of the kernel zero-set: `Ψ(u, v) = 0 ↔ Ψ(ω(u, v)) = 0`. -/
theorem g6_zero_iff_omega (u v : ℤ) : N.Ψ u v = 0 ↔ N.Ψ (-v) (u - v) = 0 := by
  rw [N.homega u v, mul_eq_zero]
  simp [N.hβ]

/-- Exact `L_GLV`-invariance of the zero-set under translation by `v₁ = (a₁, b₁)`. -/
theorem qp1_zero_iff (u v : ℤ) : N.Ψ u v = 0 ↔ N.Ψ (u + a₁) (v + b₁) = 0 := by
  rw [N.hqp1 u v]
  have hfac : N.c₁ * N.A₁ ^ u * N.B₁ ^ v ≠ 0 :=
    mul_ne_zero (mul_ne_zero N.hc₁ (zpow_ne_zero u N.hA₁)) (zpow_ne_zero v N.hB₁)
  simp [hfac]

/-- **2D Rotated-Basis Quasi-Periodicity Law:**
    Quasi-periodicity along `v₁ = (a₁, b₁)` with invariants `(c₁, A₁, B₁)` automatically
    implies exact quasi-periodicity along `v₂ = ω v₁ = (-b₁, a₁ - b₁)` with transformed
    invariants `(c₂, A₂, B₂) = (c₁, (A₁ * B₁)⁻¹, A₁)`. -/
theorem qp_along_rotated_basis (u v : ℤ) :
    N.Ψ (u - b₁) (v + (a₁ - b₁)) = N.c₁ * (N.A₁ * N.B₁)⁻¹ ^ u * N.A₁ ^ v * N.Ψ u v := by
  have hrot := N.homega (v - u + a₁) (-u + b₁)
  have hx : -(-u + b₁) = u - b₁ := by ring
  have hy : v - u + a₁ - (-u + b₁) = v + (a₁ - b₁) := by ring
  rw [hx, hy, N.hqp1 (v - u) (-u), N.omega_inv_eq u v] at hrot
  have hAB : N.A₁ ^ (v - u) * N.B₁ ^ (-u) = (N.A₁ * N.B₁)⁻¹ ^ u * N.A₁ ^ v := by
    rw [zpow_sub₀ N.hA₁, zpow_neg, inv_zpow, mul_zpow, mul_inv]
    field_simp [zpow_ne_zero u N.hA₁, zpow_ne_zero u N.hB₁]
  calc
    N.Ψ (u - b₁) (v + (a₁ - b₁))
        = N.β * (N.c₁ * N.A₁ ^ (v - u) * N.B₁ ^ (-u) * (N.β ^ 2 * N.Ψ u v)) := hrot
    _ = N.β ^ 3 * (N.c₁ * (N.A₁ ^ (v - u) * N.B₁ ^ (-u)) * N.Ψ u v) := by ring
    _ = 1 * (N.c₁ * ((N.A₁ * N.B₁)⁻¹ ^ u * N.A₁ ^ v) * N.Ψ u v) := by rw [N.hβ3, hAB]
    _ = N.c₁ * (N.A₁ * N.B₁)⁻¹ ^ u * N.A₁ ^ v * N.Ψ u v := by ring

/-- Exact `L_GLV`-invariance of the zero-set under translation by `v₂ = ω v₁`. -/
theorem qp2_zero_iff (u v : ℤ) : N.Ψ u v = 0 ↔ N.Ψ (u - b₁) (v + (a₁ - b₁)) = 0 := by
  rw [N.qp_along_rotated_basis u v, mul_eq_zero]
  have hABne : (N.A₁ * N.B₁)⁻¹ ≠ 0 := inv_ne_zero (mul_ne_zero N.hA₁ N.hB₁)
  have hfac : N.c₁ * (N.A₁ * N.B₁)⁻¹ ^ u * N.A₁ ^ v ≠ 0 :=
    mul_ne_zero (mul_ne_zero N.hc₁ (zpow_ne_zero u hABne)) (zpow_ne_zero v N.hA₁)
  exact ⟨fun h => Or.inr h, fun h => h.resolve_left hfac⟩

/-- **2D Quadratic Invariant Identity (`c₁² = A₁^{a₁} * B₁^{b₁}`):**
    Whenever `Ψ` is non-trivial (`∃ u₀ v₀, Ψ u₀ v₀ ≠ 0`), odd symmetry plus `v₁`-quasi-periodicity
    forces `c₁ ^ 2 = A₁ ^ a₁ * B₁ ^ b₁`. -/
theorem qp_const_sq_identity (hne : ∃ u₀ v₀ : ℤ, N.Ψ u₀ v₀ ≠ 0) :
    N.c₁ ^ 2 = N.A₁ ^ a₁ * N.B₁ ^ b₁ := by
  rcases hne with ⟨u₀, v₀, h0⟩
  have h1 := N.hqp1 (-u₀ - a₁) (-v₀ - b₁)
  have hx1 : -u₀ - a₁ + a₁ = -u₀ := by ring
  have hy1 : -v₀ - b₁ + b₁ = -v₀ := by ring
  have hx2 : -u₀ - a₁ = -(u₀ + a₁) := by ring
  have hy2 : -v₀ - b₁ = -(v₀ + b₁) := by ring
  rw [hx1, hy1, N.hodd u₀ v₀] at h1
  rw [hx2, hy2, N.hodd (u₀ + a₁) (v₀ + b₁), N.hqp1 u₀ v₀] at h1
  have hA_cancel : N.A₁ ^ (-(u₀ + a₁)) * N.A₁ ^ u₀ = N.A₁ ^ (-a₁) := by
    rw [← zpow_add₀ N.hA₁]
    congr 1; ring
  have hB_cancel : N.B₁ ^ (-(v₀ + b₁)) * N.B₁ ^ v₀ = N.B₁ ^ (-b₁) := by
    rw [← zpow_add₀ N.hB₁]
    congr 1; ring
  have hsimp : -N.Ψ u₀ v₀ = -(N.c₁ ^ 2 * N.A₁ ^ (-a₁) * N.B₁ ^ (-b₁) * N.Ψ u₀ v₀) := by
    calc
      -N.Ψ u₀ v₀
          = N.c₁ * N.A₁ ^ (-(u₀ + a₁)) * N.B₁ ^ (-(v₀ + b₁)) *
              -(N.c₁ * N.A₁ ^ u₀ * N.B₁ ^ v₀ * N.Ψ u₀ v₀) := h1
      _ = -(N.c₁ ^ 2 * (N.A₁ ^ (-(u₀ + a₁)) * N.A₁ ^ u₀) *
            (N.B₁ ^ (-(v₀ + b₁)) * N.B₁ ^ v₀) * N.Ψ u₀ v₀) := by ring
      _ = -(N.c₁ ^ 2 * N.A₁ ^ (-a₁) * N.B₁ ^ (-b₁) * N.Ψ u₀ v₀) := by
            rw [hA_cancel, hB_cancel]
  have heq : N.Ψ u₀ v₀ = N.c₁ ^ 2 * N.A₁ ^ (-a₁) * N.B₁ ^ (-b₁) * N.Ψ u₀ v₀ :=
    neg_inj.mp hsimp
  have hone : N.c₁ ^ 2 * N.A₁ ^ (-a₁) * N.B₁ ^ (-b₁) = 1 := by
    apply mul_right_cancel₀ h0
    rw [one_mul]
    exact heq.symm
  have hAa : N.A₁ ^ (-a₁) * N.A₁ ^ a₁ = 1 := by
    rw [← zpow_add₀ N.hA₁, neg_add_cancel, zpow_zero]
  have hBb : N.B₁ ^ (-b₁) * N.B₁ ^ b₁ = 1 := by
    rw [← zpow_add₀ N.hB₁, neg_add_cancel, zpow_zero]
  calc
    N.c₁ ^ 2
        = N.c₁ ^ 2 * (N.A₁ ^ (-a₁) * N.A₁ ^ a₁) * (N.B₁ ^ (-b₁) * N.B₁ ^ b₁) := by
            rw [hAa, hBb, mul_one, mul_one]
    _ = (N.c₁ ^ 2 * N.A₁ ^ (-a₁) * N.B₁ ^ (-b₁)) * (N.A₁ ^ a₁ * N.B₁ ^ b₁) := by ring
    _ = 1 * (N.A₁ ^ a₁ * N.B₁ ^ b₁) := by rw [hone]
    _ = N.A₁ ^ a₁ * N.B₁ ^ b₁ := one_mul _

/-- Multi-step quasi-periodicity along `q * v₁` for all `q : ℕ`. -/
theorem qp1_shift_nat (q : ℕ) :
    ∀ u v : ℤ,
      N.Ψ (u + (q : ℤ) * a₁) (v + (q : ℤ) * b₁) =
        N.c₁ ^ q * (N.A₁ ^ a₁ * N.B₁ ^ b₁) ^ (q * (q - 1) / 2) *
          (N.A₁ ^ u * N.B₁ ^ v) ^ q * N.Ψ u v := by
  induction q with
  | zero =>
    intro u v
    simp
  | succ m ih =>
    intro u v
    have hx : u + ((m + 1 : ℕ) : ℤ) * a₁ = (u + (m : ℤ) * a₁) + a₁ := by push_cast; ring
    have hy : v + ((m + 1 : ℕ) : ℤ) * b₁ = (v + (m : ℤ) * b₁) + b₁ := by push_cast; ring
    rw [hx, hy, N.hqp1, ih u v]
    have htri : (m + 1) * m / 2 = m * (m - 1) / 2 + m := by
      cases m with
      | zero => simp
      | succ t =>
        have h1 : (t + 1 + 1) * (t + 1) = (t + 1) * t + 2 * (t + 1) := by ring
        rw [h1, Nat.add_mul_div_left _ _ (by norm_num : 0 < 2)]
        simp
    simp only [Nat.add_sub_cancel]
    rw [htri, pow_add, pow_succ, pow_succ]
    have hA_split : N.A₁ ^ (u + (m : ℤ) * a₁) = N.A₁ ^ u * (N.A₁ ^ a₁) ^ m := by
      rw [zpow_add₀ N.hA₁, mul_comm (m : ℤ) a₁, zpow_mul, zpow_natCast]
    have hB_split : N.B₁ ^ (v + (m : ℤ) * b₁) = N.B₁ ^ v * (N.B₁ ^ b₁) ^ m := by
      rw [zpow_add₀ N.hB₁, mul_comm (m : ℤ) b₁, zpow_mul, zpow_natCast]
    rw [hA_split, hB_split, mul_pow]
    ring

/-- Every non-negative lattice combination `q₁ v₁ + q₂ v₂` in `L_GLV` is a zero of `Ψ`. -/
theorem qp_lattice_zero (h0 : N.Ψ 0 0 = 0) (q₁ q₂ : ℕ) :
    N.Ψ ((q₁ : ℤ) * a₁ - (q₂ : ℤ) * b₁) ((q₁ : ℤ) * b₁ + (q₂ : ℤ) * (a₁ - b₁)) = 0 := by
  induction q₂ with
  | zero =>
    simp only [Nat.cast_zero, zero_mul, sub_zero, add_zero]
    have h := N.qp1_shift_nat q₁ 0 0
    simp only [zero_add, h0, mul_zero] at h
    exact h
  | succ m ih =>
    have hx : (q₁ : ℤ) * a₁ - ((m + 1 : ℕ) : ℤ) * b₁ =
        ((q₁ : ℤ) * a₁ - (m : ℤ) * b₁) - b₁ := by push_cast; ring
    have hy : (q₁ : ℤ) * b₁ + ((m + 1 : ℕ) : ℤ) * (a₁ - b₁) =
        ((q₁ : ℤ) * b₁ + (m : ℤ) * (a₁ - b₁)) + (a₁ - b₁) := by push_cast; ring
    rw [hx, hy]
    exact (N.qp2_zero_iff _ _).mp ih

end EisensteinNet2D

end R16_Net2D
