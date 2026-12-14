/-
Smart's p-adic lift attack: the algebraic dichotomy.

Part 1 (coprime splitting).  Let `pi : G →+ H` be a surjective homomorphism of additive
commutative groups, `K = ker pi`.  Suppose `H` has exponent dividing `r`, `K` has exponent
dividing `n` (every `x` with `pi x = 0` satisfies `n • x = 0`), and `Nat.Coprime r n`.
Then there is a *unique* homomorphic section `sigma : H →+ G` with `pi ∘ sigma = id`.

Part 2 (vanishing of p-power-torsion functionals).  If `A` has exponent dividing `n` and
`gcd(r,n) = 1`, then every homomorphism `psi : G →+ A` vanishes on the `r`-torsion of `G`.

Part 3 (lift identities).  For lifts `tilde_Q` of `Q` the kernel component is invisible modulo
`n` and the `r`-part is killed exactly: `n • tilde_Q = n • sigma Q` and `r • tilde_Q = r • eps`.
-/
import Mathlib

namespace SmartLift

open AddMonoidHom

/-- Coercion bridge: `ℤ`-scalar agrees with the `ℕ`-scalar. -/
theorem zsmul_natCast_eq {A : Type*} [AddCommGroup A] (n : ℕ) (a : A) :
    ((n : ℤ) • a) = n • a := by
  induction n with
  | zero => simp
  | succ k ih =>
      rw [Nat.cast_succ, add_one_zsmul, ih, succ_nsmul]

/-- Bézout in integer form, specialised to `Nat.Coprime`. -/
theorem bezout_int {r n : ℕ} (h : Nat.Coprime r n) :
    ∃ a b : ℤ, a * (r : ℤ) + b * (n : ℤ) = 1 := by
  have hg : Nat.gcd r n = 1 := h.gcd_eq_one
  have h2 := Nat.gcd_eq_gcd_ab r n
  refine ⟨(Nat.gcdA r n : ℤ), (Nat.gcdB r n : ℤ), ?_⟩
  rw [hg] at h2
  simpa [mul_comm] using h2.symm

/-- **Part 2.**  A homomorphism into a group of exponent dividing `n` vanishes on the
`r`-torsion whenever `gcd(r,n) = 1`. -/
theorem psi_vanishes {G A : Type*} [AddCommGroup G] [AddCommGroup A]
    (ψ : G →+ A) {r n : ℕ} (hAn : ∀ a : A, n • a = 0) (hcop : Nat.Coprime r n)
    {x : G} (hx : r • x = 0) : ψ x = 0 := by
  obtain ⟨a, b, hab⟩ := bezout_int hcop
  have hx' : x = a • (r • x) + b • (n • x) := by
    calc x = ((a * (r : ℤ) + b * (n : ℤ))) • x := by rw [hab, one_zsmul]
      _ = a • (r • x) + b • (n • x) := by
            rw [add_zsmul, mul_zsmul, mul_zsmul, zsmul_natCast_eq, zsmul_natCast_eq]
  have hpx : ψ (n • x) = 0 := by
    rw [map_nsmul]
    exact hAn (ψ x)
  calc ψ x = ψ (a • (r • x) + b • (n • x)) := by rw [← hx']
    _ = a • ψ (r • x) + b • ψ (n • x) := by rw [map_add, map_zsmul, map_zsmul]
    _ = 0 := by simp [hx, hpx]

/-- **Part 3a.**  Two lifts of the same point differ by a kernel element, so their `n`-multiples
coincide: the kernel noise is invisible modulo the `p`-power part. -/
theorem lift_nsmul_eq {G H : Type*} [AddCommGroup G] [AddCommGroup H]
    (π : G →+ H) {n : ℕ} (hk : ∀ x : G, π x = 0 → n • x = 0)
    {tQ sQ : G} (h : π tQ = π sQ) : n • tQ = n • sQ := by
  have hzero : π (tQ - sQ) = 0 := by
    rw [map_sub, h, sub_self]
  have := hk (tQ - sQ) hzero
  rwa [nsmul_sub, sub_eq_zero] at this

/-- **Part 3b.**  The `r`-multiple of a lift equals the `r`-multiple of its kernel error, and the
`r`-multiple of the section point is zero. -/
theorem lift_rpart {G H : Type*} [AddCommGroup G] [AddCommGroup H]
    (π : G →+ H) (σ : H →+ G) (hσ : π.comp σ = AddMonoidHom.id H)
    {r : ℕ} (hr : ∀ y : H, r • y = 0) (Q : H) (tQ : G) (hQ : π tQ = Q) :
    r • tQ = r • (tQ - σ Q) := by
  have hσQ : π (σ Q) = Q := by
    have := congrArg (fun f => f Q) hσ
    simpa using this
  have hzero : π (tQ - σ Q) = 0 := by rw [map_sub, hQ, hσQ, sub_self]
  have hrσ : r • σ Q = 0 := by
    rw [← map_nsmul, hr Q]
    exact map_zero σ
  rw [nsmul_sub, hrσ, sub_zero]

/-- **Part 1.**  Coprime splitting: a surjection onto a group of exponent `r` whose kernel has
exponent `n`, with `gcd(r,n) = 1`, admits a unique homomorphic section. -/
theorem exists_unique_section {G H : Type*} [AddCommGroup G] [AddCommGroup H]
    (π : G →+ H) (hπ : Function.Surjective π) {r n : ℕ}
    (hr : ∀ y : H, r • y = 0) (hk : ∀ x : G, π x = 0 → n • x = 0)
    (hcop : Nat.Coprime r n) :
    ∃! σ : H →+ G, π.comp σ = AddMonoidHom.id H := by
  classical
  obtain ⟨a, b, hab⟩ := bezout_int hcop
  set g : H → G := fun y => Classical.choose (hπ y) with hgdef
  have hgπ : ∀ y : H, π (g y) = y := fun y => Classical.choose_spec (hπ y)
  -- the candidate section
  set σ : H → G := fun y => b • (n • g y) with hσdef
  have hkey : ∀ x : G, π x = 0 → b • (n • x) = 0 := by
    intro x hx
    rw [hk x hx, smul_zero]
  have hσadd : ∀ y y' : H, σ (y + y') = σ y + σ y' := by
    intro y y'
    have hker : π (g (y + y') - (g y + g y')) = 0 := by
      rw [map_sub, hgπ, map_add, hgπ, hgπ]
      simp
    have hz : b • (n • (g (y + y') - (g y + g y'))) = 0 := hkey _ hker
    have hsplit : b • (n • (g (y + y') - (g y + g y')))
        = b • (n • g (y + y')) - b • (n • (g y + g y')) := by
      rw [nsmul_sub, smul_sub]
    have hsum : b • (n • (g y + g y')) = b • (n • g y) + b • (n • g y') := by
      rw [nsmul_add, smul_add]
    rw [hsplit, hsum] at hz
    have : b • (n • g (y + y')) = b • (n • g y) + b • (n • g y') := sub_eq_zero.mp hz
    simpa [hσdef] using this
  have hσzero : σ 0 = 0 := by
    have h0 : π (g 0) = 0 := by rw [hgπ]
    exact hkey (g 0) h0
  let σhom : H →+ G :=
    { toFun := σ, map_zero' := hσzero, map_add' := hσadd }
  have hcomp : π.comp σhom = AddMonoidHom.id H := by
    ext y
    have : π (σ y) = b • (n • (y : H)) := by
      simp only [hσdef]
      rw [map_zsmul, map_nsmul, hgπ]
    have hy : b • (n • (y : H)) = y := by
      have h1 : (b * (n : ℤ)) • y = (1 - a * (r : ℤ)) • y := by
        congr 1; linarith
      have hrz : ((r : ℤ) • y) = 0 := by
        rw [zsmul_natCast_eq]; exact hr y
      rw [mul_zsmul] at h1
      rw [sub_smul, one_zsmul, mul_zsmul, hrz, smul_zero, sub_zero] at h1
      rw [zsmul_natCast_eq] at h1
      exact h1
    simpa [σhom, σ] using (this.trans hy)
  refine ⟨σhom, hcomp, ?_⟩
  -- uniqueness
  intro τ hτ
  ext y
  have hσy : π (σhom y) = y := by
    have := congrArg (fun f => f y) hcomp
    simpa using this
  have hτy : π (τ y) = y := by
    have := congrArg (fun f => f y) hτ
    simpa using this
  have hker : π (σhom y - τ y) = 0 := by
    rw [map_sub, hσy, hτy, sub_self]
  have hn : n • (σhom y - τ y) = 0 := hk _ hker
  have hrσ : r • σhom y = 0 := by
    rw [← map_nsmul]
    simp [hr y]
  have hrτ : r • τ y = 0 := by
    rw [← map_nsmul]
    simp [hr y]
  have hrd : r • (σhom y - τ y) = 0 := by
    rw [nsmul_sub, hrσ, hrτ, sub_self]
  have hzero : σhom y - τ y = 0 := by
    have h1 : σhom y - τ y = ((a * (r : ℤ) + b * (n : ℤ))) • (σhom y - τ y) := by
      rw [hab, one_zsmul]
    rw [h1, add_zsmul, mul_zsmul, mul_zsmul, zsmul_natCast_eq, zsmul_natCast_eq, hrd, hn,
      smul_zero, smul_zero, add_zero]
  exact (sub_eq_zero.mp hzero).symm

end SmartLift
