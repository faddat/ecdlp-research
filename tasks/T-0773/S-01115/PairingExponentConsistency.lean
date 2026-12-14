import Mathlib.GroupTheory.OrderOfElement
import Mathlib.Data.Nat.ModEq
import Mathlib.Tactic

/-!
# Exponent Consistency for the Bilinear Pairing Transfer (`T-0773`)

Self-contained Lean 4 formalization of:
1. **Exponent consistency in a commutative group `M`** (`exponent_consistent`,
   `exponent_consistent_modEq`, `zpow_consistent`):
   if `g ^ n = g ^ m` with `m ≤ n`, then `orderOf g ∣ n - m` (and unconditionally
   `n ≡ m [MOD orderOf g]`).
2. **Bilinear pairing abstraction & `nsmul` / `zsmul` transfer** (`BilinearPairing`,
   `nsmul_left`, `nsmul_right`, `zsmul_left`, `zsmul_right`, `transfer`, `transfer_self`,
   `transfer_bilin`):
   if `Q = k • P`, then `e Q R = (e P R) ^ k` (and `e Q P = (e P P) ^ k`).
3. **MOV / Frey-Rück transfer soundness & uniqueness** (`transfer_exponent_consistent`,
   `transfer_exponent_modEq`, `transfer_unique_of_nondegenerate`, `transfer_order_dvd_left`,
   `transfer_order_dvd_right`):
   any exponent `k'` satisfying `(e P R) ^ k' = e Q R` for `Q = k • P` satisfies
   `k' ≡ k [MOD orderOf (e P R)]`, and when `e P R` is non-degenerate of order `r`
   with `k, k' < r`, the transferred discrete logarithm is uniquely determined (`k' = k`).

All proofs use standard Lean 4 / Mathlib axioms only (`propext`, `Classical.choice`,
`Quot.sound`), with zero `sorry`, zero `axiom`, and zero `native_decide`.
-/

namespace PairingExponentConsistency

section ExponentConsistency

variable {M : Type*} [CommGroup M]

/-- **Core exponent-consistency lemma:** in a commutative group `M`, if `g ^ n = g ^ m`
with `m ≤ n`, then `orderOf g ∣ n - m`. -/
theorem exponent_consistent (g : M) {m n : ℕ} (h : g ^ n = g ^ m) (hmn : m ≤ n) :
    orderOf g ∣ n - m := by
  have h1 : g ^ n = g ^ m * g ^ (n - m) := by
    rw [← pow_add, Nat.add_sub_of_le hmn]
  rw [h] at h1
  have h2 : g ^ m * 1 = g ^ m * g ^ (n - m) := by
    rw [mul_one]
    exact h1
  have h3 : g ^ (n - m) = 1 := (mul_left_cancel h2).symm
  exact orderOf_dvd_iff_pow_eq_one.mpr h3

/-- Unconditional congruence form: `g ^ n = g ^ m → n ≡ m [MOD orderOf g]`. -/
theorem exponent_consistent_modEq (g : M) {m n : ℕ} (h : g ^ n = g ^ m) :
    n ≡ m [MOD orderOf g] := by
  rcases le_total m n with hmn | hnm
  · obtain ⟨q, hq⟩ := exponent_consistent g h hmn
    have heq : n = m + orderOf g * q := by omega
    rw [Nat.ModEq, heq, Nat.add_mul_mod_self_left]
  · obtain ⟨q, hq⟩ := exponent_consistent g h.symm hnm
    have heq : m = n + orderOf g * q := by omega
    rw [Nat.ModEq, heq, Nat.add_mul_mod_self_left]

/-- Integer-exponent consistency: `g ^ a = g ^ b → (orderOf g : ℤ) ∣ a - b`. -/
theorem zpow_consistent (g : M) {a b : ℤ} (h : g ^ a = g ^ b) :
    (orderOf g : ℤ) ∣ a - b := by
  have h1 : g ^ (a - b) = 1 := by
    rw [zpow_sub, h, mul_inv_cancel]
  exact orderOf_dvd_iff_zpow_eq_one.mpr h1

end ExponentConsistency

section BilinearPairingTransfer

/-- A bilinear pairing `e : G × G → M` from an additive commutative group `G`
to a multiplicative commutative group `M`. -/
structure BilinearPairing (G M : Type*) [AddCommGroup G] [CommGroup M] where
  toFun : G → G → M
  map_add_left' : ∀ P₁ P₂ Q : G, toFun (P₁ + P₂) Q = toFun P₁ Q * toFun P₂ Q
  map_add_right' : ∀ P Q₁ Q₂ : G, toFun P (Q₁ + Q₂) = toFun P Q₁ * toFun P Q₂

namespace BilinearPairing

variable {G M : Type*} [AddCommGroup G] [CommGroup M]

instance : CoeFun (BilinearPairing G M) (fun _ => G → G → M) where
  coe e := e.toFun

theorem map_add_left (e : BilinearPairing G M) (P₁ P₂ Q : G) :
    e (P₁ + P₂) Q = e P₁ Q * e P₂ Q :=
  e.map_add_left' P₁ P₂ Q

theorem map_add_right (e : BilinearPairing G M) (P Q₁ Q₂ : G) :
    e P (Q₁ + Q₂) = e P Q₁ * e P Q₂ :=
  e.map_add_right' P Q₁ Q₂

theorem map_zero_left (e : BilinearPairing G M) (Q : G) :
    e 0 Q = 1 := by
  have h := e.map_add_left 0 0 Q
  rw [zero_add] at h
  have h2 : e 0 Q * 1 = e 0 Q * e 0 Q := by
    rw [mul_one]
    exact h
  exact (mul_left_cancel h2).symm

theorem map_zero_right (e : BilinearPairing G M) (P : G) :
    e P 0 = 1 := by
  have h := e.map_add_right P 0 0
  rw [zero_add] at h
  have h2 : e P 0 * 1 = e P 0 * e P 0 := by
    rw [mul_one]
    exact h
  exact (mul_left_cancel h2).symm

theorem map_neg_left (e : BilinearPairing G M) (P Q : G) :
    e (-P) Q = (e P Q)⁻¹ := by
  have h : e (-P) Q * e P Q = 1 := by
    rw [← e.map_add_left, neg_add_cancel, e.map_zero_left]
  exact eq_inv_of_mul_eq_one_left h

theorem map_neg_right (e : BilinearPairing G M) (P Q : G) :
    e P (-Q) = (e P Q)⁻¹ := by
  have h : e P (-Q) * e P Q = 1 := by
    rw [← e.map_add_right, neg_add_cancel, e.map_zero_right]
  exact eq_inv_of_mul_eq_one_left h

/-- Left scalar-multiplication law (`nsmul_left`): `e (n • P) Q = (e P Q) ^ n`. -/
theorem nsmul_left (e : BilinearPairing G M) (n : ℕ) (P Q : G) :
    e (n • P) Q = (e P Q) ^ n := by
  induction n with
  | zero =>
    simp [e.map_zero_left]
  | succ k ih =>
    rw [succ_nsmul, e.map_add_left, ih, pow_succ]

/-- Right scalar-multiplication law (`nsmul_right`): `e P (n • Q) = (e P Q) ^ n`. -/
theorem nsmul_right (e : BilinearPairing G M) (n : ℕ) (P Q : G) :
    e P (n • Q) = (e P Q) ^ n := by
  induction n with
  | zero =>
    simp [e.map_zero_right]
  | succ k ih =>
    rw [succ_nsmul, e.map_add_right, ih, pow_succ]

/-- Signed left scalar-multiplication law: `e (k • P) Q = (e P Q) ^ k` for `k : ℤ`. -/
theorem zsmul_left (e : BilinearPairing G M) (k : ℤ) (P Q : G) :
    e (k • P) Q = (e P Q) ^ k := by
  cases k with
  | ofNat n =>
    simp [e.nsmul_left]
  | negSucc n =>
    rw [negSucc_zsmul, zpow_negSucc, e.map_neg_left, e.nsmul_left]

/-- Signed right scalar-multiplication law: `e P (k • Q) = (e P Q) ^ k` for `k : ℤ`. -/
theorem zsmul_right (e : BilinearPairing G M) (k : ℤ) (P Q : G) :
    e P (k • Q) = (e P Q) ^ k := by
  cases k with
  | ofNat n =>
    simp [e.nsmul_right]
  | negSucc n =>
    rw [negSucc_zsmul, zpow_negSucc, e.map_neg_right, e.nsmul_right]

/-- **Pairing transfer theorem (`transfer`):** if `Q = k • P`, then `e Q R = (e P R) ^ k`. -/
theorem transfer (e : BilinearPairing G M) {P Q R : G} {k : ℕ} (hQ : Q = k • P) :
    e Q R = (e P R) ^ k := by
  rw [hQ, e.nsmul_left]

/-- Self-pairing specialization: if `Q = k • P`, then `e Q P = (e P P) ^ k`. -/
theorem transfer_self (e : BilinearPairing G M) {P Q : G} {k : ℕ} (hQ : Q = k • P) :
    e Q P = (e P P) ^ k :=
  e.transfer hQ

/-- Bilinear transfer in both arguments: if `Q = k • P` and `S = m • R`, then
`e Q S = (e P R) ^ (k * m)`. -/
theorem transfer_bilin (e : BilinearPairing G M) {P Q R S : G} {k m : ℕ}
    (hQ : Q = k • P) (hS : S = m • R) :
    e Q S = (e P R) ^ (k * m) := by
  rw [hQ, hS, e.nsmul_left, e.nsmul_right, ← pow_mul, mul_comm]

/-- **Transferred exponent consistency (divisibility form):**
if `Q = k • P` and `(e P R) ^ k' = e Q R` with `k' ≤ k`, then `orderOf (e P R) ∣ k - k'`. -/
theorem transfer_exponent_consistent (e : BilinearPairing G M) {P Q R : G} {k k' : ℕ}
    (hQ : Q = k • P) (hlog : (e P R) ^ k' = e Q R) (hle : k' ≤ k) :
    orderOf (e P R) ∣ k - k' := by
  have heq : (e P R) ^ k = (e P R) ^ k' := by
    rw [hlog, e.transfer hQ]
  exact exponent_consistent (e P R) heq hle

/-- **Transferred exponent consistency (self-pairing form):**
if `Q = k • P` and `(e P P) ^ k' = e Q P` with `k' ≤ k`, then `orderOf (e P P) ∣ k - k'`. -/
theorem transfer_self_exponent_consistent (e : BilinearPairing G M) {P Q : G} {k k' : ℕ}
    (hQ : Q = k • P) (hlog : (e P P) ^ k' = e Q P) (hle : k' ≤ k) :
    orderOf (e P P) ∣ k - k' :=
  e.transfer_exponent_consistent hQ hlog hle

/-- **Transferred exponent uniqueness modulo `orderOf (e P R)`:**
if `Q = k • P` and `(e P R) ^ k' = e Q R`, then `k' ≡ k [MOD orderOf (e P R)]`. -/
theorem transfer_exponent_modEq (e : BilinearPairing G M) {P Q R : G} {k k' : ℕ}
    (hQ : Q = k • P) (hlog : (e P R) ^ k' = e Q R) :
    k' ≡ k [MOD orderOf (e P R)] := by
  have heq : (e P R) ^ k' = (e P R) ^ k := by
    rw [hlog, e.transfer hQ]
  exact exponent_consistent_modEq (e P R) heq

/-- **Exact discrete-log recovery under non-degeneracy:**
if `Q = k • P`, `(e P R) ^ k' = e Q R`, `orderOf (e P R) = r`, and `k, k' < r`,
then `k' = k`. -/
theorem transfer_unique_of_nondegenerate (e : BilinearPairing G M) {P Q R : G} {k k' r : ℕ}
    (hQ : Q = k • P) (hlog : (e P R) ^ k' = e Q R)
    (hord : orderOf (e P R) = r) (hk : k < r) (hk' : k' < r) :
    k' = k := by
  have hmod : k' ≡ k [MOD r] := by
    rw [← hord]
    exact e.transfer_exponent_modEq hQ hlog
  rw [Nat.ModEq, Nat.mod_eq_of_lt hk', Nat.mod_eq_of_lt hk] at hmod
  exact hmod

/-- The multiplicative order of `e P R` divides the additive order of `P`. -/
theorem transfer_order_dvd_left (e : BilinearPairing G M) (P R : G) :
    orderOf (e P R) ∣ addOrderOf P := by
  apply orderOf_dvd_iff_pow_eq_one.mpr
  rw [← e.nsmul_left, addOrderOf_nsmul_eq_zero, e.map_zero_left]

/-- The multiplicative order of `e P R` divides the additive order of `R`. -/
theorem transfer_order_dvd_right (e : BilinearPairing G M) (P R : G) :
    orderOf (e P R) ∣ addOrderOf R := by
  apply orderOf_dvd_iff_pow_eq_one.mpr
  rw [← e.nsmul_right, addOrderOf_nsmul_eq_zero, e.map_zero_right]

end BilinearPairing

end BilinearPairingTransfer

end PairingExponentConsistency
