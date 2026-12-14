import Mathlib.GroupTheory.OrderOfElement
import Mathlib.Data.Nat.ModEq
import Mathlib.Tactic

/-!
# Transfer-Uniqueness Capstone Stated Outside the Pairing Namespace (`T-0775`)

Self-contained Lean 4 formalization delivering:
1. `BilinPair`: bilinear pairing structure and its three core theorems
   (`nsmul_left`, `transfer`, and standalone `exponent_consistent`).
2. `TransferCapstone` (a separate namespace outside `BilinPair`, taking `e : BilinPair G M`
   as an explicit argument): proves `transfer_unique` (`Q = n • P`, `Q = m • P`, `m ≤ n`,
   `orderOf (e.toFun P P) = r` → `r ∣ n - m`) directly via `BilinPair.transfer`,
   `hn.symm.trans hm` / `hn.trans hm.symm`, and `exponent_consistent`, together with
   arbitrary-auxiliary-point, congruence, and `< r` equality corollaries.

All proofs use standard Lean 4 / Mathlib axioms only (`propext`, `Classical.choice`,
`Quot.sound`), with zero `sorry`, zero `axiom`, and zero `native_decide`.
-/

/-- Standalone exponent consistency in a commutative group `M` (independent of any pairing `e`):
if `g ^ n = g ^ m` and `m ≤ n`, then `orderOf g ∣ n - m`. -/
theorem exponent_consistent {M : Type*} [CommGroup M] (g : M) {m n : ℕ}
    (h : g ^ n = g ^ m) (hmn : m ≤ n) :
    orderOf g ∣ n - m := by
  have h1 : g ^ n = g ^ m * g ^ (n - m) := by
    rw [← pow_add, Nat.add_sub_of_le hmn]
  rw [h] at h1
  have h2 : g ^ m * 1 = g ^ m * g ^ (n - m) := by
    rw [mul_one]
    exact h1
  have h3 : g ^ (n - m) = 1 := (mul_left_cancel h2).symm
  exact orderOf_dvd_iff_pow_eq_one.mpr h3

/-- Unconditional congruence form of exponent consistency: `g ^ n = g ^ m → n ≡ m [MOD orderOf g]`. -/
theorem exponent_consistent_modEq {M : Type*} [CommGroup M] (g : M) {m n : ℕ}
    (h : g ^ n = g ^ m) :
    n ≡ m [MOD orderOf g] := by
  rcases le_total m n with hmn | hnm
  · obtain ⟨q, hq⟩ := exponent_consistent g h hmn
    have heq : n = m + orderOf g * q := by omega
    rw [Nat.ModEq, heq, Nat.add_mul_mod_self_left]
  · obtain ⟨q, hq⟩ := exponent_consistent g h.symm hnm
    have heq : m = n + orderOf g * q := by omega
    rw [Nat.ModEq, heq, Nat.add_mul_mod_self_left]

/-- A bilinear pairing `e : G × G → M` between an additive commutative group `G`
and a multiplicative commutative group `M`. -/
structure BilinPair (G M : Type*) [AddCommGroup G] [CommGroup M] where
  toFun : G → G → M
  map_add_left : ∀ P₁ P₂ Q : G, toFun (P₁ + P₂) Q = toFun P₁ Q * toFun P₂ Q
  map_add_right : ∀ P Q₁ Q₂ : G, toFun P (Q₁ + Q₂) = toFun P Q₁ * toFun P Q₂

namespace BilinPair

variable {G M : Type*} [AddCommGroup G] [CommGroup M]

instance : CoeFun (BilinPair G M) (fun _ => G → G → M) where
  coe e := e.toFun

theorem map_zero_left (e : BilinPair G M) (Q : G) : e 0 Q = 1 := by
  have h := e.map_add_left 0 0 Q
  rw [zero_add] at h
  have h2 : e 0 Q * 1 = e 0 Q * e 0 Q := by
    rw [mul_one]
    exact h
  exact (mul_left_cancel h2).symm

theorem map_zero_right (e : BilinPair G M) (P : G) : e P 0 = 1 := by
  have h := e.map_add_right P 0 0
  rw [zero_add] at h
  have h2 : e P 0 * 1 = e P 0 * e P 0 := by
    rw [mul_one]
    exact h
  exact (mul_left_cancel h2).symm

/-- Left scalar-multiplication law (`nsmul_left`): `e (n • P) Q = (e P Q) ^ n`. -/
theorem nsmul_left (e : BilinPair G M) (n : ℕ) (P Q : G) :
    e (n • P) Q = (e P Q) ^ n := by
  induction n with
  | zero =>
    simp [e.map_zero_left]
  | succ k ih =>
    rw [succ_nsmul, e.map_add_left, ih, pow_succ]

/-- Right scalar-multiplication law (`nsmul_right`): `e P (n • Q) = (e P Q) ^ n`. -/
theorem nsmul_right (e : BilinPair G M) (n : ℕ) (P Q : G) :
    e P (n • Q) = (e P Q) ^ n := by
  induction n with
  | zero =>
    simp [e.map_zero_right]
  | succ k ih =>
    rw [succ_nsmul, e.map_add_right, ih, pow_succ]

/-- Pairing transfer theorem (`transfer`): if `Q = n • P`, then `e Q R = (e P R) ^ n`. -/
theorem transfer (e : BilinPair G M) {P Q R : G} {n : ℕ} (hQ : Q = n • P) :
    e Q R = (e P R) ^ n := by
  rw [hQ, e.nsmul_left]

/-- Self-pairing specialization: if `Q = n • P`, then `e Q P = (e P P) ^ n`. -/
theorem transfer_self (e : BilinPair G M) {P Q : G} {n : ℕ} (hQ : Q = n • P) :
    e Q P = (e P P) ^ n :=
  e.transfer hQ

/-- Namespace re-export of exponent consistency without binding `e`. -/
theorem exponent_consistent_in_ns (g : M) {m n : ℕ} (h : g ^ n = g ^ m) (hmn : m ≤ n) :
    orderOf g ∣ n - m :=
  _root_.exponent_consistent g h hmn

end BilinPair

/-! ## Separate Capstone Namespace Outside `BilinPair` -/

namespace TransferCapstone

variable {G M : Type*} [AddCommGroup G] [CommGroup M]

/-- **Transfer-uniqueness capstone (stated outside `BilinPair` with explicit `e`):**
if `Q = n • P` and `Q = m • P` with `m ≤ n` and `orderOf (e P P) = r`, then `r ∣ n - m`. -/
theorem transfer_unique (e : BilinPair G M) {P Q : G} {m n r : ℕ}
    (hQn : Q = n • P) (hQm : Q = m • P) (hmn : m ≤ n) (hord : orderOf (e P P) = r) :
    r ∣ n - m := by
  have hn : (e P P) ^ n = e Q P := (BilinPair.transfer e (R := P) hQn).symm
  have hm : (e P P) ^ m = e Q P := (BilinPair.transfer e (R := P) hQm).symm
  have hpow : (e P P) ^ n = (e P P) ^ m := hn.trans hm.symm
  rw [← hord]
  exact exponent_consistent (e P P) hpow hmn

/-- General auxiliary-point transfer uniqueness outside `BilinPair`:
if `Q = n • P`, `Q = m • P`, `m ≤ n`, and `orderOf (e P R) = r`, then `r ∣ n - m`. -/
theorem transfer_unique_aux (e : BilinPair G M) {P Q R : G} {m n r : ℕ}
    (hQn : Q = n • P) (hQm : Q = m • P) (hmn : m ≤ n) (hord : orderOf (e P R) = r) :
    r ∣ n - m := by
  have hn : (e P R) ^ n = e Q R := (BilinPair.transfer e (R := R) hQn).symm
  have hm : (e P R) ^ m = e Q R := (BilinPair.transfer e (R := R) hQm).symm
  have hpow : (e P R) ^ n = (e P R) ^ m := hn.trans hm.symm
  rw [← hord]
  exact exponent_consistent (e P R) hpow hmn

/-- Target-group discrete-log soundness outside `BilinPair`:
if `Q = n • P`, `(e P P) ^ m = e Q P`, `m ≤ n`, and `orderOf (e P P) = r`, then `r ∣ n - m`. -/
theorem transfer_unique_of_dlog (e : BilinPair G M) {P Q : G} {m n r : ℕ}
    (hQn : Q = n • P) (hdlog : (e P P) ^ m = e Q P) (hmn : m ≤ n) (hord : orderOf (e P P) = r) :
    r ∣ n - m := by
  have hn : (e P P) ^ n = e Q P := (BilinPair.transfer e (R := P) hQn).symm
  have hpow : (e P P) ^ n = (e P P) ^ m := hn.trans hdlog.symm
  rw [← hord]
  exact exponent_consistent (e P P) hpow hmn

/-- Unconditional congruence form outside `BilinPair`:
`Q = n • P ∧ Q = m • P ∧ orderOf (e P P) = r → n ≡ m [MOD r]`. -/
theorem transfer_unique_modEq (e : BilinPair G M) {P Q : G} {m n r : ℕ}
    (hQn : Q = n • P) (hQm : Q = m • P) (hord : orderOf (e P P) = r) :
    n ≡ m [MOD r] := by
  have hn : (e P P) ^ n = e Q P := (BilinPair.transfer e (R := P) hQn).symm
  have hm : (e P P) ^ m = e Q P := (BilinPair.transfer e (R := P) hQm).symm
  have hpow : (e P P) ^ n = (e P P) ^ m := hn.trans hm.symm
  rw [← hord]
  exact exponent_consistent_modEq (e P P) hpow

/-- Exact uniqueness in `[0, r)` outside `BilinPair`:
if `Q = n • P = m • P`, `orderOf (e P P) = r`, and `m, n < r`, then `n = m`. -/
theorem transfer_unique_eq_of_lt (e : BilinPair G M) {P Q : G} {m n r : ℕ}
    (hQn : Q = n • P) (hQm : Q = m • P) (hord : orderOf (e P P) = r)
    (hn : n < r) (hm : m < r) :
    n = m := by
  have hmod := transfer_unique_modEq e hQn hQm hord
  rw [Nat.ModEq, Nat.mod_eq_of_lt hn, Nat.mod_eq_of_lt hm] at hmod
  exact hmod

end TransferCapstone
