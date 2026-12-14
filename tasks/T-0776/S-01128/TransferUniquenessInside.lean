import Mathlib.GroupTheory.OrderOfElement
import Mathlib.Data.Nat.ModEq
import Mathlib.Tactic

/-!
# Transfer Uniqueness Inside the `BilinPair` Namespace (`T-0776`)

Self-contained Lean 4 formalization resolving the `T-0775` / `S-01116` binder-order blocker
directly INSIDE `namespace BilinPair` with `variable (e : BilinPair G M)` in scope:
- `BilinPair.nsmul_left` & `BilinPair.nsmul_right`
- `BilinPair.transfer` & `BilinPair.transfer_self`
- `BilinPair.exponent_consistent` & `BilinPair.exponent_consistent_modEq`
  (note: in Lean 4, a `variable (e : BilinPair G M)` is automatically omitted from any
  theorem whose type/proof does not mention `e`, so `exponent_consistent` takes `g` directly
  without an `e` argument, whereas `transfer` takes `e` via dot notation `e.transfer`)
- `BilinPair.transfer_unique`: stated directly inside `namespace BilinPair`, proving
  `Q = n • P → Q = m • P → m ≤ n → orderOf (e P P) = r → r ∣ n - m`,
  plus auxiliary-point (`transfer_unique_aux`), target-dlog (`transfer_unique_of_dlog`),
  unconditional congruence (`transfer_unique_modEq`), and `< r` uniqueness
  (`transfer_unique_eq_of_lt`) corollaries.

All proofs use standard Lean 4 / Mathlib axioms only (`propext`, `Classical.choice`,
`Quot.sound`), with zero `sorry`, zero `axiom`, and zero `native_decide`.
-/

/-- A bilinear pairing `e : G × G → M` from an additive commutative group `G`
to a multiplicative commutative group `M`. -/
structure BilinPair (G M : Type*) [AddCommGroup G] [CommGroup M] where
  toFun : G → G → M
  map_add_left : ∀ P₁ P₂ Q : G, toFun (P₁ + P₂) Q = toFun P₁ Q * toFun P₂ Q
  map_add_right : ∀ P Q₁ Q₂ : G, toFun P (Q₁ + Q₂) = toFun P Q₁ * toFun P Q₂

namespace BilinPair

variable {G M : Type*} [AddCommGroup G] [CommGroup M] (e : BilinPair G M)

instance : CoeFun (BilinPair G M) (fun _ => G → G → M) where
  coe f := f.toFun

theorem map_zero_left (Q : G) : e 0 Q = 1 := by
  have h := e.map_add_left 0 0 Q
  rw [zero_add] at h
  have h2 : e 0 Q * 1 = e 0 Q * e 0 Q := by
    rw [mul_one]
    exact h
  exact (mul_left_cancel h2).symm

theorem map_zero_right (P : G) : e P 0 = 1 := by
  have h := e.map_add_right P 0 0
  rw [zero_add] at h
  have h2 : e P 0 * 1 = e P 0 * e P 0 := by
    rw [mul_one]
    exact h
  exact (mul_left_cancel h2).symm

/-- Left scalar-multiplication law (`nsmul_left`): `e (n • P) Q = (e P Q) ^ n`. -/
theorem nsmul_left (n : ℕ) (P Q : G) : e (n • P) Q = (e P Q) ^ n := by
  induction n with
  | zero =>
    simp [e.map_zero_left]
  | succ k ih =>
    rw [succ_nsmul, e.map_add_left, ih, pow_succ]

/-- Right scalar-multiplication law (`nsmul_right`): `e P (n • Q) = (e P Q) ^ n`. -/
theorem nsmul_right (n : ℕ) (P Q : G) : e P (n • Q) = (e P Q) ^ n := by
  induction n with
  | zero =>
    simp [e.map_zero_right]
  | succ k ih =>
    rw [succ_nsmul, e.map_add_right, ih, pow_succ]

/-- Pairing transfer theorem (`transfer`): if `Q = n • P`, then `e Q R = (e P R) ^ n`. -/
theorem transfer {P Q R : G} {n : ℕ} (hQ : Q = n • P) :
    e Q R = (e P R) ^ n := by
  rw [hQ, e.nsmul_left]

/-- Self-pairing specialization: if `Q = n • P`, then `e Q P = (e P P) ^ n`. -/
theorem transfer_self {P Q : G} {n : ℕ} (hQ : Q = n • P) :
    e Q P = (e P P) ^ n :=
  e.transfer hQ

/-- Exponent consistency inside `BilinPair` (`exponent_consistent`):
since `e` is not referenced here, Lean omits `e` from the binder list cleanly. -/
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

/-- Unconditional congruence form inside `BilinPair`: `g ^ n = g ^ m → n ≡ m [MOD orderOf g]`. -/
theorem exponent_consistent_modEq (g : M) {m n : ℕ} (h : g ^ n = g ^ m) :
    n ≡ m [MOD orderOf g] := by
  rcases le_total m n with hmn | hnm
  · obtain ⟨q, hq⟩ := exponent_consistent g h hmn
    have heq : n = m + orderOf g * q := by omega
    rw [Nat.ModEq, heq, Nat.add_mul_mod_self_left]
  · obtain ⟨q, hq⟩ := exponent_consistent g h.symm hnm
    have heq : m = n + orderOf g * q := by omega
    rw [Nat.ModEq, heq, Nat.add_mul_mod_self_left]

/-- **Transfer-uniqueness capstone inside `BilinPair` (`transfer_unique`):**
if `Q = n • P` and `Q = m • P` with `m ≤ n` and `orderOf (e P P) = r`, then `r ∣ n - m`. -/
theorem transfer_unique {P Q : G} {m n r : ℕ}
    (hQn : Q = n • P) (hQm : Q = m • P) (hmn : m ≤ n) (hord : orderOf (e P P) = r) :
    r ∣ n - m := by
  have hn : (e P P) ^ n = e Q P := (e.transfer_self hQn).symm
  have hm : (e P P) ^ m = e Q P := (e.transfer_self hQm).symm
  have hpow : (e P P) ^ n = (e P P) ^ m := hn.trans hm.symm
  rw [← hord]
  exact exponent_consistent (e P P) hpow hmn

/-- General auxiliary-point transfer uniqueness inside `BilinPair`:
if `Q = n • P`, `Q = m • P`, `m ≤ n`, and `orderOf (e P R) = r`, then `r ∣ n - m`. -/
theorem transfer_unique_aux {P Q R : G} {m n r : ℕ}
    (hQn : Q = n • P) (hQm : Q = m • P) (hmn : m ≤ n) (hord : orderOf (e P R) = r) :
    r ∣ n - m := by
  have hn : (e P R) ^ n = e Q R := (e.transfer (R := R) hQn).symm
  have hm : (e P R) ^ m = e Q R := (e.transfer (R := R) hQm).symm
  have hpow : (e P R) ^ n = (e P R) ^ m := hn.trans hm.symm
  rw [← hord]
  exact exponent_consistent (e P R) hpow hmn

/-- Target-group discrete-log soundness inside `BilinPair`:
if `Q = n • P`, `(e P P) ^ m = e Q P`, `m ≤ n`, and `orderOf (e P P) = r`, then `r ∣ n - m`. -/
theorem transfer_unique_of_dlog {P Q : G} {m n r : ℕ}
    (hQn : Q = n • P) (hdlog : (e P P) ^ m = e Q P) (hmn : m ≤ n) (hord : orderOf (e P P) = r) :
    r ∣ n - m := by
  have hn : (e P P) ^ n = e Q P := (e.transfer_self hQn).symm
  have hpow : (e P P) ^ n = (e P P) ^ m := hn.trans hdlog.symm
  rw [← hord]
  exact exponent_consistent (e P P) hpow hmn

/-- Unconditional congruence form inside `BilinPair`:
`Q = n • P ∧ Q = m • P ∧ orderOf (e P P) = r → n ≡ m [MOD r]`. -/
theorem transfer_unique_modEq {P Q : G} {m n r : ℕ}
    (hQn : Q = n • P) (hQm : Q = m • P) (hord : orderOf (e P P) = r) :
    n ≡ m [MOD r] := by
  have hn : (e P P) ^ n = e Q P := (e.transfer_self hQn).symm
  have hm : (e P P) ^ m = e Q P := (e.transfer_self hQm).symm
  have hpow : (e P P) ^ n = (e P P) ^ m := hn.trans hm.symm
  rw [← hord]
  exact exponent_consistent_modEq (e P P) hpow

/-- Exact discrete-log uniqueness in `[0, r)` inside `BilinPair`:
if `Q = n • P = m • P`, `orderOf (e P P) = r`, and `m, n < r`, then `n = m`. -/
theorem transfer_unique_eq_of_lt {P Q : G} {m n r : ℕ}
    (hQn : Q = n • P) (hQm : Q = m • P) (hord : orderOf (e P P) = r)
    (hn : n < r) (hm : m < r) :
    n = m := by
  have hmod := e.transfer_unique_modEq hQn hQm hord
  rw [Nat.ModEq, Nat.mod_eq_of_lt hn, Nat.mod_eq_of_lt hm] at hmod
  exact hmod

end BilinPair
