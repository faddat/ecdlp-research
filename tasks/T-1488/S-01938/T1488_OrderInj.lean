import Mathlib

namespace T1488

/-- Exact additive order hypothesis for P: zero iff r divides the integer scalar. -/
def ExactOrder {G : Type*} [AddCommGroup G] (P : G) (r : ℕ) : Prop :=
  ∀ k : ℤ, k • P = 0 ↔ (r : ℤ) ∣ k

/-- Scalar injectivity on [0,r) follows from exact order r. -/
theorem scalar_injective {G : Type*} [AddCommGroup G] (P : G) (r : ℕ) (hr : 0 < r)
    (hord : ExactOrder P r) :
    ∀ a b : ℕ, a < r → b < r → a • P = b • P → a = b := by
  intro a b ha hb h
  have hsub : ((a : ℤ) - (b : ℤ)) • P = 0 := by
    calc
      ((a : ℤ) - (b : ℤ)) • P = (a : ℤ) • P - (b : ℤ) • P := by rw [sub_smul]
      _ = a • P - b • P := by simp
      _ = 0 := by rw [h, sub_self]
  have hdiv : (r : ℤ) ∣ ((a : ℤ) - (b : ℤ)) := (hord _).mp hsub
  obtain ⟨c, hc⟩ := hdiv
  have har : (a : ℤ) < (r : ℤ) := by exact_mod_cast ha
  have hbr : (b : ℤ) < (r : ℤ) := by exact_mod_cast hb
  have ha0 : (0 : ℤ) ≤ (a : ℤ) := by omega
  have hb0 : (0 : ℤ) ≤ (b : ℤ) := by omega
  have h1 : |(a : ℤ) - (b : ℤ)| < (r : ℤ) := by
    rw [abs_lt]; constructor <;> omega
  have hrpos : (0 : ℤ) < (r : ℤ) := by exact_mod_cast hr
  have h2 : |(a : ℤ) - (b : ℤ)| = (r : ℤ) * |c| := by
    rw [hc, abs_mul, abs_of_nonneg (by exact_mod_cast Nat.zero_le r)]
  have hcabs : |c| < 1 := by nlinarith [abs_nonneg c, h1, h2, hrpos]
  have hc0 : c = 0 := by
    have := abs_lt.mp hcabs; omega
  rw [hc0, mul_zero] at hc
  omega

/-- Equivalent subtract/cancel form for a,b<r. -/
theorem scalar_cancel_iff {G : Type*} [AddCommGroup G] (P : G) (r : ℕ) (hr : 0 < r)
    (hord : ExactOrder P r) (a b : ℕ) (ha : a < r) (hb : b < r) :
    a • P = b • P ↔ ((a : ℤ) - (b : ℤ)) • P = 0 := by
  constructor
  · intro h
    have hsub : ((a : ℤ) - (b : ℤ)) • P = 0 := by
      calc
        ((a : ℤ) - (b : ℤ)) • P = (a : ℤ) • P - (b : ℤ) • P := by rw [sub_smul]
        _ = a • P - b • P := by simp
        _ = 0 := by rw [h, sub_self]
    exact hsub
  · intro h
    have hsub : (a : ℤ) • P = (b : ℤ) • P := by
      have := congrArg (fun x : G => x + (b : ℤ) • P) h
      simpa [sub_smul, sub_eq_zero, sub_add_cancel] using this
    have hn : a • P = b • P := by simpa using hsub
    exact hn

/-- The zero-test form: below r, a•P=0 iff a=0. -/
theorem scalar_eq_zero_iff {G : Type*} [AddCommGroup G] (P : G) (r : ℕ) (hr : 0 < r)
    (hord : ExactOrder P r) (a : ℕ) (ha : a < r) : a • P = 0 ↔ a = 0 := by
  constructor
  · intro h
    have h0 : a • P = (0 : ℕ) • P := by simpa using h
    exact scalar_injective P r hr hord a 0 ha hr h0
  · intro h; subst h; simp

/-! The T-1457 recovery theorem, with the scalar-injectivity hypothesis replaced
by exact order; the proof calls the injectivity theorem above. -/
theorem recovery_exactOrder {G : Type*} [AddCommGroup G] (P : G) (r m n i j : ℕ)
    (hr : 0 < r) (hm : 0 < m) (hi : i ≤ m) (hj : j < m)
    (hn : n < r) (hij : i * m - j < r) (hge : j ≤ i * m)
    (hord : ExactOrder P r)
    (hcoll : (i * m) • P - (n • P) = j • P) :
    n = i * m - j := by
  have hinj := scalar_injective P r hr hord
  have hsum : i * m - j + j = i * m := Nat.sub_add_cancel hge
  have hA : (i * m) • P = (i * m - j) • P + j • P := by
    calc
      (i * m) • P = (i * m - j + j) • P := by rw [hsum]
      _ = (i * m - j) • P + j • P := by rw [add_nsmul]
  have hA2 : (i * m) • P = n • P + j • P := by
    have h := congrArg (fun x : G => x + n • P) hcoll
    rw [sub_add_cancel] at h
    simpa [add_comm] using h
  have hEq : (i * m - j) • P = n • P := by
    have htmp : (i * m - j) • P + j • P = n • P + j • P := by
      rw [← hA, hA2]
    exact add_right_cancel htmp
  exact (hinj (i * m - j) n hij hn hEq).symm

/-- Q-version of the exact-order recovery. -/
theorem recovery_exactOrder_Q {G : Type*} [AddCommGroup G] (P Q : G) (r m n i j : ℕ)
    (hr : 0 < r) (hm : 0 < m) (hi : i ≤ m) (hj : j < m)
    (hn : n < r) (hij : i * m - j < r) (hge : j ≤ i * m)
    (hord : ExactOrder P r) (hQ : Q = n • P)
    (hcoll : (i * m) • P - Q = j • P) : n = i * m - j := by
  apply recovery_exactOrder P r m n i j hr hm hi hj hn hij hge hord
  rwa [hQ] at hcoll

/-! Numeric and boundary checks (abstract and concrete). -/

/-- Boundary: r=1, the interval [0,1) has only one scalar. -/
example {G : Type*} [AddCommGroup G] (P : G)
    (hord : ExactOrder P 1) :
    ∀ a b : ℕ, a < 1 → b < 1 → a • P = b • P → a = b :=
  scalar_injective P 1 (by norm_num) hord

/-- Concrete group check on ZMod 5 with P=1: exact order 5. -/
example : ExactOrder (1 : ZMod 5) 5 := by
  intro k
  dsimp [ExactOrder]
  rw [show k • (1 : ZMod 5) = (k : ZMod 5) by simp]
  exact ZMod.intCast_zmod_eq_zero_iff_dvd k 5

/-- Numeric injectivity instance: on ZMod 5 the five scalars 0..4 give distinct points. -/
example : ∀ a b : ℕ, a < 5 → b < 5 → a • (1 : ZMod 5) = b • (1 : ZMod 5) → a = b :=
  scalar_injective (1 : ZMod 5) 5 (by norm_num)
    (by intro k; dsimp [ExactOrder]; rw [show k • (1 : ZMod 5) = (k : ZMod 5) by simp]; exact ZMod.intCast_zmod_eq_zero_iff_dvd k 5)

/-- Boundary arithmetic for the BSGS ranges: n=0 and n=m^2-1 extremes. -/
example (m : ℕ) (hm : 0 < m) : (0 : ℤ) = 0 * (m : ℤ) - 0 := by norm_num
example (m : ℕ) (hm : 1 < m) : ((m^2 - 1 : ℕ) : ℤ) = (m : ℤ) * (m : ℤ) - 1 := by
  have hle : 1 ≤ m^2 := by nlinarith
  have hcast : ((m^2 - 1 : ℕ) : ℤ) = (m : ℤ)^2 - 1 := by
    rw [Nat.cast_sub hle]; norm_num
  rw [hcast]; ring

end T1488
