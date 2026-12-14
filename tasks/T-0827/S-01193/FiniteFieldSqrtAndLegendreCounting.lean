/-
T-0827 -- Finite-field square roots (Euler, p = 3 mod 4, Cipolla, Tonelli-Shanks)
and exact Legendre-symbol point counting for short Weierstrass curves over F_p.

Self-contained Lean 4 + Mathlib formalization, zero sorry.

 1. Euler's criterion forward, the nonzero dichotomy, the p = 3 mod 4 closed form
    (a^((p+1)/4))^2 = a, and exact 2-to-1 square-root decompression.
 2. The explicit quadratic extension QuadExt F d = F[sqrt d] (CommRing instance),
    Brahmagupta-Fibonacci norm multiplicativity, the Frobenius conjugation
    (u,v)^p = (u,-v) for a non-residue d, and complete correctness of Cipolla's
    algorithm (w.im = 0 and w.re^2 = a).
 3. Tonelli-Shanks: the 3-part invariant TSInv, initialization, the strict
    measure-decreasing step, EXISTENCE of the order index i (via the minimal
    exponent of t, no postulate), and termination soundness t = 1 -> r^2 = a.
 4. Exact fiber cardinality yFiberCard = 1 + legendreSym, the card-of-filter
    lemma identifying the affine solution set of y^2 = x^3 + a x + b with the sum
    of the fibers (+ 1 for the point at infinity), the short-Weierstrass point
    count p + 1 + sum chi(x^3 + a x + b), and the quadratic-twist sum
    #E + #E_d = 2p + 2.
-/

import Mathlib

namespace FiniteFieldSqrt

variable {K : Type*} [Field K]

/-! ## 1. Euler's criterion and the p = 3 mod 4 square root -/

/-- Euler's criterion, forward: for `y ≠ 0` in `ZMod p` (p odd prime), `(y^2)^((p-1)/2) = 1`. -/
theorem euler_criterion_of_sq (p : ℕ) [Fact (Nat.Prime p)] (hp2 : p ≠ 2) (y : ZMod p)
    (hy : y ≠ 0) : (y ^ 2) ^ ((p - 1) / 2) = 1 := by
  have hodd : Odd p := (Fact.out : Nat.Prime p).odd_of_ne_two hp2
  have h2 : 2 ∣ p - 1 := Even.two_dvd (Nat.Odd.sub_odd hodd (by decide))
  rw [← pow_mul, Nat.mul_div_cancel' h2]
  exact ZMod.pow_card_sub_one_eq_one hy

/-- Euler's criterion dichotomy: for `a ≠ 0`, `a^((p-1)/2)` is `1` or `-1`. -/
theorem euler_criterion_dichotomy (p : ℕ) [Fact (Nat.Prime p)] (hp2 : p ≠ 2)
    (a : ZMod p) (ha : a ≠ 0) :
    a ^ ((p - 1) / 2) = 1 ∨ a ^ ((p - 1) / 2) = -1 := by
  have hodd : Odd p := (Fact.out : Nat.Prime p).odd_of_ne_two hp2
  have h2 : 2 ∣ p - 1 := Even.two_dvd (Nat.Odd.sub_odd hodd (by decide))
  have hsq : (a ^ ((p - 1) / 2)) ^ 2 = 1 := by
    rw [← pow_mul, mul_comm, Nat.mul_div_cancel' h2]
    exact ZMod.pow_card_sub_one_eq_one ha
  have hfac : (a ^ ((p - 1) / 2) - 1) * (a ^ ((p - 1) / 2) + 1) = 0 := by
    linear_combination hsq
  rcases mul_eq_zero.mp hfac with h1 | h2'
  · left; linear_combination h1
  · right; linear_combination h2'

/-- Closed-form square root when `p = 3 (mod 4)`. -/
theorem sqrt_mod4_eq3_correct (p : ℕ) [Fact (Nat.Prime p)] (hmod : p % 4 = 3)
    (a : ZMod p) (hqr : a ^ ((p - 1) / 2) = 1) :
    (a ^ ((p + 1) / 4)) ^ 2 = a := by
  have hexp : (p + 1) / 4 * 2 = (p - 1) / 2 + 1 := by omega
  rw [← pow_mul, hexp, pow_succ, hqr, one_mul]

/-- Exact 2-to-1 square-root decompression in any field of characteristic ≠ 2. -/
theorem two_square_roots (h2 : (2 : K) ≠ 0) (a y₁ y₂ : K) (hy₁ : y₁ ^ 2 = a)
    (hy₂ : y₂ ^ 2 = a) : (y₂ = y₁ ∨ y₂ = -y₁) ∧ (y₁ ≠ 0 → y₁ ≠ -y₁) := by
  constructor
  · have hfac : (y₂ - y₁) * (y₂ + y₁) = 0 := by linear_combination hy₂ - hy₁
    rcases mul_eq_zero.mp hfac with h | h
    · left; linear_combination h
    · right; linear_combination h
  · intro hy0 heq
    have h2y : 2 * y₁ = 0 := by linear_combination heq
    exact mul_ne_zero h2 hy0 h2y

/-! ## 1b. Cube roots of unity and the quadratic factorization -/

/-- `x^3 = 1` implies `x = 1` or `x^2 + x + 1 = 0`. -/
theorem cube_roots (x : K) (h : x ^ 3 = 1) : x = 1 ∨ x ^ 2 + x + 1 = 0 := by
  have hfac : (x - 1) * (x ^ 2 + x + 1) = 0 := by
    have h' : (x - 1) * (x ^ 2 + x + 1) = x ^ 3 - 1 := by ring
    rw [h', h]; ring
  rcases mul_eq_zero.1 hfac with h1 | h2
  · left; linear_combination h1
  · exact Or.inr h2

/-- If `beta^2 + beta + 1 = 0` then `x^2 + x + 1 = (x - beta)(x - beta^2)`. -/
theorem quadratic_factor (beta : K) (hbeta : beta ^ 2 + beta + 1 = 0) (x : K) :
    x ^ 2 + x + 1 = (x - beta) * (x - beta ^ 2) := by
  have hsum : beta + beta ^ 2 = -1 := by linear_combination hbeta
  have hcube : beta ^ 3 = 1 := by
    have h1 : beta * (beta ^ 2 + beta + 1) = 0 := by rw [hbeta]; ring
    have h2 : beta ^ 3 + beta ^ 2 + beta = 0 := by linear_combination h1
    linear_combination h2 - hbeta
  have hexp : (x - beta) * (x - beta ^ 2) = x ^ 2 - (beta + beta ^ 2) * x + beta ^ 3 := by ring
  rw [hexp, hsum, hcube]; ring

/-- Roots of `x^2 + x + 1` are `beta` and `beta^2`. -/
theorem quadratic_roots (beta : K) (hbeta : beta ^ 2 + beta + 1 = 0) (x : K)
    (h : x ^ 2 + x + 1 = 0) : x = beta ∨ x = beta ^ 2 := by
  have hfac := quadratic_factor beta hbeta x
  rw [h] at hfac
  rcases mul_eq_zero.1 hfac.symm with h1 | h2
  · left; linear_combination h1
  · right; linear_combination h2

/-- The cube roots of unity are exactly `1, beta, beta^2`. -/
theorem three_cube_roots (beta : K) (hbeta : beta ^ 2 + beta + 1 = 0) (x : K)
    (h : x ^ 3 = 1) : x = 1 ∨ x = beta ∨ x = beta ^ 2 := by
  rcases cube_roots x h with h1 | h2
  · exact Or.inl h1
  · rcases quadratic_roots beta hbeta x h2 with h3 | h4
    · exact Or.inr (Or.inl h3)
    · exact Or.inr (Or.inr h4)

/-- `x^3 = y^3` with `y ≠ 0` forces `x ∈ {y, beta y, beta^2 y}`. -/
theorem x_coord_class (beta : K) (hbeta : beta ^ 2 + beta + 1 = 0) {x y : K} (hy : y ≠ 0)
    (h : x ^ 3 = y ^ 3) : x = y ∨ x = beta * y ∨ x = beta ^ 2 * y := by
  have hy3 : y ^ 3 ≠ 0 := pow_ne_zero 3 hy
  have hcube : (x / y) ^ 3 = 1 := by rw [div_pow, h, div_self hy3]
  rcases three_cube_roots beta hbeta (x / y) hcube with h1 | h2 | h3
  · left; exact (div_eq_one_iff_eq hy).1 h1
  · right; left; exact (div_eq_iff hy).1 h2
  · right; right; exact (div_eq_iff hy).1 h3

/-! ## 2. The quadratic extension F[sqrt d] and Cipolla's algorithm -/

/-- `F[sqrt d] = {re + im * sqrt d}`. -/
@[ext]
structure QuadExt (F : Type*) (d : F) where
  re : F
  im : F

namespace QuadExt

variable {F : Type*} [CommRing F] {d : F}

instance : Zero (QuadExt F d) := ⟨⟨0, 0⟩⟩
instance : One (QuadExt F d) := ⟨⟨1, 0⟩⟩
instance : Add (QuadExt F d) := ⟨fun x y => ⟨x.re + y.re, x.im + y.im⟩⟩
instance : Neg (QuadExt F d) := ⟨fun x => ⟨-x.re, -x.im⟩⟩
instance : Sub (QuadExt F d) := ⟨fun x y => ⟨x.re - y.re, x.im - y.im⟩⟩
instance : Mul (QuadExt F d) :=
  ⟨fun x y => ⟨x.re * y.re + d * x.im * y.im, x.re * y.im + x.im * y.re⟩⟩

@[simp] theorem zero_re : (0 : QuadExt F d).re = 0 := rfl
@[simp] theorem zero_im : (0 : QuadExt F d).im = 0 := rfl
@[simp] theorem one_re : (1 : QuadExt F d).re = 1 := rfl
@[simp] theorem one_im : (1 : QuadExt F d).im = 0 := rfl
@[simp] theorem add_re (x y : QuadExt F d) : (x + y).re = x.re + y.re := rfl
@[simp] theorem add_im (x y : QuadExt F d) : (x + y).im = x.im + y.im := rfl
@[simp] theorem neg_re (x : QuadExt F d) : (-x).re = -x.re := rfl
@[simp] theorem neg_im (x : QuadExt F d) : (-x).im = -x.im := rfl
@[simp] theorem sub_re (x y : QuadExt F d) : (x - y).re = x.re - y.re := rfl
@[simp] theorem sub_im (x y : QuadExt F d) : (x - y).im = x.im - y.im := rfl
@[simp] theorem mul_re (x y : QuadExt F d) :
    (x * y).re = x.re * y.re + d * x.im * y.im := rfl
@[simp] theorem mul_im (x y : QuadExt F d) :
    (x * y).im = x.re * y.im + x.im * y.re := rfl

instance : CommRing (QuadExt F d) where
  add_assoc a b c := by ext <;> simp [add_assoc]
  zero_add a := by ext <;> simp
  add_zero a := by ext <;> simp
  nsmul := nsmulRec
  zsmul := zsmulRec
  neg_add_cancel a := by ext <;> simp
  add_comm a b := by ext <;> simp [add_comm]
  sub_eq_add_neg a b := by ext <;> simp [sub_eq_add_neg]
  mul_assoc a b c := by ext <;> simp <;> ring
  one_mul a := by ext <;> simp
  mul_one a := by ext <;> simp
  left_distrib a b c := by ext <;> simp <;> ring
  right_distrib a b c := by ext <;> simp <;> ring
  zero_mul a := by ext <;> simp
  mul_zero a := by ext <;> simp
  mul_comm a b := by ext <;> simp <;> ring

/-- Algebraic norm `u^2 - d v^2`. -/
def norm (x : QuadExt F d) : F := x.re ^ 2 - d * x.im ^ 2

/-- Brahmagupta-Fibonacci norm multiplicativity. -/
theorem norm_mul (x y : QuadExt F d) : norm (x * y) = norm x * norm y := by
  dsimp only [norm]; simp; ring

/-- `(u,0)^n = (u^n, 0)`. -/
theorem pow_mk_zero (u : F) : ∀ n : ℕ, (⟨u, 0⟩ : QuadExt F d) ^ n = ⟨u ^ n, 0⟩ := by
  intro n
  induction n with
  | zero => ext <;> simp
  | succ n ih => rw [pow_succ, ih]; ext <;> simp [pow_succ]

/-- `(0,v)^(2k) = ((d v^2)^k, 0)`. -/
theorem pow_zero_mk_even (v : F) (k : ℕ) :
    (⟨0, v⟩ : QuadExt F d) ^ (2 * k) = ⟨(d * v ^ 2) ^ k, 0⟩ := by
  have hsq : (⟨0, v⟩ : QuadExt F d) ^ 2 = ⟨d * v ^ 2, 0⟩ := by
    rw [sq]; ext <;> simp <;> ring
  rw [pow_mul, hsq, pow_mk_zero]

/-- Characteristic `p` for `QuadExt (ZMod p) d`. -/
instance charP_zmod (p : ℕ) [Fact (Nat.Prime p)] (d : ZMod p) :
    CharP (QuadExt (ZMod p) d) p := by
  constructor
  intro n
  have hcast : ∀ m : ℕ, ((m : QuadExt (ZMod p) d)) = ⟨(m : ZMod p), 0⟩ := by
    intro m
    induction m with
    | zero => ext <;> simp
    | succ m ih => rw [Nat.cast_succ, ih]; ext <;> simp
  rw [hcast n]
  constructor
  · intro h
    have hre : (n : ZMod p) = 0 := congrArg QuadExt.re h
    exact (ZMod.natCast_eq_zero_iff n p).mp hre
  · intro hdvd
    have hre : (n : ZMod p) = 0 := (ZMod.natCast_eq_zero_iff n p).mpr hdvd
    ext <;> simp [hre]

/-- Frobenius conjugation `(u,v)^p = (u,-v)` for a non-residue `d`. -/
theorem frobenius_eq_conj (p : ℕ) [Fact (Nat.Prime p)] (hp2 : p ≠ 2) (d : ZMod p)
    (hd : d ^ ((p - 1) / 2) = -1) (x : QuadExt (ZMod p) d) : x ^ p = ⟨x.re, -x.im⟩ := by
  have hp_prime : Nat.Prime p := Fact.out
  have hsplit : x = ⟨x.re, 0⟩ + ⟨0, x.im⟩ := by ext <;> simp
  rw [hsplit, add_pow_char]
  have h1 : (⟨x.re, 0⟩ : QuadExt (ZMod p) d) ^ p = ⟨x.re, 0⟩ := by
    rw [pow_mk_zero, ZMod.pow_card]
  have hp_odd : 2 * ((p - 1) / 2) + 1 = p := by
    have hodd := hp_prime.odd_of_ne_two hp2
    have h2 : 2 ∣ p - 1 := Even.two_dvd (Nat.Odd.sub_odd hodd (by decide))
    have hpos := hp_prime.one_lt
    omega
  have h2 : (⟨0, x.im⟩ : QuadExt (ZMod p) d) ^ p = ⟨0, -x.im⟩ := by
    have hpow : (⟨0, x.im⟩ : QuadExt (ZMod p) d) ^ p =
        (⟨0, x.im⟩ : QuadExt (ZMod p) d) ^ (2 * ((p - 1) / 2) + 1) :=
      congrArg ((⟨0, x.im⟩ : QuadExt (ZMod p) d) ^ ·) hp_odd.symm
    rw [hpow, pow_succ, pow_zero_mk_even]
    ext
    · simp
    · simp only [mul_im, mul_zero, zero_add]
      by_cases hv : x.im = 0
      · simp [hv]
      · rw [mul_pow, hd, euler_criterion_of_sq p hp2 x.im hv]
        ring
  rw [h1, h2]
  ext <;> simp

/-- Complete correctness of Cipolla's algorithm. -/
theorem cipolla_sqrt_correct (p : ℕ) [Fact (Nat.Prime p)] (hp2 : p ≠ 2) (a t : ZMod p)
    (ha_qr : a ^ ((p - 1) / 2) = 1) (hd_nr : (t ^ 2 - a) ^ ((p - 1) / 2) = -1) :
    let d := t ^ 2 - a
    let w : QuadExt (ZMod p) d := (⟨t, 1⟩ : QuadExt (ZMod p) d) ^ ((p + 1) / 2)
    w.im = 0 ∧ w.re ^ 2 = a := by
  intro d w
  have hp_prime : Nat.Prime p := Fact.out
  have hp1_even : (p + 1) / 2 * 2 = p + 1 := by
    have hodd := hp_prime.odd_of_ne_two hp2
    obtain ⟨k, hk⟩ := hodd
    omega
  have hw2 : w ^ 2 = ⟨a, 0⟩ := by
    dsimp only [w]
    rw [← pow_mul, hp1_even, pow_succ, frobenius_eq_conj p hp2 d hd_nr]
    ext
    · simp; ring
    · simp
  have hre : w.re ^ 2 + d * w.im ^ 2 = a := by
    have := congrArg QuadExt.re hw2
    rw [sq, mul_re] at this
    linear_combination this
  have him : 2 * w.re * w.im = 0 := by
    have := congrArg QuadExt.im hw2
    rw [sq, mul_im] at this
    linear_combination this
  have h2_ne : (2 : ZMod p) ≠ 0 := by
    intro h0
    have hdvd : p ∣ 2 := (ZMod.natCast_eq_zero_iff 2 p).mp h0
    have hle : p ≤ 2 := Nat.le_of_dvd (by norm_num) hdvd
    have hge : 2 ≤ p := hp_prime.two_le
    exact hp2 (le_antisymm hle hge)
  have hre_mul_im : w.re * w.im = 0 := by
    have hmul : (2 : ZMod p) * (w.re * w.im) = 0 := by linear_combination him
    exact (mul_eq_zero.mp hmul).resolve_left h2_ne
  have him0 : w.im = 0 := by
    by_contra him_ne
    have hre0 : w.re = 0 := (mul_eq_zero.mp hre_mul_im).resolve_right him_ne
    rw [hre0] at hre
    have ha_eq : a = d * w.im ^ 2 := by linear_combination -hre
    have hcontra : a ^ ((p - 1) / 2) = -1 := by
      rw [ha_eq, mul_pow, hd_nr, euler_criterion_of_sq p hp2 w.im him_ne, mul_one]
    rw [ha_qr] at hcontra
    have h2zero : (2 : ZMod p) = 0 := by linear_combination hcontra
    exact h2_ne h2zero
  refine ⟨him0, ?_⟩
  rw [him0] at hre
  linear_combination hre

end QuadExt

/-! ## 3. Tonelli-Shanks: invariant, step, index existence and termination -/

/-- The 3-part Tonelli-Shanks loop invariant. -/
structure TSInv (p : ℕ) (a : ZMod p) (m : ℕ) (c t r : ZMod p) : Prop where
  hm_pos : 1 ≤ m
  hr_sq : r ^ 2 = a * t
  ht_ord : t ^ (2 ^ (m - 1)) = 1
  hc_ord : c ^ (2 ^ (m - 1)) = -1

/-- Initialization of the invariant. -/
theorem tonelli_shanks_init (p q s : ℕ) [Fact (Nat.Prime p)] (hs : 1 ≤ s)
    (hq_odd : q % 2 = 1)
    (hp_fac : p - 1 = q * 2 ^ s) (a z : ZMod p)
    (ha_qr : a ^ ((p - 1) / 2) = 1) (hz_nr : z ^ ((p - 1) / 2) = -1) :
    TSInv p a s (z ^ q) (a ^ q) (a ^ ((q + 1) / 2)) := by
  have hhalf : (p - 1) / 2 = q * 2 ^ (s - 1) := by
    have hpow : 2 ^ s = 2 ^ (s - 1) * 2 := by
      conv_lhs => rw [← Nat.sub_add_cancel hs, pow_succ]
    rw [hp_fac, hpow, ← mul_assoc, Nat.mul_div_cancel _ (by norm_num)]
  refine ⟨hs, ?_, ?_, ?_⟩
  · have hq1 : (q + 1) / 2 * 2 = q + 1 := by omega
    rw [← pow_mul, hq1, pow_succ, mul_comm]
  · rw [← pow_mul, ← hhalf, ha_qr]
  · rw [← pow_mul, ← hhalf, hz_nr]

/-- The Tonelli-Shanks step: strict measure decrease and invariant preservation. -/
theorem tonelli_shanks_step (p m i : ℕ) (a c t r : ZMod p)
    (hinv : TSInv p a m c t r) (hi1 : 1 ≤ i) (him : i < m)
    (hti : t ^ (2 ^ i) = 1) (hti_prev : t ^ (2 ^ (i - 1)) = -1) :
    let b := c ^ (2 ^ (m - i - 1))
    i < m ∧ TSInv p a i (b ^ 2) (t * b ^ 2) (r * b) := by
  intro b
  have hexp_b : 2 ^ (m - i - 1) * 2 ^ i = 2 ^ (m - 1) := by
    rw [← pow_add]; congr 1; omega
  have hb2_pow : (b ^ 2) ^ (2 ^ (i - 1)) = -1 := by
    dsimp only [b]
    rw [← pow_mul, ← pow_mul]
    have h2 : 2 * 2 ^ (i - 1) = 2 ^ i := by
      conv_rhs => rw [← Nat.sub_add_cancel hi1, pow_succ']
    rw [h2, hexp_b, hinv.hc_ord]
  refine ⟨him, ⟨hi1, ?_, ?_, hb2_pow⟩⟩
  · rw [mul_pow, hinv.hr_sq]; ring
  · rw [mul_pow, hti_prev, hb2_pow]; ring

/-- **Existence of the order index**: if `t ≠ 1` satisfies the invariant, there is an
`i` with `1 ≤ i < m`, `t^(2^i) = 1` and `t^(2^(i-1)) = -1`. -/
theorem tonelli_shanks_index_exists (p : ℕ) [Fact (Nat.Prime p)] (a : ZMod p) {m : ℕ}
    {c t r : ZMod p} (hinv : TSInv p a m c t r) (ht : t ≠ 1) :
    ∃ i, 1 ≤ i ∧ i < m ∧ t ^ (2 ^ i) = 1 ∧ t ^ (2 ^ (i - 1)) = -1 := by
  let P : ℕ → Prop := fun e => t ^ (2 ^ e) = 1
  have hP : P (m - 1) := by simpa [P] using hinv.ht_ord
  have hne : ∃ e, P e := ⟨m - 1, hP⟩
  let e := Nat.find hne
  have he_pow : P e := Nat.find_spec hne
  have he_le : e ≤ m - 1 := Nat.find_min' hne hP
  have he_min : ∀ e' < e, ¬ P e' := by
    intro e' h' hc
    have hle : Nat.find hne ≤ e' := Nat.find_min' hne hc
    omega
  have he_pos : 1 ≤ e := by
    rcases Nat.eq_zero_or_pos e with h0 | hpos
    · exfalso
      have h1 : t ^ (2 ^ 0) = 1 := by simpa [P, h0] using he_pow
      have h2 : t = 1 := by simpa using h1
      exact ht h2
    · exact hpos
  have hprev_ne : t ^ (2 ^ (e - 1)) ≠ 1 := he_min (e - 1) (by omega)
  have h2 : 2 ^ (e - 1) * 2 = 2 ^ e := by
    calc 2 ^ (e - 1) * 2 = 2 ^ (e - 1 + 1) := by rw [pow_succ]
      _ = 2 ^ e := by rw [Nat.sub_add_cancel he_pos]
  have hsq : (t ^ (2 ^ (e - 1))) ^ 2 = 1 := by
    rw [← pow_mul, h2]
    exact he_pow
  have hprev : t ^ (2 ^ (e - 1)) = -1 := by
    have hfac : (t ^ (2 ^ (e - 1)) - 1) * (t ^ (2 ^ (e - 1)) + 1) = 0 := by
      linear_combination hsq
    rcases mul_eq_zero.mp hfac with h1 | h2
    · exact absurd (by linear_combination h1) hprev_ne
    · linear_combination h2
  exact ⟨e, he_pos, lt_of_le_of_lt he_le (Nat.sub_lt hinv.hm_pos (by decide)),
    he_pow, hprev⟩

/-- Termination soundness: at `t = 1`, the invariant gives `r^2 = a`. -/
theorem tonelli_shanks_done (p m : ℕ) (a c r : ZMod p) (hinv : TSInv p a m c 1 r) :
    r ^ 2 = a := by
  simpa using hinv.hr_sq

/-! ## 4. Legendre-symbol point counting -/

/-- Number of `y` with `y^2 = u`. -/
def yFiberCard (p : ℕ) [NeZero p] (u : ZMod p) : ℕ :=
  (Finset.univ.filter (fun y : ZMod p => y ^ 2 = u)).card

/-- Exact fiber cardinality `1 + legendreSym`. -/
theorem yFiberCard_eq_one_add_legendreSym (p : ℕ) [Fact (Nat.Prime p)] (hp2 : p ≠ 2)
    (u : ZMod p) : (yFiberCard p u : ℤ) = 1 + legendreSym p (ZMod.val u) := by
  have hp_prime : Nat.Prime p := Fact.out
  have h2_ne : (2 : ZMod p) ≠ 0 := by
    intro h0
    have hdvd : p ∣ 2 := (ZMod.natCast_eq_zero_iff 2 p).mp h0
    exact hp2 (le_antisymm (Nat.le_of_dvd (by norm_num) hdvd) hp_prime.two_le)
  unfold yFiberCard
  by_cases hu0 : u = 0
  · subst hu0
    have hfilt : Finset.univ.filter (fun y : ZMod p => y ^ 2 = 0) = {0} := by
      ext y; simp [sq_eq_zero_iff]
    rw [hfilt, Finset.card_singleton]
    simp [ZMod.val_zero]
  · by_cases hsq : IsSquare u
    · obtain ⟨y₀, hy₀⟩ := hsq
      have hy₀_sq : y₀ ^ 2 = u := by rw [sq, ← hy₀]
      have hy₀_ne : y₀ ≠ 0 := by
        intro h0; rw [h0, zero_pow (by norm_num)] at hy₀_sq; exact hu0 hy₀_sq.symm
      have hne_neg : y₀ ≠ -y₀ := (two_square_roots h2_ne u y₀ y₀ hy₀_sq hy₀_sq).2 hy₀_ne
      have hfilt : Finset.univ.filter (fun y : ZMod p => y ^ 2 = u) = {y₀, -y₀} := by
        ext y
        simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_insert,
          Finset.mem_singleton]
        constructor
        · intro hy; exact (two_square_roots h2_ne u y₀ y hy₀_sq hy).1
        · rintro (rfl | rfl)
          · exact hy₀_sq
          · rw [neg_sq, hy₀_sq]
      rw [hfilt, Finset.card_pair hne_neg]
      have hleg : legendreSym p (ZMod.val u) = 1 := by
        have hu_eq : ((ZMod.val u : ℤ) : ZMod p) = u := by simp [ZMod.natCast_zmod_val]
        have hu_cast : ((ZMod.val u : ℤ) : ZMod p) ≠ 0 := by rwa [hu_eq]
        rw [legendreSym.eq_one_iff p hu_cast, hu_eq]
        exact ⟨y₀, hy₀⟩
      rw [hleg]; norm_num
    · have hfilt : Finset.univ.filter (fun y : ZMod p => y ^ 2 = u) = ∅ := by
        ext y
        simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.notMem_empty, iff_false]
        intro hy
        exact hsq ⟨y, by rw [← hy, sq]⟩
      rw [hfilt, Finset.card_empty]
      have hleg : legendreSym p (ZMod.val u) = -1 := by
        rw [legendreSym.eq_neg_one_iff]
        simpa [ZMod.natCast_zmod_val] using hsq
      rw [hleg]; norm_num

/-- **Card-of-filter lemma**: the affine solutions of `y^2 = x^3 + a x + b` are the disjoint
union of the `y`-fibers, so their cardinality is the sum of the fiber cardinalities. -/
theorem affine_card_eq_sum_yFiberCard (p : ℕ) [Fact (Nat.Prime p)] (a b : ZMod p) :
    (Finset.univ.sigma (fun x : ZMod p =>
        Finset.univ.filter (fun y : ZMod p => y ^ 2 = x ^ 3 + a * x + b))).card
      = ∑ x : ZMod p, yFiberCard p (x ^ 3 + a * x + b) := by
  rw [Finset.card_sigma]
  simp [yFiberCard]

/-- **Exact Legendre-symbol point count** of a short Weierstrass curve including infinity. -/
theorem ec_point_count_legendre (p : ℕ) [Fact (Nat.Prime p)] (hp2 : p ≠ 2) (a b : ZMod p) :
    (1 : ℤ) + (Finset.univ.sigma (fun x : ZMod p =>
        Finset.univ.filter (fun y : ZMod p => y ^ 2 = x ^ 3 + a * x + b))).card
      = (p : ℤ) + 1 + ∑ x : ZMod p, legendreSym p (ZMod.val (x ^ 3 + a * x + b)) := by
  rw [affine_card_eq_sum_yFiberCard]
  push_cast
  have hterm : ∀ x : ZMod p, (yFiberCard p (x ^ 3 + a * x + b) : ℤ) =
      1 + legendreSym p (ZMod.val (x ^ 3 + a * x + b)) :=
    fun x => yFiberCard_eq_one_add_legendreSym p hp2 _
  simp_rw [hterm, Finset.sum_add_distrib, Finset.sum_const, Finset.card_univ, ZMod.card,
    nsmul_eq_mul, mul_one]
  ring

/-- **Quadratic-twist complementarity** `#E + #E_d = 2p + 2` for a non-residue `d`. -/
theorem quadratic_twist_sum_from_legendre (p : ℕ) [Fact (Nat.Prime p)] (hp2 : p ≠ 2)
    (a b d : ZMod p) (hd : legendreSym p (ZMod.val d) = -1) :
    ((1 : ℤ) + ∑ x : ZMod p, (yFiberCard p (x ^ 3 + a * x + b) : ℤ)) +
    ((1 : ℤ) + ∑ x : ZMod p, (yFiberCard p (d * (x ^ 3 + a * x + b)) : ℤ)) =
      2 * (p : ℤ) + 2 := by
  have hcancel : ∀ x : ZMod p,
      (yFiberCard p (x ^ 3 + a * x + b) : ℤ) +
      (yFiberCard p (d * (x ^ 3 + a * x + b)) : ℤ) = 2 := by
    intro x
    rw [yFiberCard_eq_one_add_legendreSym p hp2, yFiberCard_eq_one_add_legendreSym p hp2]
    set u := x ^ 3 + a * x + b
    have hmul : legendreSym p (ZMod.val (d * u)) =
        legendreSym p (ZMod.val d) * legendreSym p (ZMod.val u) := by
      have hcast : ((ZMod.val (d * u) : ℤ) : ZMod p) =
          (((ZMod.val d : ℤ) : ZMod p) * ((ZMod.val u : ℤ) : ZMod p)) := by
        simp [ZMod.natCast_zmod_val]
      change quadraticChar (ZMod p) ((ZMod.val (d * u) : ℤ) : ZMod p) =
        quadraticChar (ZMod p) ((ZMod.val d : ℤ) : ZMod p) *
        quadraticChar (ZMod p) ((ZMod.val u : ℤ) : ZMod p)
      rw [hcast, map_mul]
    rw [hmul, hd]; ring
  have hsum : (∑ x : ZMod p, (yFiberCard p (x ^ 3 + a * x + b) : ℤ)) +
      (∑ x : ZMod p, (yFiberCard p (d * (x ^ 3 + a * x + b)) : ℤ)) = 2 * (p : ℤ) := by
    rw [← Finset.sum_add_distrib]
    simp_rw [hcancel, Finset.sum_const, Finset.card_univ, ZMod.card, nsmul_eq_mul]
    ring
  linarith

end FiniteFieldSqrt
