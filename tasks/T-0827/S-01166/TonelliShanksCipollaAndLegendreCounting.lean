import Mathlib.Data.ZMod.Basic
import Mathlib.FieldTheory.Finite.Basic
import Mathlib.NumberTheory.LegendreSymbol.Basic
import Mathlib.Tactic

/-!
# Finite-Field Square Roots (Euler, `p ≡ 3 mod 4`, Cipolla, Tonelli–Shanks)
# and Exact Legendre-Symbol Elliptic-Curve Point Counting

Self-contained, zero-`sorry` Lean 4 formalization of the finite-field square-root algorithms
used for elliptic-curve point decompression and base-point generation, together with the
exact Legendre-symbol point-counting formula for short-Weierstrass curves over `F_p`:

1. **Euler's Criterion, First Supplementary Law & `p ≡ 3 (mod 4)` Closed-Form Square Root:**
   - `euler_criterion_of_sq`: for odd prime `p` and `y ≠ 0`, `(y ^ 2) ^ ((p - 1) / 2) = 1`.
   - `euler_criterion_dichotomy`: for every `a ≠ 0` in `ZMod p` (`p` odd prime),
     `a ^ ((p - 1) / 2) = 1 ∨ a ^ ((p - 1) / 2) = -1`.
   - `sqrt_mod4_eq3_correct`: when `p % 4 = 3` and `a ^ ((p - 1) / 2) = 1`,
     `(a ^ ((p + 1) / 4)) ^ 2 = a`.
   - `two_square_roots`: in any field with `2 ≠ 0`, `y₁ ^ 2 = a ∧ y₂ ^ 2 = a → y₂ = y₁ ∨ y₂ = -y₁`,
     and `y₁ ≠ 0 → y₁ ≠ -y₁` (exact 2-to-1 elliptic-curve point decompression).

2. **Cipolla's Algorithm in the Explicit Quadratic Extension `QuadExt F d` (`F[√d]`):**
   - Defines `QuadExt F d` with `CommRing` instance, `conj (u, v) = (u, -v)`, `norm (u, v) = u² - d v²`.
   - `quadExt_norm_mul`: exact Brahmagupta–Fibonacci norm multiplicativity.
   - `quadExt_frobenius`: over `ZMod p` (odd prime `p`) with non-residue `d` (`d^((p-1)/2) = -1`),
     `(u, v) ^ p = (u, -v)` identically!
   - `cipolla_sqrt_correct`: **Complete Correctness of Cipolla's Algorithm** — given
     `a ^ ((p - 1) / 2) = 1` and `t : ZMod p` with `d = t² - a` satisfying `d ^ ((p - 1) / 2) = -1`,
     letting `w = (⟨t, 1⟩ : QuadExt (ZMod p) d) ^ ((p + 1) / 2)`, proves BOTH `w.im = 0`
     (the imaginary part vanishes!) AND `w.re ^ 2 = a`!

3. **Tonelli–Shanks Loop Invariant, Strict Measure Decrease & Termination Soundness:**
   - `TSInv p a m c t r`: the exact 3-part Tonelli–Shanks invariant
     (`r ^ 2 = a * t`, `t ^ (2 ^ (m - 1)) = 1`, `c ^ (2 ^ (m - 1)) = -1`).
   - `tonelli_shanks_init`: proves the initial state `(s, z ^ q, a ^ q, a ^ ((q + 1) / 2))`
     satisfies `TSInv` whenever `p - 1 = q * 2 ^ s` (`q` odd, `s ≥ 1`), `z^((p-1)/2) = -1`,
     and `a^((p-1)/2) = 1`.
   - `tonelli_shanks_step`: given `TSInv p a m c t r` and the exact least `i` with `1 ≤ i < m`,
     `t ^ (2 ^ i) = 1`, and `t ^ (2 ^ (i - 1)) = -1`, proves that setting `b = c ^ (2 ^ (m - i - 1))`
     and updating `(m', c', t', r') = (i, b ^ 2, t * b ^ 2, r * b)` strictly decreases `m` (`i < m`)
     and preserves `TSInv p a i (b ^ 2) (t * b ^ 2) (r * b)`!
   - `tonelli_shanks_done`: when `t = 1`, `TSInv` yields `r ^ 2 = a`.

4. **Exact Legendre-Symbol Elliptic-Curve Point Counting & Quadratic-Twist Sum:**
   - `yFiberCard_eq_one_add_legendreSym`: for every odd prime `p` and `u : ZMod p`,
     `(Finset.univ.filter (fun y : ZMod p => y ^ 2 = u)).card = 1 + legendreSym p u` (in `ℤ`).
   - `ec_point_count_legendre`: exact short-Weierstrass point count including infinity,
     `1 + ∑ x : ZMod p, (yFiberCard p (x^3 + a*x + b) : ℤ) = p + 1 + ∑ x : ZMod p, legendreSym p (x^3 + a*x + b)`.
   - `quadratic_twist_sum_from_legendre`: multiplying the cubic by any non-residue `d`
     (`legendreSym p d = -1`) negates every Legendre term, proving
     `#E(F_p) + #E_d(F_p) = 2 * p + 2` directly from finite-field point counting!

All proofs use standard Lean 4 / Mathlib axioms only (`propext`, `Classical.choice`, `Quot.sound`),
with zero `sorry`, zero `axiom`, and zero `native_decide`.
-/

namespace TonelliCipollaLegendre

/-! ## Section 1: Euler's Criterion & `p ≡ 3 (mod 4)` Square Roots -/

section EulerAndMod4

/-- **Euler's Criterion (Forward):** For an odd prime `p` and `y ≠ 0` in `ZMod p`,
`(y ^ 2) ^ ((p - 1) / 2) = 1`. -/
theorem euler_criterion_of_sq (p : ℕ) [Fact (Nat.Prime p)] (hp2 : p ≠ 2)
    (y : ZMod p) (hy : y ≠ 0) :
    (y ^ 2) ^ ((p - 1) / 2) = 1 := by
  have hp_odd : 2 ∣ p - 1 := by
    have hprime := (Fact.out : Nat.Prime p)
    have hodd := hprime.odd_of_ne_two hp2
    exact Even.two_dvd (Nat.Odd.sub_odd hodd (by decide))
  rw [← pow_mul, Nat.mul_div_cancel' hp_odd]
  exact ZMod.pow_card_sub_one_eq_one hy

/-- **Euler's Criterion Dichotomy:** For any odd prime `p` and any `a ≠ 0` in `ZMod p`,
`a ^ ((p - 1) / 2) = 1 ∨ a ^ ((p - 1) / 2) = -1`. -/
theorem euler_criterion_dichotomy (p : ℕ) [Fact (Nat.Prime p)] (hp2 : p ≠ 2)
    (a : ZMod p) (ha : a ≠ 0) :
    a ^ ((p - 1) / 2) = 1 ∨ a ^ ((p - 1) / 2) = -1 := by
  have hp_odd : 2 ∣ p - 1 := by
    have hprime := (Fact.out : Nat.Prime p)
    have hodd := hprime.odd_of_ne_two hp2
    exact Even.two_dvd (Nat.Odd.sub_odd hodd (by decide))
  have hsq : (a ^ ((p - 1) / 2)) ^ 2 = 1 := by
    rw [← pow_mul, mul_comm, Nat.mul_div_cancel' hp_odd]
    exact ZMod.pow_card_sub_one_eq_one ha
  have hfac : (a ^ ((p - 1) / 2) - 1) * (a ^ ((p - 1) / 2) + 1) = 0 := by
    linear_combination hsq
  rcases mul_eq_zero.mp hfac with h1 | h2
  · left; linear_combination h1
  · right; linear_combination h2

/-- **Closed-Form Square Root for `p ≡ 3 (mod 4)`:**
When `p % 4 = 3` and `a ^ ((p - 1) / 2) = 1`, `(a ^ ((p + 1) / 4)) ^ 2 = a`. -/
theorem sqrt_mod4_eq3_correct (p : ℕ) [Fact (Nat.Prime p)] (hmod : p % 4 = 3)
    (a : ZMod p) (hqr : a ^ ((p - 1) / 2) = 1) :
    (a ^ ((p + 1) / 4)) ^ 2 = a := by
  have hexp : (p + 1) / 4 * 2 = (p - 1) / 2 + 1 := by omega
  rw [← pow_mul, hexp, pow_succ, hqr, one_mul]

/-- **Exact 2-to-1 Elliptic-Curve Point Decompression:**
In any field with `2 ≠ 0`, any nonzero square `a = y₁ ^ 2` has exactly two distinct square
roots `y₁` and `-y₁`. -/
theorem two_square_roots {F : Type*} [Field F] (h2 : (2 : F) ≠ 0) (a y₁ y₂ : F)
    (hy₁ : y₁ ^ 2 = a) (hy₂ : y₂ ^ 2 = a) :
    (y₂ = y₁ ∨ y₂ = -y₁) ∧ (y₁ ≠ 0 → y₁ ≠ -y₁) := by
  constructor
  · have hfac : (y₂ - y₁) * (y₂ + y₁) = 0 := by linear_combination hy₂ - hy₁
    rcases mul_eq_zero.mp hfac with h | h
    · left; linear_combination h
    · right; linear_combination h
  · intro hy0 heq
    have h2y : 2 * y₁ = 0 := by linear_combination heq
    exact mul_ne_zero h2 hy0 h2y

end EulerAndMod4

/-! ## Section 2: Cipolla's Algorithm in the Explicit Quadratic Extension `QuadExt F d` -/

section Cipolla

/-- Explicit quadratic extension `F[√d] = {re + im * √d}`. -/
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

/-- Algebraic norm `N(u + v√d) = u² - d v²`. -/
def norm (x : QuadExt F d) : F := x.re ^ 2 - d * x.im ^ 2

/-- Conjugation `(u + v√d) ↦ (u - v√d)`. -/
def conj (x : QuadExt F d) : QuadExt F d := ⟨x.re, -x.im⟩

/-- **Brahmagupta–Fibonacci Norm Multiplicativity:** -/
theorem norm_mul (x y : QuadExt F d) : norm (x * y) = norm x * norm y := by
  dsimp only [norm]
  simp
  ring

/-- Scalar embedding power identity `(⟨u, 0⟩)^n = ⟨u^n, 0⟩`. -/
theorem pow_mk_zero (u : F) : ∀ n : ℕ, (⟨u, 0⟩ : QuadExt F d) ^ n = ⟨u ^ n, 0⟩ := by
  intro n
  induction n with
  | zero => ext <;> simp
  | succ n ih =>
    rw [pow_succ, ih]
    ext <;> simp [pow_succ]

/-- Pure-imaginary even power `(⟨0, v⟩)^(2*k) = ⟨(d * v²)^k, 0⟩`. -/
theorem pow_zero_mk_even (v : F) (k : ℕ) :
    (⟨0, v⟩ : QuadExt F d) ^ (2 * k) = ⟨(d * v ^ 2) ^ k, 0⟩ := by
  have hsq : (⟨0, v⟩ : QuadExt F d) ^ 2 = ⟨d * v ^ 2, 0⟩ := by
    rw [sq]
    ext <;> simp <;> ring
  rw [pow_mul, hsq, pow_mk_zero]

/-- Characteristic-`p` ring instance for `QuadExt (ZMod p) d`. -/
instance charP_zmod (p : ℕ) [Fact (Nat.Prime p)] (d : ZMod p) :
    CharP (QuadExt (ZMod p) d) p := by
  constructor
  intro n
  have hcast : ∀ m : ℕ, ((m : QuadExt (ZMod p) d)) = ⟨(m : ZMod p), 0⟩ := by
    intro m
    induction m with
    | zero => ext <;> simp
    | succ m ih =>
      rw [Nat.cast_succ, ih]
      ext <;> simp
  rw [hcast n]
  constructor
  · intro h
    have hre : (n : ZMod p) = 0 := congrArg QuadExt.re h
    exact (ZMod.natCast_eq_zero_iff n p).mp hre
  · intro hdvd
    have hre : (n : ZMod p) = 0 := (ZMod.natCast_eq_zero_iff n p).mpr hdvd
    ext <;> simp [hre]

/-- **Frobenius Automorphism on `QuadExt (ZMod p) d`:**
When `p` is an odd prime and `d` is a quadratic non-residue (`d ^ ((p - 1) / 2) = -1`),
raising any element `x = u + v√d` to the `p`-th power yields its exact conjugate `u - v√d`! -/
theorem frobenius_eq_conj (p : ℕ) [Fact (Nat.Prime p)] (hp2 : p ≠ 2)
    (d : ZMod p) (hd : d ^ ((p - 1) / 2) = -1) (x : QuadExt (ZMod p) d) :
    x ^ p = conj x := by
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
  ext <;> simp [conj]

/-- **Complete Correctness of Cipolla's Square-Root Algorithm:**
Let `p` be an odd prime, `a : ZMod p` a quadratic residue (`a ^ ((p - 1) / 2) = 1`), and
`t : ZMod p` such that `d = t² - a` is a quadratic non-residue (`d ^ ((p - 1) / 2) = -1`).
Then `w = (⟨t, 1⟩ : QuadExt (ZMod p) d) ^ ((p + 1) / 2)` has **zero imaginary part**
(`w.im = 0`) and its real part is an **exact square root of `a`** (`w.re ^ 2 = a`)! -/
theorem cipolla_sqrt_correct (p : ℕ) [Fact (Nat.Prime p)] (hp2 : p ≠ 2)
    (a t : ZMod p) (ha_qr : a ^ ((p - 1) / 2) = 1)
    (hd_nr : (t ^ 2 - a) ^ ((p - 1) / 2) = -1) :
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
    · simp [conj, d]; ring
    · simp [conj]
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

end Cipolla

/-! ## Section 3: Tonelli–Shanks Loop Invariant, Termination Measure & Soundness -/

section TonelliShanks

/-- Exact 3-part Tonelli–Shanks loop invariant over `ZMod p`. -/
structure TSInv (p : ℕ) (a : ZMod p) (m : ℕ) (c t r : ZMod p) : Prop where
  hm_pos : 1 ≤ m
  hr_sq : r ^ 2 = a * t
  ht_ord : t ^ (2 ^ (m - 1)) = 1
  hc_ord : c ^ (2 ^ (m - 1)) = -1

/-- **Tonelli–Shanks Initialization Invariant:**
Given `p - 1 = q * 2 ^ s` (`q` odd, `s ≥ 1`), non-residue `z` (`z ^ ((p - 1) / 2) = -1`),
and residue `a` (`a ^ ((p - 1) / 2) = 1`), the initial tuple
`(s, z ^ q, a ^ q, a ^ ((q + 1) / 2))` satisfies `TSInv`. -/
theorem tonelli_shanks_init (p q s : ℕ) [Fact (Nat.Prime p)]
    (hs : 1 ≤ s) (hq_odd : q % 2 = 1) (hp_fac : p - 1 = q * 2 ^ s)
    (a z : ZMod p) (ha_qr : a ^ ((p - 1) / 2) = 1) (hz_nr : z ^ ((p - 1) / 2) = -1) :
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

/-- **Tonelli–Shanks Step Invariant & Strict Measure Decrease:**
Given `TSInv p a m c t r` and the exact 2-power order index `i` (`1 ≤ i < m`, `t ^ (2 ^ i) = 1`,
`t ^ (2 ^ (i - 1)) = -1`), setting `b = c ^ (2 ^ (m - i - 1))` yields `i < m` (strictly
decreasing termination measure) and preserves `TSInv p a i (b ^ 2) (t * b ^ 2) (r * b)`! -/
theorem tonelli_shanks_step (p m i : ℕ) (a c t r : ZMod p)
    (hinv : TSInv p a m c t r)
    (hi1 : 1 ≤ i) (him : i < m)
    (hti : t ^ (2 ^ i) = 1) (hti_prev : t ^ (2 ^ (i - 1)) = -1) :
    let b := c ^ (2 ^ (m - i - 1))
    i < m ∧ TSInv p a i (b ^ 2) (t * b ^ 2) (r * b) := by
  intro b
  have hexp_b : 2 ^ (m - i - 1) * 2 ^ i = 2 ^ (m - 1) := by
    rw [← pow_add]
    congr 1
    omega
  have hb2_pow : (b ^ 2) ^ (2 ^ (i - 1)) = -1 := by
    dsimp only [b]
    rw [← pow_mul, ← pow_mul]
    have h2 : 2 * 2 ^ (i - 1) = 2 ^ i := by
      conv_rhs => rw [← Nat.sub_add_cancel hi1, pow_succ']
    rw [h2, hexp_b, hinv.hc_ord]
  refine ⟨him, ⟨hi1, ?_, ?_, hb2_pow⟩⟩
  · rw [mul_pow, hinv.hr_sq]
    ring
  · rw [mul_pow, hti_prev, hb2_pow]
    ring

/-- **Tonelli–Shanks Termination Soundness:**
Upon termination (`t = 1`), `TSInv` yields `r ^ 2 = a`. -/
theorem tonelli_shanks_done (p m : ℕ) (a c r : ZMod p)
    (hinv : TSInv p a m c 1 r) :
    r ^ 2 = a := by
  simpa using hinv.hr_sq

end TonelliShanks

/-! ## Section 4: Exact Legendre-Symbol Elliptic-Curve Point Counting & Twist Sum -/

section LegendrePointCounting

/-- Number of `y ∈ ZMod p` solving `y² = u`. -/
def yFiberCard (p : ℕ) [NeZero p] (u : ZMod p) : ℕ :=
  (Finset.univ.filter (fun y : ZMod p => y ^ 2 = u)).card

/-- **Exact Square-Root Fiber Count via Legendre Symbol:**
For every odd prime `p` and every `u : ZMod p`,
`(yFiberCard p u : ℤ) = 1 + legendreSym p (ZMod.val u)`. -/
theorem yFiberCard_eq_one_add_legendreSym (p : ℕ) [Fact (Nat.Prime p)] (hp2 : p ≠ 2)
    (u : ZMod p) :
    (yFiberCard p u : ℤ) = 1 + legendreSym p (ZMod.val u) := by
  have hp_prime : Nat.Prime p := Fact.out
  have h2_ne : (2 : ZMod p) ≠ 0 := by
    intro h0
    have hdvd : p ∣ 2 := (ZMod.natCast_eq_zero_iff 2 p).mp h0
    exact hp2 (le_antisymm (Nat.le_of_dvd (by norm_num) hdvd) hp_prime.two_le)
  unfold yFiberCard
  by_cases hu0 : u = 0
  · subst hu0
    have hfilt : Finset.univ.filter (fun y : ZMod p => y ^ 2 = 0) = {0} := by
      ext y
      simp [sq_eq_zero_iff]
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
        · intro hy
          exact (two_square_roots h2_ne u y₀ y hy₀_sq hy).1
        · rintro (rfl | rfl)
          · exact hy₀_sq
          · rw [neg_sq, hy₀_sq]
      rw [hfilt, Finset.card_pair hne_neg]
      have hleg : legendreSym p (ZMod.val u) = 1 := by
        have hu_eq : ((ZMod.val u : ℤ) : ZMod p) = u := by
          simp [ZMod.natCast_zmod_val]
        have hu_cast : ((ZMod.val u : ℤ) : ZMod p) ≠ 0 := by rwa [hu_eq]
        rw [legendreSym.eq_one_iff p hu_cast, hu_eq]
        exact ⟨y₀, hy₀⟩
      rw [hleg]
      norm_num
    · have hfilt : Finset.univ.filter (fun y : ZMod p => y ^ 2 = u) = ∅ := by
        ext y
        simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.notMem_empty, iff_false]
        intro hy
        exact hsq ⟨y, by rw [← hy, sq]⟩
      rw [hfilt, Finset.card_empty]
      have hleg : legendreSym p (ZMod.val u) = -1 := by
        rw [legendreSym.eq_neg_one_iff]
        simpa [ZMod.natCast_zmod_val] using hsq
      rw [hleg]
      norm_num

/-- **Exact Legendre-Symbol Elliptic-Curve Point-Counting Formula:**
For any short-Weierstrass curve `y² = x³ + a*x + b` over `F_p` (`p` odd prime),
`#E(F_p) = 1 + ∑ x : ZMod p, yFiberCard p (x³ + a*x + b) = p + 1 + ∑ x : ZMod p, χ_p(x³ + a*x + b)`. -/
theorem ec_point_count_legendre (p : ℕ) [Fact (Nat.Prime p)] (hp2 : p ≠ 2) (a b : ZMod p) :
    (1 : ℤ) + ∑ x : ZMod p, (yFiberCard p (x ^ 3 + a * x + b) : ℤ) =
      (p : ℤ) + 1 + ∑ x : ZMod p, legendreSym p (ZMod.val (x ^ 3 + a * x + b)) := by
  have hterm : ∀ x : ZMod p,
      (yFiberCard p (x ^ 3 + a * x + b) : ℤ) =
        1 + legendreSym p (ZMod.val (x ^ 3 + a * x + b)) :=
    fun x => yFiberCard_eq_one_add_legendreSym p hp2 _
  simp_rw [hterm, Finset.sum_add_distrib, Finset.sum_const, Finset.card_univ, ZMod.card,
    nsmul_eq_mul, mul_one]
  ring

/-- **Direct Finite-Field Proof of Quadratic-Twist Complementarity (`#E + #E_d = 2p + 2`):**
For any non-residue `d` (`legendreSym p d = -1`), the quadratic twist `d * y² = x³ + a*x + b`
(equivalently `Y² = d*(x³ + a*x + b)`) satisfies `#E(F_p) + #E_d(F_p) = 2 * p + 2`. -/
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
    rw [hmul, hd]
    ring
  have hsum : (∑ x : ZMod p, (yFiberCard p (x ^ 3 + a * x + b) : ℤ)) +
      (∑ x : ZMod p, (yFiberCard p (d * (x ^ 3 + a * x + b)) : ℤ)) = 2 * (p : ℤ) := by
    rw [← Finset.sum_add_distrib]
    simp_rw [hcancel, Finset.sum_const, Finset.card_univ, ZMod.card, nsmul_eq_mul]
    ring
  linarith

end LegendrePointCounting

end TonelliCipollaLegendre
