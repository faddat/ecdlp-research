import Mathlib.Data.ZMod.Basic
import Mathlib.NumberTheory.LegendreSymbol.QuadraticChar.Basic
import Mathlib.GroupTheory.OrderOfElement
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Nat.GCD.Basic
import Mathlib.Tactic

/-!
# R23.2 (T-1161): Exact Period Formula, Legendre-Symbol Symmetries, Palindrome Zero-Bias, and CRT Valuation Erasure

This standalone Lean 4 file formalizes the exact algebraic theorems underlying the R23.2
small-prime Elliptic Divisibility Sequence (EDS) invariant census:

1. **Exact Global Period Formula (`QuasiPeriodicEDS`):**
   For any quasi-periodic EDS `W : ℕ → K` over a field `K` with rank of apparition `r ≥ 5`
   satisfying `W (n + r) = c * α ^ n * W n`, `c ^ 2 = α ^ r`, and `W n = 0 ↔ r ∣ n`
   (all proved from Ward's recurrence in T-1160), every global period `T` is a multiple `q * r`
   with `α ^ q = 1` and `c ^ q * α ^ (r * C(q, 2)) = 1`. When `α` has finite multiplicative
   order `d = orderOf α > 0`, the **exact minimal positive period** is:
   `T_full = if Even d ∨ c ^ d = 1 then r * d else 2 * r * d`.

2. **Quadratic-Residue & Legendre-Symbol (`quadraticChar`) Symmetry Theorems:**
   - For any odd `r`, `c ^ 2 = α ^ r` with `α ≠ 0` forces `IsSquare α` over ANY field `K`,
     hence `quadraticChar F α = 1` over every finite field `F` (including `𝔽_p = ZMod p`).
   - Consequently, `χ(W_{n+r}) = χ(c) * χ(W_n)` independently of `n`.
   - From mirror symmetry `W_{r-k} = -c * (α⁻¹)^k * W_k` (`1 ≤ k < r`), we prove:
     * `χ(W_{r-k}) = χ(-c) * χ(W_k)` (exact palindrome or anti-palindrome),
     * `χ(W_{r-1-k} * W_{r-k}) = χ(W_k * W_{k+1})` (always an exact even palindrome),
     * when `χ(-c) = -1`, `∑_{k=1}^{r-1} χ(W_k) = 0` (exact 50/50 balance),
     * `χ(a / b^2) = χ(a)` for `b ≠ 0`, so `χ(x_P - x([n]P)) = χ(W_{n-1} W_{n+1})`.

3. **Exact Zero Parity & MSB Bias for Palindrome Observables:**
   - For any odd `r` and any observable `f : ℕ → ℤ` satisfying `f (r - k) = f k` on `1 ≤ k < r`
     (such as ANY function of `x([n]P)`, or `L1` whenever `χ(-c) = +1`), the sum of `f` over
     even scalars equals its sum over odd scalars, and its sum over the lower half `1 ≤ k < (r+1)/2`
     equals its sum over the upper half `(r+1)/2 ≤ k < r` (exact 0 mutual information with parity & MSB).

4. **Characteristic-0 Lift Valuation Erasure (Bézout / CRT):**
   For any coprime `p ≥ 1`, `ℓ ≥ 2`, any target residue `w ∈ ZMod p`, and any prescribed
   `ℓ`-adic valuation `k ∈ ℕ`, there exists an integer lift `z ∈ ℤ` with `(z : ZMod p) = w`
   and exact `ℓ`-adic valuation `v_ℓ(z) = k`.
-/

namespace R23_Census

/-! ## Section 1: Exact Global Period of a Quasi-Periodic EDS -/

/-- Quasi-periodic EDS over an arbitrary field `K` (output of T-1160 Ward's theorem). -/
structure QuasiPeriodicEDS (K : Type*) [Field K] (r : ℕ) where
  W : ℕ → K
  c : K
  α : K
  hr : 5 ≤ r
  hW0 : W 0 = 0
  hW1 : W 1 = 1
  hW2 : W 2 ≠ 0
  hα : α ≠ 0
  hc : c ≠ 0
  hc_sq : c ^ 2 = α ^ r
  hqp : ∀ n, W (n + r) = c * α ^ n * W n
  hzero : ∀ n, W n = 0 ↔ r ∣ n

namespace QuasiPeriodicEDS

open scoped Classical

variable {K : Type*} [Field K] {r : ℕ}

/-- A natural number `T` is a global period of `E.W`. -/
def IsPeriod (E : QuasiPeriodicEDS K r) (T : ℕ) : Prop :=
  ∀ n, E.W (n + T) = E.W n

/-- Triangular number step identity `(q + 1) * q / 2 = q * (q - 1) / 2 + q`. -/
theorem tri_step (q : ℕ) : (q + 1) * q / 2 = q * (q - 1) / 2 + q := by
  cases q with
  | zero => simp
  | succ m =>
    have h1 : (m + 1 + 1) * (m + 1) = (m + 1) * m + 2 * (m + 1) := by ring
    rw [h1, Nat.add_mul_div_left _ _ (by norm_num : 0 < 2)]
    simp

/-- Multi-period quasi-periodicity: `W(n + q*r) = c^q * α^(q*n + r * C(q, 2)) * W(n)`. -/
theorem shift_mul (E : QuasiPeriodicEDS K r) (q : ℕ) :
    ∀ n, E.W (n + q * r) = E.c ^ q * E.α ^ (q * n + r * (q * (q - 1) / 2)) * E.W n := by
  induction q with
  | zero =>
    intro n
    simp
  | succ m ih =>
    intro n
    have hidx : n + (m + 1) * r = (n + m * r) + r := by ring
    rw [hidx, E.hqp, ih n]
    have htri : (m + 1) * m / 2 = m * (m - 1) / 2 + m := tri_step m
    have hexp : (m + 1) * n + r * ((m + 1) * m / 2) =
        (n + m * r) + (m * n + r * (m * (m - 1) / 2)) := by
      rw [htri]
      ring
    simp only [Nat.add_sub_cancel]
    rw [hexp, pow_add, pow_succ]
    ring

/-- Every global period of `E.W` is divisible by the rank of apparition `r`. -/
theorem dvd_of_isPeriod (E : QuasiPeriodicEDS K r) {T : ℕ} (hT : E.IsPeriod T) : r ∣ T := by
  have h0 : E.W T = 0 := by
    have := hT 0
    simpa [E.hW0] using this
  exact (E.hzero T).mp h0

/-- Exact algebraic characterization of when `q * r` is a global period. -/
theorem period_mul_iff (E : QuasiPeriodicEDS K r) (q : ℕ) :
    E.IsPeriod (q * r) ↔
      E.α ^ q = 1 ∧ E.c ^ q * E.α ^ (r * (q * (q - 1) / 2)) = 1 := by
  constructor
  · intro hP
    have h1 := hP 1
    rw [E.shift_mul q 1, E.hW1, mul_one] at h1
    have h2 := hP 2
    rw [E.shift_mul q 2] at h2
    have h2' : E.c ^ q * E.α ^ (q * 2 + r * (q * (q - 1) / 2)) = 1 := by
      apply mul_right_cancel₀ E.hW2
      rw [one_mul]
      exact h2
    have hsplit1 : q * 1 + r * (q * (q - 1) / 2) = q + r * (q * (q - 1) / 2) := by ring
    have hsplit2 : q * 2 + r * (q * (q - 1) / 2) = q + (q + r * (q * (q - 1) / 2)) := by ring
    rw [hsplit1] at h1
    rw [hsplit2, pow_add] at h2'
    have hαq : E.α ^ q = 1 := by
      have hfac : E.α ^ q * (E.c ^ q * E.α ^ (q + r * (q * (q - 1) / 2))) = 1 := by
        calc
          E.α ^ q * (E.c ^ q * E.α ^ (q + r * (q * (q - 1) / 2)))
              = E.c ^ q * (E.α ^ q * E.α ^ (q + r * (q * (q - 1) / 2))) := by ring
          _ = 1 := h2'
      rw [h1, mul_one] at hfac
      exact hfac
    have hcf : E.c ^ q * E.α ^ (r * (q * (q - 1) / 2)) = 1 := by
      rw [pow_add, hαq, one_mul] at h1
      exact h1
    exact ⟨hαq, hcf⟩
  · rintro ⟨hαq, hcf⟩ n
    rw [E.shift_mul q n, pow_add, pow_mul, hαq, one_pow, one_mul, hcf, one_mul]

/-- When `q` is even and `α ^ q = 1`, the `c^q * α^(r * C(q, 2))` factor equals `1` automatically. -/
theorem even_period_factor_auto (E : QuasiPeriodicEDS K r) {q : ℕ}
    (hαq : E.α ^ q = 1) (heven : Even q) :
    E.c ^ q * E.α ^ (r * (q * (q - 1) / 2)) = 1 := by
  rcases heven with ⟨m, rfl⟩
  cases m with
  | zero => simp
  | succ k =>
    have hq_eq : k + 1 + (k + 1) = 2 * (k + 1) := by ring
    have htri : (2 * (k + 1)) * (2 * (k + 1) - 1) / 2 = (k + 1) * (2 * k + 1) := by
      have hsub : 2 * (k + 1) - 1 = 2 * k + 1 := by omega
      rw [hsub]
      have hmul : 2 * (k + 1) * (2 * k + 1) = 2 * ((k + 1) * (2 * k + 1)) := by ring
      rw [hmul, Nat.mul_div_cancel_left _ (by norm_num : 0 < 2)]
    rw [hq_eq] at hαq ⊢
    rw [htri]
    calc
      E.c ^ (2 * (k + 1)) * E.α ^ (r * ((k + 1) * (2 * k + 1)))
          = (E.c ^ 2) ^ (k + 1) * E.α ^ (r * ((k + 1) * (2 * k + 1))) := by rw [pow_mul]
      _ = (E.α ^ r) ^ (k + 1) * E.α ^ (r * ((k + 1) * (2 * k + 1))) := by rw [E.hc_sq]
      _ = E.α ^ (r * (k + 1)) * E.α ^ (r * ((k + 1) * (2 * k + 1))) := by rw [← pow_mul]
      _ = E.α ^ (r * (k + 1) + r * ((k + 1) * (2 * k + 1))) := by rw [← pow_add]
      _ = E.α ^ ((2 * (k + 1)) * (r * (k + 1))) := by
          congr 1
          ring
      _ = (E.α ^ (2 * (k + 1))) ^ (r * (k + 1)) := by rw [pow_mul]
      _ = 1 ^ (r * (k + 1)) := by rw [hαq]
      _ = 1 := one_pow _

/-- When `q` is odd and `α ^ q = 1`, `α ^ (r * C(q, 2)) = 1`, so the factor simplifies to `c ^ q`. -/
theorem odd_period_factor_eq (E : QuasiPeriodicEDS K r) {q : ℕ}
    (hαq : E.α ^ q = 1) (hodd : Odd q) :
    E.c ^ q * E.α ^ (r * (q * (q - 1) / 2)) = E.c ^ q := by
  rcases hodd with ⟨m, rfl⟩
  have htri : (2 * m + 1) * (2 * m + 1 - 1) / 2 = (2 * m + 1) * m := by
    have hsub : 2 * m + 1 - 1 = 2 * m := by omega
    rw [hsub]
    have hmul : (2 * m + 1) * (2 * m) = 2 * ((2 * m + 1) * m) := by ring
    rw [hmul, Nat.mul_div_cancel_left _ (by norm_num : 0 < 2)]
  rw [htri]
  have hα_part : E.α ^ (r * ((2 * m + 1) * m)) = 1 := by
    have hexp : r * ((2 * m + 1) * m) = (2 * m + 1) * (r * m) := by ring
    rw [hexp, pow_mul, hαq, one_pow]
  rw [hα_part, mul_one]

/-- Whenever `α ^ q = 1`, `(c ^ q) ^ 2 = 1`. -/
theorem pow_c_sq_eq_one (E : QuasiPeriodicEDS K r) {q : ℕ} (hαq : E.α ^ q = 1) :
    (E.c ^ q) ^ 2 = 1 := by
  calc
    (E.c ^ q) ^ 2 = (E.c ^ 2) ^ q := by rw [← pow_mul, mul_comm, pow_mul]
    _ = (E.α ^ r) ^ q := by rw [E.hc_sq]
    _ = (E.α ^ q) ^ r := by rw [← pow_mul, mul_comm, pow_mul]
    _ = 1 ^ r := by rw [hαq]
    _ = 1 := one_pow _

/-- Whenever `α ^ q = 1`, `c ^ q = 1` or `c ^ q = -1`. -/
theorem pow_c_eq_one_or_neg_one (E : QuasiPeriodicEDS K r) {q : ℕ} (hαq : E.α ^ q = 1) :
    E.c ^ q = 1 ∨ E.c ^ q = -1 :=
  sq_eq_one_iff.mp (E.pow_c_sq_eq_one hαq)

/-- Exact minimal positive period formula for `E.W` when `α` has finite multiplicative order. -/
noncomputable def exactPeriod (E : QuasiPeriodicEDS K r) : ℕ :=
  if Even (orderOf E.α) ∨ E.c ^ (orderOf E.α) = 1 then
    r * orderOf E.α
  else
    2 * r * orderOf E.α

/-- `exactPeriod` is strictly positive whenever `orderOf E.α > 0`. -/
theorem exactPeriod_pos (E : QuasiPeriodicEDS K r) (hd : 0 < orderOf E.α) :
    0 < E.exactPeriod := by
  have hrpos : 0 < r := by have := E.hr; omega
  unfold exactPeriod
  split_ifs
  · exact Nat.mul_pos hrpos hd
  · exact Nat.mul_pos (Nat.mul_pos (by norm_num) hrpos) hd

/-- `exactPeriod` is a global period of `E.W`. -/
theorem isPeriod_exactPeriod (E : QuasiPeriodicEDS K r) : E.IsPeriod E.exactPeriod := by
  set d := orderOf E.α with hd_def
  have hαd : E.α ^ d = 1 := pow_orderOf_eq_one E.α
  unfold exactPeriod
  rw [← hd_def]
  split_ifs with hcond
  · have hmul : r * d = d * r := Nat.mul_comm r d
    rw [hmul, E.period_mul_iff]
    refine ⟨hαd, ?_⟩
    rcases hcond with heven | hcd
    · exact E.even_period_factor_auto hαd heven
    · rcases Nat.even_or_odd d with hev | hodd
      · exact E.even_period_factor_auto hαd hev
      · rw [E.odd_period_factor_eq hαd hodd, hcd]
  · have hmul : 2 * r * d = (2 * d) * r := by ring
    rw [hmul, E.period_mul_iff]
    have hα2d : E.α ^ (2 * d) = 1 := by
      rw [mul_comm, pow_mul, hαd, one_pow]
    refine ⟨hα2d, E.even_period_factor_auto hα2d ⟨d, by ring⟩⟩

/-- Every global period `T` of `E.W` is divisible by `exactPeriod`. -/
theorem exactPeriod_dvd_of_isPeriod (E : QuasiPeriodicEDS K r) {T : ℕ} (hT : E.IsPeriod T) :
    E.exactPeriod ∣ T := by
  set d := orderOf E.α with hd_def
  have hrT : r ∣ T := E.dvd_of_isPeriod hT
  rcases hrT with ⟨q, rfl⟩
  have hqr : r * q = q * r := Nat.mul_comm r q
  rw [hqr] at hT ⊢
  obtain ⟨hαq, hcf⟩ := (E.period_mul_iff q).mp hT
  have hdq : d ∣ q := orderOf_dvd_of_pow_eq_one hαq
  rcases hdq with ⟨k, rfl⟩
  unfold exactPeriod
  rw [← hd_def]
  split_ifs with hcond
  · exact ⟨k, by ring⟩
  · push Not at hcond
    rcases hcond with ⟨hodd_d, hcd_ne_one⟩
    have hαd : E.α ^ d = 1 := pow_orderOf_eq_one E.α
    have hcd_neg : E.c ^ d = -1 := by
      rcases E.pow_c_eq_one_or_neg_one hαd with h1 | hneg
      · exact absurd h1 hcd_ne_one
      · exact hneg
    have heven_k : Even k := by
      by_contra hnot_even_k
      have hodd_k : Odd k := Nat.not_even_iff_odd.mp hnot_even_k
      have hodd_dk : Odd (d * k) := Odd.mul hodd_d hodd_k
      rw [E.odd_period_factor_eq hαq hodd_dk] at hcf
      have hck : E.c ^ (d * k) = -1 := by
        rw [pow_mul, hcd_neg]
        rcases hodd_k with ⟨j, rfl⟩
        rw [pow_add, pow_mul]
        norm_num
      rw [hck] at hcf
      exact hcd_ne_one (hcd_neg.trans hcf)
    rcases heven_k with ⟨m, rfl⟩
    exact ⟨m, by ring⟩

/-- `exactPeriod` is the exact minimal positive period of `E.W`. -/
theorem exactPeriod_le_of_isPeriod_pos (E : QuasiPeriodicEDS K r) {T : ℕ}
    (hTpos : 0 < T) (hT : E.IsPeriod T) : E.exactPeriod ≤ T :=
  Nat.le_of_dvd hTpos (E.exactPeriod_dvd_of_isPeriod hT)

end QuasiPeriodicEDS

/-! ## Section 2: Quadratic-Residue & Legendre-Symbol (`quadraticChar`) Symmetry Theorems -/

/-- Over any field `K`, if `c ^ 2 = α ^ r` with `α ≠ 0` and `r` odd, then `α` is a square. -/
theorem alpha_isSquare_of_odd_r {K : Type*} [Field K] {c α : K} {r : ℕ}
    (hα : α ≠ 0) (hc_sq : c ^ 2 = α ^ r) (hodd : Odd r) : IsSquare α := by
  rcases hodd with ⟨k, rfl⟩
  refine ⟨c / α ^ k, ?_⟩
  have hαk : α ^ k ≠ 0 := pow_ne_zero k hα
  have hsq_ne : (α ^ k) ^ 2 ≠ 0 := pow_ne_zero 2 hαk
  calc
    α = α * (α ^ k) ^ 2 / (α ^ k) ^ 2 := by rw [mul_div_cancel_right₀ _ hsq_ne]
    _ = α ^ (2 * k + 1) / (α ^ k) ^ 2 := by
        congr 1
        rw [← pow_mul, mul_comm k 2, pow_succ']
    _ = c ^ 2 / (α ^ k) ^ 2 := by rw [← hc_sq]
    _ = (c / α ^ k) * (c / α ^ k) := by ring

section QuadraticCharSymmetry

variable {F : Type*} [Field F] [Fintype F] [DecidableEq F]

/-- Basic trichotomy of `quadraticChar F` for nonzero elements. -/
theorem qchar_eq_one_or_neg_one {a : F} (ha : a ≠ 0) :
    quadraticChar F a = 1 ∨ quadraticChar F a = -1 := by
  rw [quadraticChar_apply, quadraticCharFun]
  simp only [ha, ↓reduceIte]
  split_ifs
  · exact Or.inl rfl
  · exact Or.inr rfl

/-- Over any finite field `F` (including `ZMod p`), if `c ^ 2 = α ^ r` with `α ≠ 0` and `r` odd,
    then `quadraticChar F α = 1`. -/
theorem qchar_alpha_eq_one {c α : F} {r : ℕ}
    (hα : α ≠ 0) (hc_sq : c ^ 2 = α ^ r) (hodd : Odd r) :
    quadraticChar F α = 1 := by
  rw [quadraticChar_apply, quadraticCharFun]
  simp [hα, alpha_isSquare_of_odd_r hα hc_sq hodd]

/-- For any odd `r`, the quadratic character (Legendre symbol on `ZMod p`) of a quasi-periodic
    EDS shifts by `χ(c)` independently of `n`: `χ(W_{n+r}) = χ(c) * χ(W_n)`. -/
theorem qchar_shift_eq {r : ℕ} (E : QuasiPeriodicEDS F r) (hodd : Odd r) (n : ℕ) :
    quadraticChar F (E.W (n + r)) = quadraticChar F E.c * quadraticChar F (E.W n) := by
  rw [E.hqp n, map_mul, map_mul, map_pow,
      qchar_alpha_eq_one E.hα E.hc_sq hodd, one_pow, mul_one]

/-- The quadratic character of an inverse equals the quadratic character of the element. -/
theorem qchar_inv_eq (a : F) : quadraticChar F a⁻¹ = quadraticChar F a := by
  by_cases ha : a = 0
  · subst ha; simp
  · have hmul : quadraticChar F a * quadraticChar F a⁻¹ = 1 := by
      rw [← map_mul, mul_inv_cancel₀ ha, map_one]
    have hsq : quadraticChar F a * quadraticChar F a = 1 := by
      rcases qchar_eq_one_or_neg_one ha with h1 | hneg
      · rw [h1]; norm_num
      · rw [hneg]; norm_num
    have hne : quadraticChar F a ≠ 0 := by
      intro h0
      rw [h0, zero_mul] at hsq
      exact zero_ne_one hsq
    exact mul_left_cancel₀ hne (hmul.trans hsq.symm)

/-- Mirror symmetry for EDS Legendre symbols: if `W(r - k) = -c * (α⁻¹)^k * W(k)` and `r` is odd,
    then `χ(W_{r-k}) = χ(-c) * χ(W_k)` (exact palindrome or anti-palindrome). -/
theorem qchar_mirror {r : ℕ} {W : ℕ → F} {c α : F}
    (hα : α ≠ 0) (hc_sq : c ^ 2 = α ^ r) (hodd : Odd r)
    {k : ℕ} (hmirror : W (r - k) = -c * (α⁻¹) ^ k * W k) :
    quadraticChar F (W (r - k)) = quadraticChar F (-c) * quadraticChar F (W k) := by
  rw [hmirror, map_mul, map_mul, map_pow, qchar_inv_eq,
      qchar_alpha_eq_one hα hc_sq hodd, one_pow, mul_one]

/-- Adjacent-pair Legendre symbol is ALWAYS an exact even palindrome regardless of `χ(-c)`:
    `χ(W_{r-1-k} * W_{r-k}) = χ(W_k * W_{k+1})`. -/
theorem qchar_pair_mirror {r : ℕ} {W : ℕ → F} {c α : F}
    (hα : α ≠ 0) (hc : c ≠ 0) (hc_sq : c ^ 2 = α ^ r) (hodd : Odd r)
    {k : ℕ}
    (hm1 : W (r - k) = -c * (α⁻¹) ^ k * W k)
    (hm2 : W (r - (k + 1)) = -c * (α⁻¹) ^ (k + 1) * W (k + 1)) :
    quadraticChar F (W (r - (k + 1)) * W (r - k)) = quadraticChar F (W k * W (k + 1)) := by
  rw [map_mul, qchar_mirror hα hc_sq hodd hm2, qchar_mirror hα hc_sq hodd hm1, map_mul]
  have hnc_ne : (-c : F) ≠ 0 := neg_ne_zero.mpr hc
  have hsq : quadraticChar F (-c) * quadraticChar F (-c) = 1 := by
    rcases qchar_eq_one_or_neg_one hnc_ne with h1 | hneg
    · rw [h1]; norm_num
    · rw [hneg]; norm_num
  calc
    quadraticChar F (-c) * quadraticChar F (W (k + 1)) *
        (quadraticChar F (-c) * quadraticChar F (W k))
        = (quadraticChar F (-c) * quadraticChar F (-c)) *
          (quadraticChar F (W k) * quadraticChar F (W (k + 1))) := by ring
    _ = 1 * (quadraticChar F (W k) * quadraticChar F (W (k + 1))) := by rw [hsq]
    _ = quadraticChar F (W k) * quadraticChar F (W (k + 1)) := one_mul _

/-- When `χ(-c) = -1`, `χ(W_k)` is an exact anti-palindrome on `1 ≤ k < r`, so its sum over
    `{1, ..., r - 1}` is identically `0` (exact 50/50 balance). -/
theorem qchar_anti_palindrome_sum_zero {r : ℕ} {W : ℕ → F} {c α : F}
    (hα : α ≠ 0) (hc_sq : c ^ 2 = α ^ r) (hodd : Odd r)
    (hnegc : quadraticChar F (-c) = -1)
    (hmirror : ∀ k, 1 ≤ k → k < r → W (r - k) = -c * (α⁻¹) ^ k * W k) :
    ∑ k ∈ Finset.Ico 1 r, quadraticChar F (W k) = 0 := by
  set S : ℤ := ∑ k ∈ Finset.Ico 1 r, quadraticChar F (W k) with hS
  have hbij :
      ∑ k ∈ Finset.Ico 1 r, quadraticChar F (W (r - k)) = S := by
    rw [hS]
    refine Finset.sum_nbij (fun k => r - k) ?_ ?_ ?_ ?_
    · intro k hk
      simp only [Finset.mem_Ico] at hk ⊢
      omega
    · intro a ha b hb hab
      dsimp only at hab
      simp only [Finset.mem_coe, Finset.mem_Ico] at ha hb
      omega
    · intro y hy
      simp only [Finset.mem_coe, Finset.mem_Ico] at hy
      refine ⟨r - y, ?_, by dsimp only; omega⟩
      simp only [Finset.mem_coe, Finset.mem_Ico]
      omega
    · intro k _
      rfl
  have hneg : ∑ k ∈ Finset.Ico 1 r, quadraticChar F (W (r - k)) = -S := by
    calc
      ∑ k ∈ Finset.Ico 1 r, quadraticChar F (W (r - k))
          = ∑ k ∈ Finset.Ico 1 r, -quadraticChar F (W k) := by
            refine Finset.sum_congr rfl ?_
            intro k hk
            simp only [Finset.mem_Ico] at hk
            rw [qchar_mirror hα hc_sq hodd (hmirror k hk.1 hk.2), hnegc]
            ring
      _ = -(∑ k ∈ Finset.Ico 1 r, quadraticChar F (W k)) := by rw [Finset.sum_neg_distrib]
      _ = -S := rfl
  have hSeq : S = -S := hbij.symm.trans hneg
  omega

/-- Dividing by any nonzero square preserves `quadraticChar`; hence the attacker-observable
    x-difference `x_P - x([n]P) = W_{n-1} W_{n+1} / W_n^2` has `χ(x_P - x([n]P)) = χ(W_{n-1} W_{n+1})`. -/
theorem qchar_div_sq {a b : F} (hb : b ≠ 0) :
    quadraticChar F (a / b ^ 2) = quadraticChar F a := by
  rw [div_eq_mul_inv, map_mul, qchar_inv_eq, sq, map_mul]
  have hsq : quadraticChar F b * quadraticChar F b = 1 := by
    rcases qchar_eq_one_or_neg_one hb with h1 | hneg
    · rw [h1]; norm_num
    · rw [hneg]; norm_num
  rw [hsq, mul_one]

end QuadraticCharSymmetry

/-! ## Section 3: Exact Zero Parity & MSB Bias for Palindrome Observables -/

/-- Any palindrome observable `f(r - k) = f(k)` on `1 ≤ k < r` (for odd `r`) has identical
    sums on even and odd scalars (in particular, ANY function of `x([n]P)` has exact zero
    mutual information with scalar parity `n mod 2`). -/
theorem palindrome_parity_sum_eq {r : ℕ} (hodd : Odd r) (f : ℕ → ℤ)
    (hpal : ∀ k, 1 ≤ k → k < r → f (r - k) = f k) :
    ∑ k ∈ (Finset.Ico 1 r).filter (fun n => n % 2 = 0), f k =
      ∑ k ∈ (Finset.Ico 1 r).filter (fun n => n % 2 = 1), f k := by
  rcases hodd with ⟨m, rfl⟩
  refine Finset.sum_nbij (fun k => (2 * m + 1) - k) ?_ ?_ ?_ ?_
  · intro k hk
    simp only [Finset.mem_filter, Finset.mem_Ico] at hk ⊢
    omega
  · intro a ha b hb hab
    dsimp only at hab
    simp only [Finset.mem_coe, Finset.mem_filter, Finset.mem_Ico] at ha hb
    omega
  · intro y hy
    simp only [Finset.mem_coe, Finset.mem_filter, Finset.mem_Ico] at hy
    refine ⟨(2 * m + 1) - y, ?_, by dsimp only; omega⟩
    simp only [Finset.mem_coe, Finset.mem_filter, Finset.mem_Ico]
    omega
  · intro k hk
    simp only [Finset.mem_filter, Finset.mem_Ico] at hk
    exact (hpal k hk.1.1 hk.1.2).symm

/-- Any palindrome observable `f(r - k) = f(k)` on `1 ≤ k < r` (for odd `r = 2m + 1`) has
    identical sums on the lower half `1 ≤ k ≤ m` and upper half `m + 1 ≤ k ≤ 2m` (exact zero
    mutual information with the scalar MSB half `n < r / 2`). -/
theorem palindrome_msb_sum_eq {m : ℕ} (f : ℕ → ℤ)
    (hpal : ∀ k, 1 ≤ k → k < 2 * m + 1 → f ((2 * m + 1) - k) = f k) :
    ∑ k ∈ Finset.Ico 1 (m + 1), f k = ∑ k ∈ Finset.Ico (m + 1) (2 * m + 1), f k := by
  refine Finset.sum_nbij (fun k => (2 * m + 1) - k) ?_ ?_ ?_ ?_
  · intro k hk
    simp only [Finset.mem_Ico] at hk ⊢
    omega
  · intro a ha b hb hab
    dsimp only at hab
    simp only [Finset.mem_coe, Finset.mem_Ico] at ha hb
    omega
  · intro y hy
    simp only [Finset.mem_coe, Finset.mem_Ico] at hy
    refine ⟨(2 * m + 1) - y, ?_, by dsimp only; omega⟩
    simp only [Finset.mem_coe, Finset.mem_Ico]
    omega
  · intro k hk
    simp only [Finset.mem_Ico] at hk
    exact (hpal k hk.1 (by omega)).symm

/-! ## Section 4: Characteristic-0 Lift Valuation Erasure (Bézout / CRT) -/

/-- For any coprime `p ≥ 1` and `ℓ ≥ 2`, any target residue `w ∈ ZMod p`, and any prescribed
    `ℓ`-adic valuation `k ∈ ℕ`, there exists an integer lift `z ∈ ℤ` such that:
    `(z : ZMod p) = w`, `ℓ^k ∣ z`, and `¬ (ℓ^(k+1) ∣ z)`. -/
theorem crt_valuation_erasure (p ℓ k : ℕ) [NeZero p] (hℓ : 2 ≤ ℓ)
    (hcop : Nat.Coprime p ℓ) (w : ZMod p) :
    ∃ z : ℤ, (z : ZMod p) = w ∧ ((ℓ : ℤ) ^ k ∣ z) ∧ ¬ ((ℓ : ℤ) ^ (k + 1) ∣ z) := by
  set M : ℕ := ℓ ^ (k + 1) with hM_def
  have hcopM : Nat.Coprime p M := hcop.pow_right (k + 1)
  have hbez : (p : ℤ) * Nat.gcdA p M + (M : ℤ) * Nat.gcdB p M = 1 := by
    have h := Nat.gcd_eq_gcd_ab p M
    rw [hcopM.gcd_eq_one] at h
    exact h.symm
  set u : ℤ := Nat.gcdA p M
  set v : ℤ := Nat.gcdB p M
  set m : ℤ := (w.val : ℤ)
  refine ⟨m * (M : ℤ) * v + (ℓ : ℤ) ^ k * (p : ℤ) * u, ?_, ?_, ?_⟩
  · have hMv_mod : (M : ZMod p) * (v : ZMod p) = 1 := by
      have h1 : (((p : ℤ) * u + (M : ℤ) * v : ℤ) : ZMod p) = (1 : ZMod p) := by
        rw [hbez]
        norm_num
      push_cast at h1
      simpa using h1
    push_cast
    calc
      (m : ZMod p) * (M : ZMod p) * (v : ZMod p) +
          (ℓ : ZMod p) ^ k * (p : ZMod p) * (u : ZMod p)
          = (m : ZMod p) * ((M : ZMod p) * (v : ZMod p)) +
            (ℓ : ZMod p) ^ k * 0 * (u : ZMod p) := by
              rw [ZMod.natCast_self]; ring
      _ = (m : ZMod p) * 1 + 0 := by
            rw [hMv_mod]; ring
      _ = w := by
            simp [m]
  · have hM_cast : (M : ℤ) = (ℓ : ℤ) ^ k * (ℓ : ℤ) := by
      rw [hM_def]
      push_cast
      rw [pow_succ]
    refine ⟨m * (ℓ : ℤ) * v + (p : ℤ) * u, ?_⟩
    rw [hM_cast]
    ring
  · intro hdvd
    have hM_cast : (M : ℤ) = (ℓ : ℤ) ^ k * (ℓ : ℤ) := by
      rw [hM_def]
      push_cast
      rw [pow_succ]
    have hpow_ne : ((ℓ : ℤ) ^ k) ≠ 0 := by
      positivity
    rcases hdvd with ⟨t, ht⟩
    have hfact : (ℓ : ℤ) ^ k * (m * (ℓ : ℤ) * v + (p : ℤ) * u) = (ℓ : ℤ) ^ k * ((ℓ : ℤ) * t) := by
      calc
        (ℓ : ℤ) ^ k * (m * (ℓ : ℤ) * v + (p : ℤ) * u)
            = m * ((ℓ : ℤ) ^ k * (ℓ : ℤ)) * v + (ℓ : ℤ) ^ k * (p : ℤ) * u := by ring
        _ = m * (M : ℤ) * v + (ℓ : ℤ) ^ k * (p : ℤ) * u := by rw [← hM_cast]
        _ = (ℓ : ℤ) ^ (k + 1) * t := ht
        _ = (ℓ : ℤ) ^ k * ((ℓ : ℤ) * t) := by rw [pow_succ]; ring
    have hlin : m * (ℓ : ℤ) * v + (p : ℤ) * u = (ℓ : ℤ) * t :=
      mul_left_cancel₀ hpow_ne hfact
    have hℓ_dvd_pu : (ℓ : ℤ) ∣ (p : ℤ) * u := by
      refine ⟨t - m * v, ?_⟩
      linarith
    have hℓ_dvd_Mv : (ℓ : ℤ) ∣ (M : ℤ) * v := by
      refine ⟨(ℓ : ℤ) ^ k * v, ?_⟩
      rw [hM_cast]
      ring
    have hℓ_dvd_one : (ℓ : ℤ) ∣ 1 := by
      rw [← hbez]
      exact dvd_add hℓ_dvd_pu hℓ_dvd_Mv
    have hle : (ℓ : ℤ) ≤ 1 := Int.le_of_dvd (by norm_num) hℓ_dvd_one
    omega

end R23_Census
