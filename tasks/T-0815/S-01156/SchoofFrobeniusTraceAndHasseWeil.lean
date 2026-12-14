import Mathlib.Data.ZMod.Basic
import Mathlib.Data.Int.ModEq
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic

/-!
# Schoof's Algorithm, Frobenius Trace Recurrence, Hasse–Weil Extension Counting,
# Quadratic Twists, Supersingular/Anomalous Dichotomy, and CM Norm Identities

Self-contained, zero-`sorry` Lean 4 formalization of the Frobenius endomorphism algebra
and point-counting theorems underlying Schoof's algorithm and elliptic-curve security checks:

1. **Frobenius Trace Recurrence & Weil Extension-Field Point Counting (`#E(F_{q^k})`):**
   - `frobTrace t q k`: Lucas sequence `t₀ = 2`, `t₁ = t`, `t_{k+2} = t * t_{k+1} - q * t_k`.
   - `frobComp t q k`: companion sequence `u₀ = 0`, `u₁ = 1`, `u_{k+2} = t * u_{k+1} - q * u_k`.
   - `ecCard t q k := q ^ k + 1 - frobTrace t q k`: exact Weil formula for `#E(F_{q^k})`.
   - `frobTrace_eq_pow_sum`: for any roots `α, β` with `α + β = t` and `α * β = q`,
     `α ^ k + β ^ k = frobTrace t q k` for all `k : ℕ`.
   - `ecCard_eq_weil_factor`: `(1 - α ^ k) * (1 - β ^ k) = ecCard t q k` for all `k : ℕ`.
   - `frobenius_pow_reduction`: in any ring where `π² = t * π - q`,
     `π ^ (k + 1) = u_{k+1} * π - q * u_k` for all `k : ℕ`.
   - `ecCard_recurrence`: exact integer recurrence
     `N_{k+2} = (q + 1) * N_{k+1} - q * N_k + N_1 * t_{k+1}`.
   - `ecCard_one_dvd_ecCard`: unconditional divisibility `#E(F_q) ∣ #E(F_{q^k})` for all `k : ℕ`.

2. **Hasse–Weil Bound & Schoof's CRT Uniqueness Theorem:**
   - `hasse_sq_iff_abs_le`: `(t : ℝ) ^ 2 ≤ 4 * q ↔ |t| ≤ 2 * √q` (for `q ≥ 0`).
   - `hasse_trace_diff_sq_bound`: `t₁² ≤ 4 q ∧ t₂² ≤ 4 q → (t₁ - t₂)² ≤ 16 q`.
   - `schoof_crt_uniqueness`: if `M > 0`, `16 * q < M ^ 2` (i.e. `M > 4√q`), both `t₁, t₂`
     satisfy Hasse's bound, and `M ∣ (t₁ - t₂)`, then `t₁ = t₂`.
   - `schoof_prime_product_uniqueness`: combining pairwise-coprime primes `∏ ℓ ∈ S, ℓ > 4√q`
     with per-prime congruences `t₁ ≡ t₂ [ZMOD ℓ]` uniquely determines the Frobenius trace `t`.

3. **Quadratic Twists, Supersingular Curves (`p ≥ 5`), and Anomalous Curves (`t = 1`):**
   - `quadratic_twist_card_sum`: `ecCard t q 1 + ecCard (-t) q 1 = 2 * q + 2`.
   - `quadratic_twist_card_prod`: `ecCard t q 2 = ecCard t q 1 * ecCard (-t) q 1`.
   - `supersingular_prime_field_trace_zero`: for prime `p ≥ 5`, `p ∣ t ∧ t² ≤ 4 p → t = 0`.
   - `supersingular_embedding_degree_le_two`: when `t = 0`, `#E(F_p) = p + 1` divides `p² - 1`
     (forcing MOV embedding degree `k ≤ 2` into `F_{p^2}ˣ`).
   - `anomalous_iff_trace_one`: `ecCard t q 1 = q ↔ t = 1`.
   - `anomalous_no_mov_embedding`: for prime `p` and all `k ≥ 1`, `¬(p ∣ p ^ k - 1)`
     (confirming MOV does not apply to anomalous curves; Smart's `p`-adic lift is required).
   - `anomalous_frobTrace_mod_p` & `anomalous_ecCard_mod_p`: if `t ≡ 1 [ZMOD p]` (`p ≥ 1`),
     then `frobTrace t p k ≡ 1 [ZMOD p]` and `p ∣ ecCard t p k` for all `k ≥ 1`.

4. **CM Norm Equation (`4 q = t² + D v²`) and Exact `j = 1728` / `j = 0` Parameterizations:**
   - `cm_norm_implies_hasse`: `4 * q = t ^ 2 + D * v ^ 2` (`D ≥ 0`) implies `t ^ 2 ≤ 4 * q`.
   - `cm_j1728_card_formula`: if `q = a ^ 2 + b ^ 2` and `t = 2 * a`, then
     `t ^ 2 ≤ 4 * q` and `ecCard t q 1 = (a - 1) ^ 2 + b ^ 2`.
   - `cm_j0_six_twists_hasse`: if `q = a ^ 2 - a * b + b ^ 2`, all three CM trace magnitudes
     `2 * a - b`, `a + b`, `a - 2 * b` satisfy Hasse's bound `t ^ 2 ≤ 4 * q` and sum of squares
     `(2*a - b)^2 + (a + b)^2 + (a - 2*b)^2 = 6 * q`.

All proofs use standard Lean 4 / Mathlib axioms only (`propext`, `Classical.choice`, `Quot.sound`),
with zero `sorry`, zero `axiom`, and zero `native_decide`.
-/

namespace SchoofFrobenius

/-! ## Section 1: Frobenius Trace Recurrence & Weil Extension-Field Point Counting -/

section FrobeniusRecurrence

/-- Frobenius trace sequence `t_k` for `#E(F_{q^k}) = q^k + 1 - t_k`. -/
def frobTrace (t q : ℤ) : ℕ → ℤ
  | 0 => 2
  | 1 => t
  | k + 2 => t * frobTrace t q (k + 1) - q * frobTrace t q k

/-- Companion Lucas sequence `u_k` (`π^{k+1} = u_{k+1} * π - q * u_k`). -/
def frobComp (t q : ℤ) : ℕ → ℤ
  | 0 => 0
  | 1 => 1
  | k + 2 => t * frobComp t q (k + 1) - q * frobComp t q k

/-- Exact Weil cardinality `#E(F_{q^k}) = q ^ k + 1 - t_k`. -/
def ecCard (t q : ℤ) (k : ℕ) : ℤ :=
  q ^ k + 1 - frobTrace t q k

/-- **Frobenius Power-Sum Identity:**
In any commutative ring `R`, if `α + β = t` and `α * β = q`, then `α ^ k + β ^ k = t_k`. -/
theorem frobTrace_eq_pow_sum {R : Type*} [CommRing R] (t q : ℤ) (α β : R)
    (hsum : α + β = (t : R)) (hprod : α * β = (q : R)) :
    ∀ k : ℕ, α ^ k + β ^ k = (frobTrace t q k : R) := by
  have hpair : ∀ k : ℕ,
      α ^ k + β ^ k = (frobTrace t q k : R) ∧
      α ^ (k + 1) + β ^ (k + 1) = (frobTrace t q (k + 1) : R) := by
    intro k
    induction k with
    | zero =>
      constructor
      · simp [frobTrace]; ring
      · simpa [frobTrace] using hsum
    | succ k ih =>
      refine ⟨ih.2, ?_⟩
      simp only [frobTrace, Int.cast_sub, Int.cast_mul]
      rw [← ih.1, ← ih.2, ← hsum, ← hprod]
      ring
  intro k
  exact (hpair k).1

/-- **Exact Weil Factorization of `#E(F_{q^k})`:**
If `α + β = t` and `α * β = q`, then `(1 - α ^ k) * (1 - β ^ k) = ecCard t q k`. -/
theorem ecCard_eq_weil_factor {R : Type*} [CommRing R] (t q : ℤ) (α β : R)
    (hsum : α + β = (t : R)) (hprod : α * β = (q : R)) (k : ℕ) :
    (1 - α ^ k) * (1 - β ^ k) = (ecCard t q k : R) := by
  have htr := frobTrace_eq_pow_sum t q α β hsum hprod k
  have hpow : α ^ k * β ^ k = (q : R) ^ k := by
    rw [← mul_pow, hprod]
  simp only [ecCard, Int.cast_sub, Int.cast_add, Int.cast_pow, Int.cast_one]
  rw [← htr, ← hpow]
  ring

/-- **Frobenius Endomorphism Power Reduction:**
In any commutative ring `R`, if `π² = t * π - q`, then
`π ^ (k + 1) = u_{k+1} * π - q * u_k` for every `k : ℕ`. -/
theorem frobenius_pow_reduction {R : Type*} [CommRing R] (t q : ℤ) (π : R)
    (hchar : π ^ 2 = (t : R) * π - (q : R)) :
    ∀ k : ℕ, π ^ (k + 1) = (frobComp t q (k + 1) : R) * π - (q : R) * (frobComp t q k : R) := by
  intro k
  induction k with
  | zero =>
    simp [frobComp]
  | succ k ih =>
    have hstep : π ^ (k + 2) = π * π ^ (k + 1) := by ring
    rw [hstep, ih]
    simp only [frobComp, Int.cast_sub, Int.cast_mul]
    have hsq : π * ((frobComp t q (k + 1) : R) * π - (q : R) * (frobComp t q k : R))
        = (frobComp t q (k + 1) : R) * π ^ 2 - (q : R) * (frobComp t q k : R) * π := by ring
    rw [hsq, hchar]
    ring

/-- **Exact Integer Recurrence for `#E(F_{q^k})`:**
`N_{k+2} = (q + 1) * N_{k+1} - q * N_k + N_1 * t_{k+1}` identically over `ℤ`. -/
theorem ecCard_recurrence (t q : ℤ) (k : ℕ) :
    ecCard t q (k + 2) =
      (q + 1) * ecCard t q (k + 1) - q * ecCard t q k +
      ecCard t q 1 * frobTrace t q (k + 1) := by
  unfold ecCard
  simp only [frobTrace]
  ring

/-- **Unconditional Extension-Tower Divisibility (`#E(F_q) ∣ #E(F_{q^k})`):**
For all `t, q : ℤ` and every `k : ℕ`, `ecCard t q 1 ∣ ecCard t q k`. -/
theorem ecCard_one_dvd_ecCard (t q : ℤ) :
    ∀ k : ℕ, ecCard t q 1 ∣ ecCard t q k := by
  have hpair : ∀ k : ℕ,
      ecCard t q 1 ∣ ecCard t q k ∧ ecCard t q 1 ∣ ecCard t q (k + 1) := by
    intro k
    induction k with
    | zero =>
      refine ⟨?_, dvd_refl _⟩
      have h0 : ecCard t q 0 = 0 := by simp [ecCard, frobTrace]
      rw [h0]
      exact dvd_zero _
    | succ k ih =>
      refine ⟨ih.2, ?_⟩
      rw [ecCard_recurrence]
      have h1 : ecCard t q 1 ∣ (q + 1) * ecCard t q (k + 1) := dvd_mul_of_dvd_right ih.2 _
      have h2 : ecCard t q 1 ∣ q * ecCard t q k := dvd_mul_of_dvd_right ih.1 _
      have h3 : ecCard t q 1 ∣ ecCard t q 1 * frobTrace t q (k + 1) := dvd_mul_right _ _
      exact dvd_add (dvd_sub h1 h2) h3
  intro k
  exact (hpair k).1

end FrobeniusRecurrence

/-! ## Section 2: Hasse–Weil Bound & Schoof's CRT Uniqueness Theorem -/

section HasseAndSchoof

/-- **Hasse–Weil Bound Equivalence:** For `q ≥ 0`, `t² ≤ 4 q ↔ |t| ≤ 2 √q`. -/
theorem hasse_sq_iff_abs_le {t q : ℝ} (hq : 0 ≤ q) :
    t ^ 2 ≤ 4 * q ↔ |t| ≤ 2 * Real.sqrt q := by
  have h2sq : (2 * Real.sqrt q) ^ 2 = 4 * q := by
    rw [mul_pow, Real.sq_sqrt hq]
    norm_num
  have hnn : 0 ≤ 2 * Real.sqrt q := by positivity
  constructor
  · intro h
    have habs : |t| ^ 2 ≤ (2 * Real.sqrt q) ^ 2 := by
      rw [sq_abs, h2sq]
      exact h
    nlinarith [abs_nonneg t]
  · intro h
    have habs : |t| ^ 2 ≤ (2 * Real.sqrt q) ^ 2 := by
      nlinarith [abs_nonneg t]
    rwa [sq_abs, h2sq] at habs

/-- **Hasse Interval Width Bound:**
If both `t₁` and `t₂` satisfy Hasse's bound (`tᵢ² ≤ 4 q`), then `(t₁ - t₂)² ≤ 16 q`. -/
theorem hasse_trace_diff_sq_bound (t₁ t₂ q : ℤ)
    (h₁ : t₁ ^ 2 ≤ 4 * q) (h₂ : t₂ ^ 2 ≤ 4 * q) :
    (t₁ - t₂) ^ 2 ≤ 16 * q := by
  have hsq : 0 ≤ (t₁ + t₂) ^ 2 := sq_nonneg _
  nlinarith

/-- **Schoof's CRT Uniqueness Theorem (Modulus `M > 4√q`):**
If `t₁, t₂` lie in the Hasse interval (`t₁² ≤ 4 q`, `t₂² ≤ 4 q`), `M ∣ (t₁ - t₂)`, and
`16 * q < M ^ 2`, then `t₁ = t₂`. -/
theorem schoof_crt_uniqueness (t₁ t₂ q M : ℤ)
    (h₁ : t₁ ^ 2 ≤ 4 * q) (h₂ : t₂ ^ 2 ≤ 4 * q)
    (hM : 16 * q < M ^ 2) (hdvd : M ∣ t₁ - t₂) :
    t₁ = t₂ := by
  obtain ⟨k, hk⟩ := hdvd
  have hbound : (t₁ - t₂) ^ 2 ≤ 16 * q := hasse_trace_diff_sq_bound t₁ t₂ q h₁ h₂
  rw [hk, mul_pow] at hbound
  have hk0 : k = 0 := by
    by_contra hne
    have hk1 : 1 ≤ k ^ 2 := by
      rcases lt_or_gt_of_ne hne with hlt | hgt
      · nlinarith
      · nlinarith
    have hM2_pos : 0 ≤ M ^ 2 := sq_nonneg M
    have hle : M ^ 2 ≤ M ^ 2 * k ^ 2 := by nlinarith
    linarith
  subst hk0
  omega

/-- **Schoof's Multi-Prime CRT Uniqueness:**
Given a finite set `S` of pairwise coprime natural moduli `ℓ` whose product `M = ∏ ℓ ∈ S, ℓ`
satisfies `16 * q < M ^ 2`, knowing `t mod ℓ` for every `ℓ ∈ S` uniquely determines `t`
within the Hasse interval. -/
theorem schoof_prime_product_uniqueness (S : Finset ℕ) (t₁ t₂ q : ℤ)
    (hcop : (S : Set ℕ).Pairwise Nat.Coprime)
    (h₁ : t₁ ^ 2 ≤ 4 * q) (h₂ : t₂ ^ 2 ≤ 4 * q)
    (hM : 16 * q < ((∏ ℓ ∈ S, ℓ : ℕ) : ℤ) ^ 2)
    (hmod : ∀ ℓ ∈ S, (ℓ : ℤ) ∣ t₁ - t₂) :
    t₁ = t₂ := by
  have hdvd_prod : ∀ (T : Finset ℕ),
      (T : Set ℕ).Pairwise Nat.Coprime →
      (∀ ℓ ∈ T, (ℓ : ℤ) ∣ t₁ - t₂) →
      ((∏ ℓ ∈ T, ℓ : ℕ) : ℤ) ∣ t₁ - t₂ := by
    intro T
    induction T using Finset.induction with
    | empty =>
      intro _ _
      simp
    | @insert a U haU ih =>
      intro hcopU hmodU
      rw [Finset.prod_insert haU, Nat.cast_mul]
      have hcop_sub : (U : Set ℕ).Pairwise Nat.Coprime :=
        hcopU.mono (by intro z hz; exact Finset.mem_insert_of_mem hz)
      have hmod_sub : ∀ ℓ ∈ U, (ℓ : ℤ) ∣ t₁ - t₂ :=
        fun ℓ hℓ => hmodU ℓ (Finset.mem_insert_of_mem hℓ)
      have ha_dvd : (a : ℤ) ∣ t₁ - t₂ := hmodU a (Finset.mem_insert_self a U)
      have hU_dvd : ((∏ ℓ ∈ U, ℓ : ℕ) : ℤ) ∣ t₁ - t₂ := ih hcop_sub hmod_sub
      have hcop_nat : Nat.Coprime a (∏ ℓ ∈ U, ℓ) := by
        refine Nat.Coprime.prod_right fun ℓ hℓ => ?_
        have hne : a ≠ ℓ := fun h => haU (h ▸ hℓ)
        exact hcopU (Finset.mem_insert_self a U) (Finset.mem_insert_of_mem hℓ) hne
      have hcop_int : IsCoprime (a : ℤ) ((∏ ℓ ∈ U, ℓ : ℕ) : ℤ) :=
        Nat.isCoprime_iff_coprime.mpr hcop_nat
      exact hcop_int.mul_dvd ha_dvd hU_dvd
  exact schoof_crt_uniqueness t₁ t₂ q (∏ ℓ ∈ S, ℓ : ℕ) h₁ h₂ hM (hdvd_prod S hcop hmod)

end HasseAndSchoof

/-! ## Section 3: Quadratic Twists, Supersingular Curves & Anomalous Curves -/

section TwistsSupersingularAnomalous

/-- **Quadratic Twist Sum Identity:** `#E(F_q) + #E'(F_q) = 2 * q + 2`. -/
theorem quadratic_twist_card_sum (t q : ℤ) :
    ecCard t q 1 + ecCard (-t) q 1 = 2 * q + 2 := by
  simp [ecCard, frobTrace]
  ring

/-- **Quadratic Twist Product = `#E(F_{q^2})`:**
`ecCard t q 2 = ecCard t q 1 * ecCard (-t) q 1`. -/
theorem quadratic_twist_card_prod (t q : ℤ) :
    ecCard t q 2 = ecCard t q 1 * ecCard (-t) q 1 := by
  simp [ecCard, frobTrace]
  ring

/-- **Supersingular Prime-Field Trace Vanishing (`p ≥ 5`):**
Over a prime field `F_p` with `p ≥ 5`, if `p ∣ t` and `t² ≤ 4 p`, then `t = 0`
(and hence `#E(F_p) = p + 1`). -/
theorem supersingular_prime_field_trace_zero (p : ℕ) (t : ℤ)
    (hp : 5 ≤ p) (hdvd : (p : ℤ) ∣ t) (hhasse : t ^ 2 ≤ 4 * (p : ℤ)) :
    t = 0 := by
  obtain ⟨k, hk⟩ := hdvd
  rw [hk, mul_pow] at hhasse
  have hk0 : k = 0 := by
    by_contra hne
    have hk1 : 1 ≤ k ^ 2 := by
      rcases lt_or_gt_of_ne hne with hlt | hgt
      · nlinarith
      · nlinarith
    have hp_int : (5 : ℤ) ≤ (p : ℤ) := by exact_mod_cast hp
    nlinarith
  rw [hk, hk0, mul_zero]

/-- **Supersingular Curves Have Embedding Degree `k ≤ 2`:**
When `t = 0`, `#E(F_p) = p + 1` divides `p² - 1` (exposing the curve to MOV in `F_{p^2}ˣ`). -/
theorem supersingular_embedding_degree_le_two (p : ℤ) :
    ecCard 0 p 1 ∣ p ^ 2 - 1 := by
  refine ⟨p - 1, ?_⟩
  simp [ecCard, frobTrace]
  ring

/-- **Anomalous Curve Characterization:** `#E(F_q) = q` iff `t = 1`. -/
theorem anomalous_iff_trace_one (t q : ℤ) :
    ecCard t q 1 = q ↔ t = 1 := by
  simp [ecCard, frobTrace]
  omega

/-- **Anomalous Curves Have No MOV Embedding (`p ∤ p^k - 1`):**
For any prime `p` and any `k ≥ 1`, `p` does not divide `p ^ k - 1`
(showing why Smart / Semaev / Satoh–Araki `p`-adic lifting is distinct from MOV). -/
theorem anomalous_no_mov_embedding (p k : ℕ) (hp : Nat.Prime p) (hk : 1 ≤ k) :
    ¬ (p ∣ p ^ k - 1) := by
  intro hdvd
  have hpk : p ∣ p ^ k := dvd_pow_self p (by omega)
  have h1le : 1 ≤ p ^ k := Nat.one_le_pow k p hp.pos
  have hdvd1 : p ∣ 1 := by
    have hsub : p ^ k - (p ^ k - 1) = 1 := by omega
    rw [← hsub]
    exact Nat.dvd_sub hpk hdvd
  exact hp.not_dvd_one hdvd1

/-- **Anomalous Extension Trace Invariance (`t_k ≡ 1 [ZMOD p]`):**
If `t ≡ 1 [ZMOD p]` (e.g. `t = 1`), then `frobTrace t p k ≡ 1 [ZMOD p]` for all `k ≥ 1`,
and consequently `p ∣ ecCard t p k` for every `k ≥ 1`. -/
theorem anomalous_frobTrace_mod_p (t p : ℤ) (ht : t ≡ 1 [ZMOD p]) :
    ∀ k : ℕ, 1 ≤ k → frobTrace t p k ≡ 1 [ZMOD p] := by
  have hpair : ∀ k : ℕ,
      frobTrace t p (k + 1) ≡ 1 [ZMOD p] ∧ frobTrace t p (k + 2) ≡ 1 [ZMOD p] := by
    intro k
    induction k with
    | zero =>
      refine ⟨ht, ?_⟩
      change t * t - p * 2 ≡ 1 [ZMOD p]
      have h1 : t * t ≡ 1 * 1 [ZMOD p] := ht.mul ht
      have hp0 : p * 2 ≡ 0 [ZMOD p] := Int.modEq_zero_iff_dvd.mpr (dvd_mul_right p 2)
      have hsub : t * t - p * 2 ≡ 1 * 1 - 0 [ZMOD p] := h1.sub hp0
      simpa using hsub
    | succ k ih =>
      refine ⟨ih.2, ?_⟩
      change t * frobTrace t p (k + 2) - p * frobTrace t p (k + 1) ≡ 1 [ZMOD p]
      have h1 : t * frobTrace t p (k + 2) ≡ 1 * 1 [ZMOD p] := ht.mul ih.2
      have hp0 : p * frobTrace t p (k + 1) ≡ 0 [ZMOD p] :=
        Int.modEq_zero_iff_dvd.mpr (dvd_mul_right p _)
      have hsub : t * frobTrace t p (k + 2) - p * frobTrace t p (k + 1) ≡ 1 * 1 - 0 [ZMOD p] :=
        h1.sub hp0
      simpa using hsub
  intro k hk
  obtain ⟨m, rfl⟩ := Nat.exists_eq_succ_of_ne_zero (by omega : k ≠ 0)
  exact (hpair m).1

/-- **Anomalous Extension Divisibility:**
If `t ≡ 1 [ZMOD p]`, then `p ∣ ecCard t p k` for every `k ≥ 1`. -/
theorem anomalous_ecCard_mod_p (t p : ℤ) (ht : t ≡ 1 [ZMOD p]) (k : ℕ) (hk : 1 ≤ k) :
    p ∣ ecCard t p k := by
  have htr : frobTrace t p k ≡ 1 [ZMOD p] := anomalous_frobTrace_mod_p t p ht k hk
  have hpk : p ^ k ≡ 0 [ZMOD p] :=
    Int.modEq_zero_iff_dvd.mpr (dvd_pow_self p (by omega))
  have hcard : ecCard t p k ≡ 0 + 1 - 1 [ZMOD p] := by
    unfold ecCard
    exact (hpk.add_right 1).sub htr
  simp only [zero_add, sub_self] at hcard
  exact Int.modEq_zero_iff_dvd.mp hcard

end TwistsSupersingularAnomalous

/-! ## Section 4: CM Norm Equation & Exact `j = 1728` / `j = 0` Trace Parameterizations -/

section CMNormIdentities

/-- **CM Norm Equation Implies Hasse Bound:**
Whenever `4 * q = t ^ 2 + D * v ^ 2` with `0 ≤ D`, Hasse's bound `t ^ 2 ≤ 4 * q` holds. -/
theorem cm_norm_implies_hasse (q t D v : ℤ) (hD : 0 ≤ D)
    (hnorm : 4 * q = t ^ 2 + D * v ^ 2) :
    t ^ 2 ≤ 4 * q := by
  have hnn : 0 ≤ D * v ^ 2 := mul_nonneg hD (sq_nonneg v)
  linarith

/-- **Gaussian CM (`j = 1728`, `q = a² + b²`) Cardinality & Hasse Identity:**
Setting `t = 2 * a` gives `t² ≤ 4 q` and `#E(F_q) = (a - 1)² + b²`. -/
theorem cm_j1728_card_formula (q a b : ℤ) (hq : q = a ^ 2 + b ^ 2) :
    (2 * a) ^ 2 ≤ 4 * q ∧ ecCard (2 * a) q 1 = (a - 1) ^ 2 + b ^ 2 := by
  constructor
  · have hnn : 0 ≤ b ^ 2 := sq_nonneg b
    nlinarith
  · simp [ecCard, frobTrace, hq]
    ring

/-- **Eisenstein CM (`j = 0`, `q = a² - a*b + b²`) Three-Axis Trace Identity:**
All three CM twist trace axes `t₁ = 2*a - b`, `t₂ = a + b`, `t₃ = a - 2*b` satisfy
Hasse's bound `tᵢ² ≤ 4 q`, obey `t₁ - t₂ - t₃ = 0`, and satisfy the exact norm-sum identity
`(2*a - b)^2 + (a + b)^2 + (a - 2*b)^2 = 6 * q`. -/
theorem cm_j0_six_twists_hasse (q a b : ℤ) (hq : q = a ^ 2 - a * b + b ^ 2) :
    (2 * a - b) ^ 2 ≤ 4 * q ∧
    (a + b) ^ 2 ≤ 4 * q ∧
    (a - 2 * b) ^ 2 ≤ 4 * q ∧
    (2 * a - b) ^ 2 + (a + b) ^ 2 + (a - 2 * b) ^ 2 = 6 * q := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · have h : 4 * q - (2 * a - b) ^ 2 = 3 * b ^ 2 := by rw [hq]; ring
    have hnn : 0 ≤ 3 * b ^ 2 := by positivity
    linarith
  · have h : 4 * q - (a + b) ^ 2 = 3 * (a - b) ^ 2 := by rw [hq]; ring
    have hnn : 0 ≤ 3 * (a - b) ^ 2 := by positivity
    linarith
  · have h : 4 * q - (a - 2 * b) ^ 2 = 3 * a ^ 2 := by rw [hq]; ring
    have hnn : 0 ≤ 3 * a ^ 2 := by positivity
    linarith
  · rw [hq]; ring

end CMNormIdentities

end SchoofFrobenius
