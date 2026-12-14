import Mathlib.Data.Fintype.Pigeonhole
import Mathlib.Data.ZMod.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.GroupTheory.OrderOfElement
import Mathlib.Tactic

/-!
# Pollard Rho Cycle-Finding Correctness (Floyd & Brent), Quotient DLP Extraction,
# Distinguished-Point Coalescence, and Multi-Target Shared-Table Optimal Balance Barriers

Self-contained, zero-`sorry` Lean 4 formalization covering the core mathematical foundations
of Pollard rho and shared-table multi-target ECDLP campaigns:

1. **Finite-State Functional Graph Periodicity, Floyd & Brent Cycle-Finding:**
   - `pigeonhole_orbit_repeat`: on any finite type `[Fintype α]` (`N = Fintype.card α`), every
     orbit `f^[n] x₀` repeats within at most `N` steps (`∃ i < j ≤ N, f^[i] x₀ = f^[j] x₀`).
   - `orbit_periodic_shift` & `orbit_periodic_mul`: once `f^[μ] x₀ = f^[μ + λ] x₀`, the orbit
     is strictly periodic with period `λ` for all indices `k ≥ μ`.
   - `floyd_collision_exists`: whenever `f^[μ] x₀ = f^[μ + λ] x₀` (`λ > 0`), Floyd's
     tortoise-and-hare collide at `t = (μ / λ + 1) * λ` satisfying `μ < t ≤ μ + λ` and
     `f^[t] x₀ = f^[2 * t] x₀`.
   - `brent_collision_at_power_of_two`: for `p = 2 ^ k ≥ μ` (always existing with `k = μ`),
     Brent's algorithm detects the exact period `λ` via `f^[p] x₀ = f^[p + λ] x₀`.
2. **Distinguished-Point (DP) Permanent Coalescence & Quotient DLP Extraction:**
   - `dp_permanent_coalescence` & `dp_shared_termination`: once two walks collide, they remain
     identical forever and terminate at the exact same distinguished point.
   - `rho_quotient_dlp_extract_zmod`, `rho_dlp_extract_zmod`, and `rho_quotient_dlp_group_sound`:
     exact recovery of `k mod r` in `ZMod r` (`r` prime) from any non-degenerate class-quotient
     collision `a₁ • P + b₁ • Q = c • (a₂ • P + b₂ • Q)`.
3. **Multi-Target Shared-Table Optimal Balance & Cross-Family Scaling Barriers:**
   - `multi_target_cost_lower_bound` & `multi_target_cost_eq_iff`: for all `M, N, D > 0`,
     `D + M * N / D ≥ 2 * √(M * N)` with equality iff `D = √(M * N)`.
   - `multi_target_per_target_lower_bound`: `(D + M * N / D) / M ≥ 2 * √(N / M)` (exact
     `M^(-1/2)` amortization with persistent `Ω(√N)` barrier at fixed `M`).
   - `cross_family_sqrt3_ratio`: `N_neg = 3 * N_G6 → 2 * √(M * N_neg) = √3 * (2 * √(M * N_G6))`.
   - `restart_corrected_cost_lower_bound`: for any `0 < p_hit ≤ 1`,
     `D + M * (N / D) / p_hit ≥ 2 * √(M * N / p_hit) ≥ 2 * √(M * N)`.
4. **Exact Hit-Probability Sandwich Bounds (Bernoulli & Exponential):**
   - `bernoulli_hit_upper_bound`: for `0 ≤ x ≤ 1`, `1 - (1 - x)^n ≤ n * x`.
   - `exp_hit_lower_bound`: for `0 ≤ x ≤ 1`, `1 - exp(-n * x) ≤ 1 - (1 - x)^n`.
   - `one_sub_prod_le_sum`: general union bound `1 - ∏_{i ∈ s} (1 - p i) ≤ ∑_{i ∈ s} p i`.

All proofs use standard Lean 4 / Mathlib axioms only (`propext`, `Classical.choice`, `Quot.sound`),
with zero `sorry`, zero `axiom`, and zero `native_decide`.
-/

namespace PollardRhoBarriers

/-! ## Section 1: Functional-Graph Periodicity, Floyd & Brent Cycle-Finding -/

section CycleFinding

/-- **Pigeonhole Repeat on Finite State Spaces:**
Every orbit `f^[n] x₀` on a finite type `α` of cardinality `N` repeats within at most `N` steps. -/
theorem pigeonhole_orbit_repeat {α : Type*} [Fintype α] (f : α → α) (x₀ : α) :
    ∃ i j : ℕ, i < j ∧ j ≤ Fintype.card α ∧ f^[i] x₀ = f^[j] x₀ := by
  let g : Fin (Fintype.card α + 1) → α := fun k => f^[k.val] x₀
  have hlt : Fintype.card α < Fintype.card (Fin (Fintype.card α + 1)) := by simp
  obtain ⟨a, b, hab, hgab⟩ := Fintype.exists_ne_map_eq_of_card_lt g hlt
  have hval_ne : a.val ≠ b.val := Fin.val_ne_of_ne hab
  rcases lt_or_gt_of_ne hval_ne with hlt' | hgt'
  · exact ⟨a.val, b.val, hlt', Nat.le_of_lt_succ b.isLt, hgab⟩
  · exact ⟨b.val, a.val, hgt', Nat.le_of_lt_succ a.isLt, hgab.symm⟩

/-- Shifting a repeat forward along an orbit: `f^[μ] x₀ = f^[μ + λ] x₀ → ∀ k ≥ μ, f^[k] x₀ = f^[k + λ] x₀`. -/
theorem orbit_periodic_shift {α : Type*} (f : α → α) (x₀ : α) {μ lam : ℕ}
    (hrep : f^[μ] x₀ = f^[μ + lam] x₀) :
    ∀ k : ℕ, μ ≤ k → f^[k] x₀ = f^[k + lam] x₀ := by
  intro k hk
  obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le hk
  clear hk
  induction d with
  | zero =>
    simpa using hrep
  | succ n ih =>
    have h1 : μ + (n + 1) = (μ + n) + 1 := by omega
    have h2 : μ + (n + 1) + lam = (μ + n + lam) + 1 := by omega
    rw [h2, h1, Function.iterate_succ_apply', Function.iterate_succ_apply', ih]

/-- Full periodicity for arbitrary multiples of `λ`: `∀ k ≥ μ, ∀ q, f^[k + q * λ] x₀ = f^[k] x₀`. -/
theorem orbit_periodic_mul {α : Type*} (f : α → α) (x₀ : α) {μ lam : ℕ}
    (hrep : f^[μ] x₀ = f^[μ + lam] x₀) {k : ℕ} (hk : μ ≤ k) (q : ℕ) :
    f^[k + q * lam] x₀ = f^[k] x₀ := by
  induction q with
  | zero => simp
  | succ m ih =>
    have hstep : k + (m + 1) * lam = (k + m * lam) + lam := by ring
    rw [hstep, ← orbit_periodic_shift f x₀ hrep (k + m * lam) (by omega), ih]

/-- **Floyd Tortoise-and-Hare Cycle Detection Correctness:**
If `f^[μ] x₀ = f^[μ + λ] x₀` with `λ > 0`, then at `t = (μ / λ + 1) * λ` we have
`μ < t ≤ μ + λ` and `f^[t] x₀ = f^[2 * t] x₀`. -/
theorem floyd_collision_exists {α : Type*} (f : α → α) (x₀ : α) {μ lam : ℕ}
    (hlam : 0 < lam) (hrep : f^[μ] x₀ = f^[μ + lam] x₀) :
    ∃ t : ℕ, 0 < t ∧ μ < t ∧ t ≤ μ + lam ∧ f^[t] x₀ = f^[2 * t] x₀ := by
  set q := μ / lam + 1
  set t := q * lam
  have hmod : μ = lam * (μ / lam) + μ % lam := (Nat.div_add_mod μ lam).symm
  have hrem : μ % lam < lam := Nat.mod_lt μ hlam
  have hμ_lt : μ < t := by
    have : t = lam * (μ / lam) + lam := by simp only [t, q]; ring
    omega
  have ht_le : t ≤ μ + lam := by
    have : t = lam * (μ / lam) + lam := by simp only [t, q]; ring
    omega
  refine ⟨t, by omega, hμ_lt, ht_le, ?_⟩
  have h2t : 2 * t = t + q * lam := by simp only [t]; ring
  rw [h2t, orbit_periodic_mul f x₀ hrep (le_of_lt hμ_lt) q]

/-- **Brent Power-of-Two Cycle Detection Correctness:**
For any orbit with tail `μ` and period `λ`, there exists a power of two `p = 2 ^ k ≥ μ`
such that `f^[p] x₀ = f^[p + λ] x₀`. -/
theorem brent_collision_at_power_of_two {α : Type*} (f : α → α) (x₀ : α) {μ lam : ℕ}
    (hrep : f^[μ] x₀ = f^[μ + lam] x₀) :
    ∃ k : ℕ, μ ≤ 2 ^ k ∧ f^[2 ^ k] x₀ = f^[2 ^ k + lam] x₀ := by
  have hle : μ ≤ 2 ^ μ := le_of_lt (Nat.lt_two_pow_self)
  exact ⟨μ, hle, orbit_periodic_shift f x₀ hrep (2 ^ μ) hle⟩

end CycleFinding

/-! ## Section 2: Distinguished-Point Coalescence & Quotient DLP Extraction -/

section DPAndExtraction

/-- **Permanent Coalescence:** once two walks collide (`f^[i] x₀ = f^[j] y₀`), they stay identical forever. -/
theorem dp_permanent_coalescence {α : Type*} (f : α → α) {x₀ y₀ : α} {i j : ℕ}
    (hcol : f^[i] x₀ = f^[j] y₀) (d : ℕ) :
    f^[i + d] x₀ = f^[j + d] y₀ := by
  induction d with
  | zero => simpa using hcol
  | succ n ih =>
    have h1 : i + (n + 1) = (i + n) + 1 := by omega
    have h2 : j + (n + 1) = (j + n) + 1 := by omega
    rw [h1, h2, Function.iterate_succ_apply', Function.iterate_succ_apply', ih]

/-- **Distinguished-Point Shared Termination:** if walk 1 hits a distinguished point `DP` at
distance `d` after colliding with walk 2, then walk 2 hits the exact same distinguished point. -/
theorem dp_shared_termination {α : Type*} (f : α → α) (isDP : α → Prop)
    {x₀ y₀ : α} {i j d : ℕ} (hcol : f^[i] x₀ = f^[j] y₀)
    (hdp : isDP (f^[i + d] x₀)) :
    isDP (f^[j + d] y₀) ∧ f^[j + d] y₀ = f^[i + d] x₀ := by
  have heq := (dp_permanent_coalescence f hcol d).symm
  exact ⟨heq ▸ hdp, heq⟩

/-- **Quotient-Automorphism DLP Extraction in `ZMod r` (`r` prime):**
If `a₁ + b₁ * k = c * (a₂ + b₂ * k)` in `ZMod r` and `c * b₂ - b₁ ≠ 0`, then
`k = (a₁ - c * a₂) / (c * b₂ - b₁)`. -/
theorem rho_quotient_dlp_extract_zmod {r : ℕ} [Fact r.Prime]
    {a₁ b₁ a₂ b₂ c k : ZMod r}
    (hcol : a₁ + b₁ * k = c * (a₂ + b₂ * k)) (hden : c * b₂ - b₁ ≠ 0) :
    k = (a₁ - c * a₂) / (c * b₂ - b₁) := by
  rw [eq_div_iff hden]
  linear_combination -hcol

/-- Standard (`c = 1`) Pollard rho DLP extraction in `ZMod r`. -/
theorem rho_dlp_extract_zmod {r : ℕ} [Fact r.Prime]
    {a₁ b₁ a₂ b₂ k : ZMod r}
    (hcol : a₁ + b₁ * k = a₂ + b₂ * k) (hden : b₂ - b₁ ≠ 0) :
    k = (a₁ - a₂) / (b₂ - b₁) := by
  have hc : a₁ + b₁ * k = 1 * (a₂ + b₂ * k) := by simpa using hcol
  have hd : (1 : ZMod r) * b₂ - b₁ ≠ 0 := by simpa using hden
  simpa using rho_quotient_dlp_extract_zmod hc hd

/-- **Group-Level Soundness of Quotient-Class Collision Extraction:**
In any `[AddCommGroup G]` with generator `P` of prime additive order `r`, `Q = k • P`, and
class collision `a₁ • P + b₁ • Q = c • (a₂ • P + b₂ • Q)`, the discrete log `k mod r` is
uniquely recovered as `((a₁ : ZMod r) - c * a₂) / (c * b₂ - b₁)` whenever `c * b₂ - b₁ ≠ 0`. -/
theorem rho_quotient_dlp_group_sound {G : Type*} [AddCommGroup G]
    {r : ℕ} [Fact r.Prime] {P Q : G} {a₁ b₁ a₂ b₂ c k : ℕ}
    (hord : addOrderOf P = r) (hQ : Q = k • P)
    (hcol : a₁ • P + b₁ • Q = c • (a₂ • P + b₂ • Q))
    (hden : ((c : ZMod r) * (b₂ : ZMod r) - (b₁ : ZMod r)) ≠ 0) :
    (k : ZMod r) = ((a₁ : ZMod r) - (c : ZMod r) * (a₂ : ZMod r)) /
      ((c : ZMod r) * (b₂ : ZMod r) - (b₁ : ZMod r)) := by
  have hlhs : a₁ • P + b₁ • Q = (a₁ + b₁ * k) • P := by
    rw [hQ, ← mul_nsmul', ← add_nsmul]
  have hrhs : c • (a₂ • P + b₂ • Q) = (c * (a₂ + b₂ * k)) • P := by
    rw [hQ, ← mul_nsmul', ← add_nsmul, ← mul_nsmul']
  rw [hlhs, hrhs] at hcol
  have hmodeq : a₁ + b₁ * k ≡ c * (a₂ + b₂ * k) [MOD r] := by
    rw [← hord]
    exact nsmul_eq_nsmul_iff_modEq.mp hcol
  have hzmod : ((a₁ + b₁ * k : ℕ) : ZMod r) = ((c * (a₂ + b₂ * k) : ℕ) : ZMod r) :=
    (ZMod.natCast_eq_natCast_iff _ _ r).mpr hmodeq
  push_cast at hzmod
  exact rho_quotient_dlp_extract_zmod hzmod hden

end DPAndExtraction

/-! ## Section 3: Multi-Target Shared-Table Optimal Balance & Cross-Family Barriers -/

section MultiTargetBarriers

/-- **Multi-Target Shared-Table AM-GM Lower Bound (`multi_target_cost_lower_bound`):**
For any `M > 0`, `N > 0`, and table size `D > 0`, `D + M * N / D ≥ 2 * √(M * N)`. -/
theorem multi_target_cost_lower_bound {M N D : ℝ} (hM : 0 < M) (hN : 0 < N) (hD : 0 < D) :
    2 * Real.sqrt (M * N) ≤ D + M * N / D := by
  have hMN : 0 ≤ M * N := le_of_lt (mul_pos hM hN)
  have hsq : 0 ≤ (D - Real.sqrt (M * N)) ^ 2 := sq_nonneg _
  have hsqrt_sq : (Real.sqrt (M * N)) ^ 2 = M * N := Real.sq_sqrt hMN
  have hnum : 2 * Real.sqrt (M * N) * D ≤ D ^ 2 + M * N := by nlinarith
  have hrew : D + M * N / D = (D ^ 2 + M * N) / D := by
    field_simp [ne_of_gt hD]
  rw [hrew, le_div_iff₀ hD]
  exact hnum

/-- **Exact Optimum Characterization:** `D + M * N / D = 2 * √(M * N) ↔ D = √(M * N)`. -/
theorem multi_target_cost_eq_iff {M N D : ℝ} (hM : 0 < M) (hN : 0 < N) (hD : 0 < D) :
    D + M * N / D = 2 * Real.sqrt (M * N) ↔ D = Real.sqrt (M * N) := by
  have hMN : 0 ≤ M * N := le_of_lt (mul_pos hM hN)
  have hsqrt_sq : (Real.sqrt (M * N)) ^ 2 = M * N := Real.sq_sqrt hMN
  have hrew : D + M * N / D = (D ^ 2 + M * N) / D := by
    field_simp [ne_of_gt hD]
  rw [hrew, div_eq_iff (ne_of_gt hD)]
  constructor
  · intro heq
    have hsq0 : (D - Real.sqrt (M * N)) ^ 2 = 0 := by nlinarith
    exact sub_eq_zero.mp (sq_eq_zero_iff.mp hsq0)
  · intro hDeq
    rw [hDeq]
    nlinarith [hsqrt_sq]

/-- **Per-Target Amortization Barrier:**
`(D + M * N / D) / M ≥ 2 * √(N / M)`, proving `M^(-1/2)` amortization without beating `Ω(√N)`. -/
theorem multi_target_per_target_lower_bound {M N D : ℝ} (hM : 0 < M) (hN : 0 < N) (hD : 0 < D) :
    2 * Real.sqrt (N / M) ≤ (D + M * N / D) / M := by
  have hbase := multi_target_cost_lower_bound hM hN hD
  have hsqrt : Real.sqrt (N / M) = Real.sqrt (M * N) / M := by
    have h1 : Real.sqrt (M * N) / M = Real.sqrt (M * N) / Real.sqrt (M ^ 2) := by
      rw [Real.sqrt_sq (le_of_lt hM)]
    rw [h1, ← Real.sqrt_div (le_of_lt (mul_pos hM hN))]
    congr 1
    field_simp [ne_of_gt hM]
  rw [hsqrt]
  have hrew : 2 * (Real.sqrt (M * N) / M) = (2 * Real.sqrt (M * N)) / M := by ring
  rw [hrew]
  exact div_le_div_of_nonneg_right hbase (le_of_lt hM)

/-- **Exact Cross-Family `√3` Scaling Law (`negation` vs `G₆`):**
When `N_neg = 3 * N_G6` (`M, N_G6 > 0`), `2 * √(M * N_neg) = √3 * (2 * √(M * N_G6))`. -/
theorem cross_family_sqrt3_ratio {M N_G6 : ℝ} (hM : 0 < M) (hN : 0 < N_G6) :
    2 * Real.sqrt (M * (3 * N_G6)) = Real.sqrt 3 * (2 * Real.sqrt (M * N_G6)) := by
  have hre : M * (3 * N_G6) = 3 * (M * N_G6) := by ring
  rw [hre, Real.sqrt_mul (by norm_num : (0 : ℝ) ≤ 3)]
  ring

/-- **Restart-Corrected Cost Barrier:**
For any hit probability `0 < p_hit ≤ 1`,
`2 * √(M * N) ≤ 2 * √(M * N / p_hit) ≤ D + M * (N / D) / p_hit`. -/
theorem restart_corrected_cost_lower_bound {M N D p_hit : ℝ}
    (hM : 0 < M) (hN : 0 < N) (hD : 0 < D) (hp0 : 0 < p_hit) (hp1 : p_hit ≤ 1) :
    2 * Real.sqrt (M * N) ≤ 2 * Real.sqrt (M * N / p_hit) ∧
    2 * Real.sqrt (M * N / p_hit) ≤ D + M * (N / D) / p_hit := by
  constructor
  · have hle : M * N ≤ M * N / p_hit := by
      rw [le_div_iff₀ hp0]
      nlinarith [mul_pos hM hN]
    have hs := Real.sqrt_le_sqrt hle
    linarith
  · have hnp : 0 < N / p_hit := div_pos hN hp0
    have hbase := multi_target_cost_lower_bound hM hnp hD
    have heq1 : M * (N / p_hit) = M * N / p_hit := by ring
    have heq2 : (M * N / p_hit) / D = M * (N / D) / p_hit := by ring
    rw [heq1, heq2] at hbase
    exact hbase

end MultiTargetBarriers

/-! ## Section 4: Exact Hit-Probability Sandwich Bounds (Bernoulli & Exponential) -/

section HitProbabilityBounds

/-- **Bernoulli Upper Bound on Cumulative Hit Probability:**
For `0 ≤ x ≤ 1` and every `n : ℕ`, `1 - (1 - x)^n ≤ n * x`. -/
theorem bernoulli_hit_upper_bound {x : ℝ} (hx0 : 0 ≤ x) (hx1 : x ≤ 1) (n : ℕ) :
    1 - (1 - x) ^ n ≤ (n : ℝ) * x := by
  induction n with
  | zero => simp
  | succ k ih =>
    push_cast
    have hpow_ge : 0 ≤ (1 - x) ^ k := pow_nonneg (by linarith) k
    have hpow_le : (1 - x) ^ k ≤ 1 := pow_le_one₀ (by linarith) (by linarith)
    rw [pow_succ]
    nlinarith

/-- **Exponential Lower Bound on Cumulative Hit Probability:**
For `0 ≤ x ≤ 1` and every `n : ℕ`, `1 - exp(-n * x) ≤ 1 - (1 - x)^n`. -/
theorem exp_hit_lower_bound {x : ℝ} (_hx0 : 0 ≤ x) (hx1 : x ≤ 1) (n : ℕ) :
    1 - Real.exp (-(n : ℝ) * x) ≤ 1 - (1 - x) ^ n := by
  have h1 : 1 - x ≤ Real.exp (-x) := by
    have := Real.add_one_le_exp (-x)
    linarith
  have hexp : (Real.exp (-x)) ^ n = Real.exp (-(n : ℝ) * x) := by
    induction n with
    | zero => simp
    | succ k ih =>
      rw [pow_succ, ih, ← Real.exp_add]
      congr 1
      push_cast
      ring
  have hpow : (1 - x) ^ n ≤ (Real.exp (-x)) ^ n :=
    pow_le_pow_left₀ (by linarith) h1 n
  rw [hexp] at hpow
  linarith

private lemma prod_one_sub_bounds {ι : Type*} [DecidableEq ι] (s : Finset ι) (p : ι → ℝ)
    (hp0 : ∀ i ∈ s, 0 ≤ p i) (hp1 : ∀ i ∈ s, p i ≤ 1) :
    0 ≤ s.prod (fun i => 1 - p i) ∧ s.prod (fun i => 1 - p i) ≤ 1 := by
  induction s using Finset.induction_on with
  | empty => simp
  | @insert b u hb ihu =>
    rw [Finset.prod_insert hb]
    have hb0 : 0 ≤ p b := hp0 b (Finset.mem_insert_self b u)
    have hb1 : p b ≤ 1 := hp1 b (Finset.mem_insert_self b u)
    rcases ihu (fun i hi => hp0 i (Finset.mem_insert_of_mem hi))
               (fun i hi => hp1 i (Finset.mem_insert_of_mem hi)) with ⟨hu0, hu1⟩
    exact ⟨mul_nonneg (by linarith) hu0, by nlinarith⟩

/-- **General Finite Union Bound:**
For any finite set `s` and probabilities `0 ≤ p i ≤ 1`,
`1 - ∏ i ∈ s, (1 - p i) ≤ ∑ i ∈ s, p i`. -/
theorem one_sub_prod_le_sum {ι : Type*} [DecidableEq ι] (s : Finset ι) (p : ι → ℝ)
    (hp0 : ∀ i ∈ s, 0 ≤ p i) (hp1 : ∀ i ∈ s, p i ≤ 1) :
    1 - s.prod (fun i => 1 - p i) ≤ s.sum p := by
  induction s using Finset.induction_on with
  | empty => simp
  | @insert a t ha ih =>
    rw [Finset.prod_insert ha, Finset.sum_insert ha]
    have ha0 : 0 ≤ p a := hp0 a (Finset.mem_insert_self a t)
    have ha1 : p a ≤ 1 := hp1 a (Finset.mem_insert_self a t)
    have ht_ih : 1 - t.prod (fun i => 1 - p i) ≤ t.sum p :=
      ih (fun i hi => hp0 i (Finset.mem_insert_of_mem hi))
         (fun i hi => hp1 i (Finset.mem_insert_of_mem hi))
    have ht_bounds := prod_one_sub_bounds t p
      (fun i hi => hp0 i (Finset.mem_insert_of_mem hi))
      (fun i hi => hp1 i (Finset.mem_insert_of_mem hi))
    have ht_prod_ge : 0 ≤ t.prod (fun i => 1 - p i) := ht_bounds.1
    have ht_prod_le : t.prod (fun i => 1 - p i) ≤ 1 := ht_bounds.2
    nlinarith

end HitProbabilityBounds

end PollardRhoBarriers
