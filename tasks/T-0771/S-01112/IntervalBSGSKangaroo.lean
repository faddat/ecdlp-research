import Mathlib.Data.Finset.Card
import Mathlib.Data.Finset.Image
import Mathlib.GroupTheory.OrderOfElement
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic

/-!
# Interval ECDLP: Shanks Baby-Step Giant-Step (Classical & Negation-Halved),
# Unconditional Space–Time Product Barriers, and Pollard's Kangaroo Soundness

Zero-sorry Lean 4 formalization proving unconditionally over arbitrary `AddCommGroup G`:
1. **Classical Interval BSGS (`bsgs_interval_completeness`, `bsgs_recovery_sound`,
   `bsgs_recovery_unique`):** Exact completeness, soundness, and uniqueness modulo
   `addOrderOf P` for any interval `[L, L + W)` covered by `m * t ≥ W`.
2. **Negation-Enhanced Symmetric Interval BSGS (`negation_bsgs_completeness`,
   `negation_bsgs_sound`, `negation_bsgs_cost_am_gm`):** Using free point negation `±j • P`
   with giant-step stride `2*m + 1`, covering `[L, L + (2*m + 1) * t)` and improving total
   work from `2 * √W` to `√(2 * W)`.
3. **Unconditional Space–Time Product Barriers (`bsgs_space_time_product_lower_bound`,
   `bsgs_total_work_lower_bound`, `automorphism_bsgs_space_time_barrier`):**
   Any baby table `A` (`|A| = S`) and giant query set `B` (`|B| = T`) covering an interval
   of `W` exponents via differences `B - A` MUST satisfy `W ≤ S * T` and `2 * √W ≤ S + T`;
   with an order-`m` automorphism group `U` (`m = 2` negation, `m = 6` for `j = 0`),
   `W ≤ m * S * T` and `2 * √(W / m) ≤ S + T`.
4. **Pollard's Kangaroo (Tame–Wild) Formalization (`tame_kangaroo_invariant`,
   `wild_kangaroo_invariant`, `kangaroo_coalesce_forever`, `kangaroo_collision_sound`,
   `kangaroo_collision_unique`, `kangaroo_step_am_gm`):**
   Exact tame/wild distance invariants, permanent coalescence once trajectories meet,
   exact discrete-log recovery soundness & uniqueness, and exact AM–GM jump-mean optimization
   `2 * √W ≤ W / (2 * μ) + 2 * μ` attained at `μ* = √W / 2`.
-/

namespace IntervalBSGSKangaroo

/-! ## Section 1: Classical Shanks Baby-Step Giant-Step on `[L, L + W)` -/

section BSGS

variable {G : Type*} [AddCommGroup G]

/-- **BSGS Completeness:** If `Q = n • P` with `L ≤ n < L + W` and `W ≤ m * t` (`0 < m`),
    then there exist giant-step index `i < t` and baby-step index `j < m` such that
    `Q - (L + (i * m : ℕ)) • P = j • P`. -/
theorem bsgs_interval_completeness {P Q : G} {L n : ℤ} {W m t : ℕ}
    (hm : 0 < m) (hcov : W ≤ m * t)
    (hlo : L ≤ n) (hhi : n < L + (W : ℤ))
    (hQ : Q = n • P) :
    ∃ i < t, ∃ j < m, Q - (L + ((i * m : ℕ) : ℤ)) • P = (j : ℤ) • P := by
  set d : ℕ := (n - L).toNat
  have hd_eq : (d : ℤ) = n - L := Int.toNat_of_nonneg (by linarith)
  have hd_lt_W : d < W := by omega
  have hd_lt_mt : d < m * t := lt_of_lt_of_le hd_lt_W hcov
  refine ⟨d / m, ?_, d % m, Nat.mod_lt d hm, ?_⟩
  · exact (Nat.div_lt_iff_lt_mul hm).mpr (by linarith : d < t * m)
  · have hdiv : m * (d / m) + d % m = d := Nat.div_add_mod d m
    have hn_eq : n = L + (((d / m * m : ℕ) : ℤ)) + ((d % m : ℕ) : ℤ) := by
      have : ((d / m * m : ℕ) : ℤ) + ((d % m : ℕ) : ℤ) = (d : ℤ) := by
        exact_mod_cast (by linarith : d / m * m + d % m = d)
      linarith
    rw [hQ, hn_eq, add_zsmul, add_sub_cancel_left]

/-- **BSGS Recovery Soundness:** Any baby-giant match `Q - (L + i*m) • P = j • P`
    recovers `n_rec = L + i*m + j` satisfying `n_rec • P = Q`. -/
theorem bsgs_recovery_sound {P Q : G} {L : ℤ} {i m j : ℕ}
    (hmatch : Q - (L + ((i * m : ℕ) : ℤ)) • P = (j : ℤ) • P) :
    (L + ((i * m : ℕ) : ℤ) + (j : ℤ)) • P = Q := by
  rw [add_zsmul, ← hmatch, add_sub_cancel]

/-- Exact uniqueness of `ℤ`-scalar multiplication modulo `addOrderOf P` on any interval
    of width `< r = addOrderOf P`. -/
theorem zsmul_eq_iff_eq_of_interval {P : G} {r : ℕ} {a n₁ n₂ : ℤ}
    (hord : addOrderOf P = r)
    (h1_lo : a ≤ n₁) (h1_hi : n₁ < a + (r : ℤ))
    (h2_lo : a ≤ n₂) (h2_hi : n₂ < a + (r : ℤ))
    (heq : n₁ • P = n₂ • P) :
    n₁ = n₂ := by
  have hsub : (n₁ - n₂) • P = 0 := by rw [sub_zsmul, heq]; abel
  have hdvd : (r : ℤ) ∣ (n₁ - n₂) := by
    rw [← hord]
    exact addOrderOf_dvd_iff_zsmul_eq_zero.mpr hsub
  rcases hdvd with ⟨k, hk⟩
  have hlt : -(r : ℤ) < n₁ - n₂ ∧ n₁ - n₂ < (r : ℤ) := ⟨by linarith, by linarith⟩
  have hk0 : k = 0 := by
    by_contra hne
    have h1 : 1 ≤ k ∨ k ≤ -1 := by omega
    rcases h1 with hpos | hneg
    · have : (r : ℤ) ≤ (r : ℤ) * k := by nlinarith
      linarith
    · have : (r : ℤ) * k ≤ -(r : ℤ) := by nlinarith
      linarith
  rw [hk0, mul_zero] at hk
  linarith

/-- **BSGS Uniqueness:** If `Q = n • P` with `n ∈ [L, L + W)`, `W ≤ r = addOrderOf P`, and
    the recovered scalar `n_rec = L + i*m + j` lies in `[L, L + r)`, then `n_rec = n`. -/
theorem bsgs_recovery_unique {P Q : G} {L n : ℤ} {r W i m j : ℕ}
    (hord : addOrderOf P = r) (hWr : W ≤ r)
    (hlo : L ≤ n) (hhi : n < L + (W : ℤ))
    (hrec_hi : (i * m + j : ℕ) < r)
    (hQ : Q = n • P)
    (hmatch : Q - (L + ((i * m : ℕ) : ℤ)) • P = (j : ℤ) • P) :
    L + ((i * m : ℕ) : ℤ) + (j : ℤ) = n := by
  have hsound := bsgs_recovery_sound hmatch
  rw [hQ] at hsound
  exact zsmul_eq_iff_eq_of_interval hord
    (by omega) (by omega) hlo (by omega) hsound

/-! ## Section 2: Negation-Enhanced Interval BSGS (Stride `2*m + 1`) -/

/-- **Negation-Enhanced BSGS Completeness:** Storing only `{0, 1, ..., m} • P` and checking
    both `+` and `-` against giant steps of stride `2*m + 1` covers `[L, L + (2*m + 1) * t)`. -/
theorem negation_bsgs_completeness {P Q : G} {L n : ℤ} {m t : ℕ}
    (hlo : L ≤ n) (hhi : n < L + (((2 * m + 1) * t : ℕ) : ℤ))
    (hQ : Q = n • P) :
    ∃ i < t, ∃ j ≤ m, ∃ sgn : ℤ, (sgn = 1 ∨ sgn = -1) ∧
      Q - (L + (m : ℤ) + ((i * (2 * m + 1) : ℕ) : ℤ)) • P = (sgn * (j : ℤ)) • P := by
  set stride : ℕ := 2 * m + 1
  have hstr_pos : 0 < stride := by omega
  set d : ℕ := (n - L).toNat
  have hd_eq : (d : ℤ) = n - L := Int.toNat_of_nonneg (by linarith)
  have hd_lt : d < stride * t := by omega
  set i : ℕ := d / stride
  set rem : ℕ := d % stride
  have hi_lt : i < t := (Nat.div_lt_iff_lt_mul hstr_pos).mpr (by linarith : d < t * stride)
  have hrem_lt : rem < 2 * m + 1 := Nat.mod_lt d hstr_pos
  have hdiv : stride * i + rem = d := Nat.div_add_mod d stride
  by_cases hge : m ≤ rem
  · refine ⟨i, hi_lt, rem - m, by omega, 1, Or.inl rfl, ?_⟩
    have hn_eq : n = L + (m : ℤ) + ((i * stride : ℕ) : ℤ) + (1 * ((rem - m : ℕ) : ℤ)) := by
      have hcast : ((i * stride : ℕ) : ℤ) + (rem : ℤ) = (d : ℤ) := by
        exact_mod_cast (by linarith : i * stride + rem = d)
      have hsub : ((rem - m : ℕ) : ℤ) = (rem : ℤ) - (m : ℤ) := Nat.cast_sub hge
      linarith
    rw [hQ, hn_eq, add_zsmul, add_sub_cancel_left]
  · refine ⟨i, hi_lt, m - rem, by omega, -1, Or.inr rfl, ?_⟩
    have hle : rem ≤ m := by omega
    have hn_eq : n = L + (m : ℤ) + ((i * stride : ℕ) : ℤ) + (-1 * ((m - rem : ℕ) : ℤ)) := by
      have hcast : ((i * stride : ℕ) : ℤ) + (rem : ℤ) = (d : ℤ) := by
        exact_mod_cast (by linarith : i * stride + rem = d)
      have hsub : ((m - rem : ℕ) : ℤ) = (m : ℤ) - (rem : ℤ) := Nat.cast_sub hle
      linarith
    rw [hQ, hn_eq, add_zsmul, add_sub_cancel_left]

/-- **Negation-Enhanced BSGS Recovery Soundness:** Either `+j • P` or `-j • P` match recovers
    exact `n_rec = L + m + i*(2*m + 1) + sgn*j` satisfying `n_rec • P = Q`. -/
theorem negation_bsgs_sound {P Q : G} {L sgn : ℤ} {i m j : ℕ}
    (hmatch : Q - (L + (m : ℤ) + ((i * (2 * m + 1) : ℕ) : ℤ)) • P = (sgn * (j : ℤ)) • P) :
    (L + (m : ℤ) + ((i * (2 * m + 1) : ℕ) : ℤ) + sgn * (j : ℤ)) • P = Q := by
  rw [add_zsmul, ← hmatch, add_sub_cancel]

/-- Exact AM–GM cost comparison: negation-enhanced BSGS (`2 * S * T ≥ W`) achieves
    `S + T ≥ √(2 * W)`, beating classical BSGS (`2 * √W`) by exact factor `√2`. -/
theorem negation_bsgs_cost_am_gm {W S T : ℝ} (hW : 0 ≤ W) (hS : 0 ≤ S) (hT : 0 ≤ T)
    (hcov : W ≤ 2 * S * T) :
    Real.sqrt (2 * W) ≤ S + T := by
  have hsq : 2 * W ≤ (S + T) ^ 2 := by nlinarith [sq_nonneg (S - T)]
  have h1 : Real.sqrt (2 * W) ≤ Real.sqrt ((S + T) ^ 2) := Real.sqrt_le_sqrt hsq
  rwa [Real.sqrt_sq (by linarith)] at h1

end BSGS

/-! ## Section 3: Unconditional Space–Time Product Barriers (`S * T ≥ W / m`) -/

section SpaceTimeBarrier

/-- Cardinality of the difference image `B - A` is at most `A.card * B.card`. -/
theorem card_diff_image_le_mul (A B : Finset ℤ) :
    ((B ×ˢ A).image (fun p => p.1 - p.2)).card ≤ A.card * B.card := by
  calc ((B ×ˢ A).image (fun p => p.1 - p.2)).card
      ≤ (B ×ˢ A).card := Finset.card_image_le
    _ = B.card * A.card := Finset.card_product B A
    _ = A.card * B.card := mul_comm _ _

/-- **Unconditional Classical BSGS Space–Time Product Barrier:**
    If baby-step set `A` (`|A| = S`) and giant-step set `B` (`|B| = T`) cover a target
    exponent set `I` of cardinality `W` via differences `B - A`, then `W ≤ S * T`. -/
theorem bsgs_space_time_product_lower_bound (I A B : Finset ℤ)
    (hcov : I ⊆ (B ×ˢ A).image (fun p => p.1 - p.2)) :
    I.card ≤ A.card * B.card :=
  le_trans (Finset.card_le_card hcov) (card_diff_image_le_mul A B)

/-- **Unconditional Classical BSGS Total-Work Lower Bound (`S + T ≥ 2 * √W`):** -/
theorem bsgs_total_work_lower_bound (I A B : Finset ℤ)
    (hcov : I ⊆ (B ×ˢ A).image (fun p => p.1 - p.2)) :
    2 * Real.sqrt (I.card : ℝ) ≤ (A.card : ℝ) + (B.card : ℝ) := by
  have hprod : (I.card : ℝ) ≤ (A.card : ℝ) * (B.card : ℝ) := by
    exact_mod_cast bsgs_space_time_product_lower_bound I A B hcov
  have hsq : 4 * (I.card : ℝ) ≤ ((A.card : ℝ) + (B.card : ℝ)) ^ 2 := by
    nlinarith [sq_nonneg ((A.card : ℝ) - (B.card : ℝ))]
  have h1 : Real.sqrt (4 * (I.card : ℝ)) ≤ Real.sqrt (((A.card : ℝ) + (B.card : ℝ)) ^ 2) :=
    Real.sqrt_le_sqrt hsq
  have hnn : (0 : ℝ) ≤ (A.card : ℝ) + (B.card : ℝ) := by positivity
  rw [Real.sqrt_sq hnn, Real.sqrt_mul (by norm_num : (0 : ℝ) ≤ 4)] at h1
  have h4 : Real.sqrt 4 = 2 := by
    rw [show (4 : ℝ) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
  rwa [h4] at h1

/-- **Unconditional Automorphism-Assisted BSGS Space–Time Barrier (`W ≤ |U| * S * T`):**
    Even with an automorphism scalar set `U` (e.g. `|U| = 2` for negation `{±1}`, or `|U| = 6`
    for `j = 0` `G₆`), any baby table `A` (`|A| = S`) and giant query set `B` (`|B| = T`)
    covering `I` via `{b - u * a : u ∈ U, a ∈ A, b ∈ B}` satisfies `|I| ≤ |U| * |A| * |B|`
    and `2 * √(|I| / |U|) ≤ |A| + |B|`. -/
theorem automorphism_bsgs_space_time_barrier (I U A B : Finset ℤ)
    (hcov : I ⊆ ((U ×ˢ B) ×ˢ A).image (fun p => p.1.2 - p.1.1 * p.2)) :
    I.card ≤ U.card * A.card * B.card := by
  calc I.card
      ≤ (((U ×ˢ B) ×ˢ A).image (fun p => p.1.2 - p.1.1 * p.2)).card := Finset.card_le_card hcov
    _ ≤ ((U ×ˢ B) ×ˢ A).card := Finset.card_image_le
    _ = (U.card * B.card) * A.card := by rw [Finset.card_product, Finset.card_product]
    _ = U.card * A.card * B.card := by ring

theorem automorphism_bsgs_total_work_lower_bound (I U A B : Finset ℤ) (hU : 0 < U.card)
    (hcov : I ⊆ ((U ×ˢ B) ×ˢ A).image (fun p => p.1.2 - p.1.1 * p.2)) :
    2 * Real.sqrt ((I.card : ℝ) / (U.card : ℝ)) ≤ (A.card : ℝ) + (B.card : ℝ) := by
  have hprod : (I.card : ℝ) ≤ (U.card : ℝ) * (A.card : ℝ) * (B.card : ℝ) := by
    exact_mod_cast automorphism_bsgs_space_time_barrier I U A B hcov
  have hU_pos : (0 : ℝ) < (U.card : ℝ) := Nat.cast_pos.mpr hU
  have hdiv : (I.card : ℝ) / (U.card : ℝ) ≤ (A.card : ℝ) * (B.card : ℝ) := by
    rw [div_le_iff₀ hU_pos]
    linarith
  have hsq : 4 * ((I.card : ℝ) / (U.card : ℝ)) ≤ ((A.card : ℝ) + (B.card : ℝ)) ^ 2 := by
    nlinarith [sq_nonneg ((A.card : ℝ) - (B.card : ℝ))]
  have h1 := Real.sqrt_le_sqrt hsq
  have hnn : (0 : ℝ) ≤ (A.card : ℝ) + (B.card : ℝ) := by positivity
  rw [Real.sqrt_sq hnn, Real.sqrt_mul (by norm_num : (0 : ℝ) ≤ 4)] at h1
  have h4 : Real.sqrt 4 = 2 := by
    rw [show (4 : ℝ) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
  rwa [h4] at h1

end SpaceTimeBarrier

/-! ## Section 4: Pollard's Kangaroo (Tame–Wild) Invariants, Coalescence & Optimization -/

section Kangaroo

variable {G : Type*} [AddCommGroup G]

/-- Deterministic kangaroo walk starting at point `X₀` with jump-size function `step : G → ℕ`. -/
def kangarooPt (P : G) (step : G → ℕ) (X₀ : G) : ℕ → G
  | 0 => X₀
  | k + 1 => kangarooPt P step X₀ k + (step (kangarooPt P step X₀ k) : ℤ) • P

/-- Cumulative scalar distance travelled by a kangaroo after `k` jumps. -/
def kangarooDist (P : G) (step : G → ℕ) (X₀ : G) : ℕ → ℕ
  | 0 => 0
  | k + 1 => kangarooDist P step X₀ k + step (kangarooPt P step X₀ k)

/-- General kangaroo walk invariant: `kangarooPt P step X₀ k = X₀ + (kangarooDist P step X₀ k) • P`. -/
theorem kangaroo_walk_invariant (P : G) (step : G → ℕ) (X₀ : G) (k : ℕ) :
    kangarooPt P step X₀ k = X₀ + (kangarooDist P step X₀ k : ℤ) • P := by
  induction k with
  | zero => simp [kangarooPt, kangarooDist]
  | succ n ih =>
    simp only [kangarooPt, kangarooDist, Nat.cast_add, add_zsmul]
    rw [ih, add_assoc]

/-- **Tame Kangaroo Invariant:** Starting at `b • P`, after `k` jumps the tame kangaroo sits at
    `(b + d_k) • P`. -/
theorem tame_kangaroo_invariant (P : G) (step : G → ℕ) (b : ℤ) (k : ℕ) :
    kangarooPt P step (b • P) k = (b + (kangarooDist P step (b • P) k : ℤ)) • P := by
  rw [kangaroo_walk_invariant, add_zsmul]

/-- **Wild Kangaroo Invariant:** Starting at `Q`, after `k` jumps the wild kangaroo sits at
    `Q + w_k • P`. -/
theorem wild_kangaroo_invariant (P Q : G) (step : G → ℕ) (k : ℕ) :
    kangarooPt P step Q k = Q + (kangarooDist P step Q k : ℤ) • P :=
  kangaroo_walk_invariant P step Q k

/-- **Permanent Coalescence Theorem:** Because both kangaroos share the deterministic step
    function `step : G → ℕ`, once `W_j = T_i` they coalesce forever: `W_{j + t} = T_{i + t}`
    for every `t : ℕ` (justifying trapping at a single final tame point or distinguished points). -/
theorem kangaroo_coalesce_forever (P : G) (step : G → ℕ) (X₀ Y₀ : G) {i j : ℕ}
    (hmeet : kangarooPt P step X₀ i = kangarooPt P step Y₀ j) (t : ℕ) :
    kangarooPt P step X₀ (i + t) = kangarooPt P step Y₀ (j + t) := by
  induction t with
  | zero => simpa using hmeet
  | succ m ih =>
    have hi : i + (m + 1) = (i + m) + 1 := by omega
    have hj : j + (m + 1) = (j + m) + 1 := by omega
    rw [hi, hj, kangarooPt, kangarooPt, ih]

/-- **Tame–Wild Collision Soundness:** Whenever the wild kangaroo hits any tame point
    `W_j = T_i`, the recovered scalar `n_rec = b + d_i - w_j` satisfies `n_rec • P = Q`. -/
theorem kangaroo_collision_sound {P Q : G} {step : G → ℕ} {b : ℤ} {i j : ℕ}
    (hcoll : kangarooPt P step Q j = kangarooPt P step (b • P) i) :
    (b + (kangarooDist P step (b • P) i : ℤ) - (kangarooDist P step Q j : ℤ)) • P = Q := by
  rw [wild_kangaroo_invariant, tame_kangaroo_invariant] at hcoll
  rw [sub_zsmul, ← hcoll]
  abel

/-- **Tame–Wild Collision Uniqueness:** If `Q = n • P` with `n` and `n_rec = b + d_i - w_j`
    both lying in an interval `[a, a + r)` of width `r = addOrderOf P`, then `n_rec = n`. -/
theorem kangaroo_collision_unique {P Q : G} {step : G → ℕ} {a b n : ℤ} {r i j : ℕ}
    (hord : addOrderOf P = r)
    (hn_lo : a ≤ n) (hn_hi : n < a + (r : ℤ))
    (hrec_lo : a ≤ b + (kangarooDist P step (b • P) i : ℤ) - (kangarooDist P step Q j : ℤ))
    (hrec_hi : b + (kangarooDist P step (b • P) i : ℤ) - (kangarooDist P step Q j : ℤ) < a + (r : ℤ))
    (hQ : Q = n • P)
    (hcoll : kangarooPt P step Q j = kangarooPt P step (b • P) i) :
    b + (kangarooDist P step (b • P) i : ℤ) - (kangarooDist P step Q j : ℤ) = n := by
  have hsound := (kangaroo_collision_sound hcoll).trans hQ
  exact zsmul_eq_iff_eq_of_interval hord hrec_lo hrec_hi hn_lo hn_hi hsound

/-- **General Kangaroo Mean-Jump AM–GM Optimization:** For positive constants `α, β > 0`
    and interval width `W > 0`, `W / (α * μ) + β * μ ≥ 2 * √((β / α) * W)` with exact
    equality at `μ* = √(W / (α * β))`. -/
theorem kangaroo_general_step_am_gm {W α β μ : ℝ}
    (hW : 0 ≤ W) (hα : 0 < α) (hβ : 0 < β) (hμ : 0 < μ) :
    2 * Real.sqrt ((β / α) * W) ≤ W / (α * μ) + β * μ := by
  have hrad_nn : 0 ≤ (β / α) * W := mul_nonneg (div_nonneg (le_of_lt hβ) (le_of_lt hα)) hW
  have hsq : Real.sqrt ((β / α) * W) ^ 2 = (β / α) * W := Real.sq_sqrt hrad_nn
  have hnonneg : 0 ≤ (β * μ - Real.sqrt ((β / α) * W)) ^ 2 := sq_nonneg _
  have hαμ : 0 < α * μ := mul_pos hα hμ
  have hkey : 2 * Real.sqrt ((β / α) * W) * (α * μ) ≤ W + β * α * μ ^ 2 := by
    have h1 : 2 * β * μ * Real.sqrt ((β / α) * W) ≤ β ^ 2 * μ ^ 2 + (β / α) * W := by nlinarith
    have h2 : α * (2 * β * μ * Real.sqrt ((β / α) * W)) ≤ α * (β ^ 2 * μ ^ 2 + (β / α) * W) :=
      mul_le_mul_of_nonneg_left h1 (le_of_lt hα)
    have hα_ne : α ≠ 0 := ne_of_gt hα
    have hsimp : α * (β ^ 2 * μ ^ 2 + (β / α) * W) = β * (W + β * α * μ ^ 2) := by
      field_simp [hα_ne]; ring
    rw [hsimp] at h2
    have h3 : β * (2 * Real.sqrt ((β / α) * W) * (α * μ)) ≤ β * (W + β * α * μ ^ 2) := by linarith
    exact le_of_mul_le_mul_left h3 hβ
  have hdiv := div_le_div_of_nonneg_right hkey (le_of_lt hαμ)
  have hαμ_ne : α * μ ≠ 0 := ne_of_gt hαμ
  have hlhs : 2 * Real.sqrt ((β / α) * W) * (α * μ) / (α * μ) = 2 * Real.sqrt ((β / α) * W) := by
    field_simp [hαμ_ne]
  have hrhs : (W + β * α * μ ^ 2) / (α * μ) = W / (α * μ) + β * μ := by
    field_simp [hαμ_ne]
  linarith

/-- **Pollard's Classic Kangaroo Constant (`2 * √W`):** Specializing `α = 2, β = 2`,
    `2 * √W ≤ W / (2 * μ) + 2 * μ` with exact attainment at `μ* = √W / 2`. -/
theorem kangaroo_classic_step_bound {W μ : ℝ} (hW : 0 ≤ W) (hμ : 0 < μ) :
    2 * Real.sqrt W ≤ W / (2 * μ) + 2 * μ := by
  have h := kangaroo_general_step_am_gm hW (by norm_num : (0 : ℝ) < 2) (by norm_num : (0 : ℝ) < 2) hμ
  norm_num at h
  exact h

theorem kangaroo_classic_step_optimal_eq {W : ℝ} (hW : 0 < W) :
    W / (2 * (Real.sqrt W / 2)) + 2 * (Real.sqrt W / 2) = 2 * Real.sqrt W := by
  have hs_pos : 0 < Real.sqrt W := Real.sqrt_pos.mpr hW
  have hs_ne : Real.sqrt W ≠ 0 := ne_of_gt hs_pos
  have hsq : Real.sqrt W * Real.sqrt W = W := Real.mul_self_sqrt (le_of_lt hW)
  field_simp [hs_ne]
  nlinarith

end Kangaroo

end IntervalBSGSKangaroo
