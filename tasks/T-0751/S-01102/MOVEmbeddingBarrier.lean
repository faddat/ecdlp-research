import Mathlib.Data.ZMod.Basic
import Mathlib.FieldTheory.Finite.Basic
import Mathlib.GroupTheory.OrderOfElement
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic

/-!
# MOV / Frey–Rück Pairing Reduction, Exact Embedding-Degree Criteria,
# and Balasubramanian–Koblitz Counting Barrier (Task T-0751)

Zero-sorry Lean 4 formalization establishing unconditionally:
1. **Bilinear Pairing ECDLP Transfer (`BilinearPairing`, `mov_pairing_transfers_dlog`,
   `mov_dlog_unique_mod_order`):** Any non-degenerate bilinear pairing `e : G × G → M` with
   `orderOf (e P P) = r` transfers `Q = n • P` to `e Q P = (e P P) ^ n` and preserves `n mod r`
   uniquely.
2. **Exact Embedding-Degree Theory (`embDeg p r := orderOf (p : ZMod r)`):**
   - `embedding_degree_dvd_iff`: `r ∣ (p ^ m - 1) ↔ embDeg p r ∣ m` (for prime `r ∤ p`).
   - `embedding_degree_dvd_pred`: `embDeg p r ∣ (r - 1)`.
   - `anomalous_never_embeds`: when `r = p` is prime, `¬ (r ∣ (p ^ m - 1))` for every `m ≥ 1`.
   - Exact small-`k` criteria: `k = 1` (`r ∣ p - 1`), supersingular trace-0 `k = 2` (`r ∣ p + 1`,
     `r ≥ 3`), `k = 3` (`r ∣ p^2 + p + 1`, `r ≥ 5`), `k = 4` (`r ∣ p^2 + 1`, `r ≥ 3`), and
     `k = 6` (`r ∣ p^2 - p + 1`, `r ≥ 5`).
3. **Unconditional Balasubramanian–Koblitz Counting Barrier:**
   For any `p ≥ 2`, `B ≥ 1`, `R_min ≥ 2`, and finite set `S` of primes `r ≥ R_min` with `¬ r ∣ p`
   and `embDeg p r ≤ B`:
   - `balasubramanian_koblitz_pow_bound`: `R_min ^ S.card ≤ p ^ (B * (B + 1) / 2)`.
   - `balasubramanian_koblitz_card_le_hasse`: whenever `p ≤ R_min ^ 2`, `S.card ≤ B * (B + 1)`.
   - `balasubramanian_koblitz_card_le_half`: whenever `p ≤ R_min`, `S.card ≤ B * (B + 1) / 2`.
   - `hasse_lower_sq_ge_p`: for every `p ≥ 7`, `p ≤ (p + 1 - 2 * Nat.sqrt p) ^ 2`.
4. **Subexponential NFS Crossover Barrier (`mov_beats_rho_implies_cubic_log_bound`,
   `mov_fails_when_embDeg_large`, `mov_embDeg_quad_log_bound`):**
   For `L_{p^k}(1/3, c)` to beat Pollard rho `√r = exp((1/2) ln r)` when `ln(k ln p) ≥ 1`,
   one must have `k * ln p < (ln r / (2 * c)) ^ 3` (and `k < (ln r)^2 / (4 * c^3)` when
   `(1/2) ln r ≤ ln p`).
-/

open scoped BigOperators

namespace MOVEmbeddingBarrier

/-! ## Section 1: Abstract Bilinear Pairing ECDLP Transfer -/

/-- An abstract bilinear pairing from an additive abelian group `G` to a multiplicative
    abelian group `M` (modeling the Weil or Tate pairing `E[r] × E[r] → μ_r(F_{p^k}ˣ)`). -/
structure BilinearPairing (G M : Type*) [AddCommGroup G] [CommGroup M] where
  pair : G → G → M
  pair_add_left : ∀ P₁ P₂ Q, pair (P₁ + P₂) Q = pair P₁ Q * pair P₂ Q
  pair_add_right : ∀ P Q₁ Q₂, pair P (Q₁ + Q₂) = pair P Q₁ * pair P Q₂

namespace BilinearPairing

variable {G M : Type*} [AddCommGroup G] [CommGroup M]

lemma pair_zero_left (e : BilinearPairing G M) (Q : G) : e.pair 0 Q = 1 := by
  have h := e.pair_add_left 0 0 Q
  rw [zero_add] at h
  have h1 : e.pair 0 Q * e.pair 0 Q = e.pair 0 Q * 1 := by rw [mul_one, ← h]
  exact mul_left_cancel h1

lemma pair_zero_right (e : BilinearPairing G M) (P : G) : e.pair P 0 = 1 := by
  have h := e.pair_add_right P 0 0
  rw [zero_add] at h
  have h1 : e.pair P 0 * e.pair P 0 = e.pair P 0 * 1 := by rw [mul_one, ← h]
  exact mul_left_cancel h1

theorem pair_nsmul_left (e : BilinearPairing G M) (n : ℕ) (P Q : G) :
    e.pair (n • P) Q = (e.pair P Q) ^ n := by
  induction n with
  | zero => simp [pair_zero_left]
  | succ k ih =>
    rw [succ_nsmul, e.pair_add_left, ih, pow_succ]

theorem pair_nsmul_right (e : BilinearPairing G M) (n : ℕ) (P Q : G) :
    e.pair P (n • Q) = (e.pair P Q) ^ n := by
  induction n with
  | zero => simp [pair_zero_right]
  | succ k ih =>
    rw [succ_nsmul, e.pair_add_right, ih, pow_succ]

theorem pair_nsmul_both (e : BilinearPairing G M) (a b : ℕ) (P Q : G) :
    e.pair (a • P) (b • Q) = (e.pair P Q) ^ (a * b) := by
  rw [e.pair_nsmul_left, e.pair_nsmul_right, ← pow_mul, mul_comm]

theorem pair_neg_left (e : BilinearPairing G M) (P Q : G) :
    e.pair (-P) Q = (e.pair P Q)⁻¹ := by
  apply eq_inv_of_mul_eq_one_left
  rw [← e.pair_add_left, neg_add_cancel, e.pair_zero_left]

theorem pair_zsmul_left (e : BilinearPairing G M) (z : ℤ) (P Q : G) :
    e.pair (z • P) Q = (e.pair P Q) ^ z := by
  cases z with
  | ofNat n => simp [e.pair_nsmul_left]
  | negSucc n =>
    rw [negSucc_zsmul, e.pair_neg_left, e.pair_nsmul_left, zpow_negSucc]

/-- MOV / Frey–Rück ECDLP transfer: if `Q = n • P`, then `e(Q, P) = e(P, P) ^ n`. -/
theorem mov_pairing_transfers_dlog (e : BilinearPairing G M) {P Q : G} {n : ℕ}
    (hQ : Q = n • P) :
    e.pair Q P = (e.pair P P) ^ n := by
  rw [hQ, e.pair_nsmul_left]

/-- Multiplicative power equality modulo exact element order. -/
lemma pow_eq_pow_iff_modEq {g : M} {r m n : ℕ} (hord : orderOf g = r) :
    g ^ m = g ^ n ↔ m ≡ n [MOD r] := by
  have aux : ∀ a b : ℕ, b ≤ a → (g ^ a = g ^ b ↔ a ≡ b [MOD r]) := by
    intro a b hle
    have hsub : g ^ a = g ^ b ↔ g ^ (a - b) = 1 := by
      constructor
      · intro h
        have h1 : g ^ (a - b) * g ^ b = 1 * g ^ b := by
          rw [← pow_add, Nat.sub_add_cancel hle, one_mul, h]
        exact mul_right_cancel h1
      · intro h
        calc g ^ a = g ^ (a - b + b) := by rw [Nat.sub_add_cancel hle]
          _ = g ^ (a - b) * g ^ b := pow_add g (a - b) b
          _ = 1 * g ^ b := by rw [h]
          _ = g ^ b := one_mul _
    rw [hsub, ← orderOf_dvd_iff_pow_eq_one, hord, Nat.ModEq.comm, Nat.modEq_iff_dvd' hle]
  rcases le_total n m with hle | hle
  · exact aux m n hle
  · rw [eq_comm, Nat.ModEq.comm]
    exact aux n m hle

/-- Faithful preservation of the discrete logarithm mod `r` under a non-degenerate pairing. -/
theorem mov_dlog_unique_mod_order (e : BilinearPairing G M) {P Q : G} {r m n : ℕ}
    (hord : orderOf (e.pair P P) = r) (hQ : Q = n • P) :
    e.pair Q P = (e.pair P P) ^ m ↔ m ≡ n [MOD r] := by
  rw [e.mov_pairing_transfers_dlog hQ, eq_comm, pow_eq_pow_iff_modEq hord]

/-- Torsion order divisibility: if `r • P = 0`, then `orderOf (e P Q) ∣ r`. -/
theorem mov_torsion_order_dvd (e : BilinearPairing G M) {P Q : G} {r : ℕ}
    (hP : r • P = 0) :
    orderOf (e.pair P Q) ∣ r := by
  rw [orderOf_dvd_iff_pow_eq_one, ← e.pair_nsmul_left, hP, e.pair_zero_left]

/-- Non-degenerate pairing on a prime-order subgroup has exact target order `r`. -/
theorem mov_prime_nondegenerate_order (e : BilinearPairing G M) {P : G} {r : ℕ}
    (hr : r.Prime) (hP : r • P = 0) (hne : e.pair P P ≠ 1) :
    orderOf (e.pair P P) = r := by
  have hdvd : orderOf (e.pair P P) ∣ r := e.mov_torsion_order_dvd hP
  rcases hr.eq_one_or_self_of_dvd _ hdvd with h1 | hr_eq
  · exfalso
    exact hne (orderOf_eq_one_iff.mp h1)
  · exact hr_eq

end BilinearPairing

/-! ## Section 2: Exact Embedding-Degree Theory and Small-`k` Criteria -/

/-- The embedding degree `k_emb(p, r)` is the multiplicative order of `p` in `ZMod r`. -/
noncomputable def embDeg (p r : ℕ) : ℕ :=
  orderOf (p : ZMod r)

lemma zmod_pow_eq_one_iff_dvd {p r m : ℕ} (hp : 0 < p) :
    (p : ZMod r) ^ m = 1 ↔ r ∣ (p ^ m - 1) := by
  have h1 : 1 ≤ p ^ m := Nat.one_le_pow m p hp
  rw [← ZMod.natCast_eq_zero_iff, Nat.cast_sub h1, Nat.cast_pow, Nat.cast_one, sub_eq_zero]

/-- Fundamental embedding-degree characterization: `r ∣ (p^m - 1) ↔ embDeg p r ∣ m`. -/
theorem embedding_degree_dvd_iff {p r m : ℕ} (hp : 0 < p) :
    r ∣ (p ^ m - 1) ↔ embDeg p r ∣ m := by
  rw [← zmod_pow_eq_one_iff_dvd hp, embDeg, orderOf_dvd_iff_pow_eq_one]

/-- For prime `r` not dividing `p`, `embDeg p r ∣ (r - 1)` by Fermat's little theorem. -/
theorem embedding_degree_dvd_pred {p r : ℕ} [Fact r.Prime] (hndvd : ¬ r ∣ p) :
    embDeg p r ∣ (r - 1) := by
  have hne : (p : ZMod r) ≠ 0 := by
    intro h0
    exact hndvd ((ZMod.natCast_eq_zero_iff p r).mp h0)
  rw [embDeg, orderOf_dvd_iff_pow_eq_one]
  exact ZMod.pow_card_sub_one_eq_one hne

/-- For prime `r ∤ p`, the embedding degree is strictly positive (`0 < embDeg p r`). -/
theorem embedding_degree_pos {p r : ℕ} [Fact r.Prime] (hndvd : ¬ r ∣ p) :
    0 < embDeg p r := by
  have hdvd := embedding_degree_dvd_pred (p := p) (r := r) hndvd
  have hpos : 0 < r - 1 := Nat.sub_pos_of_lt (Fact.out : r.Prime).one_lt
  exact Nat.pos_of_dvd_of_pos hdvd hpos

/-- Minimality of the embedding degree: `r ∣ p^(embDeg p r) - 1`, and no smaller `0 < d < embDeg p r`
    satisfies `r ∣ p^d - 1`. -/
theorem embedding_degree_minimal {p r : ℕ} [Fact r.Prime] (hp : 0 < p) (hndvd : ¬ r ∣ p) :
    r ∣ (p ^ embDeg p r - 1) ∧ ∀ d, 0 < d → d < embDeg p r → ¬ r ∣ (p ^ d - 1) := by
  constructor
  · exact (embedding_degree_dvd_iff hp).mpr (dvd_refl _)
  · intro d hd_pos hd_lt hdvd
    have h1 : embDeg p r ∣ d := (embedding_degree_dvd_iff hp).mp hdvd
    have h2 : embDeg p r ≤ d := Nat.le_of_dvd hd_pos h1
    omega

/-- Anomalous impossibility: if `r = p` is prime, then `r` NEVER divides `p^m - 1` for any `m ≥ 1`,
    so MOV pairing transfer into any finite extension `F_{p^m}` is impossible. -/
theorem anomalous_never_embeds {p m : ℕ} (hp : p.Prime) (hm : 1 ≤ m) :
    ¬ p ∣ (p ^ m - 1) := by
  intro hdvd
  have hpm : p ∣ p ^ m := dvd_pow_self p (by omega)
  have h1le : 1 ≤ p ^ m := Nat.one_le_pow m p hp.pos
  have h1 : p ∣ 1 := by
    have hsub : p ^ m - (p ^ m - 1) = 1 := by omega
    rw [← hsub]
    exact Nat.dvd_sub hpm hdvd
  exact hp.not_dvd_one h1

/-- Exact `k = 1` criterion (trace `t = 2`, `r ∣ p - 1`): `embDeg p r = 1 ↔ r ∣ (p - 1)`. -/
theorem embDeg_eq_one_iff {p r : ℕ} [Fact r.Prime] (hp : 0 < p) (hndvd : ¬ r ∣ p) :
    embDeg p r = 1 ↔ r ∣ (p - 1) := by
  have hpos := embedding_degree_pos (p := p) (r := r) hndvd
  have hiff := embedding_degree_dvd_iff (p := p) (r := r) (m := 1) hp
  rw [pow_one] at hiff
  constructor
  · intro h1
    exact hiff.mpr (by rw [h1])
  · intro hdvd
    exact Nat.eq_one_of_dvd_one (hiff.mp hdvd)

/-- Supersingular trace-0 criterion (`r ∣ p + 1`, `r ≥ 3`): `¬ r ∣ p` and `embDeg p r = 2`. -/
theorem supersingular_trace_zero_emb_eq_two {p r : ℕ} [Fact r.Prime]
    (hp : 0 < p) (hr3 : 3 ≤ r) (hdvd : r ∣ (p + 1)) :
    ¬ r ∣ p ∧ embDeg p r = 2 := by
  have hndvd : ¬ r ∣ p := by
    intro hdiv
    have h1 : r ∣ 1 := by
      have h := Nat.dvd_sub hdvd hdiv
      simpa using h
    exact (Fact.out : r.Prime).not_dvd_one h1
  have hp_neg : (p : ZMod r) = -1 := by
    have h0 : ((p + 1 : ℕ) : ZMod r) = 0 := (ZMod.natCast_eq_zero_iff (p + 1) r).mpr hdvd
    push_cast at h0
    exact eq_neg_of_add_eq_zero_left h0
  have hdvd2 : embDeg p r ∣ 2 := by
    rw [embDeg, orderOf_dvd_iff_pow_eq_one, hp_neg]
    norm_num
  have hpos := embedding_degree_pos (p := p) (r := r) hndvd
  have hne1 : embDeg p r ≠ 1 := by
    intro h1
    have hp1 : (p : ZMod r) = 1 := by
      have := (embDeg_eq_one_iff hp hndvd).mp h1
      have h0 : ((p - 1 : ℕ) : ZMod r) = 0 := (ZMod.natCast_eq_zero_iff (p - 1) r).mpr this
      rw [Nat.cast_sub hp, Nat.cast_one, sub_eq_zero] at h0
      exact h0
    have h2zero : (2 : ZMod r) = 0 := by
      have : (1 : ZMod r) + 1 = 0 := by
        calc (1 : ZMod r) + 1 = (p : ZMod r) + 1 := by rw [hp1]
          _ = -1 + 1 := by rw [hp_neg]
          _ = 0 := neg_add_cancel 1
      simpa [one_add_one_eq_two] using this
    have hr2 : r ∣ 2 := (ZMod.natCast_eq_zero_iff 2 r).mp (by simpa using h2zero)
    have hle : r ≤ 2 := Nat.le_of_dvd (by norm_num) hr2
    omega
  refine ⟨hndvd, ?_⟩
  have hle2 : embDeg p r ≤ 2 := Nat.le_of_dvd (by norm_num) hdvd2
  omega

/-- Exact `k = 3` criterion (`r ∣ p^2 + p + 1`, `r ≥ 5`): `¬ r ∣ p` and `embDeg p r = 3`. -/
theorem embDeg_eq_three_of_dvd_phi3 {p r : ℕ} [Fact r.Prime]
    (hp : 0 < p) (hr5 : 5 ≤ r) (hdvd : r ∣ (p ^ 2 + p + 1)) :
    ¬ r ∣ p ∧ embDeg p r = 3 := by
  have hndvd : ¬ r ∣ p := by
    intro hdiv
    have h1 : r ∣ 1 := by
      have hpp : r ∣ (p ^ 2 + p) := dvd_add (dvd_pow hdiv (by norm_num)) hdiv
      have h := Nat.dvd_sub hdvd hpp
      simpa using h
    exact (Fact.out : r.Prime).not_dvd_one h1
  have hphi : (p : ZMod r) ^ 2 + (p : ZMod r) + 1 = 0 := by
    have h0 : ((p ^ 2 + p + 1 : ℕ) : ZMod r) = 0 := (ZMod.natCast_eq_zero_iff _ r).mpr hdvd
    push_cast at h0
    exact h0
  have hdvd3 : embDeg p r ∣ 3 := by
    rw [embDeg, orderOf_dvd_iff_pow_eq_one]
    linear_combination ((p : ZMod r) - 1) * hphi
  have hpos := embedding_degree_pos (p := p) (r := r) hndvd
  have hne1 : embDeg p r ≠ 1 := by
    intro h1
    have hp1 : (p : ZMod r) = 1 := by
      have := (embDeg_eq_one_iff hp hndvd).mp h1
      have h0 : ((p - 1 : ℕ) : ZMod r) = 0 := (ZMod.natCast_eq_zero_iff (p - 1) r).mpr this
      rw [Nat.cast_sub hp, Nat.cast_one, sub_eq_zero] at h0
      exact h0
    have h3zero : (3 : ZMod r) = 0 := by
      rw [hp1] at hphi
      norm_num at hphi
      exact hphi
    have hr3 : r ∣ 3 := (ZMod.natCast_eq_zero_iff 3 r).mp (by simpa using h3zero)
    have hle : r ≤ 3 := Nat.le_of_dvd (by norm_num) hr3
    omega
  refine ⟨hndvd, ?_⟩
  rcases (Nat.prime_three.eq_one_or_self_of_dvd _ hdvd3) with h1 | h3
  · exact absurd h1 hne1
  · exact h3

/-- Exact `k = 4` criterion (`r ∣ p^2 + 1`, `r ≥ 3`): `¬ r ∣ p` and `embDeg p r = 4`. -/
theorem embDeg_eq_four_of_dvd_phi4 {p r : ℕ} [Fact r.Prime]
    (hp : 0 < p) (hr3 : 3 ≤ r) (hdvd : r ∣ (p ^ 2 + 1)) :
    ¬ r ∣ p ∧ embDeg p r = 4 := by
  have hndvd : ¬ r ∣ p := by
    intro hdiv
    have h1 : r ∣ 1 := by
      have hp2 : r ∣ p ^ 2 := dvd_pow hdiv (by norm_num : 2 ≠ 0)
      have h := Nat.dvd_sub hdvd hp2
      simpa using h
    exact (Fact.out : r.Prime).not_dvd_one h1
  have hphi : (p : ZMod r) ^ 2 + 1 = 0 := by
    have h0 : ((p ^ 2 + 1 : ℕ) : ZMod r) = 0 := (ZMod.natCast_eq_zero_iff _ r).mpr hdvd
    push_cast at h0
    exact h0
  have hdvd4 : embDeg p r ∣ 4 := by
    rw [embDeg, orderOf_dvd_iff_pow_eq_one]
    linear_combination ((p : ZMod r) ^ 2 - 1) * hphi
  have hpos := embedding_degree_pos (p := p) (r := r) hndvd
  have hndvd2 : ¬ embDeg p r ∣ 2 := by
    intro h2
    have hp2 : (p : ZMod r) ^ 2 = 1 := (orderOf_dvd_iff_pow_eq_one).mp h2
    have h2zero : (2 : ZMod r) = 0 := by
      have : (1 : ZMod r) + 1 = 0 := by rwa [hp2] at hphi
      simpa [one_add_one_eq_two] using this
    have hr2 : r ∣ 2 := (ZMod.natCast_eq_zero_iff 2 r).mp (by simpa using h2zero)
    have hle : r ≤ 2 := Nat.le_of_dvd (by norm_num) hr2
    omega
  refine ⟨hndvd, ?_⟩
  have hle4 : embDeg p r ≤ 4 := Nat.le_of_dvd (by norm_num) hdvd4
  have hcases : embDeg p r = 1 ∨ embDeg p r = 2 ∨ embDeg p r = 3 ∨ embDeg p r = 4 := by omega
  rcases hcases with h1 | h2 | h3 | h4
  · exfalso; exact hndvd2 (by rw [h1]; norm_num)
  · exfalso; exact hndvd2 (by rw [h2])
  · exfalso; rw [h3] at hdvd4; norm_num at hdvd4
  · exact h4

/-- Exact `k = 6` criterion (`r ∣ p^2 - p + 1`, `r ≥ 5`): `¬ r ∣ p` and `embDeg p r = 6`. -/
theorem embDeg_eq_six_of_dvd_phi6 {p r : ℕ} [Fact r.Prime]
    (hp : 0 < p) (hr5 : 5 ≤ r) (hdvd : r ∣ (p ^ 2 - p + 1)) :
    ¬ r ∣ p ∧ embDeg p r = 6 := by
  have hp_le_sq : p ≤ p ^ 2 := by nlinarith
  have hndvd : ¬ r ∣ p := by
    intro hdiv
    have h1 : r ∣ 1 := by
      have hpp : r ∣ (p ^ 2 - p) := Nat.dvd_sub (dvd_pow hdiv (by norm_num)) hdiv
      have h := Nat.dvd_sub hdvd hpp
      simpa using h
    exact (Fact.out : r.Prime).not_dvd_one h1
  have hphi : (p : ZMod r) ^ 2 - (p : ZMod r) + 1 = 0 := by
    have h0 : ((p ^ 2 - p + 1 : ℕ) : ZMod r) = 0 := (ZMod.natCast_eq_zero_iff _ r).mpr hdvd
    rw [Nat.cast_add, Nat.cast_sub hp_le_sq, Nat.cast_pow, Nat.cast_one] at h0
    exact h0
  have hp3_neg : (p : ZMod r) ^ 3 = -1 := by
    linear_combination ((p : ZMod r) + 1) * hphi
  have hp3_add : (p : ZMod r) ^ 3 + 1 = 0 := by
    linear_combination hp3_neg
  have hdvd6 : embDeg p r ∣ 6 := by
    rw [embDeg, orderOf_dvd_iff_pow_eq_one]
    linear_combination ((p : ZMod r) ^ 3 - 1) * hp3_add
  have hpos := embedding_degree_pos (p := p) (r := r) hndvd
  have hndvd3 : ¬ embDeg p r ∣ 3 := by
    intro h3
    have hp3 : (p : ZMod r) ^ 3 = 1 := (orderOf_dvd_iff_pow_eq_one).mp h3
    have h2zero : (2 : ZMod r) = 0 := by
      have : (1 : ZMod r) + 1 = 0 := by
        calc (1 : ZMod r) + 1 = (p : ZMod r) ^ 3 + 1 := by rw [hp3]
          _ = -1 + 1 := by rw [hp3_neg]
          _ = 0 := neg_add_cancel 1
      simpa [one_add_one_eq_two] using this
    have hr2 : r ∣ 2 := (ZMod.natCast_eq_zero_iff 2 r).mp (by simpa using h2zero)
    have hle : r ≤ 2 := Nat.le_of_dvd (by norm_num) hr2
    omega
  have hndvd2 : ¬ embDeg p r ∣ 2 := by
    intro h2
    have hp2 : (p : ZMod r) ^ 2 = 1 := (orderOf_dvd_iff_pow_eq_one).mp h2
    have hp_neg1 : (p : ZMod r) = -1 := by
      have hmul : (p : ZMod r) * (p : ZMod r) ^ 2 = (p : ZMod r) ^ 3 := by ring
      rw [hp2, mul_one, hp3_neg] at hmul
      exact hmul
    have h3zero : (3 : ZMod r) = 0 := by
      rw [hp_neg1] at hphi
      norm_num at hphi
      exact hphi
    have hr3 : r ∣ 3 := (ZMod.natCast_eq_zero_iff 3 r).mp (by simpa using h3zero)
    have hle : r ≤ 3 := Nat.le_of_dvd (by norm_num) hr3
    omega
  refine ⟨hndvd, ?_⟩
  have hle6 : embDeg p r ≤ 6 := Nat.le_of_dvd (by norm_num) hdvd6
  have hcases : embDeg p r = 1 ∨ embDeg p r = 2 ∨ embDeg p r = 3 ∨
      embDeg p r = 4 ∨ embDeg p r = 5 ∨ embDeg p r = 6 := by omega
  rcases hcases with h1 | h2 | h3 | h4 | h5 | h6
  · exfalso; exact hndvd2 (by rw [h1]; norm_num)
  · exfalso; exact hndvd2 (by rw [h2])
  · exfalso; exact hndvd3 (by rw [h3])
  · exfalso; rw [h4] at hdvd6; norm_num at hdvd6
  · exfalso; rw [h5] at hdvd6; norm_num at hdvd6
  · exact h6

/-! ## Section 3: Unconditional Balasubramanian–Koblitz Prime-Counting Barrier -/

/-- If `S` is a finite set of distinct primes each dividing `M`, then their product divides `M`. -/
lemma prod_primes_dvd_of_forall_dvd (S : Finset ℕ) (M : ℕ)
    (hprime : ∀ r ∈ S, r.Prime) (hdvd : ∀ r ∈ S, r ∣ M) :
    (∏ r ∈ S, r) ∣ M := by
  classical
  induction S using Finset.induction_on with
  | empty => simp
  | @insert a s ha ih =>
    rw [Finset.prod_insert ha]
    have ha_p : a.Prime := hprime a (Finset.mem_insert_self a s)
    have ha_dvd : a ∣ M := hdvd a (Finset.mem_insert_self a s)
    have hs_dvd : (∏ r ∈ s, r) ∣ M :=
      ih (fun r hr => hprime r (Finset.mem_insert_of_mem hr))
         (fun r hr => hdvd r (Finset.mem_insert_of_mem hr))
    have hcop : Nat.Coprime a (∏ r ∈ s, r) := by
      refine Nat.Coprime.prod_right fun r hr => ?_
      have hr_p : r.Prime := hprime r (Finset.mem_insert_of_mem hr)
      have hne : a ≠ r := fun heq => ha (heq ▸ hr)
      exact (Nat.coprime_primes ha_p hr_p).mpr hne
    exact hcop.mul_dvd_of_dvd_of_dvd ha_dvd hs_dvd

/-- Lower bound on a finite product: if `R_min ≤ r` for all `r ∈ S`, then `R_min ^ S.card ≤ ∏ r ∈ S, r`. -/
lemma pow_card_le_prod (S : Finset ℕ) (R_min : ℕ) (hle : ∀ r ∈ S, R_min ≤ r) :
    R_min ^ S.card ≤ ∏ r ∈ S, r := by
  classical
  induction S using Finset.induction_on with
  | empty => simp
  | @insert a s ha ih =>
    rw [Finset.card_insert_of_notMem ha, pow_succ', Finset.prod_insert ha]
    exact Nat.mul_le_mul (hle a (Finset.mem_insert_self a s))
      (ih fun r hr => hle r (Finset.mem_insert_of_mem hr))

/-- Exact triangular sum on `Finset.Icc 1 B`: `∑ k ∈ Finset.Icc 1 B, k = B * (B + 1) / 2`. -/
lemma sum_Icc_one (B : ℕ) :
    ∑ k ∈ Finset.Icc 1 B, k = B * (B + 1) / 2 := by
  have h2 : 2 * ∑ k ∈ Finset.Icc 1 B, k = B * (B + 1) := by
    induction B with
    | zero => simp
    | succ n ih =>
      have hsplit : Finset.Icc 1 (n + 1) = insert (n + 1) (Finset.Icc 1 n) := by
        ext x
        simp only [Finset.mem_Icc, Finset.mem_insert]
        omega
      have hnot : n + 1 ∉ Finset.Icc 1 n := by simp
      rw [hsplit, Finset.sum_insert hnot, mul_add, ih]
      ring
  omega

private lemma prod_pow_Icc (p B : ℕ) :
    (∏ k ∈ Finset.Icc 1 B, p ^ k) = p ^ (∑ k ∈ Finset.Icc 1 B, k) := by
  induction B with
  | zero =>
    have h0 : Finset.Icc 1 0 = ∅ := by decide
    simp [h0]
  | succ n ih =>
    have hsplit : Finset.Icc 1 (n + 1) = insert (n + 1) (Finset.Icc 1 n) := by
      ext x
      simp only [Finset.mem_Icc, Finset.mem_insert]
      omega
    have hnot : n + 1 ∉ Finset.Icc 1 n := by simp
    rw [hsplit, Finset.prod_insert hnot, Finset.sum_insert hnot, ih]
    rw [pow_add p (n + 1)]

/-- Upper bound on the product of `p^k - 1` over `1 ≤ k ≤ B`:
    `∏ k ∈ Icc 1 B, (p^k - 1) ≤ p ^ (B * (B + 1) / 2)`. -/
lemma prod_pow_sub_one_le (p B : ℕ) :
    (∏ k ∈ Finset.Icc 1 B, (p ^ k - 1)) ≤ p ^ (B * (B + 1) / 2) := by
  have h1 : (∏ k ∈ Finset.Icc 1 B, (p ^ k - 1)) ≤ ∏ k ∈ Finset.Icc 1 B, p ^ k :=
    Finset.prod_le_prod' fun k _ => Nat.sub_le (p ^ k) 1
  rw [prod_pow_Icc, sum_Icc_one] at h1
  exact h1

/-- **Unconditional Balasubramanian–Koblitz Power Bound:**
    For any field prime/size `p ≥ 2`, embedding-degree ceiling `B`, threshold `R_min`, and finite
    set `S` of primes `r ≥ R_min` not dividing `p` with `embDeg p r ≤ B`:
    `R_min ^ S.card ≤ ∏ r ∈ S, r ≤ ∏ k ∈ Icc 1 B, (p^k - 1) ≤ p ^ (B * (B + 1) / 2)`. -/
theorem balasubramanian_koblitz_pow_bound {p B R_min : ℕ} (hp : 2 ≤ p) (S : Finset ℕ)
    (hprime : ∀ r ∈ S, r.Prime)
    (hndvd : ∀ r ∈ S, ¬ r ∣ p)
    (hge : ∀ r ∈ S, R_min ≤ r)
    (hemb : ∀ r ∈ S, embDeg p r ≤ B) :
    R_min ^ S.card ≤ p ^ (B * (B + 1) / 2) := by
  let M := ∏ k ∈ Finset.Icc 1 B, (p ^ k - 1)
  have hM_pos : 0 < M := by
    apply Finset.prod_pos
    intro k hk
    have hk1 : 1 ≤ k := (Finset.mem_Icc.mp hk).1
    have hpk : 2 ≤ p ^ k := by
      calc 2 ≤ p := hp
        _ = p ^ 1 := (pow_one p).symm
        _ ≤ p ^ k := Nat.pow_le_pow_right (by omega) hk1
    omega
  have hdvd_M : ∀ r ∈ S, r ∣ M := by
    intro r hr
    haveI : Fact r.Prime := ⟨hprime r hr⟩
    have hk_pos : 1 ≤ embDeg p r := embedding_degree_pos (p := p) (r := r) (hndvd r hr)
    have hk_le : embDeg p r ≤ B := hemb r hr
    have hr_div_term : r ∣ (p ^ embDeg p r - 1) :=
      (embedding_degree_dvd_iff (p := p) (r := r) (m := embDeg p r) (by omega)).mpr (dvd_refl _)
    have hmem : embDeg p r ∈ Finset.Icc 1 B := Finset.mem_Icc.mpr ⟨hk_pos, hk_le⟩
    exact dvd_trans hr_div_term (Finset.dvd_prod_of_mem (fun k => p ^ k - 1) hmem)
  have hprod_dvd : (∏ r ∈ S, r) ∣ M := prod_primes_dvd_of_forall_dvd S M hprime hdvd_M
  have hprod_le : (∏ r ∈ S, r) ≤ M := Nat.le_of_dvd hM_pos hprod_dvd
  calc R_min ^ S.card
      ≤ ∏ r ∈ S, r := pow_card_le_prod S R_min hge
    _ ≤ M := hprod_le
    _ ≤ p ^ (B * (B + 1) / 2) := prod_pow_sub_one_le p B

/-- **Balasubramanian–Koblitz Hasse-Interval Cardinality Bound:**
    Whenever `2 ≤ R_min` and `p ≤ R_min ^ 2` (covering the entire Hasse interval of `E(F_p)`
    for every `p ≥ 7`), at most `B * (B + 1)` primes `r ≥ R_min` can have `embDeg p r ≤ B`. -/
theorem balasubramanian_koblitz_card_le_hasse {p B R_min : ℕ}
    (hp : 2 ≤ p) (hR : 2 ≤ R_min) (hpR2 : p ≤ R_min ^ 2) (S : Finset ℕ)
    (hprime : ∀ r ∈ S, r.Prime)
    (hndvd : ∀ r ∈ S, ¬ r ∣ p)
    (hge : ∀ r ∈ S, R_min ≤ r)
    (hemb : ∀ r ∈ S, embDeg p r ≤ B) :
    S.card ≤ B * (B + 1) := by
  have hpow := balasubramanian_koblitz_pow_bound hp S hprime hndvd hge hemb
  have heven : 2 * (B * (B + 1) / 2) = B * (B + 1) := by
    have hd : 2 ∣ B * (B + 1) := (Nat.even_mul_succ_self B).two_dvd
    exact Nat.mul_div_cancel' hd
  have hchain : R_min ^ S.card ≤ R_min ^ (B * (B + 1)) := by
    calc R_min ^ S.card
        ≤ p ^ (B * (B + 1) / 2) := hpow
      _ ≤ (R_min ^ 2) ^ (B * (B + 1) / 2) := Nat.pow_le_pow_left hpR2 _
      _ = R_min ^ (2 * (B * (B + 1) / 2)) := (pow_mul R_min 2 _).symm
      _ = R_min ^ (B * (B + 1)) := by rw [heven]
  exact (Nat.pow_le_pow_iff_right (by omega : 1 < R_min)).mp hchain

/-- Sharper upper-half bound: when `p ≤ R_min` (e.g., positive-trace curves `r ≥ p`),
    at most `B * (B + 1) / 2` primes can have `embDeg p r ≤ B`. -/
theorem balasubramanian_koblitz_card_le_half {p B R_min : ℕ}
    (hp : 2 ≤ p) (hR : 2 ≤ R_min) (hpR : p ≤ R_min) (S : Finset ℕ)
    (hprime : ∀ r ∈ S, r.Prime)
    (hndvd : ∀ r ∈ S, ¬ r ∣ p)
    (hge : ∀ r ∈ S, R_min ≤ r)
    (hemb : ∀ r ∈ S, embDeg p r ≤ B) :
    S.card ≤ B * (B + 1) / 2 := by
  have hpow := balasubramanian_koblitz_pow_bound hp S hprime hndvd hge hemb
  have hchain : R_min ^ S.card ≤ R_min ^ (B * (B + 1) / 2) :=
    le_trans hpow (Nat.pow_le_pow_left hpR _)
  exact (Nat.pow_le_pow_iff_right (by omega : 1 < R_min)).mp hchain

/-- Hasse-interval bridge lemma: for every `p ≥ 7`, the Hasse lower endpoint `p + 1 - 2*√p`
    satisfies `p ≤ (p + 1 - 2 * Nat.sqrt p) ^ 2` (and `2 ≤ p + 1 - 2 * Nat.sqrt p`),
    so `balasubramanian_koblitz_card_le_hasse` applies directly to all Hasse-interval primes. -/
theorem hasse_lower_sq_ge_p {p : ℕ} (hp : 7 ≤ p) :
    2 ≤ p + 1 - 2 * Nat.sqrt p ∧ p ≤ (p + 1 - 2 * Nat.sqrt p) ^ 2 := by
  set s := Nat.sqrt p
  have hs_le : s * s ≤ p := Nat.sqrt_le p
  have hp_lt : p < (s + 1) * (s + 1) := Nat.lt_succ_sqrt p
  have hs2 : 2 ≤ s := by
    by_contra hlt
    push_neg at hlt
    have : s ≤ 1 := by omega
    nlinarith
  have hdiff_ge : 2 * s ≤ p := by nlinarith
  have h1 : 2 ≤ p + 1 - 2 * s := by
    by_cases hs3 : 3 ≤ s
    · have hge : 2 * s + 2 ≤ p + 1 := by nlinarith
      omega
    · have : s = 2 := by omega
      omega
  refine ⟨h1, ?_⟩
  by_cases hs4 : 4 ≤ s
  · have hge : (s + 1) + 2 * s ≤ p + 1 := by nlinarith
    have hbound : s + 1 ≤ p + 1 - 2 * s := by omega
    have hsq : (s + 1) * (s + 1) ≤ (p + 1 - 2 * s) ^ 2 := by nlinarith
    omega
  · by_cases hs3 : s = 3
    · have hp9 : 9 ≤ p := by nlinarith
      have hp15 : p ≤ 15 := by nlinarith
      have h4 : 4 ≤ p + 1 - 2 * s := by omega
      nlinarith
    · have hs_eq2 : s = 2 := by omega
      have hp8 : p ≤ 8 := by nlinarith
      have h4 : 4 ≤ p + 1 - 2 * s := by omega
      nlinarith

/-! ## Section 4: Subexponential NFS Crossover Barrier -/

/-- Standard NFS `L_{p^k}(1/3, c)` heuristic complexity written in terms of `x = k * ln p`. -/
noncomputable def nfsL (x c : ℝ) : ℝ :=
  Real.exp (c * x ^ ((1 : ℝ) / 3) * (Real.log x) ^ ((2 : ℝ) / 3))

/-- Generic Pollard-rho complexity `√r = exp((1/2) * ln r)`. -/
noncomputable def rhoCost (r : ℝ) : ℝ :=
  Real.exp ((1 / 2 : ℝ) * Real.log r)

/-- Exact identity `rhoCost r = √r` for every `r > 0`. -/
theorem rhoCost_eq_sqrt {r : ℝ} (hr : 0 < r) :
    rhoCost r = Real.sqrt r := by
  rw [rhoCost, Real.sqrt_eq_rpow, Real.rpow_def_of_pos hr]
  ring_nf

/-- **NFS vs. Pollard-Rho Crossover Necessary Condition:**
    Whenever `c > 0`, `x > 0`, `r > 0`, and `1 ≤ Real.log x`, if MOV + NFS beats Pollard rho
    (`nfsL x c < rhoCost r`), then `x < (Real.log r / (2 * c)) ^ 3`.
    In particular, for `x = k * ln p`, the embedding degree must satisfy `k * ln p < (ln r / (2c))^3`. -/
theorem mov_beats_rho_implies_cubic_log_bound {x r c : ℝ}
    (hx : 0 < x) (hc : 0 < c) (hlogx : 1 ≤ Real.log x)
    (hbeat : nfsL x c < rhoCost r) :
    x < (Real.log r / (2 * c)) ^ 3 := by
  have hexp : c * x ^ ((1 : ℝ) / 3) * (Real.log x) ^ ((2 : ℝ) / 3) < (1 / 2 : ℝ) * Real.log r :=
    Real.exp_lt_exp.mp hbeat
  have hlog_pow : (1 : ℝ) ≤ (Real.log x) ^ ((2 : ℝ) / 3) :=
    Real.one_le_rpow hlogx (by norm_num)
  have hx13_pos : 0 < x ^ ((1 : ℝ) / 3) := Real.rpow_pos_of_pos hx _
  have hcx_pos : 0 < c * x ^ ((1 : ℝ) / 3) := mul_pos hc hx13_pos
  have hle : c * x ^ ((1 : ℝ) / 3) ≤ c * x ^ ((1 : ℝ) / 3) * (Real.log x) ^ ((2 : ℝ) / 3) :=
    le_mul_of_one_le_right (le_of_lt hcx_pos) hlog_pow
  have hlt1 : c * x ^ ((1 : ℝ) / 3) < (1 / 2 : ℝ) * Real.log r := lt_of_le_of_lt hle hexp
  have hlt2 : x ^ ((1 : ℝ) / 3) < Real.log r / (2 * c) := by
    rw [lt_div_iff₀ (by linarith : 0 < 2 * c)]
    linarith
  have hcube : (x ^ ((1 : ℝ) / 3)) ^ (3 : ℕ) < (Real.log r / (2 * c)) ^ (3 : ℕ) :=
    pow_lt_pow_left₀ hlt2 (le_of_lt hx13_pos) (by norm_num)
  have hx_eq : (x ^ ((1 : ℝ) / 3)) ^ (3 : ℕ) = x := by
    rw [← Real.rpow_natCast, ← Real.rpow_mul (le_of_lt hx)]
    norm_num
  rwa [hx_eq] at hcube

/-- **Contrapositive Barrier:** Whenever `k * ln p ≥ (ln r / (2 * c)) ^ 3` and `1 ≤ ln(k * ln p)`,
    MOV + NFS cannot beat generic Pollard rho (`rhoCost r ≤ nfsL (k * ln p) c`). -/
theorem mov_fails_when_embDeg_large {k p r c : ℝ}
    (hk : 0 < k) (hp : 1 < p) (hc : 0 < c)
    (hlog : 1 ≤ Real.log (k * Real.log p))
    (hbig : (Real.log r / (2 * c)) ^ 3 ≤ k * Real.log p) :
    rhoCost r ≤ nfsL (k * Real.log p) c := by
  by_contra hlt
  push_neg at hlt
  have hx : 0 < k * Real.log p := mul_pos hk (Real.log_pos hp)
  have hcontra := mov_beats_rho_implies_cubic_log_bound hx hc hlog hlt
  linarith

/-- **Quadratic-Log Embedding-Degree Ceiling (`k = O((ln r)^2)`):**
    When `ln p ≥ (1/2) ln r` (true for every Hasse-interval prime-order curve with `p ≥ √r`),
    beating Pollard rho forces `k < (ln r)^2 / (4 * c^3)`. -/
theorem mov_embDeg_quad_log_bound {k p r c : ℝ}
    (hk : 0 < k) (hr : 1 < r) (hp : 1 < p) (hc : 0 < c)
    (hpr : (1 / 2 : ℝ) * Real.log r ≤ Real.log p)
    (hlog : 1 ≤ Real.log (k * Real.log p))
    (hbeat : nfsL (k * Real.log p) c < rhoCost r) :
    k < (Real.log r) ^ 2 / (4 * c ^ 3) := by
  have hx : 0 < k * Real.log p := mul_pos hk (Real.log_pos hp)
  have hcub := mov_beats_rho_implies_cubic_log_bound hx hc hlog hbeat
  have hlr : 0 < Real.log r := Real.log_pos hr
  have h1 : k * ((1 / 2 : ℝ) * Real.log r) ≤ k * Real.log p :=
    mul_le_mul_of_nonneg_left hpr (le_of_lt hk)
  have h2 : k * ((1 / 2 : ℝ) * Real.log r) < (Real.log r / (2 * c)) ^ 3 :=
    lt_of_le_of_lt h1 hcub
  have h3 : (Real.log r / (2 * c)) ^ 3 = (Real.log r) ^ 2 / (4 * c ^ 3) * ((1 / 2 : ℝ) * Real.log r) := by
    have hcne : c ≠ 0 := ne_of_gt hc
    field_simp [hcne]
    ring
  rw [h3] at h2
  exact lt_of_mul_lt_mul_right h2 (by linarith)

end MOVEmbeddingBarrier
