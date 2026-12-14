import Mathlib

namespace SelfReduction

/-! ## Part 1: the randomised instance is uniform (translation is a bijection) -/

/-- Translating by a fixed `q0` is a bijection of `ZMod r` (the scalar model of `<P>`, `P ↔ 1`). -/
theorem shift_bijective {r : ℕ} (q0 : ZMod r) : Function.Bijective (fun s : ZMod r => q0 + s) :=
  (Equiv.addLeft q0).bijective

/-- Every target is hit by exactly one shift: uniform `s` gives uniform `Q0 + s`. -/
theorem shift_unique_preimage {r : ℕ} (q0 t : ZMod r) : ∃! s : ZMod r, q0 + s = t :=
  ⟨t - q0, by ring, fun s hs => by rw [← hs]; ring⟩

/-- Counting form of uniformity: for any set `S` of instances, the number of shifts `s` with
`q0 + s ∈ S` equals `|S|`, so the success fraction of any oracle is preserved exactly. -/
theorem shift_preserves_card {r : ℕ} [NeZero r] (q0 : ZMod r) (S : Finset (ZMod r)) :
    (Finset.univ.filter (fun s : ZMod r => q0 + s ∈ S)).card = S.card := by
  apply Finset.card_bij (fun s _ => q0 + s)
  · intro s hs
    simpa using hs
  · intro a _ b _ hab
    exact add_left_cancel hab
  · intro t ht
    exact ⟨t - q0, by simpa using ht, by ring⟩

/-- The fraction of good shifts equals the oracle's success fraction `|S| / r`. -/
theorem shift_success_fraction {r : ℕ} [NeZero r] (q0 : ZMod r) (S : Finset (ZMod r)) :
    ((Finset.univ.filter (fun s : ZMod r => q0 + s ∈ S)).card : ℚ) / r = (S.card : ℚ) / r := by
  rw [shift_preserves_card]

/-! ## Part 2: the answer maps back exactly -/

/-- Scalar model: an answer `n'` for `Q0 + s` gives `n' - s` for `Q0`. -/
theorem recover_zmod {r : ℕ} (q0 s n' : ZMod r) (h : n' = q0 + s) : n' - s = q0 := by
  rw [h]; ring

/-- Group model: in any additive commutative group `G` with `P : G`, if `n' • P = Q0 + s • P`
then `(n' - s) • P = Q0`. -/
theorem recover_group {G : Type*} [AddCommGroup G] (P Q0 : G) (s n' : ℤ)
    (h : n' • P = Q0 + s • P) : (n' - s) • P = Q0 := by
  rw [sub_smul, h]; abel

/-- Converse: if `n • P = Q0` then `(n + s) • P = Q0 + s • P`, so the corrected answer is the
unique answer for the shifted instance. -/
theorem shift_answer {G : Type*} [AddCommGroup G] (P Q0 : G) (s n : ℤ)
    (h : n • P = Q0) : (n + s) • P = Q0 + s • P := by
  rw [add_smul, h]

/-! ## Part 3: geometric bound on the expected number of calls -/

/-- Expected number of calls until the first success when each call succeeds independently with
probability `ε`: `∑ (k+1) (1-ε)^k ε = 1/ε`. -/
theorem expected_calls (ε : ℝ) (h0 : 0 < ε) (h1 : ε ≤ 1) :
    HasSum (fun k : ℕ => ((k : ℝ) + 1) * ((1 - ε) ^ k * ε)) (1 / ε) := by
  have hq0 : (0 : ℝ) ≤ 1 - ε := by linarith
  have hq1 : (1 - ε) < 1 := by linarith
  have hn : ‖(1 - ε : ℝ)‖ < 1 := by
    rw [Real.norm_eq_abs, abs_of_nonneg hq0]; exact hq1
  have hA := hasSum_coe_mul_geometric_of_norm_lt_one hn
  have hB := hasSum_geometric_of_lt_one hq0 hq1
  have hC := (hA.add hB).mul_right ε
  convert hC using 1
  · funext k; ring
  · have h1e : (1 - (1 - ε)) = ε := by ring
    rw [h1e]
    field_simp
    ring

/-- Tail bound: the probability that more than `k` calls are needed is `(1-ε)^k ≤ exp(-ε k)`. -/
theorem tail_bound (ε : ℝ) (h1 : ε ≤ 1) (k : ℕ) :
    (1 - ε) ^ k ≤ Real.exp (-(ε * k)) := by
  have hq0 : (0 : ℝ) ≤ 1 - ε := by linarith
  have h : 1 - ε ≤ Real.exp (-ε) := by
    have := Real.add_one_le_exp (-ε)
    linarith
  calc (1 - ε) ^ k ≤ (Real.exp (-ε)) ^ k := pow_le_pow_left₀ hq0 h k
    _ = Real.exp (-(ε * k)) := by rw [← Real.exp_nat_mul]; ring_nf

/-- The probability of needing more than `k` calls is a decreasing geometric sequence. -/
theorem tail_antitone (ε : ℝ) (h0 : 0 < ε) (h1 : ε ≤ 1) :
    Antitone (fun k : ℕ => (1 - ε) ^ k) := by
  intro a b hab
  exact pow_le_pow_of_le_one (by linarith) (by linarith) hab

end SelfReduction
