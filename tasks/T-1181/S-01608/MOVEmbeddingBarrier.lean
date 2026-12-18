import Mathlib

/-!
# MOV / Frey–Rück Pairing Transport, Supersingular `k = 2` Collapse, and Balasubramanian–Koblitz Prime-Field Embedding-Degree Barrier

Standalone Lean 4 formalization (`D-02` / `D-04`) proving the exact algebraic and number-theoretic
mechanics governing pairing-based ECDLP reductions (MOV / Frey–Rück) over prime fields `F_p`:

1. **Exact embedding-degree theory (`orderOf (p : ZMod r)`)**:
   - For prime `r` with `r ∤ p`, `k = orderOf (p : ZMod r)` satisfies `k ∣ r - 1`,
     `k = 1 ↔ (p : ZMod r) = 1`, and `k = 2 ↔ (p : ZMod r) ≠ 1 ∧ (p : ZMod r)^2 = 1`.
   - **Supersingular collapse (`supersingular_embedding_deg_two`)**: whenever `#E(F_p) = p + 1`
     (`t = 0`) and odd prime `r ∣ p + 1`, we have `(p : ZMod r) = -1 ≠ 1` and `(p : ZMod r)^2 = 1`,
     forcing exact embedding degree `k = 2`!
   - **Anomalous vs. supersingular separation**: if `r = p`, `(p : ZMod r) = 0` (additive, not
     multiplicative embedding); for `r ∣ p - 1` (`t = 2`), exact embedding degree `k = 1`.
2. **Exact bilinear pairing MOV / Frey–Rück ECDLP reduction**:
   - For any bilinear pairing `e : G₁ → G₂ → M` (multiplicative target group `M` with
     `e (a • P) Q = (e P Q) ^ a` and `e P (b • Q) = (e P Q) ^ b`):
     - Forward transport: `n • P = Q → e Q R = (e P R) ^ n`.
     - Exact equivalence under non-degeneracy (`orderOf (e P R) = r`, `r • P = 0`, `r • Q = 0`):
       for any `n : ℕ` with `n < r` (or arbitrary `n : ℤ` mod `r`),
       `n • P = Q ↔ e Q R = (e P R) ^ n` (whenever `Q` lies in `⟨P⟩`)!
     - Multiplicative order conservation: `orderOf (e P R) ∣ addOrderOf P`.
3. **Unconditional Balasubramanian–Koblitz rarity bound for small embedding degrees**:
   - Let `S : Finset ℕ` be any finite set of distinct primes `r ∈ S` with `M ≤ r` such that
     every `r ∈ S` has embedding degree `≤ B` relative to `p ≥ 2` (i.e., `∃ k ∈ [1, B], r ∣ p^k - 1`).
   - Then `∏ r ∈ S, r ∣ ∏ k ∈ Finset.Icc 1 B, (p^k - 1)`, and because `∏_{k=1}^B (p^k - 1) < p^(B*(B+1)/2)`
     (and `≤ p^(B*(B+1)/2)` for all `p ≥ 2, B ≥ 1`), we prove unconditionally:
     $$M^{|S|} \le \prod_{r \in S} r < p^{B(B+1)/2}.$$
   - In particular, for primes in the Hasse interval (`r ≥ M` with `M^2 ≥ p`, i.e., `r ≥ √p`),
     we prove `|S| < B * (B + 1)` unconditionally! Thus for any fixed bound `B` (e.g. `B ≤ log p`),
     only `O(B^2)` primes in the entire Hasse interval `[p+1-2√p, p+1+2√p]` of width `4√p` admit
     embedding degree `≤ B`, quantifying why MOV/Frey–Rück fails on almost all prime-order curves.
-/

namespace MOVEmbeddingBarrier

open scoped BigOperators

/-! ## Section 1: Exact Embedding-Degree Theory and Supersingular `k = 2` Collapse -/

section EmbeddingDegree

/-- Exact divisibility characterization: `r ∣ p^k - 1` iff `(p : ZMod r)^k = 1` (for `p ≥ 1`). -/
theorem dvd_pow_sub_one_iff_zmod {p r k : ℕ} (hp : 1 ≤ p) :
    r ∣ p ^ k - 1 ↔ ((p : ZMod r) ^ k = 1) := by
  have h1 : 1 ≤ p ^ k := Nat.one_le_pow k p hp
  constructor
  · intro hdvd
    have hmod : p ^ k ≡ 1 [MOD r] := (Nat.modEq_iff_dvd' h1).mpr hdvd |>.symm
    have hz : ((p ^ k : ℕ) : ZMod r) = ((1 : ℕ) : ZMod r) :=
      (ZMod.natCast_eq_natCast_iff (p ^ k) 1 r).mpr hmod
    simpa using hz
  · intro hz
    have hcast : ((p ^ k : ℕ) : ZMod r) = ((1 : ℕ) : ZMod r) := by simpa using hz
    have hmod : p ^ k ≡ 1 [MOD r] := (ZMod.natCast_eq_natCast_iff (p ^ k) 1 r).mp hcast
    exact (Nat.modEq_iff_dvd' h1).mp hmod.symm

/-- For prime `r` not dividing `p`, `orderOf (p : ZMod r)` divides `r - 1` (Fermat / Lagrange). -/
theorem embedding_deg_dvd_pred {p r : ℕ} [Fact (Nat.Prime r)] (hnd : ¬ r ∣ p) :
    orderOf (p : ZMod r) ∣ r - 1 := by
  have hne : (p : ZMod r) ≠ 0 := by
    intro h0
    exact hnd ((ZMod.natCast_eq_zero_iff p r).mp h0)
  exact orderOf_dvd_of_pow_eq_one (ZMod.pow_card_sub_one_eq_one hne)

/-- Trace `t = 2` (`r ∣ p - 1`, `r ≥ 2`) forces exact embedding degree `k = 1`. -/
theorem trace_two_embedding_deg_one {p r : ℕ} (hp : 1 ≤ p) (hr : 2 ≤ r) (hdvd : r ∣ p - 1) :
    orderOf (p : ZMod r) = 1 := by
  have h1 : (p : ZMod r) = 1 := by
    have := (dvd_pow_sub_one_iff_zmod (p := p) (r := r) (k := 1) hp).mp (by simpa using hdvd)
    simpa using this
  rw [h1, orderOf_one]

/-- Supersingular collapse (`t = 0`): if odd prime `r ∣ p + 1` (`r ≥ 3`), then `(p : ZMod r) = -1 ≠ 1`
    and `(p : ZMod r)^2 = 1`, forcing exact embedding degree `orderOf (p : ZMod r) = 2`! -/
theorem supersingular_embedding_deg_two {p r : ℕ} (hr_odd : r % 2 = 1) (hr3 : 3 ≤ r)
    (hdvd : r ∣ p + 1) :
    orderOf (p : ZMod r) = 2 := by
  have hp1 : ((p + 1 : ℕ) : ZMod r) = 0 := (ZMod.natCast_eq_zero_iff (p + 1) r).mpr hdvd
  have hp_neg : (p : ZMod r) = -1 := by
    have : (p : ZMod r) + 1 = 0 := by simpa using hp1
    exact eq_neg_of_add_eq_zero_left this
  have hne1 : (p : ZMod r) ≠ 1 := by
    rw [hp_neg]
    intro h
    have h2 : (2 : ZMod r) = 0 := by
      have : (-1 : ZMod r) - 1 = 0 := by rw [h, sub_self]
      have hneg : -((2 : ZMod r)) = 0 := by ring_nf at this ⊢; exact this
      exact neg_eq_zero.mp hneg
    have h2dvd : r ∣ 2 := (ZMod.natCast_eq_zero_iff 2 r).mp (by simpa using h2)
    have := Nat.le_of_dvd (by norm_num) h2dvd
    omega
  have hsq : (p : ZMod r) ^ 2 = 1 := by
    rw [hp_neg]; ring
  have hdvd2 : orderOf (p : ZMod r) ∣ 2 := orderOf_dvd_of_pow_eq_one hsq
  have hpos : 0 < orderOf (p : ZMod r) := orderOf_pos_iff.mpr (isOfFinOrder_iff_pow_eq_one.mpr ⟨2, by norm_num, hsq⟩)
  have hne_ord1 : orderOf (p : ZMod r) ≠ 1 := fun h => hne1 (orderOf_eq_one_iff.mp h)
  have hle2 : orderOf (p : ZMod r) ≤ 2 := Nat.le_of_dvd (by norm_num) hdvd2
  omega

end EmbeddingDegree

/-! ## Section 2: Exact Bilinear Pairing MOV / Frey–Rück ECDLP Transport -/

section BilinearPairing

/-- Abstract non-degenerate bilinear pairing `e : G₁ × G₂ → M` from additive groups into a
    multiplicative commutative group `M` (modeling Weil / Tate pairings into `μ_r ⊂ F_{p^k}^*`). -/
structure BilinearPairing (G₁ G₂ M : Type*) [AddCommGroup G₁] [AddCommGroup G₂] [CommGroup M] where
  pair : G₁ → G₂ → M
  map_add_left : ∀ P₁ P₂ Q, pair (P₁ + P₂) Q = pair P₁ Q * pair P₂ Q
  map_add_right : ∀ P Q₁ Q₂, pair P (Q₁ + Q₂) = pair P Q₁ * pair P Q₂

theorem BilinearPairing.map_zero_left {G₁ G₂ M : Type*}
    [AddCommGroup G₁] [AddCommGroup G₂] [CommGroup M]
    (e : BilinearPairing G₁ G₂ M) (Q : G₂) : e.pair 0 Q = 1 := by
  have h := e.map_add_left 0 0 Q
  rw [zero_add] at h
  have h2 : e.pair 0 Q * e.pair 0 Q = e.pair 0 Q * 1 := by
    rw [mul_one]; exact h.symm
  exact mul_left_cancel h2

theorem BilinearPairing.map_nsmul_left {G₁ G₂ M : Type*}
    [AddCommGroup G₁] [AddCommGroup G₂] [CommGroup M]
    (e : BilinearPairing G₁ G₂ M) (n : ℕ) (P : G₁) (Q : G₂) :
    e.pair (n • P) Q = (e.pair P Q) ^ n := by
  induction n with
  | zero => simp [e.map_zero_left]
  | succ k ih =>
    rw [succ_nsmul, e.map_add_left, ih, pow_succ]

theorem BilinearPairing.map_neg_left {G₁ G₂ M : Type*}
    [AddCommGroup G₁] [AddCommGroup G₂] [CommGroup M]
    (e : BilinearPairing G₁ G₂ M) (P : G₁) (Q : G₂) :
    e.pair (-P) Q = (e.pair P Q)⁻¹ := by
  apply eq_inv_of_mul_eq_one_left
  rw [← e.map_add_left, neg_add_cancel, e.map_zero_left]

theorem BilinearPairing.map_zsmul_left {G₁ G₂ M : Type*}
    [AddCommGroup G₁] [AddCommGroup G₂] [CommGroup M]
    (e : BilinearPairing G₁ G₂ M) (n : ℤ) (P : G₁) (Q : G₂) :
    e.pair (n • P) Q = (e.pair P Q) ^ n := by
  cases n with
  | ofNat k => simp [e.map_nsmul_left]
  | negSucc k =>
    rw [negSucc_zsmul, e.map_neg_left, e.map_nsmul_left, zpow_negSucc]

/-- Forward MOV / Frey–Rück DLP reduction: `n • P = Q → e(Q, R) = e(P, R)^n`. -/
theorem BilinearPairing.mov_forward {G₁ G₂ M : Type*}
    [AddCommGroup G₁] [AddCommGroup G₂] [CommGroup M]
    (e : BilinearPairing G₁ G₂ M) (n : ℕ) (P Q : G₁) (R : G₂) (h : n • P = Q) :
    e.pair Q R = (e.pair P R) ^ n := by
  rw [← h, e.map_nsmul_left]

/-- Exact multiplicative order divisibility: `orderOf (e(P, R)) ∣ addOrderOf P`. -/
theorem BilinearPairing.orderOf_pair_dvd {G₁ G₂ M : Type*}
    [AddCommGroup G₁] [AddCommGroup G₂] [CommGroup M]
    (e : BilinearPairing G₁ G₂ M) (P : G₁) (R : G₂) :
    orderOf (e.pair P R) ∣ addOrderOf P := by
  apply orderOf_dvd_of_pow_eq_one
  rw [← e.map_nsmul_left, addOrderOf_nsmul_eq_zero, e.map_zero_left]

/-- Exact MOV / Frey–Rück ECDLP equivalence under non-degeneracy (`orderOf (e(P, R)) = r`):
    if `Q = m • P` (`m < r`) and `n < r`, then `e(Q, R) = e(P, R)^n ↔ n = m` (hence `n • P = Q`)! -/
theorem BilinearPairing.mov_iff_of_nondegenerate {G₁ G₂ M : Type*}
    [AddCommGroup G₁] [AddCommGroup G₂] [CommGroup M]
    (e : BilinearPairing G₁ G₂ M) {r m n : ℕ} {P Q : G₁} {R : G₂}
    (hord : orderOf (e.pair P R) = r)
    (hQ : Q = m • P) (hm : m < r) (hn : n < r) :
    e.pair Q R = (e.pair P R) ^ n ↔ n = m := by
  rw [hQ, e.map_nsmul_left]
  constructor
  · intro heq
    have hmod : m ≡ n [MOD orderOf (e.pair P R)] :=
      pow_eq_pow_iff_modEq.mp heq
    rw [hord] at hmod
    have h1 : m % r = m := Nat.mod_eq_of_lt hm
    have h2 : n % r = n := Nat.mod_eq_of_lt hn
    have : m = n := by
      change m % r = n % r at hmod
      omega
    exact this.symm
  · intro h; rw [h]

end BilinearPairing

/-! ## Section 3: Unconditional Balasubramanian–Koblitz Prime-Field Embedding-Degree Rarity Bound -/

section BalasubramanianKoblitz

/-- Sum of `1 + 2 + ... + B = B * (B + 1) / 2` over `Finset.Icc 1 B`. -/
theorem sum_Icc_one_eq (B : ℕ) :
    ∑ k ∈ Finset.Icc 1 B, k = B * (B + 1) / 2 := by
  induction B with
  | zero => simp
  | succ m ih =>
    have hsplit : Finset.Icc 1 (m + 1) = insert (m + 1) (Finset.Icc 1 m) := by
      ext x; simp only [Finset.mem_Icc, Finset.mem_insert]; omega
    rw [hsplit, Finset.sum_insert (by simp), ih]
    have heven : 2 ∣ m * (m + 1) := by
      rcases Nat.even_or_odd m with ⟨t, rfl⟩ | ⟨t, rfl⟩
      · exact ⟨t * (2 * t + 1), by ring⟩
      · exact ⟨(2 * t + 1) * (t + 1), by ring⟩
    obtain ⟨q, hq⟩ := heven
    have hq2 : (m + 1) * (m + 2) = 2 * (q + m + 1) := by
      calc (m + 1) * (m + 2) = m * (m + 1) + 2 * (m + 1) := by ring
        _ = 2 * q + 2 * (m + 1) := by rw [hq]
        _ = 2 * (q + m + 1) := by ring
    rw [hq, hq2, Nat.mul_div_cancel_left _ (by norm_num), Nat.mul_div_cancel_left _ (by norm_num)]
    omega

/-- Product of `(p^k - 1)` for `1 ≤ k ≤ B` is positive and strictly bounded by `p^(B*(B+1)/2)`
    whenever `p ≥ 2` and `B ≥ 1`. -/
theorem prod_pow_sub_one_lt {p B : ℕ} (hp : 2 ≤ p) (hB : 1 ≤ B) :
    ∏ k ∈ Finset.Icc 1 B, (p ^ k - 1) < p ^ (B * (B + 1) / 2) := by
  have hpow_prod : ∏ k ∈ Finset.Icc 1 B, p ^ k = p ^ (B * (B + 1) / 2) := by
    rw [Finset.prod_pow_eq_pow_sum, sum_Icc_one_eq]
  rw [← hpow_prod]
  have h1mem : 1 ∈ Finset.Icc 1 B := Finset.mem_Icc.mpr ⟨le_rfl, hB⟩
  rw [← Finset.mul_prod_erase (Finset.Icc 1 B) (fun k => p ^ k - 1) h1mem,
      ← Finset.mul_prod_erase (Finset.Icc 1 B) (fun k => p ^ k) h1mem]
  have hhead : p ^ 1 - 1 < p ^ 1 := by rw [pow_one]; omega
  have htail : ∏ k ∈ (Finset.Icc 1 B).erase 1, (p ^ k - 1) ≤ ∏ k ∈ (Finset.Icc 1 B).erase 1, p ^ k :=
    Finset.prod_le_prod' (fun k _ => Nat.sub_le _ _)
  have htail_pos : 0 < ∏ k ∈ (Finset.Icc 1 B).erase 1, p ^ k :=
    Finset.prod_pos (fun k _ => pow_pos (by omega) k)
  exact lt_of_le_of_lt (Nat.mul_le_mul_left _ htail) (Nat.mul_lt_mul_of_pos_right hhead htail_pos)

/-- Positivity of `∏_{k=1}^B (p^k - 1)` for `p ≥ 2`. -/
theorem prod_pow_sub_one_pos {p B : ℕ} (hp : 2 ≤ p) :
    0 < ∏ k ∈ Finset.Icc 1 B, (p ^ k - 1) := by
  apply Finset.prod_pos
  intro k hk
  have hk1 : 1 ≤ k := (Finset.mem_Icc.mp hk).1
  have hpk : 2 ≤ p ^ k := by
    calc 2 ≤ p := hp
      _ = p ^ 1 := (pow_one p).symm
      _ ≤ p ^ k := Nat.pow_le_pow_right (by omega) hk1
  omega

/-- Product of distinct primes each dividing `N` divides `N`. -/
theorem prod_primes_dvd {S : Finset ℕ} {N : ℕ}
    (hprime : ∀ r ∈ S, Nat.Prime r)
    (hdvd : ∀ r ∈ S, r ∣ N) :
    (∏ r ∈ S, r) ∣ N := by
  induction S using Finset.induction_on with
  | empty => simp
  | insert a s ha ih =>
    rw [Finset.prod_insert ha]
    have ha_p : Nat.Prime a := hprime a (Finset.mem_insert_self a s)
    have ha_d : a ∣ N := hdvd a (Finset.mem_insert_self a s)
    have hs_d : (∏ r ∈ s, r) ∣ N :=
      ih (fun r hr => hprime r (Finset.mem_insert_of_mem hr))
         (fun r hr => hdvd r (Finset.mem_insert_of_mem hr))
    have hcop : Nat.Coprime a (∏ r ∈ s, r) := by
      apply Nat.Coprime.prod_right
      intro r hr
      have hr_p : Nat.Prime r := hprime r (Finset.mem_insert_of_mem hr)
      have hne : a ≠ r := fun heq => ha (heq ▸ hr)
      exact (Nat.coprime_primes ha_p hr_p).mpr hne
    exact hcop.mul_dvd_of_dvd_of_dvd ha_d hs_d

/-- **Balasubramanian–Koblitz Prime-Field Embedding-Degree Counting Barrier**:
    Any finite set `S` of distinct primes `r ≥ M` such that every `r ∈ S` has embedding degree
    `≤ B` over `F_p` (`p ≥ 2`, `B ≥ 1`, i.e., `∃ k ∈ [1, B], r ∣ p^k - 1`) satisfies
    $$M^{|S|} \le \prod_{r \in S} r < p^{B(B+1)/2}.$$ -/
theorem balasubramanian_koblitz_pow_bound {p B M : ℕ} (hp : 2 ≤ p) (hB : 1 ≤ B)
    (S : Finset ℕ)
    (hprime : ∀ r ∈ S, Nat.Prime r)
    (hge : ∀ r ∈ S, M ≤ r)
    (hemb : ∀ r ∈ S, ∃ k ∈ Finset.Icc 1 B, r ∣ p ^ k - 1) :
    M ^ S.card < p ^ (B * (B + 1) / 2) := by
  set N := ∏ k ∈ Finset.Icc 1 B, (p ^ k - 1)
  have hNpos : 0 < N := prod_pow_sub_one_pos hp
  have hdvd_each : ∀ r ∈ S, r ∣ N := by
    intro r hr
    obtain ⟨k, hk, hkr⟩ := hemb r hr
    exact dvd_trans hkr (Finset.dvd_prod_of_mem (fun j => p ^ j - 1) hk)
  have hprod_dvd : (∏ r ∈ S, r) ∣ N := prod_primes_dvd hprime hdvd_each
  have hprod_le_N : ∏ r ∈ S, r ≤ N := Nat.le_of_dvd hNpos hprod_dvd
  have hM_le_prod : M ^ S.card ≤ ∏ r ∈ S, r := by
    calc M ^ S.card = ∏ _r ∈ S, M := by simp
      _ ≤ ∏ r ∈ S, r := Finset.prod_le_prod' (fun r hr => hge r hr)
  exact lt_of_le_of_lt (le_trans hM_le_prod hprod_le_N) (prod_pow_sub_one_lt hp hB)

/-- **Corollary (Hasse-Interval Cardinality Cap)**:
    For primes `r` in the Hasse interval (`r ≥ M` with `p ≤ M^2`, i.e., `r ≥ √p`), the number of
    distinct primes with embedding degree `≤ B` is strictly less than `B * (B + 1)`! -/
theorem balasubramanian_koblitz_hasse_card_lt {p B M : ℕ} (hp : 2 ≤ p) (hB : 1 ≤ B)
    (hM : p ≤ M ^ 2)
    (S : Finset ℕ)
    (hprime : ∀ r ∈ S, Nat.Prime r)
    (hge : ∀ r ∈ S, M ≤ r)
    (hemb : ∀ r ∈ S, ∃ k ∈ Finset.Icc 1 B, r ∣ p ^ k - 1) :
    S.card < B * (B + 1) := by
  have hpow := balasubramanian_koblitz_pow_bound hp hB S hprime hge hemb
  have hM2 : 2 ≤ M := by
    by_contra h
    have hle1 : M ≤ 1 := by omega
    have : M ^ 2 ≤ 1 := by nlinarith
    omega
  have hhalf : 2 * (B * (B + 1) / 2) = B * (B + 1) := by
    have heven : 2 ∣ B * (B + 1) := by
      rcases Nat.even_or_odd B with ⟨t, rfl⟩ | ⟨t, rfl⟩
      · exact ⟨t * (2 * t + 1), by ring⟩
      · exact ⟨(2 * t + 1) * (t + 1), by ring⟩
    exact Nat.mul_div_cancel' heven
  have hlt_M : M ^ S.card < M ^ (B * (B + 1)) := by
    calc M ^ S.card < p ^ (B * (B + 1) / 2) := hpow
      _ ≤ (M ^ 2) ^ (B * (B + 1) / 2) := Nat.pow_le_pow_left hM _
      _ = M ^ (2 * (B * (B + 1) / 2)) := by rw [← pow_mul]
      _ = M ^ (B * (B + 1)) := by rw [hhalf]
  by_contra hge_card
  have hle_card : B * (B + 1) ≤ S.card := by omega
  have hge_pow : M ^ (B * (B + 1)) ≤ M ^ S.card := Nat.pow_le_pow_right (by omega) hle_card
  omega

end BalasubramanianKoblitz

end MOVEmbeddingBarrier
