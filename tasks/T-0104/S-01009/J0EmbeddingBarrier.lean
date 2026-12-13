import Mathlib.Data.Nat.Prime.Basic
import Mathlib.Tactic

/-!
# Diophantine Impossibility of Low MOV Embedding Degrees and Sextic-Twist Factorization
# on Prime-Order j = 0 CM Elliptic Curves over Prime Fields F_p (p = 1 mod 3)

For a prime-order non-anomalous j = 0 elliptic curve E_b / F_p : y^2 = x^3 + b
with prime p >= 7 (p = 1 mod 3), prime order r = #E_b(F_p) = p + 1 - t >= 5 (r != p),
and CM norm equation 4*p = t^2 + 3*v^2 (from End(E_b) = Z[omega]):

1. `sextic_twist_order_product`: exact 6-factor identity relating #E_b(F_{p^6}) to the
   product of the six sextic-twist group orders over F_p.
2. `no_embedding_degree_1`: r does not divide p - 1.
3. `embedding_degree_2_unique`: r | (p + 1) implies (p, r, t) = (13, 7, 7).
4. `no_embedding_degree_3`: r does not divide p^2 + p + 1.
5. `no_embedding_degree_4`: r does not divide p^2 + 1.
6. `no_embedding_degree_6`: r does not divide p^2 - p + 1.
7. `bn_even_bit_pseudo_mersenne_lower_bound`: for any nonzero u in Z and any integer B
   with B^2 > p_BN(u) = 36*u^4 + 36*u^3 + 24*u^2 + 6*u + 1, we have
   B^2 - p_BN(u) >= 9*u^2 + 6*u + 3.
-/

namespace J0EmbeddingBarrier

/-- Exact 6-twist factorization of #E_b(F_{p^6}) = p^6 + 1 - Tr(pi_p^6)
    into the six sextic-twist orders over F_p whenever 4*p = t^2 + 3*v^2. -/
theorem sextic_twist_order_product (p t v : ℤ) (hnorm : 4 * p = t ^ 2 + 3 * v ^ 2) :
    16 * (p ^ 6 + 1 - (t ^ 6 - 6 * p * t ^ 4 + 9 * p ^ 2 * t ^ 2 - 2 * p ^ 3)) =
      (p + 1 - t) * (p + 1 + t) *
      (2 * p + 2 + t - 3 * v) * (2 * p + 2 + t + 3 * v) *
      (2 * p + 2 - t - 3 * v) * (2 * p + 2 - t + 3 * v) := by
  have hv : 3 * v ^ 2 = 4 * p - t ^ 2 := by linarith
  have h1 : (2 * p + 2 + t - 3 * v) * (2 * p + 2 + t + 3 * v) =
      (2 * p + 2 + t) ^ 2 - 3 * (3 * v ^ 2) := by ring
  have h2 : (2 * p + 2 - t - 3 * v) * (2 * p + 2 - t + 3 * v) =
      (2 * p + 2 - t) ^ 2 - 3 * (3 * v ^ 2) := by ring
  calc
    16 * (p ^ 6 + 1 - (t ^ 6 - 6 * p * t ^ 4 + 9 * p ^ 2 * t ^ 2 - 2 * p ^ 3))
        = (p + 1 - t) * (p + 1 + t) *
          ((2 * p + 2 + t) ^ 2 - 3 * (4 * p - t ^ 2)) *
          ((2 * p + 2 - t) ^ 2 - 3 * (4 * p - t ^ 2)) := by ring
    _ = (p + 1 - t) * (p + 1 + t) *
        ((2 * p + 2 + t) ^ 2 - 3 * (3 * v ^ 2)) *
        ((2 * p + 2 - t) ^ 2 - 3 * (3 * v ^ 2)) := by rw [hv]
    _ = (p + 1 - t) * (p + 1 + t) *
        (2 * p + 2 + t - 3 * v) * (2 * p + 2 + t + 3 * v) *
        (2 * p + 2 - t - 3 * v) * (2 * p + 2 - t + 3 * v) := by
      rw [← h1, ← h2]; ring

/-- Helper: a prime cannot equal x^2 for any integer x. -/
private lemma prime_ne_sq {p : ℕ} (hp : Nat.Prime p) (x : ℤ) : (p : ℤ) ≠ x ^ 2 := by
  intro h
  have hx_nat : p = x.natAbs * x.natAbs := by
    have h1 : (p : ℤ) = (x.natAbs : ℤ) * (x.natAbs : ℤ) := by
      rw [h]; simpa [sq] using (Int.natAbs_mul_self' x).symm
    exact_mod_cast h1
  have hdvd : x.natAbs ∣ p := ⟨x.natAbs, hx_nat⟩
  rcases hp.eq_one_or_self_of_dvd x.natAbs hdvd with h1 | hp_eq
  · rw [h1] at hx_nat; exact hp.ne_one hx_nat
  · rw [hp_eq] at hx_nat
    have hgt : p ≥ 2 := hp.two_le
    nlinarith

/-- Helper: 4*p != t^2 for any prime p. -/
private lemma four_prime_ne_sq {p : ℕ} (hp : Nat.Prime p) (t : ℤ) :
    4 * (p : ℤ) ≠ t ^ 2 := by
  intro h
  have ht_mod : t % 2 = 0 ∨ t % 2 = 1 := by omega
  rcases ht_mod with h0 | h1
  · set k : ℤ := t / 2
    have ht_eq : t = 2 * k := by omega
    rw [ht_eq] at h
    exact prime_ne_sq hp k (by linarith)
  · have ht_eq : t = 2 * (t / 2) + 1 := by omega
    rw [ht_eq] at h
    ring_nf at h
    omega

/-- Helper: for prime p >= 7 and prime r >= 5 with r = p + 1 - t and 4*p = t^2 + 3*v^2,
    both t and v are odd, and v^2 >= 1. -/
private lemma tv_odd_and_v_ne_zero {p r : ℕ} {t v : ℤ}
    (hp : Nat.Prime p) (hr : Nat.Prime r) (hp_ge : p ≥ 7) (hr_ge : r ≥ 5)
    (ht_rel : (r : ℤ) = (p : ℤ) + 1 - t) (hnorm : 4 * (p : ℤ) = t ^ 2 + 3 * v ^ 2) :
    t % 2 = 1 ∧ v % 2 = 1 ∧ v ^ 2 ≥ 1 := by
  have hp_odd : p % 2 = 1 := by
    rcases hp.eq_two_or_odd with h2 | hodd
    · omega
    · exact hodd
  have hr_odd : r % 2 = 1 := by
    rcases hr.eq_two_or_odd with h2 | hodd
    · omega
    · exact hodd
  have ht_odd : t % 2 = 1 := by omega
  have hv_ne : v ≠ 0 := by
    intro hv0
    rw [hv0] at hnorm
    exact four_prime_ne_sq hp t (by linarith)
  have hv_sq : v ^ 2 ≥ 1 := by
    have : v ≥ 1 ∨ v ≤ -1 := by omega
    rcases this with h | h <;> nlinarith
  have hv_odd : v % 2 = 1 := by
    have hmod : (t ^ 2 + 3 * v ^ 2) % 4 = 0 := by omega
    have ht2 : t ^ 2 % 4 = 1 := by
      have : t = 2 * (t / 2) + 1 := by omega
      rw [this]; ring_nf; omega
    have hv_mod : v % 2 = 0 ∨ v % 2 = 1 := by omega
    rcases hv_mod with h0 | h1
    · exfalso
      have : v = 2 * (v / 2) := by omega
      rw [this] at hmod; ring_nf at hmod; omega
    · exact h1
  exact ⟨ht_odd, hv_odd, hv_sq⟩

/-- Helper: 4*r = (t - 2)^2 + 3*v^2. -/
private lemma four_r_eq {p r : ℕ} {t v : ℤ}
    (ht_rel : (r : ℤ) = (p : ℤ) + 1 - t) (hnorm : 4 * (p : ℤ) = t ^ 2 + 3 * v ^ 2) :
    4 * (r : ℤ) = (t - 2) ^ 2 + 3 * v ^ 2 := by
  linarith

/-- Helper: no integer square lies strictly between consecutive non-negative squares. -/
private lemma no_sq_between (a x : ℤ) (ha : 0 ≤ a) (hx : 0 ≤ x)
    (h1 : a ^ 2 < x ^ 2) (h2 : x ^ 2 < (a + 1) ^ 2) : False := by
  have hlt1 : a < x := by nlinarith
  have hlt2 : x < a + 1 := by nlinarith
  omega

/-- Helper: if an odd integer equals r * c then c is odd. -/
private lemma odd_of_mul_eq_odd {a b c : ℤ} (h : a = b * c) (ha : a % 2 = 1) : c % 2 = 1 := by
  have hc : c % 2 = 0 ∨ c % 2 = 1 := by omega
  rcases hc with h0 | h1
  · exfalso
    have heq : c = 2 * (c / 2) := by omega
    rw [heq] at h
    have h2 : a = 2 * (b * (c / 2)) := by linarith
    omega
  · exact h1

/-- Theorem 2 (k = 1): No prime-order j = 0 curve over F_p (p >= 7 prime, r >= 5 prime)
    has MOV embedding degree k_emb = 1 (i.e. r does not divide p - 1). -/
theorem no_embedding_degree_1 {p r : ℕ} {t v : ℤ}
    (hp : Nat.Prime p) (hr : Nat.Prime r) (hp_ge : p ≥ 7) (hr_ge : r ≥ 5)
    (ht_rel : (r : ℤ) = (p : ℤ) + 1 - t) (hnorm : 4 * (p : ℤ) = t ^ 2 + 3 * v ^ 2) :
    ¬ ((r : ℤ) ∣ (p : ℤ) - 1) := by
  intro hdvd
  obtain ⟨ht_odd, _, hv_sq⟩ := tv_odd_and_v_ne_zero hp hr hp_ge hr_ge ht_rel hnorm
  have h4r := four_r_eq ht_rel hnorm
  have hdvd_t2 : (r : ℤ) ∣ t - 2 := by
    rcases hdvd with ⟨k, hk⟩
    exact ⟨k - 1, by linarith⟩
  have ht2_ne : t - 2 ≠ 0 := by omega
  rcases hdvd_t2 with ⟨c, hc⟩
  have hc_ne : c ≠ 0 := by
    intro hc0; rw [hc0] at hc; omega
  have hc_sq : c ^ 2 ≥ 1 := by
    have : c ≥ 1 ∨ c ≤ -1 := by omega
    rcases this with h | h <;> nlinarith
  have hsq : (t - 2) ^ 2 = (r : ℤ) ^ 2 * c ^ 2 := by rw [hc]; ring
  nlinarith

/-- Theorem 2 (k = 2): Among all prime-order non-anomalous j = 0 curves over F_p
    (p >= 7 prime, p = 1 mod 3, r >= 5 prime), r | (p + 1) implies (p, r, t) = (13, 7, 7). -/
theorem embedding_degree_2_unique {p r : ℕ} {t v : ℤ}
    (hp : Nat.Prime p) (hr : Nat.Prime r) (hp_ge : p ≥ 7) (hp_mod3 : p % 3 = 1)
    (hr_ge : r ≥ 5) (ht_rel : (r : ℤ) = (p : ℤ) + 1 - t)
    (hnorm : 4 * (p : ℤ) = t ^ 2 + 3 * v ^ 2)
    (hdvd : (r : ℤ) ∣ (p : ℤ) + 1) :
    p = 13 ∧ r = 7 ∧ t = 7 := by
  obtain ⟨ht_odd, _, hv_sq⟩ := tv_odd_and_v_ne_zero hp hr hp_ge hr_ge ht_rel hnorm
  have h4r := four_r_eq ht_rel hnorm
  have hdvd_t : (r : ℤ) ∣ t := by
    rcases hdvd with ⟨k, hk⟩
    exact ⟨k - 1, by linarith⟩
  rcases hdvd_t with ⟨c, hc⟩
  have hc_ne : c ≠ 0 := by
    intro hc0; rw [hc0] at hc; omega
  have hc_pos : c ≥ 1 := by
    by_contra hneg
    have hle : c ≤ -1 := by omega
    have ht_le : t ≤ -(r : ℤ) := by nlinarith
    nlinarith
  have hc_eq1 : c = 1 := by
    by_contra hne
    have hge2 : c ≥ 2 := by omega
    have ht_ge : t ≥ 2 * (r : ℤ) := by nlinarith
    nlinarith
  rw [hc_eq1, mul_one] at hc
  have hr_le7 : r ≤ 7 := by
    have : ((r : ℤ) - 2) ^ 2 + 3 ≤ 4 * (r : ℤ) := by nlinarith
    nlinarith
  interval_cases r
  · omega
  · norm_num at hr
  · refine ⟨?_, rfl, ?_⟩ <;> omega

/-- Theorem 2 (k = 3): No prime-order non-anomalous j = 0 curve over F_p
    (p >= 7 prime, p = 1 mod 3, r >= 5 prime) has k_emb = 3 (r does not divide p^2 + p + 1). -/
theorem no_embedding_degree_3 {p r : ℕ} {t v : ℤ}
    (hp : Nat.Prime p) (hr : Nat.Prime r) (hp_ge : p ≥ 7) (hp_mod3 : p % 3 = 1)
    (hr_ge : r ≥ 5) (ht_rel : (r : ℤ) = (p : ℤ) + 1 - t)
    (hnorm : 4 * (p : ℤ) = t ^ 2 + 3 * v ^ 2) :
    ¬ ((r : ℤ) ∣ (p : ℤ) ^ 2 + (p : ℤ) + 1) := by
  intro hdvd
  obtain ⟨ht_odd, _, hv_sq⟩ := tv_odd_and_v_ne_zero hp hr hp_ge hr_ge ht_rel hnorm
  have h4r := four_r_eq ht_rel hnorm
  have hdvd_poly : (r : ℤ) ∣ t ^ 2 - t + 1 := by
    rcases hdvd with ⟨k, hk⟩
    refine ⟨k - ((r : ℤ) + 2 * t - 1), ?_⟩
    have hp_eq : (p : ℤ) = (r : ℤ) + t - 1 := by linarith
    rw [hp_eq] at hk
    linarith
  rcases hdvd_poly with ⟨c, hc⟩
  have hpos : t ^ 2 - t + 1 > 0 := by nlinarith
  have hc_pos : c ≥ 1 := by nlinarith
  have hpoly_odd : (t ^ 2 - t + 1) % 2 = 1 := by
    have : t = 2 * (t / 2) + 1 := by omega
    rw [this]; ring_nf; omega
  have hc_odd : c % 2 = 1 := odd_of_mul_eq_odd hc hpoly_odd
  by_cases hc1 : c = 1
  · rw [hc1, mul_one] at hc
    exact prime_ne_sq hp t (by linarith)
  · by_cases hc3 : c = 3
    · rw [hc3] at hc
      have h3p : 3 * (p : ℤ) = (t + 1) ^ 2 - 3 := by linarith
      have h3dvd : (t + 1) ^ 2 % 3 = 0 := by omega
      have ht1_mod : (t + 1) % 3 = 0 := by
        have hcases : (t + 1) % 3 = 0 ∨ (t + 1) % 3 = 1 ∨ (t + 1) % 3 = 2 := by omega
        rcases hcases with h0 | h1 | h2
        · exact h0
        · exfalso
          have : t + 1 = 3 * ((t + 1) / 3) + 1 := by omega
          rw [this] at h3dvd; ring_nf at h3dvd; omega
        · exfalso
          have : t + 1 = 3 * ((t + 1) / 3) + 2 := by omega
          rw [this] at h3dvd; ring_nf at h3dvd; omega
      have : t + 1 = 3 * ((t + 1) / 3) := by omega
      rw [this] at h3p
      ring_nf at h3p
      omega
    · have hc5 : c ≥ 5 := by omega
      have hbound : 4 * (t ^ 2 - t + 1) ≥ 5 * (t - 2) ^ 2 + 15 := by nlinarith
      have ht_lo : t ≥ 3 := by nlinarith
      have ht_hi : t ≤ 13 := by nlinarith
      have hrc_ge : (r : ℤ) * c ≥ 25 := by nlinarith
      interval_cases t
      · -- t = 3: 7 >= 25
        omega
      · omega
      · -- t = 5: 21 >= 25
        omega
      · omega
      · -- t = 7: r * c = 43 with r >= 5, c >= 5 => r <= 8
        have hr_le : r ≤ 8 := by nlinarith
        interval_cases r <;> omega
      · omega
      · -- t = 9: r * c = 73 with r >= 5, c >= 5 => r <= 14
        have hr_le : r ≤ 14 := by nlinarith
        interval_cases r <;> omega
      · omega
      · -- t = 11: r * c = 111 with r >= 5, c >= 5 => r <= 22
        have hr_le : r ≤ 22 := by nlinarith
        interval_cases r <;> omega
      · omega
      · -- t = 13: r * c = 157 with r >= 5, c >= 5 => r <= 31
        have hr_le : r ≤ 31 := by nlinarith
        interval_cases r <;> omega

/-- Theorem 2 (k = 4): No prime-order non-anomalous j = 0 curve over F_p
    (p >= 7 prime, p = 1 mod 3, r >= 5 prime, r != p) has k_emb = 4 (r does not divide p^2 + 1). -/
theorem no_embedding_degree_4 {p r : ℕ} {t v : ℤ}
    (hp : Nat.Prime p) (hr : Nat.Prime r) (hp_ge : p ≥ 7) (hp_mod3 : p % 3 = 1)
    (hr_ge : r ≥ 5) (hr_ne_p : r ≠ p) (ht_rel : (r : ℤ) = (p : ℤ) + 1 - t)
    (hnorm : 4 * (p : ℤ) = t ^ 2 + 3 * v ^ 2) :
    ¬ ((r : ℤ) ∣ (p : ℤ) ^ 2 + 1) := by
  intro hdvd
  obtain ⟨ht_odd, _, hv_sq⟩ := tv_odd_and_v_ne_zero hp hr hp_ge hr_ge ht_rel hnorm
  have h4r := four_r_eq ht_rel hnorm
  have ht_ne1 : t ≠ 1 := by omega
  have hdvd_poly : (r : ℤ) ∣ t ^ 2 - 2 * t + 2 := by
    rcases hdvd with ⟨k, hk⟩
    refine ⟨k - ((r : ℤ) + 2 * t - 2), ?_⟩
    have hp_eq : (p : ℤ) = (r : ℤ) + t - 1 := by linarith
    rw [hp_eq] at hk
    linarith
  rcases hdvd_poly with ⟨c, hc⟩
  have hpos : t ^ 2 - 2 * t + 2 > 0 := by nlinarith
  have hc_pos : c ≥ 1 := by nlinarith
  have hpoly_odd : (t ^ 2 - 2 * t + 2) % 2 = 1 := by
    have : t = 2 * (t / 2) + 1 := by omega
    rw [this]; ring_nf; omega
  have hc_odd : c % 2 = 1 := odd_of_mul_eq_odd hc hpoly_odd
  by_cases hc1 : c = 1
  · rw [hc1, mul_one] at hc
    have h3v : 3 * v ^ 2 = 3 * t ^ 2 - 4 * t + 4 := by linarith
    have ht_mod3 : t % 3 = 1 := by omega
    set m : ℤ := (t - 1) / 3
    have ht_m : t = 3 * m + 1 := by omega
    rw [ht_m] at h3v
    have hv_m : v ^ 2 = 9 * m ^ 2 + 2 * m + 1 := by linarith
    have hm_ne0 : m ≠ 0 := by omega
    have hv_abs_sq : (|v|) ^ 2 = 9 * m ^ 2 + 2 * m + 1 := by rw [sq_abs]; exact hv_m
    rcases lt_or_gt_of_ne hm_ne0 with hm_neg | hm_pos
    · have hring : (-3 * m - 1 + 1) ^ 2 = 9 * m ^ 2 := by ring
      have hlo : (-3 * m - 1) ^ 2 < (|v|) ^ 2 := by nlinarith
      have hhi : (|v|) ^ 2 < (-3 * m - 1 + 1) ^ 2 := by linarith
      exact no_sq_between (-3 * m - 1) |v| (by omega) (abs_nonneg v) hlo hhi
    · have hring : (3 * m + 1) ^ 2 = 9 * m ^ 2 + 6 * m + 1 := by ring
      have hlo : (3 * m) ^ 2 < (|v|) ^ 2 := by nlinarith
      have hhi : (|v|) ^ 2 < (3 * m + 1) ^ 2 := by linarith
      exact no_sq_between (3 * m) |v| (by omega) (abs_nonneg v) hlo hhi
  · by_cases hc3 : c = 3
    · rw [hc3] at hc
      set a : ℤ := t + 2 - 3 * v
      set b : ℤ := t + 2 + 3 * v
      have hab : a * b = 8 := by
        have : (t + 2 - 3 * v) * (t + 2 + 3 * v) = 8 := by linarith [hnorm, ht_rel, hc]
        exact this
      have h6v : b - a = 6 * v := by ring
      have ha_dvd : a ∣ 8 := ⟨b, hab.symm⟩
      have hpos8 : (0 : ℤ) < 8 := by norm_num
      have h1 : a ≤ 8 := Int.le_of_dvd hpos8 ha_dvd
      have h2 : -a ≤ 8 := Int.le_of_dvd hpos8 (neg_dvd.mpr ha_dvd)
      have ha_lo : -8 ≤ a := by omega
      interval_cases a <;> omega
    · have hc5 : c ≥ 5 := by omega
      have hbound : 4 * (t ^ 2 - 2 * t + 2) ≥ 5 * (t - 2) ^ 2 + 15 := by nlinarith
      have ht_lo : t ≥ 3 := by nlinarith
      have ht_hi : t ≤ 9 := by nlinarith
      have hrc_ge : (r : ℤ) * c ≥ 25 := by nlinarith
      interval_cases t
      · omega
      · omega
      · omega
      · omega
      · -- t = 7: r * c = 37 with r >= 5, c >= 5 => r <= 7
        have hr_le : r ≤ 7 := by nlinarith
        interval_cases r <;> omega
      · omega
      · -- t = 9: r * c = 65 with r >= 5, c >= 5 => r <= 13
        have hr_le : r ≤ 13 := by nlinarith
        interval_cases r
        · have hp13 : (p : ℤ) = 13 := by omega
          nlinarith
        · omega
        · omega
        · omega
        · omega
        · omega
        · omega
        · omega
        · omega

/-- Theorem 2 (k = 6): No prime-order non-anomalous j = 0 curve over F_p
    (p >= 7 prime, p = 1 mod 3, r >= 5 prime, r != p) has k_emb = 6 (r does not divide p^2 - p + 1). -/
theorem no_embedding_degree_6 {p r : ℕ} {t v : ℤ}
    (hp : Nat.Prime p) (hr : Nat.Prime r) (hp_ge : p ≥ 7) (hp_mod3 : p % 3 = 1)
    (hr_ge : r ≥ 5) (hr_ne_p : r ≠ p) (ht_rel : (r : ℤ) = (p : ℤ) + 1 - t)
    (hnorm : 4 * (p : ℤ) = t ^ 2 + 3 * v ^ 2) :
    ¬ ((r : ℤ) ∣ (p : ℤ) ^ 2 - (p : ℤ) + 1) := by
  intro hdvd
  obtain ⟨ht_odd, _, hv_sq⟩ := tv_odd_and_v_ne_zero hp hr hp_ge hr_ge ht_rel hnorm
  have h4r := four_r_eq ht_rel hnorm
  have ht_ne1 : t ≠ 1 := by omega
  have hdvd_poly : (r : ℤ) ∣ t ^ 2 - 3 * t + 3 := by
    rcases hdvd with ⟨k, hk⟩
    refine ⟨k - ((r : ℤ) + 2 * t - 3), ?_⟩
    have hp_eq : (p : ℤ) = (r : ℤ) + t - 1 := by linarith
    rw [hp_eq] at hk
    linarith
  rcases hdvd_poly with ⟨c, hc⟩
  have hpos : t ^ 2 - 3 * t + 3 > 0 := by nlinarith
  have hc_pos : c ≥ 1 := by nlinarith
  have hpoly_odd : (t ^ 2 - 3 * t + 3) % 2 = 1 := by
    have : t = 2 * (t / 2) + 1 := by omega
    rw [this]; ring_nf; omega
  have hc_odd : c % 2 = 1 := odd_of_mul_eq_odd hc hpoly_odd
  by_cases hc1 : c = 1
  · rw [hc1, mul_one] at hc
    have h3v : 3 * v ^ 2 = 3 * t ^ 2 - 8 * t + 8 := by linarith
    have ht_mod3 : t % 3 = 1 := by omega
    set m : ℤ := (t - 1) / 3
    have ht_m : t = 3 * m + 1 := by omega
    rw [ht_m] at h3v
    have hv_m : v ^ 2 = 9 * m ^ 2 - 2 * m + 1 := by linarith
    have hm_ne0 : m ≠ 0 := by omega
    have hv_abs_sq : (|v|) ^ 2 = 9 * m ^ 2 - 2 * m + 1 := by rw [sq_abs]; exact hv_m
    rcases lt_or_gt_of_ne hm_ne0 with hm_neg | hm_pos
    · have hring : (-3 * m + 1) ^ 2 = 9 * m ^ 2 - 6 * m + 1 := by ring
      have hlo : (-3 * m) ^ 2 < (|v|) ^ 2 := by nlinarith
      have hhi : (|v|) ^ 2 < (-3 * m + 1) ^ 2 := by linarith
      exact no_sq_between (-3 * m) |v| (by omega) (abs_nonneg v) hlo hhi
    · have hring1 : (3 * m - 1) ^ 2 = 9 * m ^ 2 - 6 * m + 1 := by ring
      have hring2 : (3 * m - 1 + 1) ^ 2 = 9 * m ^ 2 := by ring
      have hlo : (3 * m - 1) ^ 2 < (|v|) ^ 2 := by linarith
      have hhi : (|v|) ^ 2 < (3 * m - 1 + 1) ^ 2 := by linarith
      exact no_sq_between (3 * m - 1) |v| (by omega) (abs_nonneg v) hlo hhi
  · by_cases hc3 : c = 3
    · rw [hc3] at hc
      have h3p : 3 * (p : ℤ) = t ^ 2 := by linarith
      have ht_mod3 : t % 3 = 0 := by
        have hcases : t % 3 = 0 ∨ t % 3 = 1 ∨ t % 3 = 2 := by omega
        rcases hcases with h0 | h1 | h2
        · exact h0
        · exfalso
          have : t = 3 * (t / 3) + 1 := by omega
          rw [this] at h3p; ring_nf at h3p; omega
        · exfalso
          have : t = 3 * (t / 3) + 2 := by omega
          rw [this] at h3p; ring_nf at h3p; omega
      have : t = 3 * (t / 3) := by omega
      rw [this] at h3p
      ring_nf at h3p
      omega
    · have hc5 : c ≥ 5 := by omega
      have hbound : 4 * (t ^ 2 - 3 * t + 3) ≥ 5 * (t - 2) ^ 2 + 15 := by nlinarith
      nlinarith

/-- Theorem 3: Even-bit-length pseudo-Mersenne incompatibility of Barreto-Naehrig k_emb = 12 primes.
    For every nonzero integer u and every integer B with B^2 > p_BN(u) = 36u^4 + 36u^3 + 24u^2 + 6u + 1,
    the offset c = B^2 - p_BN(u) satisfies c >= 9u^2 + 6u + 3 = (3u + 1)^2 + 2. -/
theorem bn_even_bit_pseudo_mersenne_lower_bound (u B : ℤ) (hu : u ≠ 0)
    (hB : B ^ 2 > 36 * u ^ 4 + 36 * u ^ 3 + 24 * u ^ 2 + 6 * u + 1) :
    B ^ 2 - (36 * u ^ 4 + 36 * u ^ 3 + 24 * u ^ 2 + 6 * u + 1) ≥ 9 * u ^ 2 + 6 * u + 3 := by
  set A : ℤ := 6 * u ^ 2 + 3 * u + 1
  have hsq_id : 36 * u ^ 4 + 36 * u ^ 3 + 24 * u ^ 2 + 6 * u + 1 = A ^ 2 + 3 * u ^ 2 := by
    dsimp [A]; ring
  have hu2 : u ^ 2 ≥ 1 := by
    have : u ≥ 1 ∨ u ≤ -1 := by omega
    rcases this with h | h <;> nlinarith
  have hA_pos : A ≥ 0 := by
    dsimp [A]
    have : 2 * (6 * u ^ 2 + 3 * u + 1) = (3 * u + 1) ^ 2 + 3 * u ^ 2 + 1 := by ring
    nlinarith
  have hB_sq_gt : (|B|) ^ 2 > A ^ 2 := by
    rw [sq_abs]
    linarith [hsq_id, hu2]
  have hB_abs_gt : |B| > A := by
    by_contra hle
    push_neg at hle
    have : (|B|) ^ 2 ≤ A ^ 2 := by nlinarith [abs_nonneg B]
    linarith
  have hB_abs_ge : |B| ≥ A + 1 := by omega
  have hB_sq_ge : B ^ 2 ≥ (A + 1) ^ 2 := by
    rw [← sq_abs B]
    nlinarith
  have hdiff : (A + 1) ^ 2 - (A ^ 2 + 3 * u ^ 2) = 9 * u ^ 2 + 6 * u + 3 := by
    dsimp [A]; ring
  linarith

end J0EmbeddingBarrier
