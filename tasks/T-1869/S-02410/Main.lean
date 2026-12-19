import Mathlib

/-! T-1869: generic collision / meet-in-the-middle barriers for
prime-order ECDLP, as exact Nat/Int statements.

(1) Shanks BSGS: Euclidean decomposition `x = i*m + j`, collision
equivalence over ℤ, covering space-time bound `r ≤ S*T`, AM-GM
`4*r ≤ (S+T)^2`.
(2) Falling-factorial birthday bound
`2*r*(r^k - r.descFactorial k) ≤ k*(k-1)*r^k` by pure-Nat induction,
with the eps = 1/2 corollary `r < k^2`.
(3) Parallel / distinguished-point caps `r < (M*T)^2`, `r < (W*D)^2`,
`r < (M*(T+D))^2` as instantiations of (2) at total sample counts
`M*T`, `W*D`, `M*(T+D)`: linear speedup cannot beat the birthday cap. -/

namespace T1869

/-- BSGS Euclidean decomposition: every `x` is `i*m + j` with `j < m`. -/
theorem bsgs_decomp (x m : ℕ) (hm : 0 < m) :
    x = (x / m) * m + x % m ∧ x % m < m := by
  refine ⟨?_, Nat.mod_lt x hm⟩
  rw [mul_comm]
  exact (Nat.div_add_mod x m).symm

/-- BSGS collision equivalence over ℤ: `Q - (i*m)*P = j*P` at the level
of exponents is `x - i*m = j`, which holds iff `x = i*m + j`. -/
theorem bsgs_collision_iff (x i m j : ℤ) :
    x - i * m = j ↔ x = i * m + j := by
  constructor <;> intro h <;> linarith

/-- Covering space-time bound: if every `x < r` is represented as
`i*T + j` with `i < S`, `j < T` (S stored baby steps, T giant steps of
size T), then `r ≤ S*T`. Representations are unique by div/mod, so the
representation map is injective into an `S*T`-element set. -/
theorem bsgs_space_time {r S T : ℕ}
    (hcov : ∀ x : ℕ, x < r → ∃ i : ℕ, i < S ∧ ∃ j : ℕ, j < T ∧ x = i * T + j) :
    r ≤ S * T := by
  classical
  have hchoice : ∀ x : ℕ, ∃ p : ℕ × ℕ,
      x < r → p.1 < S ∧ p.2 < T ∧ x = p.1 * T + p.2 := by
    intro x
    by_cases hx : x < r
    · obtain ⟨i, hi, j, hj, hxij⟩ := hcov x hx
      exact ⟨(i, j), fun _ => ⟨hi, hj, hxij⟩⟩
    · exact ⟨(0, 0), fun h => absurd h hx⟩
  choose f hf using hchoice
  have hinj : Set.InjOn f (Finset.range r : Finset ℕ) := by
    intro a ha b hb hab
    simp only [Finset.coe_range, Set.mem_Iio] at ha hb
    obtain ⟨haS, haT, haeq⟩ := hf a ha
    obtain ⟨hbS, hbT, hbeq⟩ := hf b hb
    rw [hab] at haeq haS haT
    omega
  have hcard := Finset.card_le_card_of_injOn f
    (s := Finset.range r) (t := Finset.range S ×ˢ Finset.range T)
    (by
      intro x hx
      simp at hx
      obtain ⟨hS, hT, _⟩ := hf x hx
      exact Finset.mem_product.mpr ⟨Finset.mem_range.mpr hS, Finset.mem_range.mpr hT⟩)
    hinj
  simpa [Finset.card_product] using hcard

/-- AM-GM total-work bound: `4*r ≤ (S+T)^2` from `r ≤ S*T`. -/
theorem bsgs_am_gm {r S T : ℕ} (h : r ≤ S * T) : 4 * r ≤ (S + T) ^ 2 := by
  have h1 : 4 * (S * T) ≤ (S + T) ^ 2 := by
    have h2 : (S + T) ^ 2 = 4 * (S * T) + (S - T) ^ 2 ∨
        (S + T) ^ 2 = 4 * (S * T) + (T - S) ^ 2 := by
      rcases le_total S T with hle | hle
      · right; nlinarith [Nat.sub_add_cancel hle]
      · left; nlinarith [Nat.sub_add_cancel hle]
    rcases h2 with h2 | h2 <;> omega
  omega

/-- `r.descFactorial k ≤ r^k`. -/
lemma descFactorial_le_pow (r k : ℕ) : r.descFactorial k ≤ r ^ k := by
  induction k with
  | zero => simp [Nat.descFactorial]
  | succ k ih =>
      rw [Nat.descFactorial_succ]
      calc (r - k) * r.descFactorial k ≤ r * r ^ k :=
            Nat.mul_le_mul (Nat.sub_le r k) ih
        _ = r ^ (k + 1) := (pow_succ' r k).symm

/-- Additive form of the birthday bound, by induction on `k`:
`2*r*r^k ≤ 2*r*(r.descFactorial k) + k*(k-1)*r^k`. -/
lemma birthday_additive (r k : ℕ) :
    2 * r * r ^ k ≤ 2 * r * r.descFactorial k + k * (k - 1) * r ^ k := by
  induction k with
  | zero => simp [Nat.descFactorial]
  | succ k ih =>
      have hD : r.descFactorial k ≤ r ^ k := descFactorial_le_pow r k
      have hsucc : r.descFactorial (k + 1) = (r - k) * r.descFactorial k :=
        Nat.descFactorial_succ r k
      by_cases hkr : k < r
      · have hcast : ((r - k : ℕ) : ℤ) = (r : ℤ) - k := by
          exact_mod_cast (Nat.cast_sub (le_of_lt hkr))
        have key : (2 * r * r ^ (k + 1) : ℤ)
            ≤ 2 * r * r.descFactorial (k + 1) + (k + 1) * k * r ^ (k + 1) := by
          have ih' : ((2 * r * r ^ k : ℕ) : ℤ)
              ≤ ((2 * r * r.descFactorial k + k * (k - 1) * r ^ k : ℕ) : ℤ) := by
            exact_mod_cast ih
          have hkm1 : ((k - 1 : ℕ) : ℤ) = (k : ℤ) - 1 ∨ k = 0 := by
            by_cases hk : k = 0
            · exact Or.inr hk
            · left
              rw [Nat.cast_sub (Nat.one_le_iff_ne_zero.mpr hk)]; simp
          push_cast at ih'
          have hD' : ((r.descFactorial k : ℕ) : ℤ) ≤ ((r ^ k : ℕ) : ℤ) := by
            exact_mod_cast hD
          push_cast at hD'
          rw [hsucc]
          push_cast
          rw [hcast]
          rcases hkm1 with hkm1 | hk0
          · rw [hkm1] at ih'
            have hdiff : (0 : ℤ) ≤ (r : ℤ) ^ k - ((r.descFactorial k : ℕ) : ℤ) :=
              sub_nonneg.mpr hD'
            have hpow : (r : ℤ) ^ (k + 1) = (r : ℤ) * (r : ℤ) ^ k := pow_succ' _ _
            have ihr := mul_le_mul_of_nonneg_left ih'
              (show (0 : ℤ) ≤ (r : ℤ) by positivity)
            have hknn : (0 : ℤ) ≤ 2 * (k : ℤ) * (r : ℤ) := by positivity
            rw [hpow]
            nlinarith [ih', ihr, hD', mul_nonneg hknn hdiff]
          · subst hk0
            simp [Nat.descFactorial]
        have hgoal : k + 1 - 1 = k := by omega
        rw [hgoal]
        exact_mod_cast key
      · -- k ≥ r: descFactorial (k+1) = 0 or r ≤ k, bound is loose
        have hrk : r ≤ k := by omega
        have h1 : 2 * r * r ^ (k + 1) ≤ (k + 1) * k * r ^ (k + 1) := by
          apply Nat.mul_le_mul_right
          calc 2 * r ≤ 2 * k := by omega
            _ ≤ (k + 1) * k := by
                cases k with
                | zero => simp
                | succ n =>
                    have : 2 * (n + 1) ≤ (n + 2) * (n + 1) :=
                      Nat.mul_le_mul_right (n + 1) (by omega)
                    omega
        have hgoal : k + 1 - 1 = k := by omega
        rw [hgoal]
        omega

/-- Falling-factorial birthday bound:
`2*r*(r^k - r.descFactorial k) ≤ k*(k-1)*r^k`. Collision probability
for `k` samples from `r` values is `1 - descFactorial/r^k`, so this is
`2*r*P(collision)*r^k ≤ k*(k-1)*r^k`, i.e. `P(collision) ≤ k(k-1)/(2r)`. -/
theorem birthday_bound (r k : ℕ) :
    2 * r * (r ^ k - r.descFactorial k) ≤ k * (k - 1) * r ^ k := by
  have hadd := birthday_additive r k
  have hD := descFactorial_le_pow r k
  have h2 : 2 * r * (r ^ k - r.descFactorial k)
      = 2 * r * r ^ k - 2 * r * r.descFactorial k := by
    rw [Nat.mul_sub]
  rw [h2]
  omega

/-- Probability form: collision probability at least `a/b` (in the form
`a * r^k ≤ b * (r^k - r.descFactorial k)`) forces `2*a*r ≤ b*k*(k-1)`. -/
theorem birthday_prob {r k a b : ℕ} (hr : 0 < r)
    (hprob : a * r ^ k ≤ b * (r ^ k - r.descFactorial k)) :
    2 * a * r ≤ b * (k * (k - 1)) ∨ r ^ k = 0 := by
  by_cases hpow : r ^ k = 0
  · exact Or.inr hpow
  · left
    have hb := birthday_bound r k
    have h1 : 2 * r * (a * r ^ k) ≤ 2 * r * (b * (r ^ k - r.descFactorial k)) :=
      Nat.mul_le_mul_left _ hprob
    have h2 : b * (2 * r * (r ^ k - r.descFactorial k))
        ≤ b * (k * (k - 1) * r ^ k) := Nat.mul_le_mul_left _ hb
    have hpos : 0 < r ^ k := Nat.pos_of_ne_zero hpow
    nlinarith [h1, h2, hpos]

/-- eps = 1/2 corollary: collision probability at least `1/2`
(`r^k ≤ 2*(r^k - r.descFactorial k)`) with `k ≥ 1` forces `r < k^2`:
Omega(sqrt r) samples are necessary. -/
theorem birthday_eps_half {r k : ℕ} (hr : 0 < r) (hk : 1 ≤ k)
    (hprob : r ^ k ≤ 2 * (r ^ k - r.descFactorial k)) :
    r < k ^ 2 := by
  have hb := birthday_bound r k
  have h1 : r * r ^ k ≤ 2 * r * (r ^ k - r.descFactorial k) := by
    calc r * r ^ k ≤ r * (2 * (r ^ k - r.descFactorial k)) :=
          Nat.mul_le_mul_left r hprob
      _ = 2 * r * (r ^ k - r.descFactorial k) := by ring
  have hpos : 0 < r ^ k := pow_pos hr k
  have h2 : r * r ^ k ≤ k * (k - 1) * r ^ k := le_trans h1 hb
  have h3 : r ≤ k * (k - 1) := by
    by_contra hcon
    push_neg at hcon
    have hlt : k * (k - 1) * r ^ k < r * r ^ k :=
      Nat.mul_lt_mul_of_lt_of_le hcon (le_refl _) hpos
    omega
  cases k with
  | zero => omega
  | succ n =>
      simp only [Nat.add_sub_cancel] at h3
      nlinarith [h3]

/-- Parallel collision search cap: `M` processors running `T` steps
each collect `M*T` samples; collision probability `≥ 1/2` forces
`r < (M*T)^2`. Linear speedup only: total work `M*T > sqrt r`. -/
theorem parallel_cap {r M T : ℕ} (hr : 0 < r) (hMT : 1 ≤ M * T)
    (hprob : r ^ (M * T) ≤ 2 * (r ^ (M * T) - r.descFactorial (M * T))) :
    r < (M * T) ^ 2 :=
  birthday_eps_half hr hMT hprob

/-- Distinguished-point work invariance: `W` walkers producing `D`
distinguished points each is `W*D` samples; `r < (W*D)^2`. -/
theorem dp_work_invariance {r W D : ℕ} (hr : 0 < r) (hWD : 1 ≤ W * D)
    (hprob : r ^ (W * D) ≤ 2 * (r ^ (W * D) - r.descFactorial (W * D))) :
    r < (W * D) ^ 2 :=
  birthday_eps_half hr hWD hprob

/-- DP tail overhead: with trail length `T` and `D` distinguished
points per processor, total samples `M*(T+D)`; `r < (M*(T+D))^2`. -/
theorem dp_tail_cap {r M T D : ℕ} (hr : 0 < r) (h : 1 ≤ M * (T + D))
    (hprob : r ^ (M * (T + D))
      ≤ 2 * (r ^ (M * (T + D)) - r.descFactorial (M * (T + D)))) :
    r < (M * (T + D)) ^ 2 :=
  birthday_eps_half hr h hprob

end T1869
