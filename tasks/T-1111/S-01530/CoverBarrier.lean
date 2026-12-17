import Mathlib

open Polynomial

namespace CoverBarrier

/-! ## Part 1: prime-field smoothness balancing -/

/-- factorial lower bound `2^(g-1) ≤ g!`. -/
theorem two_pow_pred_le_factorial (g : ℕ) (hg : 1 ≤ g) : 2 ^ (g - 1) ≤ g.factorial := by
  induction g, hg using Nat.le_induction with
  | base => simp
  | succ n hn ih =>
    have h2 : 2 ≤ n + 1 := by omega
    calc 2 ^ (n + 1 - 1) = 2 * 2 ^ (n - 1) := by
          have : n + 1 - 1 = (n - 1) + 1 := by omega
          rw [this, pow_succ]; ring
      _ ≤ (n + 1) * n.factorial := Nat.mul_le_mul h2 ih
      _ = (n + 1).factorial := (Nat.factorial_succ n).symm

theorem two_le_factorial (g : ℕ) (hg : 2 ≤ g) : (2 : ℝ) ≤ (g.factorial : ℝ) := by
  have h := two_pow_pred_le_factorial g (by omega)
  have h2 : 2 ≤ 2 ^ (g - 1) := by
    calc 2 = 2 ^ 1 := by norm_num
      _ ≤ 2 ^ (g - 1) := Nat.pow_le_pow_right (by norm_num) (by omega)
  exact_mod_cast le_trans h2 h

/-- relation-collection work -/
noncomputable def Crel (g : ℕ) (p B : ℝ) : ℝ := B + (g.factorial : ℝ) * p ^ g / B ^ (g - 1)

/-- quadratic linear algebra work -/
noncomputable def CLA (g : ℕ) (p B : ℝ) : ℝ := B ^ 2 + (g.factorial : ℝ) * p ^ g / B ^ (g - 1)

/-- `C_rel(B) ≥ c p` where `c = (g!)^(1/g)` is any positive real with `c^g = g!`. -/
theorem Crel_ge (g : ℕ) (hg : 2 ≤ g) (p B c : ℝ) (hp : 2 ≤ p) (hB : 1 ≤ B)
    (hc : 0 < c) (hcg : c ^ g = (g.factorial : ℝ)) : c * p ≤ Crel g p B := by
  unfold Crel
  have hp0 : 0 < p := by linarith
  have hB0 : 0 < B := by linarith
  by_cases h : c * p ≤ B
  · have : 0 ≤ (g.factorial : ℝ) * p ^ g / B ^ (g - 1) := by positivity
    linarith
  · push_neg at h
    have hBg : 0 < B ^ (g - 1) := by positivity
    have hle : B ^ (g - 1) ≤ (c * p) ^ (g - 1) := pow_le_pow_left₀ hB0.le h.le (g - 1)
    have key : c * p ≤ (g.factorial : ℝ) * p ^ g / B ^ (g - 1) := by
      rw [le_div_iff₀ hBg]
      have e : (g.factorial : ℝ) * p ^ g = (c * p) * (c * p) ^ (g - 1) := by
        rw [← hcg, ← mul_pow, ← pow_succ']
        congr 1
        omega
      rw [e]
      exact mul_le_mul_of_nonneg_left hle (by positivity)
    have : 0 ≤ B := hB0.le
    linarith

/-- `c ≥ √2`. -/
theorem sqrt_two_le (g : ℕ) (hg : 2 ≤ g) (c : ℝ) (hc : 0 < c) (hcg : c ^ g = (g.factorial : ℝ)) :
    Real.sqrt 2 ≤ c := by
  have hf : (2 : ℝ) ^ (g - 1) ≤ (g.factorial : ℝ) := by
    exact_mod_cast two_pow_pred_le_factorial g (by omega)
  have h22 : (2 : ℝ) ^ g ≤ ((g.factorial : ℝ)) ^ 2 := by
    have h1 : (2 : ℝ) ^ g ≤ ((2 : ℝ) ^ (g - 1)) ^ 2 := by
      rw [← pow_mul]
      exact pow_le_pow_right₀ (by norm_num) (by omega)
    exact le_trans h1 (pow_le_pow_left₀ (by positivity) hf 2)
  by_contra hlt
  push_neg at hlt
  have hc2 : c ^ 2 < 2 := by
    have := Real.sq_sqrt (show (0:ℝ) ≤ 2 by norm_num)
    nlinarith [Real.sqrt_nonneg 2]
  have h3 : (c ^ 2) ^ g < 2 ^ g := pow_lt_pow_left₀ hc2 (by positivity) (by omega)
  have h4 : (c ^ 2) ^ g = (g.factorial : ℝ) ^ 2 := by
    rw [← pow_mul, mul_comm, pow_mul, hcg]
  linarith

/-- Main theorem: `C_rel(B) ≥ √2 · p > √p`. -/
theorem Crel_ge_sqrt2 (g : ℕ) (hg : 2 ≤ g) (p B : ℝ) (hp : 2 ≤ p) (hB : 1 ≤ B) :
    Real.sqrt 2 * p ≤ Crel g p B ∧ Real.sqrt p < Real.sqrt 2 * p := by
  have hfpos : (0:ℝ) < g.factorial := by exact_mod_cast Nat.factorial_pos g
  obtain ⟨c, hc, hcg⟩ : ∃ c : ℝ, 0 < c ∧ c ^ g = (g.factorial : ℝ) :=
    ⟨(g.factorial : ℝ) ^ ((1:ℝ) / g), by positivity, by
      rw [← Real.rpow_natCast, ← Real.rpow_mul hfpos.le]
      have : (1:ℝ) / g * g = 1 := by field_simp
      rw [this, Real.rpow_one]⟩
  have h1 := sqrt_two_le g hg c hc hcg
  have h2 := Crel_ge g hg p B c hp hB hc hcg
  refine ⟨le_trans (mul_le_mul_of_nonneg_right h1 (by linarith)) h2, ?_⟩
  have hs1 : (1:ℝ) ≤ Real.sqrt 2 := by
    rw [show (1:ℝ) = Real.sqrt 1 by simp]
    exact Real.sqrt_le_sqrt (by norm_num)
  have hsp : Real.sqrt p < p := by
    rw [Real.sqrt_lt' (by linarith)]
    nlinarith
  nlinarith

/-- Quadratic linear algebra: `C_LA(B) ≥ s^2` where `s^3 = p^2`, i.e. `s^2 = p^(4/3)`. -/
theorem CLA_ge (g : ℕ) (hg : 2 ≤ g) (p B s : ℝ) (hp : 2 ≤ p) (hB : 1 ≤ B)
    (hs : 0 < s) (hs3 : s ^ 3 = p ^ 2) : s ^ 2 ≤ CLA g p B := by
  unfold CLA
  have hp0 : 0 < p := by linarith
  have hB0 : 0 < B := by linarith
  by_cases h : s ≤ B
  · have h1 : s ^ 2 ≤ B ^ 2 := pow_le_pow_left₀ hs.le h 2
    have : 0 ≤ (g.factorial : ℝ) * p ^ g / B ^ (g - 1) := by positivity
    linarith
  · push_neg at h
    have hBg : 0 < B ^ (g - 1) := by positivity
    have hle : B ^ (g - 1) ≤ s ^ (g - 1) := pow_le_pow_left₀ hB0.le h.le (g - 1)
    have hs1 : 1 ≤ s := by
      by_contra hlt; push_neg at hlt
      have : s ^ 3 < 1 := pow_lt_one₀ hs.le hlt (by norm_num)
      nlinarith
    -- p^g ≥ s^(g+1)
    have hpg : s ^ (g + 1) ≤ p ^ g := by
      have h1 : (s ^ (g + 1)) ^ 2 ≤ (p ^ g) ^ 2 := by
        have e1 : (p ^ g) ^ 2 = (p ^ 2) ^ g := by rw [← pow_mul, ← pow_mul, mul_comm]
        rw [e1, ← hs3, ← pow_mul, ← pow_mul]
        exact pow_le_pow_right₀ hs1 (by omega)
      by_contra hcon
      push_neg at hcon
      have := pow_lt_pow_left₀ hcon (pow_pos hp0 g).le (two_ne_zero)
      linarith
    have hsg : 0 < s ^ (g - 1) := by positivity
    have key : s ^ 2 ≤ (g.factorial : ℝ) * p ^ g / B ^ (g - 1) := by
      have h2 := two_le_factorial g hg
      have step1 : (g.factorial : ℝ) * p ^ g / s ^ (g - 1) ≤ (g.factorial : ℝ) * p ^ g / B ^ (g - 1) :=
        div_le_div_of_nonneg_left (by positivity) hBg hle
      have step2 : s ^ 2 ≤ (g.factorial : ℝ) * p ^ g / s ^ (g - 1) := by
        rw [le_div_iff₀ hsg]
        have e : s ^ 2 * s ^ (g - 1) = s ^ (g + 1) := by
          rw [← pow_add]; congr 1; omega
        rw [e]
        have : (2:ℝ) * p ^ g ≤ (g.factorial : ℝ) * p ^ g :=
          mul_le_mul_of_nonneg_right h2 (by positivity)
        nlinarith [pow_pos hp0 g]
      linarith
    have : 0 ≤ B ^ 2 := by positivity
    linarith

/-- `p^(4/3) > √p` for `p ≥ 2`, where `p^(4/3) = s^2`, `s^3 = p^2`. -/
theorem four_thirds_gt_sqrt (p s : ℝ) (hp : 2 ≤ p) (hs : 0 < s) (hs3 : s ^ 3 = p ^ 2) :
    Real.sqrt p < s ^ 2 := by
  have hp0 : 0 < p := by linarith
  have hs1 : 1 ≤ s := by
    by_contra hlt; push_neg at hlt
    have : s ^ 3 < 1 := pow_lt_one₀ hs.le hlt (by norm_num)
    nlinarith
  rw [Real.sqrt_lt' (by positivity)]
  -- p < s^4 since s^6 = p^4 and p ≥ 2 :  s^4 = p^(8/3) > p
  have h6 : (s ^ 2) ^ 3 = p ^ 4 := by
    have : (s ^ 2) ^ 3 = (s ^ 3) ^ 2 := by rw [← pow_mul, ← pow_mul, mul_comm]
    rw [this, hs3, ← pow_mul]
  by_contra hcon
  push_neg at hcon
  have : (s ^ 2) ^ 2 ≤ p := hcon
  have h3 : ((s ^ 2) ^ 2) ^ 3 ≤ p ^ 3 := pow_le_pow_left₀ (by positivity) this 3
  have e : ((s ^ 2) ^ 2) ^ 3 = p ^ 8 := by
    rw [show ((s ^ 2) ^ 2) ^ 3 = ((s ^ 2) ^ 3) ^ 2 by ring, h6]; ring
  have : p ^ 8 ≤ p ^ 3 := by rw [← e]; exact h3
  have h8 : p ^ 3 < p ^ 8 := pow_lt_pow_right₀ (by linarith) (by norm_num)
  linarith

/-- Same statement with the real power `p^(4/3)`. -/
theorem CLA_ge_rpow (g : ℕ) (hg : 2 ≤ g) (p B : ℝ) (hp : 2 ≤ p) (hB : 1 ≤ B) :
    p ^ ((4:ℝ) / 3) ≤ CLA g p B ∧ Real.sqrt p < p ^ ((4:ℝ) / 3) := by
  have hp0 : 0 < p := by linarith
  set s : ℝ := p ^ ((2:ℝ) / 3) with hsdef
  have hs : 0 < s := Real.rpow_pos_of_pos hp0 _
  have hs3 : s ^ 3 = p ^ 2 := by
    rw [hsdef, ← Real.rpow_natCast, ← Real.rpow_mul hp0.le, ← Real.rpow_natCast]
    norm_num
  have hs2 : s ^ 2 = p ^ ((4:ℝ) / 3) := by
    rw [hsdef, ← Real.rpow_natCast, ← Real.rpow_mul hp0.le]
    norm_num
  rw [← hs2]
  exact ⟨CLA_ge g hg p B s hp hB hs hs3, four_thirds_gt_sqrt p s hp hs hs3⟩

/-! ## Part 2: exponent barrier -/

theorem gt_exponent_ge_one (g : ℕ) (hg : 2 ≤ g) : (1:ℝ) ≤ 2 - 2 / (g:ℝ) ∧ (1:ℝ)/2 < 2 - 2 / (g:ℝ) := by
  have hg' : (2:ℝ) ≤ g := by exact_mod_cast hg
  have h : 2 / (g:ℝ) ≤ 1 := by rw [div_le_one (by linarith)]; exact hg'
  constructor <;> linarith

/-- (2 - 2/g)/n < 1/2 with g ≥ 2 forces n ≥ 3. -/
theorem descent_needs_n_ge_three (g n : ℕ) (hg : 2 ≤ g) (hn : 1 ≤ n)
    (h : (2 - 2 / (g:ℝ)) / n < 1 / 2) : 3 ≤ n := by
  have hg' : (2:ℝ) ≤ g := by exact_mod_cast hg
  have hn' : (0:ℝ) < n := by exact_mod_cast hn
  have h2 : 2 / (g:ℝ) ≤ 1 := by rw [div_le_one (by linarith)]; exact hg'
  rw [div_lt_iff₀ hn'] at h
  have : (2:ℝ) < n := by linarith
  have : 2 < n := by exact_mod_cast this
  omega

/-- prime field: n = 1 never beats √p. -/
theorem prime_field_no_subsqrt (g : ℕ) (hg : 2 ≤ g) : ¬ ((2 - 2 / (g:ℝ)) / (1:ℕ) < 1 / 2) := by
  intro h
  have := descent_needs_n_ge_three g 1 hg le_rfl h
  omega

/-- n = 2 neither. -/
theorem no_subsqrt_n2 (g : ℕ) (hg : 2 ≤ g) : ¬ ((2 - 2 / (g:ℝ)) / (2:ℕ) < 1 / 2) := by
  intro h
  have := descent_needs_n_ge_three g 2 hg (by norm_num) h
  omega

/-- The stronger statement with `g ≥ n` forcing `n ≥ 4` is false: `g = n = 3` gives exponent `4/9 < 1/2`. -/
theorem g_ge_n_counterexample : ((2 - 2 / ((3:ℕ):ℝ)) / (3:ℕ) < 1 / 2) := by norm_num

/-- With `g > n` (strictly more genus than extension degree), sub-√ needs `n ≥ 4`. -/
theorem genus_gt_n_forces_n_ge_four (g n : ℕ) (hg : 2 ≤ g) (hn : 1 ≤ n) (hgn : n < g)
    (h : (2 - 2 / (g:ℝ)) / n < 1 / 2) : 4 ≤ n := by
  have h3 := descent_needs_n_ge_three g n hg hn h
  by_contra hlt
  have : n = 3 := by omega
  subst this
  have hg4 : (4:ℝ) ≤ g := by exact_mod_cast (show 4 ≤ g by omega)
  have hn' : (0:ℝ) < ((3:ℕ):ℝ) := by norm_num
  rw [div_lt_iff₀ hn'] at h
  have : 2 / (g:ℝ) ≤ 1 / 2 := by
    rw [div_le_div_iff₀ (by linarith) (by norm_num)]; linarith
  norm_num at h
  linarith

/-! ## Part 3: bielliptic Mumford pullback -/

/-- Over any commutative ring: if `f(u_P) = y_P^2` then
`x^2 - (u_P - c)` divides `f(x^2 + c) - y_P^2`. -/
theorem bielliptic_pullback {K : Type*} [CommRing K] (f : K[X]) (c uP yP : K)
    (hP : f.eval uP = yP ^ 2) :
    (X ^ 2 - C (uP - c) : K[X]) ∣ f.comp (X ^ 2 + C c) - C (yP ^ 2) := by
  obtain ⟨q, hq⟩ := Polynomial.X_sub_C_dvd_sub_C_eval (a := uP) (p := f)
  refine ⟨q.comp (X ^ 2 + C c), ?_⟩
  have h := congrArg (fun r : K[X] => r.comp (X ^ 2 + C c)) hq
  simp only [sub_comp, C_comp, mul_comp, X_comp] at h
  rw [hP] at h
  rw [h]
  simp only [map_sub]
  ring

end CoverBarrier
