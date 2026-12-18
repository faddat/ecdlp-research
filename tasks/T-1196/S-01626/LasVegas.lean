import Mathlib

open Finset BigOperators

namespace LasVegasTail

/-! # Las Vegas stopping-time lower bounds from fixed-budget collision bounds

Part 1: tail-sum identity.  Part 2: hockey-stick identity.  Part 3: exact finite bound.
Part 4: sqrt(r) corollaries and the median quantile bound. -/

/-- Pr[τ ≤ t] on a finite uniform sample space. -/
noncomputable def pr {Ω : Type*} [Fintype Ω] (τ : Ω → ℕ) (t : ℕ) : ℝ :=
  ((univ.filter (fun w => τ w ≤ t)).card : ℝ) / (Fintype.card Ω : ℝ)

/-- Pr[τ > t]. -/
noncomputable def prGt {Ω : Type*} [Fintype Ω] (τ : Ω → ℕ) (t : ℕ) : ℝ :=
  ((univ.filter (fun w => t < τ w)).card : ℝ) / (Fintype.card Ω : ℝ)

/-- Natural-number tail-sum: ∑ τ = ∑_{t<B} #{τ > t} whenever τ ≤ B. -/
theorem tail_sum_nat {Ω : Type*} [Fintype Ω] (τ : Ω → ℕ) (B : ℕ) (hB : ∀ w, τ w ≤ B) :
    (∑ w, τ w) = ∑ t ∈ range B, (univ.filter (fun w => t < τ w)).card := by
  have h1 : ∀ w, τ w = ∑ t ∈ range B, (if t < τ w then 1 else 0) := by
    intro w
    rw [← Finset.card_filter]
    have : (range B).filter (fun t => t < τ w) = range (τ w) := by
      ext t
      simp only [mem_filter, mem_range]
      constructor
      · exact fun h => h.2
      · intro h
        exact ⟨lt_of_lt_of_le h (hB w), h⟩
    rw [this, card_range]
  calc ∑ w, τ w = ∑ w, ∑ t ∈ range B, (if t < τ w then 1 else 0) :=
        Finset.sum_congr rfl (fun w _ => h1 w)
    _ = ∑ t ∈ range B, ∑ w, (if t < τ w then 1 else 0) := Finset.sum_comm
    _ = _ := Finset.sum_congr rfl (fun t _ => by rw [Finset.card_filter])

/-- **Tail-sum expectation identity**: E[τ] = ∑_{t<B} Pr[τ > t] for any B ≥ max τ. -/
theorem tail_sum_expectation {Ω : Type*} [Fintype Ω] (τ : Ω → ℕ) (B : ℕ)
    (hB : ∀ w, τ w ≤ B) :
    (∑ w, (τ w : ℝ)) / (Fintype.card Ω : ℝ) = ∑ t ∈ range B, prGt τ t := by
  unfold prGt
  rw [← Finset.sum_div]
  congr 1
  have := tail_sum_nat τ B hB
  exact_mod_cast this

theorem pr_add_prGt {Ω : Type*} [Fintype Ω] [Nonempty Ω] (τ : Ω → ℕ) (t : ℕ) :
    pr τ t + prGt τ t = 1 := by
  unfold pr prGt
  have hc : (0 : ℝ) < Fintype.card Ω := by exact_mod_cast Fintype.card_pos
  rw [← add_div, div_eq_one_iff_eq hc.ne']
  have h := Finset.card_filter_add_card_filter_not (s := (univ : Finset Ω)) (fun w => τ w ≤ t)
  have e : (univ.filter (fun w => ¬ τ w ≤ t)) = univ.filter (fun w => t < τ w) := by
    ext w; simp
  rw [e] at h
  have : (univ : Finset Ω).card = Fintype.card Ω := Finset.card_univ
  rw [this] at h
  exact_mod_cast h

theorem prGt_nonneg {Ω : Type*} [Fintype Ω] (τ : Ω → ℕ) (t : ℕ) : 0 ≤ prGt τ t := by
  unfold prGt; positivity

/-- Hockey-stick identity: C(c,3) + ∑_{t<T} C(t+c,2) = C(T+c,3). -/
theorem hockey (c T : ℕ) :
    c.choose 3 + ∑ t ∈ range T, (t + c).choose 2 = (T + c).choose 3 := by
  induction T with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ, ← add_assoc, ih]
    have : (n + 1 + c) = (n + c) + 1 := by omega
    rw [this, Nat.choose_succ_succ (n + c) 2]
    ring

theorem hockey_real (c T : ℕ) :
    ∑ t ∈ range T, (((t + c).choose 2 : ℕ) : ℝ) = (((T + c).choose 3 : ℕ) : ℝ) - ((c.choose 3 : ℕ) : ℝ) := by
  have := hockey c T
  have h2 : (((c.choose 3 : ℕ) : ℝ)) + ∑ t ∈ range T, (((t + c).choose 2 : ℕ) : ℝ)
      = (((T + c).choose 3 : ℕ) : ℝ) := by exact_mod_cast this
  linarith

/-- **Exact finite lower bound.** If Pr[τ ≤ t] ≤ (k C(t+c,2)+1)/r for all t < T0, then
E[τ] ≥ T0 − (k (C(T0+c,3) − C(c,3)) + T0)/r. -/
theorem finite_lower_bound {Ω : Type*} [Fintype Ω] [Nonempty Ω] (τ : Ω → ℕ)
    (k c r T0 : ℕ) (hr : 0 < r)
    (h : ∀ t < T0, pr τ t ≤ ((k : ℝ) * (((t + c).choose 2 : ℕ) : ℝ) + 1) / (r : ℝ)) :
    (T0 : ℝ) - ((k : ℝ) * ((((T0 + c).choose 3 : ℕ) : ℝ) - ((c.choose 3 : ℕ) : ℝ)) + (T0 : ℝ)) / (r : ℝ)
      ≤ (∑ w, (τ w : ℝ)) / (Fintype.card Ω : ℝ) := by
  have hrr : (0 : ℝ) < r := by exact_mod_cast hr
  obtain ⟨B, hBdef⟩ : ∃ B, B = T0 + (univ : Finset Ω).sup τ := ⟨_, rfl⟩
  have hB : ∀ w, τ w ≤ B := fun w => by
    have : τ w ≤ (univ : Finset Ω).sup τ := Finset.le_sup (f := τ) (Finset.mem_univ w)
    omega
  rw [tail_sum_expectation τ B hB]
  have hle : T0 ≤ B := by omega
  have hsub : range T0 ⊆ range B := Finset.range_mono hle
  have h1 : ∑ t ∈ range T0, prGt τ t ≤ ∑ t ∈ range B, prGt τ t :=
    Finset.sum_le_sum_of_subset_of_nonneg hsub (fun t _ _ => prGt_nonneg τ t)
  have h2 : ∑ t ∈ range T0, (1 - ((k : ℝ) * (((t + c).choose 2 : ℕ) : ℝ) + 1) / (r : ℝ))
      ≤ ∑ t ∈ range T0, prGt τ t := by
    apply Finset.sum_le_sum
    intro t ht
    have := h t (Finset.mem_range.mp ht)
    have := pr_add_prGt τ t
    linarith
  have h3 : ∑ t ∈ range T0, (1 - ((k : ℝ) * (((t + c).choose 2 : ℕ) : ℝ) + 1) / (r : ℝ))
      = (T0 : ℝ) - ((k : ℝ) * ((((T0 + c).choose 3 : ℕ) : ℝ) - ((c.choose 3 : ℕ) : ℝ)) + (T0 : ℝ)) / (r : ℝ) := by
    rw [Finset.sum_sub_distrib, ← Finset.sum_div, Finset.sum_add_distrib, ← Finset.mul_sum,
      hockey_real]
    simp
  linarith

/-- Closed-form √r bound.  With s = √(2r/k), c ≤ s and k ≤ 2r,
E[τ] ≥ (2√2/(3√k))√r − (3 + 3c). -/
theorem sqrt_lower_bound {Ω : Type*} [Fintype Ω] [Nonempty Ω] (τ : Ω → ℕ)
    (k c r : ℕ) (hk : 0 < k) (hr : 0 < r)
    (hcs : (c : ℝ) ^ 2 * k ≤ 2 * r) (hs1 : (k : ℝ) ≤ 2 * r)
    (h : ∀ t, pr τ t ≤ ((k : ℝ) * (((t + c).choose 2 : ℕ) : ℝ) + 1) / (r : ℝ)) :
    (2 * Real.sqrt 2 / (3 * Real.sqrt k)) * Real.sqrt r - (3 + 3 * (c : ℝ))
      ≤ (∑ w, (τ w : ℝ)) / (Fintype.card Ω : ℝ) := by
  have hkk : (0 : ℝ) < k := by exact_mod_cast hk
  have hk1 : (1 : ℝ) ≤ k := by exact_mod_cast hk
  have hrr : (0 : ℝ) < r := by exact_mod_cast hr
  have hc0 : (0 : ℝ) ≤ c := Nat.cast_nonneg c
  set s : ℝ := Real.sqrt (2 * r / k) with hs
  have hs0 : 0 < s := Real.sqrt_pos.mpr (by positivity)
  have hss : s ^ 2 = 2 * r / k := Real.sq_sqrt (by positivity)
  have hks : (k : ℝ) * s ^ 2 = 2 * r := by rw [hss]; field_simp
  have hcs' : (c : ℝ) ≤ s := by
    have h2 : (c : ℝ) ^ 2 ≤ s ^ 2 := by
      rw [hss, le_div_iff₀ hkk]; linarith
    exact (pow_le_pow_iff_left₀ hc0 hs0.le (by norm_num)).mp h2
  have hs1' : 1 ≤ s := by
    have h2 : (1 : ℝ) ≤ s ^ 2 := by
      rw [hss, le_div_iff₀ hkk]; linarith
    exact (one_le_sq_iff₀ hs0.le).mp h2
  have hrs : (r : ℝ) = k * s ^ 2 / 2 := by linarith
  set u : ℕ := ⌊s⌋₊ with hu
  have hu1 : (u : ℝ) ≤ s := Nat.floor_le hs0.le
  have hu2 : s < (u : ℝ) + 1 := Nat.lt_floor_add_one s
  have hu0 : (0 : ℝ) ≤ u := Nat.cast_nonneg u
  have hfin := finite_lower_bound τ k c r u hr (fun t _ => h t)
  -- bound the cubic binomial
  have hch : (((u + c).choose 3 : ℕ) : ℝ) ≤ ((u : ℝ) + c) ^ 3 / 6 := by
    have := Nat.choose_le_pow_div (α := ℝ) 3 (u + c)
    simpa [Nat.factorial] using this
  have hch0 : (0 : ℝ) ≤ ((c.choose 3 : ℕ) : ℝ) := Nat.cast_nonneg _
  have hcube : ((u : ℝ) + c) ^ 3 ≤ s ^ 2 * (s + 7 * c) := by
    have h1 : ((u : ℝ) + c) ^ 3 ≤ (s + c) ^ 3 :=
      pow_le_pow_left₀ (by positivity) (by linarith) 3
    nlinarith [mul_nonneg hc0 hs0.le, mul_nonneg (mul_nonneg hc0 hs0.le) (sub_nonneg.mpr hcs'),
      mul_nonneg (mul_nonneg hc0 hc0) (sub_nonneg.mpr hcs'), mul_nonneg hs0.le (sub_nonneg.mpr hcs'),
      mul_nonneg (mul_nonneg hs0.le hc0) (sub_nonneg.mpr hcs')]
  have hnum : (k : ℝ) * ((((u + c).choose 3 : ℕ) : ℝ) - ((c.choose 3 : ℕ) : ℝ)) + (u : ℝ)
      ≤ (r : ℝ) * ((s + 7 * c) / 3 + 2) := by
    have e1 : (k : ℝ) * ((((u + c).choose 3 : ℕ) : ℝ) - ((c.choose 3 : ℕ) : ℝ))
        ≤ (k : ℝ) * (s ^ 2 * (s + 7 * c) / 6) := by
      apply mul_le_mul_of_nonneg_left _ hkk.le
      linarith
    have e2 : (u : ℝ) ≤ (k : ℝ) * s ^ 2 := by nlinarith
    rw [hrs]
    nlinarith
  have hX : ((k : ℝ) * ((((u + c).choose 3 : ℕ) : ℝ) - ((c.choose 3 : ℕ) : ℝ)) + (u : ℝ)) / (r : ℝ)
      ≤ (s + 7 * c) / 3 + 2 := by
    rw [div_le_iff₀ hrr]; linarith
  have hsq : s = (2 * Real.sqrt 2 / (3 * Real.sqrt k)) * Real.sqrt r * (3 / 2) := by
    have : s = Real.sqrt 2 * Real.sqrt r / Real.sqrt k := by
      rw [hs, Real.sqrt_div (by positivity), Real.sqrt_mul (by norm_num)]
    rw [this]
    have : Real.sqrt k ≠ 0 := (Real.sqrt_pos.mpr hkk).ne'
    field_simp
  have hfinal : (2 * Real.sqrt 2 / (3 * Real.sqrt k)) * Real.sqrt r = 2 * s / 3 := by
    rw [hsq]; ring
  rw [hfinal]
  nlinarith

/-- Plain GGM, k = 1. -/
theorem sqrt_lower_bound_k1 {Ω : Type*} [Fintype Ω] [Nonempty Ω] (τ : Ω → ℕ)
    (c r : ℕ) (hr : 0 < r) (hcs : (c : ℝ) ^ 2 ≤ 2 * r) (hr1 : (1 : ℝ) ≤ 2 * r)
    (h : ∀ t, pr τ t ≤ (((t + c).choose 2 : ℕ) + 1 : ℝ) / (r : ℝ)) :
    (2 * Real.sqrt 2 / 3) * Real.sqrt r - (3 + 3 * (c : ℝ))
      ≤ (∑ w, (τ w : ℝ)) / (Fintype.card Ω : ℝ) := by
  have := sqrt_lower_bound τ 1 c r one_pos hr (by simpa using hcs) (by simpa using hr1)
    (fun t => by simpa using h t)
  simpa using this

/-- Negation quotient, k = 2: constant 2/3. -/
theorem sqrt_lower_bound_k2 {Ω : Type*} [Fintype Ω] [Nonempty Ω] (τ : Ω → ℕ)
    (c r : ℕ) (hr : 0 < r) (hcs : (c : ℝ) ^ 2 ≤ r) (hr1 : (1 : ℝ) ≤ r)
    (h : ∀ t, pr τ t ≤ (2 * (((t + c).choose 2 : ℕ) : ℝ) + 1) / (r : ℝ)) :
    (2 / 3) * Real.sqrt r - (3 + 3 * (c : ℝ))
      ≤ (∑ w, (τ w : ℝ)) / (Fintype.card Ω : ℝ) := by
  have := sqrt_lower_bound τ 2 c r (by norm_num) hr (by push_cast; linarith) (by push_cast; linarith)
    (fun t => by simpa using h t)
  have e : 2 * Real.sqrt 2 / (3 * Real.sqrt ((2 : ℕ) : ℝ)) = 2 / 3 := by
    push_cast
    have : Real.sqrt 2 ≠ 0 := (Real.sqrt_pos.mpr (by norm_num)).ne'
    field_simp
  rw [e] at this
  exact this

/-- Orbit k = 6: constant 2√2/(3√6) = 2/(3√3) ≈ 0.3849. -/
theorem sqrt_lower_bound_k6 {Ω : Type*} [Fintype Ω] [Nonempty Ω] (τ : Ω → ℕ)
    (c r : ℕ) (hr : 0 < r) (hcs : (c : ℝ) ^ 2 * 6 ≤ 2 * r) (hr1 : (6 : ℝ) ≤ 2 * r)
    (h : ∀ t, pr τ t ≤ (6 * (((t + c).choose 2 : ℕ) : ℝ) + 1) / (r : ℝ)) :
    (2 / (3 * Real.sqrt 3)) * Real.sqrt r - (3 + 3 * (c : ℝ))
      ≤ (∑ w, (τ w : ℝ)) / (Fintype.card Ω : ℝ) := by
  have := sqrt_lower_bound τ 6 c r (by norm_num) hr (by push_cast; linarith) (by push_cast; linarith)
    (fun t => by simpa using h t)
  have e : 2 * Real.sqrt 2 / (3 * Real.sqrt ((6 : ℕ) : ℝ)) = 2 / (3 * Real.sqrt 3) := by
    push_cast
    have h6 : Real.sqrt 6 = Real.sqrt 2 * Real.sqrt 3 := by
      rw [← Real.sqrt_mul (by norm_num)]; norm_num
    have : Real.sqrt 2 ≠ 0 := (Real.sqrt_pos.mpr (by norm_num)).ne'
    have : Real.sqrt 3 ≠ 0 := (Real.sqrt_pos.mpr (by norm_num)).ne'
    rw [h6]
    field_simp
  rw [e] at this
  exact this

/-- **Median-quantile bound.** If Pr[τ ≤ t] ≥ 1/2 and Pr[τ ≤ t] ≤ (k C(t+c,2)+1)/r, then
k C(t+c,2) + 1 ≥ r/2. -/
theorem median_count {Ω : Type*} [Fintype Ω] (τ : Ω → ℕ) (k c r t : ℕ) (hr : 0 < r)
    (hmed : (1 : ℝ) / 2 ≤ pr τ t)
    (h : pr τ t ≤ ((k : ℝ) * (((t + c).choose 2 : ℕ) : ℝ) + 1) / (r : ℝ)) :
    (r : ℝ) / 2 ≤ (k : ℝ) * (((t + c).choose 2 : ℕ) : ℝ) + 1 := by
  have hrr : (0 : ℝ) < r := by exact_mod_cast hr
  have h1 : (1 : ℝ) / 2 ≤ ((k : ℝ) * (((t + c).choose 2 : ℕ) : ℝ) + 1) / (r : ℝ) := hmed.trans h
  rw [le_div_iff₀ hrr] at h1
  linarith

/-- **Median closed form**: t_med ≥ √(r/k) − c − 2. -/
theorem median_sqrt {Ω : Type*} [Fintype Ω] (τ : Ω → ℕ) (k c r t : ℕ) (hk : 0 < k) (hr : 0 < r)
    (hmed : (1 : ℝ) / 2 ≤ pr τ t)
    (h : pr τ t ≤ ((k : ℝ) * (((t + c).choose 2 : ℕ) : ℝ) + 1) / (r : ℝ)) :
    Real.sqrt ((r : ℝ) / k) - (c : ℝ) - 2 ≤ (t : ℝ) := by
  have hkk : (0 : ℝ) < k := by exact_mod_cast hk
  have hk1 : (1 : ℝ) ≤ k := by exact_mod_cast hk
  have hm := median_count τ k c r t hr hmed h
  have hch : (((t + c).choose 2 : ℕ) : ℝ) ≤ ((t : ℝ) + c) ^ 2 / 2 := by
    have := Nat.choose_le_pow_div (α := ℝ) 2 (t + c)
    simpa [Nat.factorial] using this
  set y : ℝ := Real.sqrt ((r : ℝ) / k) with hy
  have hy0 : 0 ≤ y := Real.sqrt_nonneg _
  have hyy : y ^ 2 = (r : ℝ) / k := Real.sq_sqrt (by positivity)
  have hky : (k : ℝ) * y ^ 2 = r := by rw [hyy]; field_simp
  have ht0 : (0 : ℝ) ≤ (t : ℝ) + c := by positivity
  by_contra hcon
  push_neg at hcon
  have hlt : (t : ℝ) + c < y - 2 := by linarith
  have hy2 : 2 < y := by linarith
  have hsq : ((t : ℝ) + c) ^ 2 < (y - 2) ^ 2 := by nlinarith
  have : (k : ℝ) * (((t : ℝ) + c) ^ 2) < k * (y - 2) ^ 2 := mul_lt_mul_of_pos_left hsq hkk
  nlinarith

end LasVegasTail
