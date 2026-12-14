import Mathlib

open Finset

/-- Sum of the first `n` terms of the geometric trail-length series:
`∑_{k<n} (1-θ)^k`, the expected number of evaluations before the first
distinguished point, truncated at `n`. -/
theorem dp_trail_extra_work_le (θ : ℚ) (h0 : 0 < θ) (h1 : θ ≤ 1) (n : ℕ) :
    ∑ k ∈ range n, (1 - θ) ^ k ≤ 1 / θ := by
  have key : θ * ∑ k ∈ range n, (1 - θ) ^ k = 1 - (1 - θ) ^ n := by
    induction n with
    | zero => simp
    | succ m ih =>
      rw [sum_range_succ, mul_add, ih]
      ring
  have hp : 0 ≤ (1 - θ) ^ n := pow_nonneg (by linarith) n
  rw [le_div_iff₀ h0]
  nlinarith [key, hp]

/-- Counting form of "expected stored DPs ≤ q * θ": summed over all `N^q`
functions `f : Fin q → Fin N`, the total number of positions whose value lies in a
distinguished set `D` equals `q * |D| * N^(q-1)`; dividing by `N^q` this is
`q * θ` with `θ = |D| / N`. -/
theorem dp_count_total (N q : ℕ) (D : Finset (Fin N)) (hq : 1 ≤ q) :
    ∑ f : Fin q → Fin N, (univ.filter (fun i => f i ∈ D)).card
      = q * D.card * N ^ (q - 1) := by
  have h1 : ∀ i : Fin q,
      (univ.filter (fun f : Fin q → Fin N => f i ∈ D)).card = D.card * N ^ (q - 1) := by
    intro i
    have : (univ.filter (fun f : Fin q → Fin N => f i ∈ D)) =
        Fintype.piFinset (fun j => if j = i then D else univ) := by
      ext f
      simp [Fintype.mem_piFinset]
      constructor
      · intro h j; by_cases hj : j = i
        · subst hj; simpa using h
        · simp [hj]
      · intro h; simpa using h i
    rw [this, Fintype.card_piFinset]
    have hp : ∏ j : Fin q, (if j = i then D else (univ : Finset (Fin N))).card
        = D.card * N ^ (q - 1) := by
      rw [← Finset.mul_prod_erase univ _ (mem_univ i)]
      have h2 : ∏ j ∈ univ.erase i, (if j = i then D else (univ : Finset (Fin N))).card
          = N ^ (q - 1) := by
        rw [prod_congr rfl (g := fun _ => N)]
        · simp [card_erase_of_mem]
        · intro j hj
          simp [ne_of_mem_erase hj]
      simp [h2]
    exact hp
  calc ∑ f : Fin q → Fin N, (univ.filter (fun i => f i ∈ D)).card
      = ∑ f : Fin q → Fin N, ∑ i : Fin q, if f i ∈ D then 1 else 0 := by
        apply sum_congr rfl; intro f _; rw [card_filter]
    _ = ∑ i : Fin q, ∑ f : Fin q → Fin N, if f i ∈ D then 1 else 0 := sum_comm
    _ = ∑ i : Fin q, D.card * N ^ (q - 1) := by
        apply sum_congr rfl; intro i _
        rw [← card_filter]; exact h1 i
    _ = q * D.card * N ^ (q - 1) := by simp [mul_assoc]
