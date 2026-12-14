import Mathlib

/-- Six traces attached to 4p = u^2 + 3 v^2 with u = v + 2k (parity condition u = v mod 2). -/
def sixTrace (v k : ℤ) : Fin 6 → ℤ
  | 0 => v + 2 * k
  | 1 => -(v + 2 * k)
  | 2 => 2 * v + k
  | 3 => -(2 * v + k)
  | 4 => k - v
  | 5 => -(k - v)

/-- The companion integer w with t^2 + 3 w^2 = 4p. -/
def sixCompanion (v k : ℤ) : Fin 6 → ℤ
  | 0 => v
  | 1 => v
  | 2 => k
  | 3 => k
  | 4 => v + k
  | 5 => v + k

/-- Each of the six traces satisfies t^2 + 3 w^2 = 4p with an explicit w. -/
theorem six_trace_identity (p v k : ℤ) (h : (v + 2 * k) ^ 2 + 3 * v ^ 2 = 4 * p) (i : Fin 6) :
    (sixTrace v k i) ^ 2 + 3 * (sixCompanion v k i) ^ 2 = 4 * p := by
  fin_cases i <;> simp [sixTrace, sixCompanion] <;> nlinarith [h]

/-- The traces are the stated halves: 2 t = u + 3 v and 2 t = u - 3 v for indices 2 and 4. -/
theorem six_trace_halves (v k : ℤ) :
    2 * sixTrace v k 2 = (v + 2 * k) + 3 * v ∧ 2 * sixTrace v k 4 = (v + 2 * k) - 3 * v := by
  simp [sixTrace]; constructor <;> ring

/-- Hasse bound over the reals for any t with t^2 + 3 w^2 = 4p. -/
theorem hasse_of_norm_form (p t w : ℤ) (hp : 0 ≤ p) (h : t ^ 2 + 3 * w ^ 2 = 4 * p) :
    |(t : ℝ)| ≤ 2 * Real.sqrt p := by
  have hp' : (0 : ℝ) ≤ p := by exact_mod_cast hp
  have h' : (t : ℝ) ^ 2 + 3 * (w : ℝ) ^ 2 = 4 * p := by exact_mod_cast h
  have hsq : (t : ℝ) ^ 2 ≤ (2 * Real.sqrt p) ^ 2 := by
    rw [mul_pow, Real.sq_sqrt hp']
    nlinarith [sq_nonneg (w : ℝ)]
  exact abs_le_of_sq_le_sq' hsq (by positivity) |> fun h => abs_le.2 h

/-- Hasse bound for all six traces. -/
theorem six_trace_hasse (p v k : ℤ) (hp : 0 ≤ p) (h : (v + 2 * k) ^ 2 + 3 * v ^ 2 = 4 * p)
    (i : Fin 6) : |(sixTrace v k i : ℝ)| ≤ 2 * Real.sqrt p :=
  hasse_of_norm_form p _ _ hp (six_trace_identity p v k h i)

/-- Coincidence criterion: two of the six traces agree iff u v (u^2 - v^2) (u^2 - 9 v^2) = 0
with u = v + 2k. -/
theorem six_trace_coincidence (v k : ℤ) :
    (∃ i j : Fin 6, i ≠ j ∧ sixTrace v k i = sixTrace v k j) ↔
      (v + 2 * k) * v * ((v + 2 * k) ^ 2 - v ^ 2) * ((v + 2 * k) ^ 2 - 9 * v ^ 2) = 0 := by
  constructor
  · rintro ⟨i, j, hij, h⟩
    fin_cases i <;> fin_cases j <;> simp [sixTrace] at hij h <;>
      first
      | (have : v + 2 * k = 0 := by linarith
         rw [this]; ring)
      | (have : v = 0 := by linarith
         rw [this]; ring)
      | (have : v + 2 * k - v = 0 := by linarith
         have e : (v + 2 * k) ^ 2 - v ^ 2 = (v + 2 * k - v) * (v + 2 * k + v) := by ring
         rw [e, this]; ring)
      | (have : v + 2 * k + v = 0 := by linarith
         have e : (v + 2 * k) ^ 2 - v ^ 2 = (v + 2 * k - v) * (v + 2 * k + v) := by ring
         rw [e, this]; ring)
      | (have : v + 2 * k - 3 * v = 0 := by linarith
         have e : (v + 2 * k) ^ 2 - 9 * v ^ 2 = (v + 2 * k - 3 * v) * (v + 2 * k + 3 * v) := by ring
         rw [e, this]; ring)
      | (have : v + 2 * k + 3 * v = 0 := by linarith
         have e : (v + 2 * k) ^ 2 - 9 * v ^ 2 = (v + 2 * k - 3 * v) * (v + 2 * k + 3 * v) := by ring
         rw [e, this]; ring)
  · intro h
    have e1 : (v + 2 * k) ^ 2 - v ^ 2 = (v + 2 * k - v) * (v + 2 * k + v) := by ring
    have e2 : (v + 2 * k) ^ 2 - 9 * v ^ 2 = (v + 2 * k - 3 * v) * (v + 2 * k + 3 * v) := by ring
    rw [e1, e2] at h
    rcases mul_eq_zero.1 h with h | h
    · rcases mul_eq_zero.1 h with h | h
      · rcases mul_eq_zero.1 h with h | h
        · exact ⟨0, 1, by decide, by simp [sixTrace]; linarith⟩
        · exact ⟨2, 4, by decide, by simp [sixTrace]; linarith⟩
      · rcases mul_eq_zero.1 h with h | h
        · exact ⟨0, 5, by decide, by simp [sixTrace]; linarith⟩
        · exact ⟨0, 3, by decide, by simp [sixTrace]; linarith⟩
    · rcases mul_eq_zero.1 h with h | h
      · exact ⟨0, 2, by decide, by simp [sixTrace]; linarith⟩
      · exact ⟨0, 4, by decide, by simp [sixTrace]; linarith⟩
