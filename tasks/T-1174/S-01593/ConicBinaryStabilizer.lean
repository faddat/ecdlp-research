import Mathlib

namespace ConicBinaryStabilizer

/-- In the nonaffine case the odd stabilizer orders and the wild
orbit size are forced by the incidence equation. -/
theorem rigid_when_nonaffine
    (u g C t : ℤ) (hu : 4 ≤ u) (hg : 1 ≤ g) (hgu : g ≤ u - 1)
    (hC : 1 < C) (hgOdd : Odd g) (htOdd : Odd t)
    (heq : t * ((u - 2) * C + 2) = u * g * C) :
    g = u - 1 ∧ t = u + 1 ∧ C = u + 1 := by
  have hD : 0 < (u - 2) * C + 2 := by
    have hp := mul_nonneg (show 0 ≤ u - 2 by omega) (show 0 ≤ C by omega)
    omega
  have hdiff : (t - g) * ((u - 2) * C + 2) = 2 * g * (C - 1) := by
    linear_combination heq
  have hgt : g < t := by
    by_contra! h
    have hnonpos :=
      mul_nonpos_of_nonpos_of_nonneg (show t - g ≤ 0 by omega) hD.le
    have hpos := mul_pos (show 0 < 2 * g by omega) (show 0 < C - 1 by omega)
    omega
  have hstep : g + 2 ≤ t := by
    obtain ⟨a, ha⟩ := hgOdd
    obtain ⟨b, hb⟩ := htOdd
    omega
  have hle : (u - 2) * C + 2 ≤ g * (C - 1) := by
    have h :
        2 * ((u - 2) * C + 2) ≤ 2 * (g * (C - 1)) := calc
      _ ≤ (t - g) * ((u - 2) * C + 2) :=
        mul_le_mul_of_nonneg_right (show 2 ≤ t - g by omega) hD.le
      _ = _ := by rw [hdiff]; ring
    omega
  have hgmax : g = u - 1 := by
    have hstrict : u - 2 < g := by
      by_contra! h
      have hbound := mul_le_mul_of_nonneg_right h (show 0 ≤ C - 1 by omega)
      have hrewrite : (u - 2) * (C - 1) = ((u - 2) * C + 2) - u := by ring
      omega
    omega
  have hupper : t < g + 3 := by
    have hstrict : 2 * g * (C - 1) < 3 * ((u - 2) * C + 2) := by
      rw [hgmax]
      have hnonneg :=
        mul_nonneg (show 0 ≤ u - 4 by omega) (show 0 ≤ C by omega)
      have hgap :
          3 * ((u - 2) * C + 2) - 2 * (u - 1) * (C - 1) =
            (u - 4) * C + 2 * u + 4 := by ring
      omega
    by_contra! h
    have hmul :=
      mul_le_mul_of_nonneg_right (show 3 ≤ t - g by omega) hD.le
    rw [hdiff] at hmul
    omega
  have htmax : t = u + 1 := by omega
  have hCeq : 2 * C = 2 * (u + 1) := by
    rw [htmax, hgmax] at heq
    linear_combination -heq
  exact ⟨hgmax, htmax, by omega⟩

/-- The complementary affine case of the same equation. -/
theorem affine_or_rigid
    (u g C t : ℤ) (hu : 4 ≤ u) (hg : 1 ≤ g) (hgu : g ≤ u - 1)
    (hC : 1 ≤ C) (hgOdd : Odd g) (htOdd : Odd t)
    (heq : t * ((u - 2) * C + 2) = u * g * C) :
    (C = 1 ∧ t = g) ∨ (g = u - 1 ∧ t = u + 1 ∧ C = u + 1) := by
  by_cases h : C = 1
  · left
    refine ⟨h, ?_⟩
    rw [h] at heq
    have hprod : u * (t - g) = 0 := by linear_combination heq
    have hz : t - g = 0 := (mul_eq_zero.mp hprod).resolve_left (by omega)
    omega
  · exact Or.inr (rigid_when_nonaffine u g C t hu hg hgu (by omega) hgOdd htOdd heq)

/-- The tame-orbit side of the fixed-point incidence formula. -/
def incidenceRhs (u g C : ℚ) : ℚ :=
  1 - (u - 2) / (u * g) - 2 / (u * g * C)

theorem incidence_rhs_split
    (u g C : ℚ) (hu : 0 < u) (hg : 0 < g) (hC : 0 < C) :
    incidenceRhs u g C = 1 - 1 / g + 2 * (C - 1) / (u * g * C) := by
  unfold incidenceRhs
  field_simp [hu.ne', hg.ne', hC.ne'] <;> ring

theorem incidence_rhs_unit
    (u C : ℚ) (hu : 0 < u) (hC : 0 < C) :
    incidenceRhs u 1 C = 2 * (C - 1) / (u * C) := by
  rw [incidence_rhs_split u 1 C hu (by norm_num) hC]
  simp

theorem incidence_unit_bounds
    (u C : ℚ) (hu : 4 ≤ u) (hC : 1 ≤ C) :
    0 ≤ incidenceRhs u 1 C ∧ incidenceRhs u 1 C < 2 / u ∧ 2 / u ≤ 1 / 2 := by
  have hu0 : 0 < u := by linarith
  have hC0 : 0 < C := by linarith
  have hrw : incidenceRhs u 1 C = 2 / u - 2 / (u * C) := by
    simp only [incidenceRhs, mul_one]
    rw [sub_div, div_self hu0.ne']
    ring
  refine ⟨?_, ?_, ?_⟩
  · rw [incidence_rhs_unit u C hu0 hC0]
    exact div_nonneg (by linarith) (mul_pos hu0 hC0).le
  · rw [hrw]
    have hpos : 0 < 2 / (u * C) := div_pos (by norm_num) (mul_pos hu0 hC0)
    linarith
  · apply (div_le_iff₀ hu0).2
    linarith

theorem incidence_tame_bounds
    (u g C : ℚ) (hu : 4 ≤ u) (hg : 3 ≤ g) (hC : 1 ≤ C) :
    2 / 3 ≤ incidenceRhs u g C ∧ incidenceRhs u g C < 1 := by
  have hu0 : 0 < u := by linarith
  have hg0 : 0 < g := by linarith
  have hC0 : 0 < C := by linarith
  have hthird : (1 : ℚ) / g ≤ 1 / 3 := (div_le_iff₀ hg0).2 (by linarith)
  constructor
  · rw [incidence_rhs_split u g C hu0 hg0 hC0]
    have hnonneg : 0 ≤ 2 * (C - 1) / (u * g * C) :=
      div_nonneg (by linarith) (mul_pos (mul_pos hu0 hg0) hC0).le
    linarith
  · unfold incidenceRhs
    have hp : 0 < (u - 2) / (u * g) := div_pos (by linarith) (mul_pos hu0 hg0)
    have hq : 0 < 2 / (u * g * C) := div_pos (by norm_num) (mul_pos (mul_pos hu0 hg0) hC0)
    linarith

open scoped BigOperators in
theorem tame_orbit_sum_lower
    {ι : Type*} (s : Finset ι) (m : ι → ℚ) (hm : ∀ i ∈ s, 3 ≤ m i) :
    (2 / 3 : ℚ) * s.card ≤ ∑ i ∈ s, (1 - 1 / m i) := by
  calc
    _ = ∑ _i ∈ s, (2 / 3 : ℚ) := by simp [nsmul_eq_mul, mul_comm]
    _ ≤ _ := by
      apply Finset.sum_le_sum
      intro i hi
      have hmi := hm i hi
      have hpos : 0 < m i := by linarith
      have hthird : (1 : ℚ) / m i ≤ 1 / 3 := (div_le_iff₀ hpos).2 (by linarith)
      linarith

open scoped BigOperators in
theorem incidence_unit_forces_affine
    {ι : Type*} (s : Finset ι) (m : ι → ℚ) (u C : ℚ)
    (hu : 4 ≤ u) (hC : 1 ≤ C) (hm : ∀ i ∈ s, 3 ≤ m i)
    (hinc : (∑ i ∈ s, (1 - 1 / m i)) = incidenceRhs u 1 C) :
    s = ∅ ∧ C = 1 := by
  have hlower := tame_orbit_sum_lower s m hm
  obtain ⟨_, hlt, hhalf⟩ := incidence_unit_bounds u C hu hC
  have hs : s = ∅ := by
    by_contra hn
    have hcard : s.card ≠ 0 := fun hz => hn (Finset.card_eq_zero.mp hz)
    have hcardQ : (1 : ℚ) ≤ s.card := by
      exact_mod_cast (show 1 ≤ s.card by omega)
    linarith
  refine ⟨hs, ?_⟩
  have hzero : ∑ i ∈ s, (1 - 1 / m i) = 0 := by simp [hs]
  have hr : incidenceRhs u 1 C = 0 := hinc.symm.trans hzero
  have hu0 : 0 < u := by linarith
  have hC0 : 0 < C := by linarith
  rw [incidence_rhs_unit u C hu0 hC0] at hr
  have hz := (div_eq_iff (mul_ne_zero hu0.ne' hC0.ne')).mp hr
  linarith

open scoped BigOperators in
theorem incidence_tame_forces_one
    {ι : Type*} (s : Finset ι) (m : ι → ℚ) (u g C : ℚ)
    (hu : 4 ≤ u) (hg : 3 ≤ g) (hC : 1 ≤ C) (hm : ∀ i ∈ s, 3 ≤ m i)
    (hinc : (∑ i ∈ s, (1 - 1 / m i)) = incidenceRhs u g C) :
    s.card = 1 := by
  have hlower := tame_orbit_sum_lower s m hm
  obtain ⟨hle, hlt⟩ := incidence_tame_bounds u g C hu hg hC
  have hcardQ : (s.card : ℚ) < 2 := by linarith
  have hcard : s.card < 2 := by exact_mod_cast hcardQ
  have hpos : s.card ≠ 0 := by
    intro hz
    have hs := Finset.card_eq_zero.mp hz
    have hzero : ∑ i ∈ s, (1 - 1 / m i) = 0 := by simp [hs]
    linarith
  omega

theorem single_tame_equation
    (u g C t : ℚ) (hu : u ≠ 0) (hg : g ≠ 0) (hC : C ≠ 0) (ht : t ≠ 0)
    (hinc : 1 - 1 / t = incidenceRhs u g C) :
    t * ((u - 2) * C + 2) = u * g * C := by
  have hsum : (u - 2) / (u * g) + 2 / (u * g * C) =
      ((u - 2) * C + 2) / (u * g * C) := by
    field_simp [hu, hg, hC] <;> ring
  have htinv : 1 / t = ((u - 2) * C + 2) / (u * g * C) := by
    unfold incidenceRhs at hinc
    linarith
  have heq := (div_eq_div_iff ht (mul_ne_zero (mul_ne_zero hu hg) hC)).mp htinv
  simpa only [one_mul, mul_comm t] using heq.symm

end ConicBinaryStabilizer
