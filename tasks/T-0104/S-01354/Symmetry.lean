import Mathlib

namespace AffineIncidence.Symmetry

def cubicOrbit {F : Type*} [Field F] (ζ x : F) : List F := [x, ζ * x, ζ ^ 2 * x]

theorem matched_products {F : Type*} [CommRing F] {ζ : F} (hζ : ζ ^ 3 = 1) (a b : F) :
    (ζ * a) * (ζ ^ 2 * b) = a * b ∧ (ζ ^ 2 * a) * (ζ * b) = a * b := by
  constructor <;> calc
    _ = ζ ^ 3 * (a * b) := by ring
    _ = a * b := by rw [hζ, one_mul]

theorem cubicOrbit_nodup {F : Type*} [Field F] {ζ x : F}
    (hζ : ζ ^ 3 = 1) (hprim : ζ ≠ 1) (hx : x ≠ 0) : (cubicOrbit ζ x).Nodup := by
  have hn : ζ ≠ 0 := by
    intro hz
    simp [hz] at hζ
  have h2 : ζ ^ 2 ≠ 1 := by
    intro heq
    apply hprim
    simpa [pow_succ ζ 2, heq] using hζ
  have h12 : ζ ≠ ζ ^ 2 := by
    intro heq
    have hmul : ζ * 1 = ζ * ζ := by simpa [pow_two] using heq
    exact hprim (mul_left_cancel₀ hn hmul).symm
  have n01 : x ≠ ζ * x := by
    intro heq
    have hmul : 1 * x = ζ * x := by simpa using heq
    exact hprim (mul_right_cancel₀ hx hmul).symm
  have n02 : x ≠ ζ ^ 2 * x := by
    intro heq
    have hmul : 1 * x = ζ ^ 2 * x := by simpa using heq
    exact h2 (mul_right_cancel₀ hx hmul).symm
  have n12 : ζ * x ≠ ζ ^ 2 * x := fun heq => h12 (mul_right_cancel₀ hx heq)
  simp [cubicOrbit, n01, n02, n12]

theorem product_matching_identity {F : Type*} [Field F] {a b c d e f : F}
    (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0) (hcd : c * d = a * f) (hbe : b * e = a * f) :
    (d - a) * (e - c) * (f - b) = (e - a) * (d - b) * (f - c) := by
  apply mul_left_cancel₀ (mul_ne_zero (mul_ne_zero ha hb) hc)
  calc
    _ = (c * d - c * a) * (b * e - b * c) * (a * f - a * b) := by ring
    _ = (b * e - b * a) * (c * d - c * b) * (a * f - a * c) := by rw [hcd, hbe] <;> ring
    _ = _ := by ring

theorem disjoint_orbits_obstruction {F : Type*} [Field F] {ζ a b : F}
    (hζ : ζ ^ 3 = 1) (hprim : ζ ≠ 1) (ha : a ≠ 0) (hb : b ≠ 0)
    (hdisj : (cubicOrbit ζ a).Disjoint (cubicOrbit ζ b)) :
    ((cubicOrbit ζ a) ++ (cubicOrbit ζ b)).Nodup ∧
    (ζ * b - a) * (ζ ^ 2 * b - ζ ^ 2 * a) * (b - ζ * a) =
      (ζ ^ 2 * b - a) * (ζ * b - ζ * a) * (b - ζ ^ 2 * a) := by
  have hn : ζ ≠ 0 := by
    intro hz
    simp [hz] at hζ
  obtain ⟨hbe, hcd⟩ := matched_products hζ a b
  constructor
  · apply List.nodup_append.mpr
    refine ⟨cubicOrbit_nodup hζ hprim ha, cubicOrbit_nodup hζ hprim hb, ?_⟩
    intro x hx y hy heq
    subst y
    exact hdisj hx hy
  · exact product_matching_identity ha (mul_ne_zero hn ha) (mul_ne_zero (pow_ne_zero 2 hn) ha) hcd hbe

theorem negation_matching_identity {R : Type*} [CommRing R] (a b c : R) :
    (-c - a) * (-b - c) * (-a - b) = (-b - a) * (-c - b) * (-a - c) := by ring

def AvoidsIncidence {F : Type*} [Field F] (S : Finset F) : Prop :=
  ∀ a b c d e f : F, [a, b, c, d, e, f].Nodup →
    (∀ x ∈ [a, b, c, d, e, f], x ∈ S) →
    (d - a) * (e - c) * (f - b) ≠ (e - a) * (d - b) * (f - c)

private theorem mem_orbit_iff {F : Type*} [Field F] {ζ a x : F} :
    x ∈ cubicOrbit ζ a ↔ x = a ∨ x = ζ * a ∨ x = ζ ^ 2 * a := by simp [cubicOrbit]

private theorem orbit_step {F : Type*} [Field F] {ζ a x : F} (hζ : ζ ^ 3 = 1)
    (hx : x ∈ cubicOrbit ζ a) : ζ * x ∈ cubicOrbit ζ a := by
  apply mem_orbit_iff.mpr
  rcases mem_orbit_iff.mp hx with rfl | rfl | rfl
  · exact Or.inr (Or.inl rfl)
  · exact Or.inr (Or.inr (by ring))
  · apply Or.inl
    calc
      _ = ζ ^ 3 * a := by ring
      _ = a := by rw [hζ, one_mul]

private theorem orbits_disjoint {F : Type*} [Field F] {ζ a b : F} (hζ : ζ ^ 3 = 1)
    (hb : b ∉ cubicOrbit ζ a) : (cubicOrbit ζ a).Disjoint (cubicOrbit ζ b) := by
  intro x hx hy
  apply hb
  rcases mem_orbit_iff.mp hy with rfl | rfl | rfl
  · exact hx
  · have hcycle : ζ * (ζ * (ζ * b)) = b := by
      calc
        _ = ζ ^ 3 * b := by ring
        _ = b := by rw [hζ, one_mul]
    simpa only [hcycle] using orbit_step hζ (orbit_step hζ hx)
  · have hcycle : ζ * (ζ ^ 2 * b) = b := by
      calc
        _ = ζ ^ 3 * b := by ring
        _ = b := by rw [hζ, one_mul]
    simpa only [hcycle] using orbit_step hζ hx

private theorem orbit_subset {F : Type*} [Field F] {ζ a : F} {S : Finset F}
    (hclosed : ∀ x ∈ S, ζ * x ∈ S) (ha : a ∈ S) : ∀ x ∈ cubicOrbit ζ a, x ∈ S := by
  intro x hx
  rcases mem_orbit_iff.mp hx with rfl | rfl | rfl
  · exact ha
  · exact hclosed a ha
  · have heq : ζ ^ 2 * a = ζ * (ζ * a) := by ring
    rw [heq]
    exact hclosed _ (hclosed _ ha)

theorem closed_avoiding_card_le_four {F : Type*} [Field F] {ζ : F} {S : Finset F}
    (hζ : ζ ^ 3 = 1) (hprim : ζ ≠ 1) (hclosed : ∀ x ∈ S, ζ * x ∈ S)
    (havoid : AvoidsIncidence S) : S.card ≤ 4 := by
  classical
  by_cases hex : ∃ a ∈ S, a ≠ 0
  · obtain ⟨a, ha, ha0⟩ := hex
    have hsub : S ⊆ ({0, a, ζ * a, ζ ^ 2 * a} : Finset F) := by
      intro b hb
      by_cases hb0 : b = 0
      · simp [hb0]
      by_cases hm : b ∈ cubicOrbit ζ a
      · rcases mem_orbit_iff.mp hm with rfl | rfl | rfl <;> simp
      exfalso
      have hnd := (disjoint_orbits_obstruction hζ hprim ha0 hb0 (orbits_disjoint hζ hm)).1
      have hin : ∀ x ∈ (cubicOrbit ζ a ++ cubicOrbit ζ b), x ∈ S := by
        intro x hx
        rcases List.mem_append.mp hx with h | h
        · exact orbit_subset hclosed ha x h
        · exact orbit_subset hclosed hb x h
      have hn : ζ ≠ 0 := by
        intro hz
        simp [hz] at hζ
      apply havoid a (ζ * a) (ζ ^ 2 * a) b (ζ * b) (ζ ^ 2 * b) hnd hin
      apply product_matching_identity ha0 (mul_ne_zero hn ha0) (mul_ne_zero (pow_ne_zero 2 hn) ha0) <;> ring
    apply (Finset.card_le_card hsub).trans
    have h₁ := Finset.card_insert_le (0 : F) ({a, ζ * a, ζ ^ 2 * a} : Finset F)
    have h₂ := Finset.card_insert_le a ({ζ * a, ζ ^ 2 * a} : Finset F)
    have h₃ := Finset.card_insert_le (ζ * a) ({ζ ^ 2 * a} : Finset F)
    simp only [Finset.card_singleton] at h₃
    omega
  · have hsub : S ⊆ ({0} : Finset F) := by
      intro a ha
      simp only [Finset.mem_singleton]
      by_contra hn
      exact hex ⟨a, ha, hn⟩
    have hcard := Finset.card_le_card hsub
    simp only [Finset.card_singleton] at hcard
    omega

end AffineIncidence.Symmetry
