import Mathlib

namespace T1468

section
variable {K : Type*} [Field K] [DecidableEq K]

/-- The rotation orbit {1, lambda, lambda^2}. -/
def G3 (lam : K) : Finset K := {1, lam, lam ^ 2}

/-- The negation-adjoined six-element orbit. -/
def G6 (lam : K) : Finset K := {1, lam, lam ^ 2, -1, -lam, -lam ^ 2}

theorem lambda_cube {lam : K} (hrel : lam ^ 2 + lam + 1 = 0) : lam ^ 3 = 1 := by
  linear_combination (lam - 1) * hrel

theorem lambda_ne_one {lam : K} (h3 : (3 : K) ≠ 0)
    (hrel : lam ^ 2 + lam + 1 = 0) : lam ≠ 1 := by
  intro h1
  rw [h1] at hrel
  norm_num at hrel
  exact h3 hrel

theorem lambda_sq_ne_one {lam : K} (h3 : (3 : K) ≠ 0)
    (hrel : lam ^ 2 + lam + 1 = 0) : lam ^ 2 ≠ 1 := by
  intro h2
  have hlc := lambda_cube hrel
  have : lam = 1 := by
    calc lam = lam * lam ^ 2 := by rw [h2]; ring
      _ = lam ^ 3 := by ring
      _ = 1 := hlc
  exact lambda_ne_one h3 hrel this

theorem lambda_sq_ne_lambda {lam : K} (h3 : (3 : K) ≠ 0)
    (hrel : lam ^ 2 + lam + 1 = 0) : lam ^ 2 ≠ lam := by
  intro h2
  have hlc := lambda_cube hrel
  have h3eq : lam ^ 3 = lam := by
    calc lam ^ 3 = lam ^ 2 * lam := by ring
      _ = lam * lam := by rw [h2]
      _ = lam ^ 2 := by ring
      _ = lam := h2
  have : lam = 1 := by
    rw [← hlc]
    exact h3eq.symm
  exact lambda_ne_one h3 hrel this

theorem orbit3_nodup {lam : K} (h3 : (3 : K) ≠ 0)
    (hrel : lam ^ 2 + lam + 1 = 0) : ([1, lam, lam ^ 2] : List K).Nodup := by
  simp [Ne.symm (lambda_ne_one h3 hrel), Ne.symm (lambda_sq_ne_one h3 hrel),
    Ne.symm (lambda_sq_ne_lambda h3 hrel)]

theorem orbit3_card {lam : K} (h3 : (3 : K) ≠ 0)
    (hrel : lam ^ 2 + lam + 1 = 0) : (G3 lam).card = 3 := by
  simpa [G3] using List.toFinset_card_of_nodup (orbit3_nodup h3 hrel)


/-- Every member of G3 lam is a cube root of unity. -/
theorem cube_eq_one_of_mem_G3 {lam z : K}
    (hrel : lam ^ 2 + lam + 1 = 0) (hz : z ∈ G3 lam) : z ^ 3 = 1 := by
  simp only [G3, Finset.mem_insert, Finset.mem_singleton] at hz
  rcases hz with rfl | rfl | rfl
  · norm_num
  · exact lambda_cube hrel
  · have hlc := lambda_cube hrel
    calc (lam ^ 2) ^ 3 = (lam ^ 3) ^ 2 := by ring
      _ = 1 := by rw [hlc]; norm_num

/-- With the extra hypothesis `-1 not in G3`, the negated orbit is disjoint
from G3.  Cubing `x = -y` gives `1 = -1`, contradicting that hypothesis. -/
theorem disjoint_G3_image_neg {lam : K} (hrel : lam ^ 2 + lam + 1 = 0)
    (hneg : (-1 : K) ∉ G3 lam) :
    Disjoint (G3 lam) ((G3 lam).image (fun x => -x)) := by
  rw [Finset.disjoint_left]
  intro x hx hximg
  obtain ⟨y, hy, hxy⟩ := Finset.mem_image.mp hximg
  have hx3 := cube_eq_one_of_mem_G3 hrel hx
  have hy3 := cube_eq_one_of_mem_G3 hrel hy
  have hxy' : x = -y := hxy.symm
  have hcube : x ^ 3 = -(y ^ 3) := by rw [hxy']; ring
  have hy3neg : -(y ^ 3) = -1 := by exact congrArg (fun t : K => -t) hy3
  have h_one_neg_one : (1 : K) = -1 := by
    calc (1 : K) = x ^ 3 := by rw [hx3]
      _ = -(y ^ 3) := hcube
      _ = -1 := hy3neg
  have hmem : (-1 : K) ∈ G3 lam := by
    rw [← h_one_neg_one]
    simp [G3]
  exact hneg hmem

theorem orbit6_card {lam : K} (h3 : (3 : K) ≠ 0)
    (hrel : lam ^ 2 + lam + 1 = 0)
    (hneg : (-1 : K) ∉ G3 lam) : (G6 lam).card = 6 := by
  have hdisj := disjoint_G3_image_neg hrel hneg
  have hnegcard : ((G3 lam).image (fun x => -x)).card = 3 := by
    rw [Finset.card_image_of_injective _ neg_injective, orbit3_card h3 hrel]
  have hset : G6 lam = G3 lam ∪ (G3 lam).image (fun x => -x) := by
    ext x
    simp [G3, G6]
    tauto
  calc (G6 lam).card = (G3 lam ∪ (G3 lam).image (fun x => -x)).card := by rw [hset]
    _ = (G3 lam).card + ((G3 lam).image (fun x => -x)).card :=
      Finset.card_union_of_disjoint hdisj
    _ = 3 + 3 := by rw [orbit3_card h3 hrel, hnegcard]
    _ = 6 := by norm_num

end
instance : Fact (Nat.Prime 7) := ⟨by decide⟩
instance : Fact (Nat.Prime 13) := ⟨by decide⟩

/-- ZMod 7 numeric example: lambda=2 satisfies x^2+x+1=0 and has a 3-orbit. -/
example : ((2 : ZMod 7) ^ 2 + 2 + 1 = 0) ∧ (G3 (2 : ZMod 7)).card = 3 := by
  constructor
  · decide
  · exact orbit3_card (by decide) (by decide)

/-- The six-element orbit exists as well at lambda=2 in ZMod 7. -/
example : (G6 (2 : ZMod 7)).card = 6 := by
  apply orbit6_card (by decide) (by decide)
  decide

/-- ZMod 13 numeric example: lambda=3 satisfies x^2+x+1=0 and has 3- and 6-orbits. -/
example : ((3 : ZMod 13) ^ 2 + 3 + 1 = 0) ∧
    (G3 (3 : ZMod 13)).card = 3 ∧ (G6 (3 : ZMod 13)).card = 6 := by
  constructor
  · decide
  constructor
  · exact orbit3_card (by decide) (by decide)
  · apply orbit6_card (by decide) (by decide)
    decide

end T1468
