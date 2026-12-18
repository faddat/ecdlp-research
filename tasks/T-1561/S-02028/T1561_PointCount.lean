import Mathlib

/-! T-1555 module docstring: exact u=x^3 fiber cardinality on nonsingular j=0 curves.

Assumptions: `p : Nat` is prime (`[Fact p.Prime]`) and `3 < p`; `b : ZMod p`
is nonzero; for the cubic statements `beta : ZMod p` satisfies
`beta^2 + beta + 1 = 0` (a primitive cube root, equivalent to `p = 1 mod 3`).
`cubeRoots u = {x : ZMod p | x^3=u}`, `sqRoots v={y | y^2=v}`, and
`chi v` is the quadratic character: 0 if v=0, 1 if v is a nonzero square,
-1 otherwise. `affineFiber b u` is the set of affine (x,y) on y^2=x^3+b with
x^3=u. Proved: `sqRoots_card_eq` (square-root count=1+chi); the cube-root
trichotomy and `cubeRoots_card_eq` (1 if u=0, 3 if u is a nonzero cube,
0 otherwise); `affineFiber_eq_product`, and the main formula
`affineFiber_card_formula`: |fiber| = (1+chi(u+b)) * #cubeRoots(u).
`cube_eq_one_of_p_mod_two` and `cube_map_bijective_of_p_mod_two` record the
p=2 mod3 remark. Small p=7 and p=13 examples are kernel checked. No
asymptotic claim. -/


namespace T1555

section
variable {p : ℕ} [Fact p.Prime] {b β : ZMod p}

/-- Cube-root fiber of u: {x : x^3 = u}. -/
def cubeRoots (u : ZMod p) : Finset (ZMod p) :=
  Finset.univ.filter (fun x => x ^ 3 = u)

/-- The roots of y^2 = v. -/
def sqRoots (v : ZMod p) : Finset (ZMod p) :=
  Finset.univ.filter (fun y => y ^ 2 = v)

/-- The quadratic character of F_p: 0 at 0, 1 at nonzero squares, -1 otherwise. -/
noncomputable def chi (v : ZMod p) : ℤ := by
  classical
  exact if v = 0 then 0 else if IsSquare v then 1 else -1

/-- The affine fiber of u under x^3 on y^2=x^3+b. -/
def affineFiber (b u : ZMod p) : Finset (ZMod p × ZMod p) :=
  Finset.univ.filter (fun q => q.1 ^ 3 = u ∧ q.2 ^ 2 = q.1 ^ 3 + b)

theorem two_ne_zero (hp : 3 < p) : (2 : ZMod p) ≠ 0 := by
  intro h
  change ((2 : ℕ) : ZMod p) = 0 at h
  rw [ZMod.natCast_eq_zero_iff] at h
  exact Nat.not_dvd_of_pos_of_lt (by decide) (by omega : 2 < p) h

/-- Number of square roots is 1+chi. -/
theorem sqRoots_card_eq (hp : 3 < p) (v : ZMod p) :
    ((sqRoots (p := p) v).card : ℤ) = 1 + chi v := by
  by_cases hv : v = 0
  · subst hv
    have hset : sqRoots (p := p) 0 = {0} := by
      ext y
      simp only [sqRoots, Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_singleton]
      constructor
      · intro hy
        exact sq_eq_zero_iff.mp hy
      · intro hy
        subst hy
        simp
    rw [hset]
    simp [chi]
  · by_cases hs : IsSquare v
    · rcases hs with ⟨r, hr⟩
      have hsq : IsSquare v := ⟨r, hr⟩
      have hr0 : r ≠ 0 := by
        intro h0
        apply hv
        rw [hr, h0]
        ring
      have hne : r ≠ -r := by
        intro h
        have h2 : (2 : ZMod p) * r = 0 := by linear_combination h
        exact hr0 ((mul_eq_zero.mp h2).resolve_left (two_ne_zero hp))
      have hset : sqRoots (p := p) v = {r, -r} := by
        rw [hr]
        ext y
        simp only [sqRoots, Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_insert,
          Finset.mem_singleton]
        constructor
        · intro hy
          have hprod : (y - r) * (y + r) = 0 := by
            have : y ^ 2 - r ^ 2 = 0 := by rw [hy]; ring
            calc (y - r) * (y + r) = y ^ 2 - r ^ 2 := by ring
              _ = 0 := this
          rcases mul_eq_zero.mp hprod with h | h
          · exact Or.inl (sub_eq_zero.mp h)
          · exact Or.inr (by linear_combination h)
        · rintro (rfl | h)
          · ring
          · rw [h]; ring
      rw [hset]
      rw [Finset.card_pair hne]
      simp [chi, hv, hsq]
    · have hset : sqRoots (p := p) v = ∅ := by
        ext y
        constructor
        · intro hy
          simp only [sqRoots, Finset.mem_filter, Finset.mem_univ, true_and] at hy
          have hy2 : v = y * y := by simpa [pow_two] using hy.symm
          exact absurd ⟨y, hy2⟩ hs
        · intro hy
          simp at hy
      rw [hset]
      simp [chi, hv, hs]

theorem three_ne_zero (hp : 3 < p) : (3 : ZMod p) ≠ 0 := by
  intro h
  change ((3 : ℕ) : ZMod p) = 0 at h
  rw [ZMod.natCast_eq_zero_iff] at h
  exact Nat.not_dvd_of_pos_of_lt (by decide) hp h

theorem beta_cube (hβ : β ^ 2 + β + 1 = 0) : β ^ 3 = 1 := by
  linear_combination (β - 1) * hβ

theorem beta_ne_one (h3 : (3 : ZMod p) ≠ 0) (hβ : β ^ 2 + β + 1 = 0) : β ≠ 1 := by
  intro h1
  rw [h1] at hβ
  norm_num at hβ
  exact h3 hβ

theorem beta_sq_ne_one (h3 : (3 : ZMod p) ≠ 0) (hβ : β ^ 2 + β + 1 = 0) :
    β ^ 2 ≠ 1 := by
  intro h2
  have hlc := beta_cube hβ
  have : β = 1 := by
    calc β = β * β ^ 2 := by rw [h2]; ring
      _ = β ^ 3 := by ring
      _ = 1 := hlc
  exact beta_ne_one h3 hβ this

theorem beta_sq_ne_beta (h3 : (3 : ZMod p) ≠ 0) (hβ : β ^ 2 + β + 1 = 0) :
    β ^ 2 ≠ β := by
  intro h2
  have hlc := beta_cube hβ
  have h3eq : β ^ 3 = β := by
    calc β ^ 3 = β ^ 2 * β := by ring
      _ = β * β := by rw [h2]
      _ = β ^ 2 := by ring
      _ = β := h2
  have : β = 1 := by
    rw [← hlc]
    exact h3eq.symm
  exact beta_ne_one h3 hβ this

theorem cube_roots (hβ : β ^ 2 + β + 1 = 0) {z : ZMod p} (hz : z ^ 3 = 1) :
    z = 1 ∨ z = β ∨ z = β ^ 2 := by
  by_cases h1 : z = 1
  · exact Or.inl h1
  · right
    have hzquad : z ^ 2 + z + 1 = 0 := by
      have hm : (z - 1) * (z ^ 2 + z + 1) = 0 := by
        calc (z - 1) * (z ^ 2 + z + 1) = z ^ 3 - 1 := by ring
          _ = 0 := by rw [hz, sub_self]
      exact (mul_eq_zero.mp hm).resolve_left (sub_ne_zero.mpr h1)
    have hprod : (z - β) * (z + β + 1) = 0 := by
      linear_combination hzquad - hβ
    rcases mul_eq_zero.mp hprod with h | h
    · left
      exact sub_eq_zero.mp h
    · right
      have hz' : z = -(β + 1) := by linear_combination h
      rw [hz']
      linear_combination -hβ

theorem cube_eq_zero {x : ZMod p} (h : x ^ 3 = 0) : x = 0 := by
  have h' : x * x * x = 0 := by simpa [pow_succ, pow_two, mul_assoc] using h
  rcases mul_eq_zero.mp h' with hxx | hx
  · rcases mul_eq_zero.mp hxx with hx | hx
    · exact hx
    · exact hx
  · exact hx

theorem cubeRoots_zero : cubeRoots (p := p) 0 = {0} := by
  ext x
  simp only [cubeRoots, Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_singleton]
  constructor
  · intro hx; exact cube_eq_zero hx
  · intro hx; subst hx; simp

def G3 (β : ZMod p) : Finset (ZMod p) := {1, β, β ^ 2}

theorem orbit3_nodup (h3 : (3 : ZMod p) ≠ 0) (hβ : β ^ 2 + β + 1 = 0) :
    ([1, β, β ^ 2] : List (ZMod p)).Nodup := by
  simp [Ne.symm (beta_ne_one h3 hβ), Ne.symm (beta_sq_ne_one h3 hβ),
    Ne.symm (beta_sq_ne_beta h3 hβ)]

theorem orbit3_card (h3 : (3 : ZMod p) ≠ 0) (hβ : β ^ 2 + β + 1 = 0) :
    (G3 β).card = 3 := by
  simpa [G3] using List.toFinset_card_of_nodup (orbit3_nodup h3 hβ)

theorem cube_eq_one_of_mem_G3 (hβ : β ^ 2 + β + 1 = 0) {z : ZMod p}
    (hz : z ∈ G3 β) : z ^ 3 = 1 := by
  simp only [G3, Finset.mem_insert, Finset.mem_singleton] at hz
  rcases hz with rfl | rfl | rfl
  · norm_num
  · exact beta_cube hβ
  · have hlc := beta_cube hβ
    calc (β ^ 2) ^ 3 = (β ^ 3) ^ 2 := by ring
      _ = 1 := by rw [hlc]; norm_num

theorem cubeRoots_eq_image_of_cube (hβ : β ^ 2 + β + 1 = 0) {u : ZMod p}
    (hu : u ≠ 0) {x0 : ZMod p} (hx0 : x0 ^ 3 = u) :
    cubeRoots (p := p) u = (G3 β).image (fun z => z * x0) := by
  have hx0ne : x0 ≠ 0 := by
    intro h0
    apply hu
    rw [← hx0, h0]
    simp
  ext x
  simp only [cubeRoots, Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_image]
  constructor
  · intro hx
    have hz3 : (x / x0) ^ 3 = 1 := by
      rw [div_pow, hx, hx0, div_self hu]
    rcases cube_roots hβ hz3 with h1 | hb | hb2
    · refine ⟨1, by simp [G3], ?_⟩
      calc (1 : ZMod p) * x0 = (x / x0) * x0 := by rw [h1]
        _ = x := by exact div_mul_cancel₀ x hx0ne
    · refine ⟨β, by simp [G3], ?_⟩
      calc β * x0 = (x / x0) * x0 := by rw [hb]
        _ = x := by exact div_mul_cancel₀ x hx0ne
    · refine ⟨β ^ 2, by simp [G3], ?_⟩
      calc β ^ 2 * x0 = (x / x0) * x0 := by rw [hb2]
        _ = x := by exact div_mul_cancel₀ x hx0ne
  · rintro ⟨z, hzmem, rfl⟩
    have hz3 : z ^ 3 = 1 := cube_eq_one_of_mem_G3 hβ hzmem
    rw [mul_pow, hz3, hx0, one_mul]

theorem cubeRoots_card_of_cube (h3 : (3 : ZMod p) ≠ 0) (hβ : β ^ 2 + β + 1 = 0)
    {u : ZMod p} (hu : u ≠ 0) {x0 : ZMod p} (hx0 : x0 ^ 3 = u) :
    (cubeRoots (p := p) u).card = 3 := by
  have hx0ne : x0 ≠ 0 := by
    intro h0
    apply hu
    rw [← hx0, h0]
    simp
  rw [cubeRoots_eq_image_of_cube hβ hu hx0]
  rw [Finset.card_image_of_injective _ (fun a b h => mul_right_cancel₀ hx0ne h)]
  exact orbit3_card h3 hβ

theorem cubeRoots_card_zero_of_no_cube (hβ : β ^ 2 + β + 1 = 0)
    {u : ZMod p} (h : ¬ ∃ x : ZMod p, x ^ 3 = u) :
    (cubeRoots (p := p) u).card = 0 := by
  rw [Finset.card_eq_zero]
  ext x
  constructor
  · intro hx
    simp only [cubeRoots, Finset.mem_filter, Finset.mem_univ, true_and] at hx
    exact absurd ⟨x, hx⟩ h
  · intro hx
    simp at hx

theorem affineFiber_eq_product (b u : ZMod p) :
    affineFiber b u = (cubeRoots (p := p) u) ×ˢ (sqRoots (p := p) (u + b)) := by
  ext q
  obtain ⟨x, y⟩ := q
  simp only [affineFiber, cubeRoots, sqRoots, Finset.mem_filter, Finset.mem_univ, true_and,
    Finset.mem_product]
  constructor
  · rintro ⟨hx, hy⟩
    exact ⟨hx, by simpa [hx] using hy⟩
  · rintro ⟨hx, hy⟩
    exact ⟨hx, by simpa [hx] using hy⟩

theorem cubeRoots_card_eq (h3 : (3 : ZMod p) ≠ 0) (hβ : β ^ 2 + β + 1 = 0)
    (u : ZMod p) :
    (cubeRoots (p := p) u).card =
      if u = 0 then 1 else if ∃ x : ZMod p, x ^ 3 = u then 3 else 0 := by
  by_cases hu : u = 0
  · subst hu
    simp [cubeRoots_zero]
  · by_cases hc : ∃ x : ZMod p, x ^ 3 = u
    · rcases hc with ⟨x, hx⟩
      have hc' : ∃ x : ZMod p, x ^ 3 = u := ⟨x, hx⟩
      rw [cubeRoots_card_of_cube h3 hβ hu hx]
      simp [hu, hc']
    · rw [cubeRoots_card_zero_of_no_cube hβ hc]
      simp [hu, hc]

/-- Exact affine-fiber cardinality: (1+chi(u+b)) times #cube roots of u. -/
theorem affineFiber_card_formula (hp : 3 < p) (hβ : β ^ 2 + β + 1 = 0)
    (_hb : b ≠ 0) (u : ZMod p) :
    ((affineFiber b u).card : ℤ) =
      (1 + chi (u + b)) * (cubeRoots (p := p) u).card := by
  rw [affineFiber_eq_product, Finset.card_product]
  push_cast
  rw [sqRoots_card_eq hp (u + b)]
  ring

theorem cube_eq_one_of_p_mod_two (hp2 : p % 3 = 2) {z : ZMod p} (hz : z ^ 3 = 1) :
    z = 1 := by
  by_cases hz0 : z = 0
  · subst hz0
    norm_num at hz
  · have hfer : z ^ (p - 1) = 1 := ZMod.pow_card_sub_one_eq_one hz0
    have hdec : p - 1 = 3 * ((p - 1) / 3) + 1 := by omega
    rw [hdec, pow_add, pow_mul, hz] at hfer
    simpa using hfer

theorem cube_map_bijective_of_p_mod_two (hp : 3 < p) (hp2 : p % 3 = 2) :
    Function.Bijective (fun x : ZMod p => x ^ 3) := by
  have hinj : Function.Injective (fun x : ZMod p => x ^ 3) := by
    intro x y hxy
    change x ^ 3 = y ^ 3 at hxy
    by_cases hx : x = 0
    · subst hx
      have hy0 : y ^ 3 = 0 := by simpa using hxy.symm
      have : y = 0 := cube_eq_zero hy0
      exact this.symm
    · have hy0 : y ≠ 0 := by
        intro hy
        subst hy
        have : x ^ 3 = 0 := by simpa using hxy
        exact hx (cube_eq_zero this)
      have hz3 : (y / x) ^ 3 = 1 := by
        rw [div_pow, hxy, div_self (pow_ne_zero 3 hy0)]
      have hz1 : y / x = 1 := cube_eq_one_of_p_mod_two hp2 hz3
      calc x = (y / x) * x := by rw [hz1]; ring
        _ = y := div_mul_cancel₀ y hx
  exact ⟨hinj, Finite.injective_iff_surjective.mp hinj⟩

/-- Fully explicit cardinality version with the 1/3/0 cube-root count. -/
theorem affineFiber_card_cases (hp : 3 < p) (h3 : (3 : ZMod p) ≠ 0)
    (hβ : β ^ 2 + β + 1 = 0) (hb : b ≠ 0) (u : ZMod p) :
    ((affineFiber b u).card : ℤ) =
      (1 + chi (u + b)) *
        (if u = 0 then (1 : ℤ) else if ∃ x : ZMod p, x ^ 3 = u then 3 else 0) := by
  rw [affineFiber_card_formula hp hβ hb u, cubeRoots_card_eq h3 hβ u]
  split_ifs <;> norm_num

end

instance : Fact (Nat.Prime 7) := ⟨by decide⟩
instance : Fact (Nat.Prime 13) := ⟨by decide⟩
instance : Fact (Nat.Prime 5) := ⟨by decide⟩

/-- p=7, b=1, beta=2: the four u classes (u=0, nonzero cube, non-cube) and
the exact affine fiber counts 2,6,3,0. -/
example : (cubeRoots (p := 7) 0).card = 1 ∧ (cubeRoots (p := 7) 1).card = 3 ∧
    (cubeRoots (p := 7) 6).card = 3 ∧ (cubeRoots (p := 7) 2).card = 0 ∧
    (affineFiber (p := 7) 1 0).card = 2 ∧ (affineFiber (p := 7) 1 1).card = 6 ∧
    (affineFiber (p := 7) 1 6).card = 3 ∧ (affineFiber (p := 7) 1 2).card = 0 := by
  decide

/-- p=13, b=1, beta=3: witness all chi values: u=1 has cube roots but
chi(2)=-1 gives 0 affine points; u=8 is a cube and a square shift gives 6;
u=12 has y=0 giving 3; u=0 gives 2. -/
example : (cubeRoots (p := 13) 1).card = 3 ∧ (affineFiber (p := 13) 1 1).card = 0 ∧
    (affineFiber (p := 13) 1 8).card = 6 ∧ (affineFiber (p := 13) 1 12).card = 3 ∧
    (affineFiber (p := 13) 1 0).card = 2 := by
  decide

/-- p=5 (=2 mod 3): the cube map is bijective, so every u has exactly one
cube root (the contrast with p=1 mod3). -/
example : Function.Bijective (fun x : ZMod 5 => x ^ 3) := by
  apply cube_map_bijective_of_p_mod_two (p := 5)
  · decide
  · decide

end T1555

/-! T-1561: point-count identities from the T-1555 u=x^3 fiber formula.
The affine point set is partitioned by u=x^3; T-1555's
`affineFiber_card_formula` gives the u-fiber sum, and a finite fiberwise
sum identity gives the x-character sum. No CM/trace theorem and no
asymptotic claim are used. -/

namespace T1555
section PointCount
variable {p : ℕ} [Fact p.Prime] {b β : ZMod p}

/-- All affine points of y^2=x^3+b. -/
def affinePoints (b : ZMod p) : Finset (ZMod p × ZMod p) :=
  Finset.univ.filter (fun q => q.2 ^ 2 = q.1 ^ 3 + b)

/-- Partition the affine points by the value u=x^3. -/
theorem affinePoints_card_eq_sum (b : ZMod p) :
    (affinePoints (p := p) b).card = ∑ u : ZMod p, (affineFiber b u).card := by
  have hpart : affinePoints (p := p) b =
      Finset.univ.biUnion (fun u : ZMod p => affineFiber b u) := by
    ext q
    constructor
    · intro hq
      simp only [affinePoints, Finset.mem_filter, Finset.mem_univ, true_and] at hq
      exact Finset.mem_biUnion.mpr
        ⟨q.1 ^ 3, Finset.mem_univ _, by simp [affineFiber, hq]⟩
    · intro hq
      rcases Finset.mem_biUnion.mp hq with ⟨u, _, hu⟩
      simp only [affineFiber, Finset.mem_filter, Finset.mem_univ, true_and] at hu
      simp only [affinePoints, Finset.mem_filter, Finset.mem_univ, true_and]
      exact hu.2
  rw [hpart, Finset.card_biUnion]
  · intro u _ v _ huv
    change Disjoint (affineFiber b u) (affineFiber b v)
    rw [Finset.disjoint_left]
    intro q hqu hqv
    simp only [affineFiber, Finset.mem_filter, Finset.mem_univ, true_and] at hqu hqv
    exact huv (hqu.1.symm.trans hqv.1)


/-- Switching the weighted sum from u to its cube roots. -/
theorem sum_cubeRoots_chi (b : ZMod p) :
    (∑ u : ZMod p, (1 + chi (u + b)) * (cubeRoots (p := p) u).card)
      = ∑ x : ZMod p, (1 + chi (x ^ 3 + b)) := by
  have h := Finset.sum_fiberwise (s := (Finset.univ : Finset (ZMod p)))
    (g := fun x : ZMod p => x ^ 3)
    (f := fun x : ZMod p => (1 + chi (x ^ 3 + b) : ℤ))
  rw [← h]
  apply Finset.sum_congr rfl
  intro u hu
  have hconst : Finset.sum (cubeRoots (p := p) u) (fun x => (1 + chi (x ^ 3 + b) : ℤ))
      = (1 + chi (u + b)) * (cubeRoots (p := p) u).card := by
    have hconst2 : Finset.sum (cubeRoots (p := p) u) (fun x => (1 + chi (x ^ 3 + b) : ℤ))
        = Finset.sum (cubeRoots (p := p) u) (fun x => (1 + chi (u + b) : ℤ)) := by
      apply Finset.sum_congr rfl
      intro x hx
      simp only [cubeRoots, Finset.mem_filter, Finset.mem_univ, true_and] at hx
      rw [hx]
    rw [hconst2, Finset.sum_const]
    simp [nsmul_eq_mul, mul_comm]
  simpa only [cubeRoots] using hconst.symm


/-- First point-count identity: the affine points plus the point at infinity,
written via the u=x^3 fiber counts. -/
theorem pointCount_fiber_sum (hp : 3 < p) (hβ : β ^ 2 + β + 1 = 0) (hb : b ≠ 0) :
    ((affinePoints (p := p) b).card : ℤ) + 1 =
      1 + ∑ u : ZMod p,
        (1 + chi (u + b)) * (cubeRoots (p := p) u).card := by
  rw [affinePoints_card_eq_sum]
  push_cast
  have hs : (∑ u : ZMod p, ((affineFiber b u).card : ℤ)) =
      ∑ u : ZMod p, (1 + chi (u + b)) * (cubeRoots (p := p) u).card := by
    apply Finset.sum_congr rfl
    intro u hu
    exact affineFiber_card_formula hp hβ hb u
  rw [hs]
  ring

/-- Second point-count identity: replace the u-fiber sum by a sum over x,
giving #E(F_p) = 1 + Σ_x (1 + chi (x^3+b)). -/
theorem pointCount_character_sum (hp : 3 < p) (hβ : β ^ 2 + β + 1 = 0)
    (hb : b ≠ 0) :
    ((affinePoints (p := p) b).card : ℤ) + 1 =
      1 + ∑ x : ZMod p, (1 + chi (x ^ 3 + b)) := by
  rw [pointCount_fiber_sum hp hβ hb, sum_cubeRoots_chi]


-- Small p=7 check: y^2=x^3+1 has 12 projective points (11 affine plus O).
example : ((affinePoints (p := 7) 1).card : ℤ) + 1 = 12 := by decide

example : (1 + ∑ u : ZMod 7,
    (1 + chi (u + 1)) * (cubeRoots (p := 7) u).card) = 12 := by
  rw [← pointCount_fiber_sum (p := 7) (b := 1) (β := 2) (by decide) (by decide) (by decide)]
  decide

example : (1 + ∑ x : ZMod 7, (1 + chi (x ^ 3 + 1))) = 12 := by
  rw [← pointCount_character_sum (p := 7) (b := 1) (β := 2) (by decide) (by decide) (by decide)]
  decide

end PointCount
end T1555
