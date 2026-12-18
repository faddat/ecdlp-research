import Mathlib

/-! T-1541 module docstring: G6 orbit sizes and u=x^3 fibers on nonsingular j=0 curves.

Assumptions: `p : Nat` is prime (`[Fact p.Prime]`) and `3 < p` where characteristic
non-2/non-3 is used; `b : ZMod p` is nonzero; `beta : ZMod p` satisfies
`beta^2 + beta + 1 = 0` (a primitive cube root of unity, so `p = 1 mod 3`).
The affine point type `Aff p b` has x,y satisfying `y^2 = x^3 + b`.
`phi(x,y) = (beta*x,y)` is defined on Aff p b and proved to be a bijection with
`phi^3 = id` (`phiEquiv`, `phi_apply_three`); `neg` is the affine negation.
The G6 orbit is the six-element image `orbit beta (beta^3) P` of {±phi^i P: i=0,1,2}.
Proved: `orbit_card_six` (x != 0 and y != 0), `orbit_card_three` (y = 0, b != 0),
`orbit_card_two` (x = 0, b != 0), `u_phi`/`u_neg`, and
`u_eq_iff_mem_orbit`: two affine points have equal `u=x^3` iff they lie in the
same G6 orbit. `uProj_eq_none_iff` records the point at infinity as its own
separate fiber. The p=7, b=1, beta=2 examples (orbit sizes 6,3,2 and u values)
are kernel checked. No elliptic-curve group-law arithmetic and no asymptotic
claim are formalized. -/


namespace T1541

section
variable {p : ℕ} [Fact p.Prime] {b β : ZMod p}

/-- Affine points of y^2 = x^3 + b over ZMod p. -/
structure Aff (p : ℕ) (b : ZMod p) where
  x : ZMod p
  y : ZMod p
  on_curve : y ^ 2 = x ^ 3 + b

@[ext] theorem Aff.ext {P Q : Aff p b} (hx : P.x = Q.x) (hy : P.y = Q.y) : P = Q := by
  cases P
  cases Q
  simp_all

/-- x^3, the quotient coordinate. -/
def u (P : Aff p b) : ZMod p := P.x ^ 3

/-- The order-three automorphism phi(x,y)=(beta*x,y). -/
def phi (β : ZMod p) (hβ3 : β ^ 3 = 1) (P : Aff p b) : Aff p b where
  x := β * P.x
  y := P.y
  on_curve := by
    rw [P.on_curve, mul_pow, hβ3, one_mul]

/-- Negation on affine points. -/
def neg (P : Aff p b) : Aff p b where
  x := P.x
  y := -P.y
  on_curve := by
    simpa using P.on_curve

theorem u_phi (hβ3 : β ^ 3 = 1) (P : Aff p b) :
    u (phi β hβ3 P) = u P := by
  simp [u, phi, mul_pow, hβ3]

theorem u_neg (P : Aff p b) : u (neg P) = u P := by
  simp [u, neg]

theorem phi_apply_three (hβ3 : β ^ 3 = 1) (P : Aff p b) :
    phi β hβ3 (phi β hβ3 (phi β hβ3 P)) = P := by
  apply Aff.ext
  · simp only [phi]
    calc β * (β * (β * P.x)) = (β ^ 3) * P.x := by ring
      _ = P.x := by rw [hβ3, one_mul]
  · simp [phi]

/-- phi is a bijection, with inverse phi squared. -/
def phiEquiv (hβ3 : β ^ 3 = 1) : Aff p b ≃ Aff p b where
  toFun := phi β hβ3
  invFun := fun P => phi β hβ3 (phi β hβ3 P)
  left_inv := by intro P; exact phi_apply_three hβ3 P
  right_inv := by intro P; exact phi_apply_three hβ3 P

theorem neg_neg (P : Aff p b) : neg (neg P) = P := by
  apply Aff.ext <;> simp [neg]

theorem neg_comm_phi (hβ3 : β ^ 3 = 1) (P : Aff p b) :
    neg (phi β hβ3 P) = phi β hβ3 (neg P) := by
  apply Aff.ext <;> simp [neg, phi]

/-- The G6 orbit {±phi^i P : i=0,1,2}. -/
noncomputable def orbit (β : ZMod p) (hβ3 : β ^ 3 = 1) (P : Aff p b) :
    Finset (Aff p b) := by
  classical
  exact {P, phi β hβ3 P, phi β hβ3 (phi β hβ3 P),
         neg P, neg (phi β hβ3 P), neg (phi β hβ3 (phi β hβ3 P))}

theorem self_mem_orbit (hβ3 : β ^ 3 = 1) (P : Aff p b) : P ∈ orbit β hβ3 P := by
  simp [orbit]

theorem phi_mem_orbit (hβ3 : β ^ 3 = 1) (P : Aff p b) : phi β hβ3 P ∈ orbit β hβ3 P := by
  simp [orbit]

theorem neg_mem_orbit (hβ3 : β ^ 3 = 1) (P : Aff p b) : neg P ∈ orbit β hβ3 P := by
  simp [orbit]

theorem three_ne_zero (hp : 3 < p) : (3 : ZMod p) ≠ 0 := by
  intro h
  change ((3 : ℕ) : ZMod p) = 0 at h
  rw [ZMod.natCast_eq_zero_iff] at h
  exact Nat.not_dvd_of_pos_of_lt (by decide) hp h

theorem two_ne_zero (hp : 3 < p) : (2 : ZMod p) ≠ 0 := by
  intro h
  change ((2 : ℕ) : ZMod p) = 0 at h
  rw [ZMod.natCast_eq_zero_iff] at h
  exact Nat.not_dvd_of_pos_of_lt (by decide) (by omega : 2 < p) h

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

/-- All cube roots of unity in the field are 1, beta or beta^2. -/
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

theorem phi2_mem_orbit (hβ3 : β ^ 3 = 1) (P : Aff p b) :
    phi β hβ3 (phi β hβ3 P) ∈ orbit β hβ3 P := by
  simp [orbit]

theorem neg_phi_mem_orbit (hβ3 : β ^ 3 = 1) (P : Aff p b) :
    neg (phi β hβ3 P) ∈ orbit β hβ3 P := by
  simp [orbit]

theorem neg_phi2_mem_orbit (hβ3 : β ^ 3 = 1) (P : Aff p b) :
    neg (phi β hβ3 (phi β hβ3 P)) ∈ orbit β hβ3 P := by
  simp [orbit]

theorem eq_or_neg_of_x_eq (P Q : Aff p b) (hx : Q.x = P.x) :
    Q = P ∨ Q = neg P := by
  have hy2 : Q.y ^ 2 = P.y ^ 2 := by
    rw [Q.on_curve, P.on_curve, hx]
  have hprod : (Q.y - P.y) * (Q.y + P.y) = 0 := by
    calc (Q.y - P.y) * (Q.y + P.y) = Q.y ^ 2 - P.y ^ 2 := by ring
      _ = 0 := by rw [hy2, sub_self]
  rcases mul_eq_zero.mp hprod with h | h
  · left
    apply Aff.ext
    · exact hx
    · exact sub_eq_zero.mp h
  · right
    apply Aff.ext
    · exact hx
    · change Q.y = -P.y
      linear_combination h

theorem cube_eq_zero {x : ZMod p} (h : x ^ 3 = 0) : x = 0 := by
  have h' : x * x * x = 0 := by simpa [pow_succ, pow_two, mul_assoc] using h
  rcases mul_eq_zero.mp h' with hxx | hx
  · rcases mul_eq_zero.mp hxx with hx | hx
    · exact hx
    · exact hx
  · exact hx

theorem mem_orbit_of_u_eq (hβ : β ^ 2 + β + 1 = 0) (P Q : Aff p b)
    (h : u Q = u P) : Q ∈ orbit β (beta_cube hβ) P := by
  have hβ3 := beta_cube hβ
  change Q.x ^ 3 = P.x ^ 3 at h
  by_cases hxP : P.x = 0
  · have hxQ : Q.x = 0 := by
      have : Q.x ^ 3 = 0 := by simpa [hxP] using h
      exact cube_eq_zero this
    rcases eq_or_neg_of_x_eq P Q (by rw [hxQ, hxP]) with hQ | hQ
    · rw [hQ]; exact self_mem_orbit hβ3 P
    · rw [hQ]; exact neg_mem_orbit hβ3 P
  · have hxQ : Q.x ≠ 0 := by
      intro h0
      apply hxP
      have : P.x ^ 3 = 0 := by simpa [h0] using h.symm
      exact cube_eq_zero this
    let z := Q.x / P.x
    have hz3 : z ^ 3 = 1 := by
      dsimp [z]
      rw [div_pow]
      rw [h, div_self (pow_ne_zero 3 hxP)]
    rcases cube_roots hβ hz3 with hz1 | hzb | hzb2
    · have hx1 : Q.x = P.x := by
        calc Q.x = z * P.x := by
              dsimp [z]
              exact (div_mul_cancel₀ Q.x hxP).symm
          _ = 1 * P.x := by rw [hz1]
          _ = P.x := by ring
      rcases eq_or_neg_of_x_eq P Q hx1 with hQ | hQ
      · rw [hQ]; exact self_mem_orbit hβ3 P
      · rw [hQ]; exact neg_mem_orbit hβ3 P
    · have hx1 : Q.x = (phi β hβ3 P).x := by
        calc Q.x = z * P.x := by
              dsimp [z]
              exact (div_mul_cancel₀ Q.x hxP).symm
          _ = β * P.x := by rw [hzb]
          _ = (phi β hβ3 P).x := by simp [phi]
      rcases eq_or_neg_of_x_eq (phi β hβ3 P) Q hx1 with hQ | hQ
      · rw [hQ]; exact phi_mem_orbit hβ3 P
      · rw [hQ]; exact neg_phi_mem_orbit hβ3 P
    · have hx1 : Q.x = (phi β hβ3 (phi β hβ3 P)).x := by
        calc Q.x = z * P.x := by
              dsimp [z]
              exact (div_mul_cancel₀ Q.x hxP).symm
          _ = β ^ 2 * P.x := by rw [hzb2]
          _ = (phi β hβ3 (phi β hβ3 P)).x := by simp [phi, pow_two]; ring
      rcases eq_or_neg_of_x_eq (phi β hβ3 (phi β hβ3 P)) Q hx1 with hQ | hQ
      · rw [hQ]; exact phi2_mem_orbit hβ3 P
      · rw [hQ]; exact neg_phi2_mem_orbit hβ3 P

theorem u_eq_iff_mem_orbit (hβ : β ^ 2 + β + 1 = 0) (P Q : Aff p b) :
    Q ∈ orbit β (beta_cube hβ) P ↔ u Q = u P := by
  constructor
  · intro hQ
    simp only [orbit, Finset.mem_insert, Finset.mem_singleton] at hQ
    rcases hQ with rfl | rfl | rfl | rfl | rfl | rfl
    · rfl
    · exact u_phi (beta_cube hβ) P
    · rw [show phi β (beta_cube hβ) (phi β (beta_cube hβ) P)
          = phi β (beta_cube hβ) (phi β (beta_cube hβ) P) from rfl]
      rw [u_phi, u_phi]
    · exact u_neg P
    · rw [u_neg, u_phi]
    · rw [u_neg, u_phi, u_phi]
  · exact mem_orbit_of_u_eq hβ P Q

/-- The rotation index i in {0,1,2}. -/
def rot (β : ZMod p) (hβ3 : β ^ 3 = 1) (P : Aff p b) : Fin 3 → Aff p b
  | ⟨0, _⟩ => P
  | ⟨1, _⟩ => phi β hβ3 P
  | ⟨2, _⟩ => phi β hβ3 (phi β hβ3 P)

/-- Include the sign bit, giving all six G6 images. -/
def act (β : ZMod p) (hβ3 : β ^ 3 = 1) (P : Aff p b) : Fin 3 × Bool → Aff p b
  | (i, false) => rot β hβ3 P i
  | (i, true) => neg (rot β hβ3 P i)

noncomputable def orbitImage (β : ZMod p) (hβ3 : β ^ 3 = 1) (P : Aff p b) :
    Finset (Aff p b) := by
  classical
  exact (Finset.univ : Finset (Fin 3 × Bool)).image (act β hβ3 P)

theorem rot_x (hβ3 : β ^ 3 = 1) (P : Aff p b) (i : Fin 3) :
    (rot β hβ3 P i).x = β ^ i.val * P.x := by
  fin_cases i <;> simp [rot, phi, pow_two] <;> ring

theorem rot_y (hβ3 : β ^ 3 = 1) (P : Aff p b) (i : Fin 3) :
    (rot β hβ3 P i).y = P.y := by
  fin_cases i <;> simp [rot, phi]

theorem orbit_eq_image_act (hβ3 : β ^ 3 = 1) (P : Aff p b) :
    orbit β hβ3 P = orbitImage β hβ3 P := by
  classical
  unfold orbitImage
  ext Q
  constructor
  · intro hQ
    simp only [orbit, Finset.mem_insert, Finset.mem_singleton] at hQ
    rcases hQ with hQ | hQ | hQ | hQ | hQ | hQ
    · subst hQ; exact Finset.mem_image.mpr ⟨((0 : Fin 3), false), by simp, by simp [act, rot]⟩
    · subst hQ; exact Finset.mem_image.mpr ⟨((1 : Fin 3), false), by simp, by simp [act, rot]⟩
    · subst hQ; exact Finset.mem_image.mpr ⟨((2 : Fin 3), false), by simp, by simp [act, rot]⟩
    · subst hQ; exact Finset.mem_image.mpr ⟨((0 : Fin 3), true), by simp, by simp [act, rot]⟩
    · subst hQ; exact Finset.mem_image.mpr ⟨((1 : Fin 3), true), by simp, by simp [act, rot]⟩
    · subst hQ; exact Finset.mem_image.mpr ⟨((2 : Fin 3), true), by simp, by simp [act, rot]⟩
  · intro hQ
    rcases Finset.mem_image.mp hQ with ⟨ij, _, rfl⟩
    rcases ij with ⟨i, b⟩
    fin_cases i <;> cases b <;> simp [act, rot, orbit]

theorem rot_index_eq (h3 : (3 : ZMod p) ≠ 0) (hβ : β ^ 2 + β + 1 = 0)
    (hx : P.x ≠ 0) {i j : Fin 3}
    (h : (rot β (beta_cube hβ) P i).x = (rot β (beta_cube hβ) P j).x) : i = j := by
  rw [rot_x, rot_x] at h
  have hpow : β ^ i.val = β ^ j.val := mul_right_cancel₀ hx h
  fin_cases i <;> fin_cases j <;> simp only [pow_zero, pow_one, pow_two] at hpow
  · rfl
  · exact absurd hpow.symm (beta_ne_one h3 hβ)
  · exact absurd (by simpa [pow_two] using hpow.symm) (beta_sq_ne_one h3 hβ)
  · exact absurd hpow (beta_ne_one h3 hβ)
  · rfl
  · exact absurd (by simpa [pow_two] using hpow.symm) (beta_sq_ne_beta h3 hβ)
  · exact absurd (by simpa [pow_two] using hpow) (beta_sq_ne_one h3 hβ)
  · exact absurd (by simpa [pow_two] using hpow) (beta_sq_ne_beta h3 hβ)
  · rfl

theorem rot_injective (h3 : (3 : ZMod p) ≠ 0) (hβ : β ^ 2 + β + 1 = 0)
    (hx : P.x ≠ 0) : Function.Injective (rot β (beta_cube hβ) P) := by
  intro i j h
  exact rot_index_eq h3 hβ hx (by rw [h])

theorem act_injective (hp : 3 < p) (hβ : β ^ 2 + β + 1 = 0)
    (hx : P.x ≠ 0) (hy : P.y ≠ 0) :
    Function.Injective (act β (beta_cube hβ) P) := by
  intro a c h
  rcases a with ⟨i, bi⟩
  rcases c with ⟨j, bj⟩
  cases bi <;> cases bj <;> simp [act] at h
  · have hij := rot_injective (three_ne_zero hp) hβ hx h
    subst hij; rfl
  · have hxeq : (rot β (beta_cube hβ) P i).x = (rot β (beta_cube hβ) P j).x := by
      simpa [neg] using congrArg Aff.x h
    have hij := rot_index_eq (three_ne_zero hp) hβ hx hxeq
    subst hij
    have hyeq : P.y = -P.y := by
      have := congrArg Aff.y h
      simp only [neg] at this
      simpa [rot_y] using this
    have h2 : (2 : ZMod p) * P.y = 0 := by linear_combination hyeq
    exfalso
    exact hy ((mul_eq_zero.mp h2).resolve_left (two_ne_zero hp))
  · have hxeq : (rot β (beta_cube hβ) P i).x = (rot β (beta_cube hβ) P j).x := by
      simpa [neg] using congrArg Aff.x h
    have hij := rot_index_eq (three_ne_zero hp) hβ hx hxeq
    subst hij
    have hyneg : -P.y = P.y := by
      have := congrArg Aff.y h
      simp only [neg] at this
      simpa [rot_y] using this
    have h2 : (2 : ZMod p) * P.y = 0 := by linear_combination -hyneg
    exfalso
    exact hy ((mul_eq_zero.mp h2).resolve_left (two_ne_zero hp))
  · have h' : rot β (beta_cube hβ) P i = rot β (beta_cube hβ) P j := by
      have := congrArg neg h
      simpa [neg_neg] using this
    have hij := rot_injective (three_ne_zero hp) hβ hx h'
    subst hij; rfl

theorem orbit_card_six (hp : 3 < p) (hβ : β ^ 2 + β + 1 = 0)
    (hx : P.x ≠ 0) (hy : P.y ≠ 0) :
    (orbit β (beta_cube hβ) P).card = 6 := by
  classical
  rw [orbit_eq_image_act]
  unfold orbitImage
  rw [Finset.card_image_of_injective _ (act_injective hp hβ hx hy)]
  simp

noncomputable def rotImage (β : ZMod p) (hβ3 : β ^ 3 = 1) (P : Aff p b) :
    Finset (Aff p b) := by
  classical
  exact (Finset.univ : Finset (Fin 3)).image (rot β hβ3 P)

theorem orbit_eq_rotImage_of_y_zero (hβ3 : β ^ 3 = 1) (P : Aff p b)
    (hy : P.y = 0) : orbit β hβ3 P = rotImage β hβ3 P := by
  classical
  have hP : neg P = P := by
    apply Aff.ext <;> simp [neg, hy]
  have hφ : neg (phi β hβ3 P) = phi β hβ3 P := by
    rw [neg_comm_phi, hP]
  have hφ2 : neg (phi β hβ3 (phi β hβ3 P)) = phi β hβ3 (phi β hβ3 P) := by
    rw [neg_comm_phi, hφ]
  have hset : orbit β hβ3 P = {P, phi β hβ3 P, phi β hβ3 (phi β hβ3 P)} := by
    simp [orbit, hP, hφ, hφ2]
  rw [hset]
  unfold rotImage
  ext Q
  simp [rot]
  constructor
  · rintro (hQ | hQ | hQ)
    · exact ⟨0, by simpa using hQ.symm⟩
    · exact ⟨1, by simpa using hQ.symm⟩
    · exact ⟨2, by simpa using hQ.symm⟩
  · rintro ⟨a, ha⟩
    fin_cases a
    · exact Or.inl (by simpa using ha.symm)
    · exact Or.inr (Or.inl (by simpa using ha.symm))
    · exact Or.inr (Or.inr (by simpa using ha.symm))

theorem orbit_card_three (hp : 3 < p) (hβ : β ^ 2 + β + 1 = 0)
    (hb : b ≠ 0) (P : Aff p b) (hy : P.y = 0) :
    (orbit β (beta_cube hβ) P).card = 3 := by
  classical
  have hx : P.x ≠ 0 := by
    intro hx0
    have hc := P.on_curve
    rw [hy, hx0] at hc
    norm_num at hc
    exact hb hc.symm
  rw [orbit_eq_rotImage_of_y_zero (beta_cube hβ) P hy]
  unfold rotImage
  rw [Finset.card_image_of_injective _ (rot_injective (three_ne_zero hp) hβ hx)]
  simp

theorem neg_ne_self_of_y_ne (hp : 3 < p) (P : Aff p b) (hy : P.y ≠ 0) :
    P ≠ neg P := by
  intro h
  have hyeq : P.y = -P.y := by simpa [neg] using congrArg Aff.y h
  have h2 : (2 : ZMod p) * P.y = 0 := by linear_combination hyeq
  exact hy ((mul_eq_zero.mp h2).resolve_left (two_ne_zero hp))

noncomputable def pairOrbit (P : Aff p b) : Finset (Aff p b) := by
  classical
  exact {P, neg P}

theorem orbit_eq_pair_of_x_zero (hβ3 : β ^ 3 = 1) (P : Aff p b) (hx : P.x = 0) :
    orbit β hβ3 P = pairOrbit P := by
  classical
  have hphi : phi β hβ3 P = P := by
    apply Aff.ext <;> simp [phi, hx]
  unfold pairOrbit
  simp [orbit, hphi]

theorem orbit_card_two (hp : 3 < p) (hβ : β ^ 2 + β + 1 = 0)
    (hb : b ≠ 0) (P : Aff p b) (hx : P.x = 0) :
    (orbit β (beta_cube hβ) P).card = 2 := by
  classical
  have hy : P.y ≠ 0 := by
    intro hy0
    have hc := P.on_curve
    rw [hx, hy0] at hc
    norm_num at hc
    exact hb hc.symm
  rw [orbit_eq_pair_of_x_zero (beta_cube hβ) P hx]
  unfold pairOrbit
  have hne : P ≠ neg P := neg_ne_self_of_y_ne hp P hy
  rw [Finset.card_pair hne]

theorem orbit_card_of_x_mul_y_ne_zero (hp : 3 < p) (hβ : β ^ 2 + β + 1 = 0)
    (P : Aff p b) (hxy : P.x * P.y ≠ 0) :
    (orbit β (beta_cube hβ) P).card = 6 := by
  have hx : P.x ≠ 0 := by intro h0; apply hxy; rw [h0]; simp
  have hy : P.y ≠ 0 := by intro h0; apply hxy; rw [h0]; simp
  exact orbit_card_six hp hβ hx hy

end

/-- Projective points: affine points plus O separately. -/
abbrev ProjectivePoint (p : ℕ) (b : ZMod p) := Option (Aff p b)

def O (p : ℕ) (b : ZMod p) : ProjectivePoint p b := none

def uProj (p : ℕ) [Fact p.Prime] (b : ZMod p) : ProjectivePoint p b → Option (ZMod p)
  | none => none
  | some P => some (u P)

theorem uProj_eq_none_iff [Fact p.Prime] (Q : ProjectivePoint p b) :
    uProj p b Q = none ↔ Q = O p b := by
  cases Q <;> simp [uProj, O]

instance : Fact (Nat.Prime 7) := ⟨by decide⟩

/-- p=7, b=1, beta=2: P=(1,3) has x,y nonzero and its G6 orbit has size 6. -/
example : (orbit (2 : ZMod 7) (by decide : (2 : ZMod 7) ^ 3 = 1)
    (⟨(1 : ZMod 7), 3, by decide⟩ : Aff 7 1)).card = 6 := by
  apply orbit_card_six (by decide : 3 < 7) (by decide : (2 : ZMod 7) ^ 2 + 2 + 1 = 0)
  · decide
  · decide

/-- p=7, b=1, beta=2: P=(3,0) has y=0 and its G6 orbit has size 3. -/
example : (orbit (2 : ZMod 7) (by decide : (2 : ZMod 7) ^ 3 = 1)
    (⟨(3 : ZMod 7), 0, by decide⟩ : Aff 7 1)).card = 3 := by
  apply orbit_card_three (by decide : 3 < 7) (by decide : (2 : ZMod 7) ^ 2 + 2 + 1 = 0)
    (by decide : (1 : ZMod 7) ≠ 0) (⟨(3 : ZMod 7), 0, by decide⟩ : Aff 7 1)
  decide

/-- p=7, b=1, beta=2: P=(0,1) has x=0 and its G6 orbit has size 2. -/
example : (orbit (2 : ZMod 7) (by decide : (2 : ZMod 7) ^ 3 = 1)
    (⟨(0 : ZMod 7), 1, by decide⟩ : Aff 7 1)).card = 2 := by
  apply orbit_card_two (by decide : 3 < 7) (by decide : (2 : ZMod 7) ^ 2 + 2 + 1 = 0)
    (by decide : (1 : ZMod 7) ≠ 0) (⟨(0 : ZMod 7), 1, by decide⟩ : Aff 7 1)
  decide

/-- p=7, b=1, beta=2: the three definitions agree: u=x^3 fiber of a point is its orbit. -/
example : (u (⟨(1 : ZMod 7), 3, by decide⟩ : Aff 7 1) = 1) ∧
    (u (⟨(3 : ZMod 7), 0, by decide⟩ : Aff 7 1) = 6) ∧
    (u (⟨(0 : ZMod 7), 1, by decide⟩ : Aff 7 1) = 0) := by decide

end T1541
