import Mathlib

/-! T-1576 extension of T-1568's orbit-partition identity.

Assumptions: `p` is prime, `3 < p`, `b ≠ 0`, and `β ^ 2 + β + 1 = 0` in
`ZMod p` (equivalently a primitive cube root; for prime `p > 3` this forces
`p ≡ 1 mod 3`).  Let `r = #Aff p b + 1` be the order of the affine curve plus
the point at infinity.  From T-1568's partition identity
`r = 1 + 6A + 3B + 2C`, with `A,B,C` the numbers of G6 orbits of sizes 6,3,2:

* `C ≤ 1` and `B ≤ 1` (the only possible size-2 fiber is `u=0`; the only
  possible size-3 fiber is `u=-b`);
* if `r` is odd and `¬ 3 ∣ r`, then `B = C = 0`, so `r = 1 + 6A` and
  `r ≡ 1 mod 6`.  For prime `r > 3` these hypotheses follow from
  `B_C_eq_zero_of_prime_order`;
* under prime order `r > 3`, `b` is a quadratic nonresidue (`¬ ∃ y, y^2 = b`);
* finite example `p=7,b=3,β=2` has `r=13`, `A=2`, `B=C=0`.

The separately formalized `B_C_eq_zero_of_odd_not_three_dvd` uses the
mathematically necessary hypothesis `¬ 3 ∣ r` (odd and `r ≠ 3` alone is not
enough: r=9 admits A=1,B=0,C=1).  Constant-factor structural statement; no
asymptotic claim. -/

/-! T-1568 module docstring: G6 orbit partition and point count.
This file includes T-1541's definitions and orbit-size theorems verbatim, then
proves (with `p` prime, `3<p`, `b != 0`, `beta^2+beta+1=0`):
`uFiber b u0` is the u=x^3 fiber and equals the G6 orbit of any member;
`uFiber_card_cases` says every such fiber has cardinal 0,2,3,6; definitions
`A`, `B`, `C` count the fibers of sizes 6,3,2.  The fibers are disjoint and
cover all affine points, giving `affine_card_orbit_count`:
|Aff|=6A+3B+2C.  Including the point at infinity,
`pointCount_orbit_count`: |E(F_p)|=1+6A+3B+2C, and
`pointCount_congruence` gives the mod-6 congruence.
`yZeroPoints_card_eq_three_B`, `B_eq_yZero_div_three`,
`xZeroPoints_card_eq_two_C`, `C_eq_xZero_div_two` prove
B=#(y=0)/3 and C=#(x=0)/2.  Kernel-checked p=7 examples verify A=B=C=1,
#y0=3, #x0=2 and |E(F_7)|=12.  No asymptotic claim. -/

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

namespace T1541

section OrbitCount
variable {p : ℕ} [Fact p.Prime] {b β : ZMod p}

def affineEquivSubtype : Aff p b ≃ {q : ZMod p × ZMod p // q.2 ^ 2 = q.1 ^ 3 + b} where
  toFun P := ⟨(P.x, P.y), P.on_curve⟩
  invFun q := ⟨q.1.1, q.1.2, q.2⟩
  left_inv P := by cases P; rfl
  right_inv q := by rcases q with ⟨⟨x, y⟩, h⟩; rfl

noncomputable instance affFintype : Fintype (Aff p b) := by
  classical
  exact Fintype.ofEquiv _ affineEquivSubtype.symm

noncomputable def uFiber (b : ZMod p) (u0 : ZMod p) : Finset (Aff p b) := by
  classical
  exact Finset.univ.filter (fun P => u P = u0)

theorem mem_uFiber {u0 : ZMod p} {P : Aff p b} :
    P ∈ uFiber b u0 ↔ u P = u0 := by
  simp [uFiber]


theorem uFiber_eq_orbit (hβ : β ^ 2 + β + 1 = 0) (P : Aff p b) :
    uFiber (p := p) b (u P) = orbit β (beta_cube hβ) P := by
  classical
  ext Q
  rw [mem_uFiber, u_eq_iff_mem_orbit hβ]

theorem uFiber_card_cases (hp : 3 < p) (hβ : β ^ 2 + β + 1 = 0) (hb : b ≠ 0)
    (u0 : ZMod p) :
    (uFiber (p := p) b u0).card = 0 ∨ (uFiber (p := p) b u0).card = 2 ∨
      (uFiber (p := p) b u0).card = 3 ∨ (uFiber (p := p) b u0).card = 6 := by
  by_cases hc : (uFiber (p := p) b u0).card = 0
  · exact Or.inl hc
  · have hpos : 0 < (uFiber (p := p) b u0).card := Nat.pos_of_ne_zero hc
    rcases Finset.card_pos.mp hpos with ⟨P, hP⟩
    rw [mem_uFiber] at hP
    have hF : uFiber (p := p) b u0 = orbit β (beta_cube hβ) P := by
      rw [← hP]
      exact uFiber_eq_orbit hβ P
    rw [hF]
    by_cases hx : P.x = 0
    · exact Or.inr (Or.inl (orbit_card_two hp hβ hb P hx))
    · by_cases hy : P.y = 0
      · exact Or.inr (Or.inr (Or.inl (orbit_card_three hp hβ hb P hy)))
      · exact Or.inr (Or.inr (Or.inr (orbit_card_six hp hβ hx hy)))


/-- A: number of u-fibers (equivalently G6 orbits) of size 6. -/
noncomputable def A : ℕ := by
  classical
  exact (Finset.univ.filter (fun u0 : ZMod p => (uFiber (p := p) b u0).card = 6)).card

/-- B: number of u-fibers (equivalently G6 orbits) of size 3. -/
noncomputable def B : ℕ := by
  classical
  exact (Finset.univ.filter (fun u0 : ZMod p => (uFiber (p := p) b u0).card = 3)).card

/-- C: number of u-fibers (equivalently G6 orbits) of size 2. -/
noncomputable def C : ℕ := by
  classical
  exact (Finset.univ.filter (fun u0 : ZMod p => (uFiber (p := p) b u0).card = 2)).card

theorem affine_card_eq_sum_uFiber :
    (Finset.univ : Finset (Aff p b)).card =
      ∑ u0 : ZMod p, (uFiber (p := p) b u0).card := by
  classical
  simpa [uFiber] using
    (Finset.card_eq_sum_card_fiberwise
      (s := (Finset.univ : Finset (Aff p b))) (f := fun P : Aff p b => u P)
      (t := (Finset.univ : Finset (ZMod p)))
      (fun _ _ => Finset.mem_univ _))

theorem sum_ite_const (P : ZMod p → Prop) [DecidablePred P] (c : ℕ) :
    (∑ u0 : ZMod p, if P u0 then c else 0)
      = c * (Finset.univ.filter P).card := by
  classical
  rw [← Finset.sum_filter]
  simp [Finset.sum_const, mul_comm]


theorem affine_card_orbit_count (hp : 3 < p) (hβ : β ^ 2 + β + 1 = 0) (hb : b ≠ 0) :
    (Finset.univ : Finset (Aff p b)).card = 6 * (A (p := p) (b := b)) + 3 * (B (p := p) (b := b)) + 2 * (C (p := p) (b := b)) := by
  rw [affine_card_eq_sum_uFiber]
  have hpoint : ∀ u0 : ZMod p,
      (uFiber (p := p) b u0).card =
        (if (uFiber (p := p) b u0).card = 6 then 6 else 0) +
        (if (uFiber (p := p) b u0).card = 3 then 3 else 0) +
        (if (uFiber (p := p) b u0).card = 2 then 2 else 0) := by
    intro u0
    rcases uFiber_card_cases hp hβ hb u0 with h | h | h | h <;> simp [h]
  rw [Finset.sum_congr rfl (fun u0 _ => hpoint u0)]
  rw [Finset.sum_add_distrib, Finset.sum_add_distrib]
  rw [sum_ite_const (p := p) (fun u0 => (uFiber (p := p) b u0).card = 6) 6]
  rw [sum_ite_const (p := p) (fun u0 => (uFiber (p := p) b u0).card = 3) 3]
  rw [sum_ite_const (p := p) (fun u0 => (uFiber (p := p) b u0).card = 2) 2]
  rfl


noncomputable def yZeroPoints : Finset (Aff p b) := by
  classical
  exact Finset.univ.filter (fun P => P.y = 0)

noncomputable def xZeroPoints : Finset (Aff p b) := by
  classical
  exact Finset.univ.filter (fun P => P.x = 0)

theorem yZero_mem_iff_fiber_three (hp : 3 < p) (hβ : β ^ 2 + β + 1 = 0) (hb : b ≠ 0)
    (P : Aff p b) :
    P.y = 0 ↔ (uFiber (p := p) b (u P)).card = 3 := by
  constructor
  · intro hy
    rw [uFiber_eq_orbit hβ P]
    exact orbit_card_three hp hβ hb P hy
  · intro hc
    have horbit : (orbit β (beta_cube hβ) P).card = 3 := by
      rwa [uFiber_eq_orbit hβ P] at hc
    by_contra hy
    by_cases hx : P.x = 0
    · have h2 := orbit_card_two hp hβ hb P hx
      omega
    · have h6 := orbit_card_six hp hβ hx hy
      omega

theorem yZeroPoints_card_eq_three_B (hp : 3 < p) (hβ : β ^ 2 + β + 1 = 0)
    (hb : b ≠ 0) : (yZeroPoints (p := p) (b := b)).card = 3 * (B (p := p) (b := b)) := by
  classical
  have hset : yZeroPoints (p := p) (b := b) =
      (Finset.univ.filter (fun u0 : ZMod p => (uFiber (p := p) b u0).card = 3)).biUnion
        (fun u0 => uFiber (p := p) b u0) := by
    ext P
    constructor
    · intro hP
      simp only [yZeroPoints, Finset.mem_filter, Finset.mem_univ, true_and] at hP
      rw [Finset.mem_biUnion]
      refine ⟨u P, ?_, ?_⟩
      · simp only [Finset.mem_filter, Finset.mem_univ, true_and]
        exact (yZero_mem_iff_fiber_three hp hβ hb P).mp hP
      · exact mem_uFiber.mpr rfl
    · intro hP
      rcases Finset.mem_biUnion.mp hP with ⟨u0, hu0, hP⟩
      simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hu0
      rw [mem_uFiber] at hP
      have hc : (uFiber (p := p) b (u P)).card = 3 := by rw [hP]; exact hu0
      simpa [yZeroPoints] using (yZero_mem_iff_fiber_three hp hβ hb P).mpr hc
  rw [hset]
  rw [Finset.card_biUnion]
  · have hsum : Finset.sum
        (Finset.univ.filter (fun u0 : ZMod p => (uFiber (p := p) b u0).card = 3))
        (fun u0 => (uFiber (p := p) b u0).card) =
      Finset.sum
        (Finset.univ.filter (fun u0 : ZMod p => (uFiber (p := p) b u0).card = 3))
        (fun _ => 3) := by
      apply Finset.sum_congr rfl
      intro u0 hu0
      simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hu0
      exact hu0
    rw [hsum]
    simp [Finset.sum_const, B, mul_comm]
  · intro u hu v hv huv
    change Disjoint (uFiber (p := p) b u) (uFiber (p := p) b v)
    rw [Finset.disjoint_left]
    intro P hPu hPv
    simp only [uFiber, Finset.mem_filter, Finset.mem_univ, true_and] at hPu hPv
    exact huv (hPu.symm.trans hPv)


theorem xZero_mem_iff_fiber_two (hp : 3 < p) (hβ : β ^ 2 + β + 1 = 0) (hb : b ≠ 0)
    (P : Aff p b) :
    P.x = 0 ↔ (uFiber (p := p) b (u P)).card = 2 := by
  constructor
  · intro hx
    rw [uFiber_eq_orbit hβ P]
    exact orbit_card_two hp hβ hb P hx
  · intro hc
    have horbit : (orbit β (beta_cube hβ) P).card = 2 := by
      rwa [uFiber_eq_orbit hβ P] at hc
    by_contra hx
    by_cases hy : P.y = 0
    · have h3 := orbit_card_three hp hβ hb P hy
      omega
    · have h6 := orbit_card_six hp hβ hx hy
      omega

theorem xZeroPoints_card_eq_two_C (hp : 3 < p) (hβ : β ^ 2 + β + 1 = 0)
    (hb : b ≠ 0) : (xZeroPoints (p := p) (b := b)).card = 2 * (C (p := p) (b := b)) := by
  classical
  have hset : xZeroPoints (p := p) (b := b) =
      (Finset.univ.filter (fun u0 : ZMod p => (uFiber (p := p) b u0).card = 2)).biUnion
        (fun u0 => uFiber (p := p) b u0) := by
    ext P
    constructor
    · intro hP
      simp only [xZeroPoints, Finset.mem_filter, Finset.mem_univ, true_and] at hP
      rw [Finset.mem_biUnion]
      refine ⟨u P, ?_, ?_⟩
      · simp only [Finset.mem_filter, Finset.mem_univ, true_and]
        exact (xZero_mem_iff_fiber_two hp hβ hb P).mp hP
      · exact mem_uFiber.mpr rfl
    · intro hP
      rcases Finset.mem_biUnion.mp hP with ⟨u0, hu0, hP⟩
      simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hu0
      rw [mem_uFiber] at hP
      have hc : (uFiber (p := p) b (u P)).card = 2 := by rw [hP]; exact hu0
      simpa [xZeroPoints] using (xZero_mem_iff_fiber_two hp hβ hb P).mpr hc
  rw [hset]
  rw [Finset.card_biUnion]
  · have hsum : Finset.sum
        (Finset.univ.filter (fun u0 : ZMod p => (uFiber (p := p) b u0).card = 2))
        (fun u0 => (uFiber (p := p) b u0).card) =
      Finset.sum
        (Finset.univ.filter (fun u0 : ZMod p => (uFiber (p := p) b u0).card = 2))
        (fun _ => 2) := by
      apply Finset.sum_congr rfl
      intro u0 hu0
      simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hu0
      exact hu0
    rw [hsum]
    simp [Finset.sum_const, C, mul_comm]
  · intro u hu v hv huv
    change Disjoint (uFiber (p := p) b u) (uFiber (p := p) b v)
    rw [Finset.disjoint_left]
    intro P hPu hPv
    simp only [uFiber, Finset.mem_filter, Finset.mem_univ, true_and] at hPu hPv
    exact huv (hPu.symm.trans hPv)

theorem pointCount_orbit_count (hp : 3 < p) (hβ : β ^ 2 + β + 1 = 0) (hb : b ≠ 0) :
    (Finset.univ : Finset (Aff p b)).card + 1 =
      1 + 6 * (A (p := p) (b := b)) + 3 * (B (p := p) (b := b)) + 2 * (C (p := p) (b := b)) := by
  rw [affine_card_orbit_count hp hβ hb]
  ring

theorem pointCount_congruence (hp : 3 < p) (hβ : β ^ 2 + β + 1 = 0) (hb : b ≠ 0) :
    ((Finset.univ : Finset (Aff p b)).card + 1) % 6 =
      (1 + 3 * (B (p := p) (b := b)) + 2 * (C (p := p) (b := b))) % 6 := by
  rw [pointCount_orbit_count hp hβ hb]
  omega

theorem B_eq_yZero_div_three (hp : 3 < p) (hβ : β ^ 2 + β + 1 = 0) (hb : b ≠ 0) :
    B (p := p) (b := b) = (yZeroPoints (p := p) (b := b)).card / 3 := by
  have h := yZeroPoints_card_eq_three_B hp hβ hb
  rw [h, Nat.mul_div_cancel_left _ (by decide : 0 < 3)]

theorem C_eq_xZero_div_two (hp : 3 < p) (hβ : β ^ 2 + β + 1 = 0) (hb : b ≠ 0) :
    C (p := p) (b := b) = (xZeroPoints (p := p) (b := b)).card / 2 := by
  have h := xZeroPoints_card_eq_two_C hp hβ hb
  rw [h, Nat.mul_div_cancel_left _ (by decide : 0 < 2)]


-- Finite p=7 test: the fiber counts are A=1, B=1, C=1, giving 1+6+3+2=12.
example : A (p := 7) (b := 1) = 1 := by decide
example : B (p := 7) (b := 1) = 1 := by decide
example : C (p := 7) (b := 1) = 1 := by decide
example : (yZeroPoints (p := 7) (b := 1)).card = 3 := by decide
example : (xZeroPoints (p := 7) (b := 1)).card = 2 := by decide


example : (Finset.univ : Finset (Aff 7 1)).card + 1 = 12 := by
  rw [pointCount_orbit_count (p := 7) (b := 1) (β := 2)
    (by decide) (by decide) (by decide)]
  have hA : A (p := 7) (b := 1) = 1 := by decide
  have hB : B (p := 7) (b := 1) = 1 := by decide
  have hC : C (p := 7) (b := 1) = 1 := by decide
  rw [hA, hB, hC]

end OrbitCount
end T1541

namespace T1541

section ZeroOrbitCounts
variable {p : ℕ} [Fact p.Prime] {b β : ZMod p}

theorem C_le_one (hp : 3 < p) (hβ : β ^ 2 + β + 1 = 0) (hb : b ≠ 0) :
    C (p := p) (b := b) ≤ 1 := by
  classical
  unfold C
  have hsub : (Finset.univ.filter (fun u0 : ZMod p =>
      (uFiber (p := p) b u0).card = 2)) ⊆ ({0} : Finset (ZMod p)) := by
    intro u0 hu
    rw [Finset.mem_filter] at hu
    have hcard := hu.2
    have hpos : 0 < (uFiber (p := p) b u0).card := by omega
    rcases Finset.card_pos.mp hpos with ⟨P, hP⟩
    rw [mem_uFiber] at hP
    have hc : (uFiber (p := p) b (u P)).card = 2 := by rw [hP]; exact hcard
    have hx := (xZero_mem_iff_fiber_two hp hβ hb P).mpr hc
    have hu0 : u0 = 0 := by rw [← hP]; simp [u, hx]
    simpa [hu0]
  simpa using Finset.card_le_card hsub

theorem B_le_one (hp : 3 < p) (hβ : β ^ 2 + β + 1 = 0) (hb : b ≠ 0) :
    B (p := p) (b := b) ≤ 1 := by
  classical
  unfold B
  have hsub : (Finset.univ.filter (fun u0 : ZMod p =>
      (uFiber (p := p) b u0).card = 3)) ⊆ ({-b} : Finset (ZMod p)) := by
    intro u0 hu
    rw [Finset.mem_filter] at hu
    have hcard := hu.2
    have hpos : 0 < (uFiber (p := p) b u0).card := by omega
    rcases Finset.card_pos.mp hpos with ⟨P, hP⟩
    rw [mem_uFiber] at hP
    have hc : (uFiber (p := p) b (u P)).card = 3 := by rw [hP]; exact hcard
    have hy := (yZero_mem_iff_fiber_three hp hβ hb P).mpr hc
    have hcube : P.x ^ 3 = -b := by
      have h := P.on_curve
      rw [hy] at h
      linear_combination -h
    have hu0 : u0 = -b := by rw [← hP]; simp [u, hcube]
    simpa [hu0]
  simpa using Finset.card_le_card hsub

theorem C_eq_zero_or_one (hp : 3 < p) (hβ : β ^ 2 + β + 1 = 0) (hb : b ≠ 0) :
    C (p := p) (b := b) = 0 ∨ C (p := p) (b := b) = 1 := by
  have h := C_le_one hp hβ hb
  omega

theorem B_eq_zero_or_one (hp : 3 < p) (hβ : β ^ 2 + β + 1 = 0) (hb : b ≠ 0) :
    B (p := p) (b := b) = 0 ∨ B (p := p) (b := b) = 1 := by
  have h := B_le_one hp hβ hb
  omega

theorem B_eq_zero_of_odd (hp : 3 < p) (hβ : β ^ 2 + β + 1 = 0) (hb : b ≠ 0)
    (hodd : Odd ((Finset.univ : Finset (Aff p b)).card + 1)) :
    B (p := p) (b := b) = 0 := by
  rcases B_eq_zero_or_one hp hβ hb with h | h
  · exact h
  · exfalso
    have hpc := pointCount_orbit_count hp hβ hb
    rw [h] at hpc
    rcases hodd with ⟨k, hk⟩
    omega

theorem C_eq_zero_of_not_three_dvd (hp : 3 < p) (hβ : β ^ 2 + β + 1 = 0) (hb : b ≠ 0)
    (hnd : ¬ 3 ∣ ((Finset.univ : Finset (Aff p b)).card + 1)) :
    C (p := p) (b := b) = 0 := by
  rcases C_eq_zero_or_one hp hβ hb with h | h
  · exact h
  · exfalso
    apply hnd
    have hpc := pointCount_orbit_count hp hβ hb
    rw [h] at hpc
    refine ⟨2 * A (p := p) (b := b) + B (p := p) (b := b) + 1, ?_⟩
    omega

theorem B_C_eq_zero_of_odd_not_three_dvd (hp : 3 < p) (hβ : β ^ 2 + β + 1 = 0)
    (hb : b ≠ 0) (hodd : Odd ((Finset.univ : Finset (Aff p b)).card + 1))
    (hnd : ¬ 3 ∣ ((Finset.univ : Finset (Aff p b)).card + 1)) :
    B (p := p) (b := b) = 0 ∧ C (p := p) (b := b) = 0 :=
  ⟨B_eq_zero_of_odd hp hβ hb hodd, C_eq_zero_of_not_three_dvd hp hβ hb hnd⟩

theorem B_C_eq_zero_of_prime_order (hp : 3 < p) (hβ : β ^ 2 + β + 1 = 0) (hb : b ≠ 0)
    (hr : Nat.Prime ((Finset.univ : Finset (Aff p b)).card + 1))
    (hr3 : 3 < (Finset.univ : Finset (Aff p b)).card + 1) :
    B (p := p) (b := b) = 0 ∧ C (p := p) (b := b) = 0 := by
  have hodd : Odd ((Finset.univ : Finset (Aff p b)).card + 1) :=
    hr.odd_of_ne_two (by omega)
  have hnd : ¬ 3 ∣ ((Finset.univ : Finset (Aff p b)).card + 1) := by
    intro h3
    rcases hr.eq_one_or_self_of_dvd 3 h3 with h1 | h3r <;> omega
  exact B_C_eq_zero_of_odd_not_three_dvd hp hβ hb hodd hnd

theorem pointCount_eq_one_add_six_mul_A_of_prime_order (hp : 3 < p)
    (hβ : β ^ 2 + β + 1 = 0) (hb : b ≠ 0)
    (hr : Nat.Prime ((Finset.univ : Finset (Aff p b)).card + 1))
    (hr3 : 3 < (Finset.univ : Finset (Aff p b)).card + 1) :
    (Finset.univ : Finset (Aff p b)).card + 1 = 1 + 6 * A (p := p) (b := b) := by
  have hpc := pointCount_orbit_count hp hβ hb
  rcases B_C_eq_zero_of_prime_order hp hβ hb hr hr3 with ⟨hB, hC⟩
  rw [hB, hC] at hpc
  simpa using hpc

theorem pointCount_mod_six_eq_one_of_prime_order (hp : 3 < p)
    (hβ : β ^ 2 + β + 1 = 0) (hb : b ≠ 0)
    (hr : Nat.Prime ((Finset.univ : Finset (Aff p b)).card + 1))
    (hr3 : 3 < (Finset.univ : Finset (Aff p b)).card + 1) :
    ((Finset.univ : Finset (Aff p b)).card + 1) % 6 = 1 := by
  have h := pointCount_eq_one_add_six_mul_A_of_prime_order hp hβ hb hr hr3
  omega

theorem b_not_square_of_prime_order (hp : 3 < p) (hβ : β ^ 2 + β + 1 = 0) (hb : b ≠ 0)
    (hr : Nat.Prime ((Finset.univ : Finset (Aff p b)).card + 1))
    (hr3 : 3 < (Finset.univ : Finset (Aff p b)).card + 1) :
    ¬ ∃ y : ZMod p, y ^ 2 = b := by
  rintro ⟨y, hy⟩
  have hC0 : C (p := p) (b := b) = 0 :=
    (B_C_eq_zero_of_prime_order hp hβ hb hr hr3).2
  let P : Aff p b := ⟨0, y, by simpa using hy⟩
  have hP : P ∈ xZeroPoints (p := p) (b := b) := by simp [xZeroPoints, P]
  have hcard := xZeroPoints_card_eq_two_C hp hβ hb
  rw [hC0] at hcard
  have hpos : 0 < (xZeroPoints (p := p) (b := b)).card := Finset.card_pos.mpr ⟨P, hP⟩
  omega

-- Finite example p=7, b=3: r=#E(F_7)=13 is prime, B=C=0, A=2, and 3 is a non-square mod 7.
example : (Finset.univ : Finset (Aff 7 3)).card + 1 = 13 := by decide
example : B (p := 7) (b := 3) = 0 := by decide
example : C (p := 7) (b := 3) = 0 := by decide
example : A (p := 7) (b := 3) = 2 := by decide

example : ¬ ∃ y : ZMod 7, y ^ 2 = (3 : ZMod 7) := by
  have hcard : (Finset.univ : Finset (Aff 7 3)).card + 1 = 13 := by decide
  have hr : Nat.Prime ((Finset.univ : Finset (Aff 7 3)).card + 1) := by
    rw [hcard]; norm_num
  have hr3 : 3 < (Finset.univ : Finset (Aff 7 3)).card + 1 := by
    rw [hcard]; norm_num
  exact b_not_square_of_prime_order (p := 7) (b := 3) (β := 2)
    (by norm_num) (by decide) (by decide) hr hr3

end ZeroOrbitCounts
end T1541

namespace T1612
open T1541
variable {p : ℕ} [Fact p.Prime] {b β : ZMod p}

/-- (i) b is a square in ZMod p iff there is a size-2 x=0 orbit, i.e. C=1. -/
theorem b_square_iff_C_eq_one (hp : 3 < p) (hβ : β ^ 2 + β + 1 = 0) (hb : b ≠ 0) :
    (∃ y : ZMod p, y ^ 2 = b) ↔ C (p := p) (b := b) = 1 := by
  constructor
  · rintro ⟨y, hy⟩
    let P : Aff p b := ⟨0, y, by simpa using hy⟩
    have hP : P ∈ xZeroPoints (p := p) (b := b) := by simp [xZeroPoints, P]
    have hpos : 0 < (xZeroPoints (p := p) (b := b)).card := Finset.card_pos.mpr ⟨P, hP⟩
    have hcard := xZeroPoints_card_eq_two_C hp hβ hb
    have hle := C_le_one hp hβ hb
    omega
  · intro hC
    have hcard : (xZeroPoints (p := p) (b := b)).card = 2 := by
      rw [xZeroPoints_card_eq_two_C hp hβ hb, hC]
    have hpos : 0 < (xZeroPoints (p := p) (b := b)).card := by omega
    rcases Finset.card_pos.mp hpos with ⟨P, hP⟩
    have hx : P.x = 0 := by simpa [xZeroPoints] using hP
    refine ⟨P.y, ?_⟩
    have hcurve := P.on_curve
    rw [hx] at hcurve
    simpa using hcurve


/-- (ii) For odd curve order r=#E, B=0 and the following four statements are
equivalent: b is a non-square, C=0, r≡1 mod6, and ¬3∣r. -/
theorem odd_order_equivalences (hp : 3 < p) (hβ : β ^ 2 + β + 1 = 0) (hb : b ≠ 0)
    (hodd : Odd ((Finset.univ : Finset (Aff p b)).card + 1)) :
    B (p := p) (b := b) = 0 ∧
    ((¬ ∃ y : ZMod p, y ^ 2 = b) ↔ C (p := p) (b := b) = 0) ∧
    (C (p := p) (b := b) = 0 ↔
      ((Finset.univ : Finset (Aff p b)).card + 1) % 6 = 1) ∧
    (((Finset.univ : Finset (Aff p b)).card + 1) % 6 = 1 ↔
      ¬ 3 ∣ ((Finset.univ : Finset (Aff p b)).card + 1)) := by
  have hB := B_eq_zero_of_odd hp hβ hb hodd
  have hC01 := C_eq_zero_or_one hp hβ hb
  have hpc := pointCount_orbit_count hp hβ hb
  have hsq := b_square_iff_C_eq_one hp hβ hb
  refine ⟨hB, ?_, ?_, ?_⟩
  · constructor
    · intro hn
      rcases hC01 with h0 | h1
      · exact h0
      · exact (hn (hsq.mpr h1)).elim
    · intro hC0 hs
      have hC1 := hsq.mp hs
      omega
  · constructor
    · intro hC0
      have hpc' := hpc
      rw [hB, hC0] at hpc'
      omega
    · intro hmod
      rcases hC01 with h0 | h1
      · exact h0
      · exfalso
        have hpc' := hpc
        rw [hB, h1] at hpc'
        omega
  · constructor
    · intro hmod h3
      rcases h3 with ⟨k, hk⟩
      omega
    · intro hnd
      have hC0 := C_eq_zero_of_not_three_dvd hp hβ hb hnd
      have hpc' := hpc
      rw [hB, hC0] at hpc'
      omega

/-- Finite p=7,b=1 example: b is a square, B=C=1 (and r=12). -/
theorem finite_p7_b1 :
    (∃ y : ZMod 7, y ^ 2 = 1) ∧
    C (p := 7) (b := 1) = 1 ∧ B (p := 7) (b := 1) = 1 ∧
    (Finset.univ : Finset (Aff 7 1)).card + 1 = 12 := by
  decide

/-- Finite p=7,b=3 example: b is a non-square, B=C=0 (and r=13). -/
theorem finite_p7_b3 :
    (¬ ∃ y : ZMod 7, y ^ 2 = 3) ∧
    C (p := 7) (b := 3) = 0 ∧ B (p := 7) (b := 3) = 0 ∧
    (Finset.univ : Finset (Aff 7 3)).card + 1 = 13 := by
  decide

end T1612
