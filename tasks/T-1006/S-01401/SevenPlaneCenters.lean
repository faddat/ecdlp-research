import Mathlib

/- Apache-2.0. The submission report carries a copy of the Apache license. -/

/- Verified baseline S-01360 by @incubator. Apache-2.0. The original import is consolidated above. -/


namespace SexticGrid

def cycleSum {R : Type*} [CommRing R] (ab ac ad ae bc bd be cd ce de : R) : R :=
  (ab * bc * cd * de * ae) ^ 2 +
  (ab * bc * ce * de * ad) ^ 2 +
  (ab * bd * cd * ce * ae) ^ 2 +
  (ab * bd * de * ce * ac) ^ 2 +
  (ab * be * ce * cd * ad) ^ 2 +
  (ab * be * de * cd * ac) ^ 2 +
  (ac * bc * bd * de * ae) ^ 2 +
  (ac * bc * be * de * ad) ^ 2 +
  (ac * cd * bd * be * ae) ^ 2 +
  (ac * ce * be * bd * ad) ^ 2 +
  (ad * bd * bc * ce * ae) ^ 2 +
  (ad * cd * bc * be * ae) ^ 2

def threeMatchings {R : Type*} [CommRing R] (m a b c d : R) : R :=
  let A := a - m
  let B := b - m
  let C := c - m
  let D := d - m
  (A * B - C * D) * (A * C - B * D) * (A * D - B * C)

def matchingProduct {R : Type*} [CommRing R] (x y z : R) : R :=
  threeMatchings 0 1 x y z * threeMatchings 1 0 x y z * threeMatchings x 0 1 y z *
  threeMatchings y 0 1 x z * threeMatchings z 0 1 x y

def clearedBoundary {R : Type*} [CommRing R] (x y z : R) : R :=
  let d23 := x - 1
  let d24 := y - 1
  let d25 := z - 1
  let d34 := y - x
  let d35 := z - x
  let d45 := z - y
  let j0 := cycleSum 1 x y z d23 d24 d25 d34 d35 d45
  let w0 := ((-1) * (-1) * (-1) * (-1) * (-1)) * j0
  let j1 := cycleSum (-1) (-1) (-1) (-1) d23 d24 d25 d34 d35 d45
  let w1 := (1 * 1 * x * y * z) * j1
  let j2 := cycleSum (-1) (-1) (-1) (-1) x y z d34 d35 d45
  let w2 := (1 * (-1) * d23 * d24 * d25) * j2
  let j3 := cycleSum (-1) (-1) (-1) (-1) 1 y z d24 d25 d45
  let w3 := (1 * (-x) * (-d23) * d34 * d35) * j3
  let j4 := cycleSum (-1) (-1) (-1) (-1) 1 x z d23 d25 d35
  let w4 := (1 * (-y) * (-d24) * (-d34) * d45) * j4
  let j5 := cycleSum (-1) (-1) (-1) (-1) 1 x y d23 d24 d34
  let w5 := (1 * (-z) * (-d25) * (-d35) * (-d45)) * j5
  w0 ^ 3 + w1 ^ 3 + w2 ^ 3 + w3 ^ 3 + w4 ^ 3 + w5 ^ 3

def gridRow (x : Nat) : Bool :=
  (List.range 16).all fun y => (List.range 16).all fun z =>
    decide (clearedBoundary (x : ℤ) (y : ℤ) (z : ℤ) = 192 * matchingProduct (x : ℤ) (y : ℤ) (z : ℤ))

private theorem row_0 : gridRow 0 = true := by decide +kernel
private theorem row_1 : gridRow 1 = true := by decide +kernel
private theorem row_2 : gridRow 2 = true := by decide +kernel
private theorem row_3 : gridRow 3 = true := by decide +kernel
private theorem row_4 : gridRow 4 = true := by decide +kernel
private theorem row_5 : gridRow 5 = true := by decide +kernel
private theorem row_6 : gridRow 6 = true := by decide +kernel
private theorem row_7 : gridRow 7 = true := by decide +kernel
private theorem row_8 : gridRow 8 = true := by decide +kernel
private theorem row_9 : gridRow 9 = true := by decide +kernel
private theorem row_10 : gridRow 10 = true := by decide +kernel
private theorem row_11 : gridRow 11 = true := by decide +kernel
private theorem row_12 : gridRow 12 = true := by decide +kernel
private theorem row_13 : gridRow 13 = true := by decide +kernel
private theorem row_14 : gridRow 14 = true := by decide +kernel
private theorem row_15 : gridRow 15 = true := by decide +kernel

theorem checked_grid : (List.range 16).all gridRow = true := by
  have hr : List.range 16 = [0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15] := by decide
  rw [hr]
  simp [row_0, row_1, row_2, row_3, row_4, row_5, row_6, row_7, row_8, row_9, row_10, row_11, row_12, row_13, row_14, row_15]

theorem integer_grid {x y z : Nat} (hx : x < 16) (hy : y < 16) (hz : z < 16) :
    clearedBoundary (x : ℤ) (y : ℤ) (z : ℤ) = 192 * matchingProduct (x : ℤ) (y : ℤ) (z : ℤ) := by
  have h := List.all_eq_true.mp checked_grid x (List.mem_range.mpr hx)
  unfold gridRow at h
  have hh := List.all_eq_true.mp h y (List.mem_range.mpr hy)
  have he := List.all_eq_true.mp hh z (List.mem_range.mpr hz)
  simpa using he

end SexticGrid


namespace SexticGrid

theorem map_boundary {R S : Type*} [CommRing R] [CommRing S] (f : R →+* S) (x y z : R) :
    f (clearedBoundary x y z) = clearedBoundary (f x) (f y) (f z) := by
  simp [clearedBoundary, cycleSum]

theorem map_matching {R S : Type*} [CommRing R] [CommRing S] (f : R →+* S) (x y z : R) :
    f (matchingProduct x y z) = matchingProduct (f x) (f y) (f z) := by
  simp [matchingProduct, threeMatchings]

private theorem eval_boundary (t : ℚ) (x y z : Polynomial ℚ) :
    (clearedBoundary x y z).eval t = clearedBoundary (x.eval t) (y.eval t) (z.eval t) :=
  map_boundary (Polynomial.evalRingHom t) x y z

private theorem eval_matching (t : ℚ) (x y z : Polynomial ℚ) :
    (matchingProduct x y z).eval t = matchingProduct (x.eval t) (y.eval t) (z.eval t) :=
  map_matching (Polynomial.evalRingHom t) x y z

private theorem three_expanded {R : Type*} [CommRing R] (m a b c d : R) :
    threeMatchings m a b c d =
      (a*b-c*d+m*(c+d-a-b)) * (a*c-b*d+m*(b+d-a-c)) * (a*d-b*c+m*(b+c-a-d)) := by
  unfold threeMatchings
  ring

private theorem unique16 (P Q : Polynomial ℚ) (hp : P.natDegree ≤ 15) (hq : Q.natDegree ≤ 15)
    (h : ∀ i : Fin 16, P.eval (i.val : ℚ) = Q.eval (i.val : ℚ)) : P = Q := by
  apply Polynomial.eq_of_degrees_lt_of_eval_index_eq (v := fun i : ℕ => (i : ℚ)) (Finset.range 16)
  · intro i _ j _ hij
    change (i : ℚ) = (j : ℚ) at hij
    exact_mod_cast hij
  · rw [Finset.card_range]
    exact lt_of_le_of_lt Polynomial.degree_le_natDegree (by exact_mod_cast (show P.natDegree < 16 by omega))
  · rw [Finset.card_range]
    exact lt_of_le_of_lt Polynomial.degree_le_natDegree (by exact_mod_cast (show Q.natDegree < 16 by omega))
  · intro i hi
    exact h ⟨i, Finset.mem_range.mp hi⟩

private theorem bound_x_left (y z : ℚ) :
    (clearedBoundary Polynomial.X (Polynomial.C y) (Polynomial.C z)).natDegree ≤ 15 := by
  simp only [clearedBoundary, cycleSum]
  compute_degree

private theorem bound_x_right (y z : ℚ) :
    ((192 : Polynomial ℚ) * matchingProduct Polynomial.X (Polynomial.C y) (Polynomial.C z)).natDegree ≤ 15 := by
  simp only [matchingProduct, three_expanded]
  compute_degree

private theorem lift_x (y z : ℚ)
    (samples : ∀ k : Fin 16, clearedBoundary (k.val : ℚ) y z = 192 * matchingProduct (k.val : ℚ) y z)
    (x : ℚ) : clearedBoundary x y z = 192 * matchingProduct x y z := by
  let L : Polynomial ℚ := clearedBoundary Polynomial.X (Polynomial.C y) (Polynomial.C z)
  let U : Polynomial ℚ := 192 * matchingProduct Polynomial.X (Polynomial.C y) (Polynomial.C z)
  have eqPoly : L = U := by
    apply unique16
    · exact bound_x_left y z
    · exact bound_x_right y z
    · intro k
      simpa [L, U, eval_boundary, eval_matching] using samples k
  have he := congrArg (Polynomial.eval x) eqPoly
  simpa [L, U, eval_boundary, eval_matching] using he

private theorem bound_y_left (x z : ℚ) :
    (clearedBoundary (Polynomial.C x) Polynomial.X (Polynomial.C z)).natDegree ≤ 15 := by
  simp only [clearedBoundary, cycleSum]
  compute_degree

private theorem bound_y_right (x z : ℚ) :
    ((192 : Polynomial ℚ) * matchingProduct (Polynomial.C x) Polynomial.X (Polynomial.C z)).natDegree ≤ 15 := by
  simp only [matchingProduct, three_expanded]
  compute_degree

private theorem lift_y (x z : ℚ)
    (samples : ∀ k : Fin 16, clearedBoundary x (k.val : ℚ) z = 192 * matchingProduct x (k.val : ℚ) z)
    (y : ℚ) : clearedBoundary x y z = 192 * matchingProduct x y z := by
  let L : Polynomial ℚ := clearedBoundary (Polynomial.C x) Polynomial.X (Polynomial.C z)
  let U : Polynomial ℚ := 192 * matchingProduct (Polynomial.C x) Polynomial.X (Polynomial.C z)
  have eqPoly : L = U := by
    apply unique16
    · exact bound_y_left x z
    · exact bound_y_right x z
    · intro k
      simpa [L, U, eval_boundary, eval_matching] using samples k
  have he := congrArg (Polynomial.eval y) eqPoly
  simpa [L, U, eval_boundary, eval_matching] using he

private theorem bound_z_left (x y : ℚ) :
    (clearedBoundary (Polynomial.C x) (Polynomial.C y) Polynomial.X).natDegree ≤ 15 := by
  simp only [clearedBoundary, cycleSum]
  compute_degree

private theorem bound_z_right (x y : ℚ) :
    ((192 : Polynomial ℚ) * matchingProduct (Polynomial.C x) (Polynomial.C y) Polynomial.X).natDegree ≤ 15 := by
  simp only [matchingProduct, three_expanded]
  compute_degree

private theorem lift_z (x y : ℚ)
    (samples : ∀ k : Fin 16, clearedBoundary x y (k.val : ℚ) = 192 * matchingProduct x y (k.val : ℚ))
    (z : ℚ) : clearedBoundary x y z = 192 * matchingProduct x y z := by
  let L : Polynomial ℚ := clearedBoundary (Polynomial.C x) (Polynomial.C y) Polynomial.X
  let U : Polynomial ℚ := 192 * matchingProduct (Polynomial.C x) (Polynomial.C y) Polynomial.X
  have eqPoly : L = U := by
    apply unique16
    · exact bound_z_left x y
    · exact bound_z_right x y
    · intro k
      simpa [L, U, eval_boundary, eval_matching] using samples k
  have he := congrArg (Polynomial.eval z) eqPoly
  simpa [L, U, eval_boundary, eval_matching] using he

theorem rational_frame_identity (x y z : ℚ) : clearedBoundary x y z = 192 * matchingProduct x y z := by
  refine lift_z x y (fun k => ?_) z
  refine lift_y x (k.val : ℚ) (fun j => ?_) y
  refine lift_x (j.val : ℚ) (k.val : ℚ) (fun i => ?_) x
  have h := congrArg (Int.castRingHom ℚ) (integer_grid i.isLt j.isLt k.isLt)
  simpa only [map_boundary, map_matching, map_mul, map_ofNat, map_natCast] using h

end SexticGrid


namespace SexticGrid

theorem integer_frame_identity (x y z : ℤ) :
    clearedBoundary x y z = 192 * matchingProduct x y z := by
  have injective : Function.Injective (Int.castRingHom ℚ) := by
    intro a b hab
    change (a : ℚ) = (b : ℚ) at hab
    exact_mod_cast hab
  apply injective
  simpa only [map_boundary, map_matching, map_mul, map_ofNat, map_natCast] using
    rational_frame_identity ((Int.castRingHom ℚ) x) ((Int.castRingHom ℚ) y)
      ((Int.castRingHom ℚ) z)

/-- Polynomial identity with integer coefficients, obtained by evaluation
    on all integer triples. The coefficient ring here is an infinite domain. -/
theorem integral_polynomial_frame_identity :
    clearedBoundary (MvPolynomial.X (0 : Fin 3) : MvPolynomial (Fin 3) ℤ)
      (MvPolynomial.X 1) (MvPolynomial.X 2) =
    192 * matchingProduct (MvPolynomial.X 0) (MvPolynomial.X 1) (MvPolynomial.X 2) := by
  apply MvPolynomial.funext
  intro v
  simpa only [map_boundary, map_matching, map_mul, map_ofNat, map_natCast,
    MvPolynomial.eval_X] using integer_frame_identity (v 0) (v 1) (v 2)

/-- Specialization of the integral coefficient identity to any commutative
    ring, including rings of positive characteristic and rings with zero divisors. -/
theorem ring_frame_identity {R : Type*} [CommRing R] (x y z : R) :
    clearedBoundary x y z = 192 * matchingProduct x y z := by
  let v : Fin 3 → R := ![x, y, z]
  have specialized := congrArg (MvPolynomial.eval₂Hom (Int.castRingHom R) v)
    integral_polynomial_frame_identity
  simp only [map_boundary, map_matching, map_mul, map_ofNat, map_natCast,
    MvPolynomial.eval₂Hom_X'] at specialized
  simpa [v] using specialized

end SexticGrid


/-! An explicit common projectivity and six individual rescalings carrying
an ordered sextuple (1,t) to the frame infinity, zero, one. -/

namespace SexticNormalize

variable {K : Type*} [Field K]

def image (A B C D s : K) (P : K × K) : K × K :=
  (s * (A * P.1 + B * P.2), s * (C * P.1 + D * P.2))

theorem normalizes (a b c d e f : K)
    (hab : a ≠ b) (hac : a ≠ c) (hbc : b ≠ c)
    (had : a ≠ d) (hae : a ≠ e) (haf : a ≠ f) :
    ∃ A B C D s0 s1 s2 s3 s4 s5 x y z : K,
      A * D - B * C ≠ 0 ∧
      s0 ≠ 0 ∧ s1 ≠ 0 ∧ s2 ≠ 0 ∧ s3 ≠ 0 ∧ s4 ≠ 0 ∧ s5 ≠ 0 ∧
      image A B C D s0 (1, a) = (0, 1) ∧
      image A B C D s1 (1, b) = (1, 0) ∧
      image A B C D s2 (1, c) = (1, 1) ∧
      image A B C D s3 (1, d) = (1, x) ∧
      image A B C D s4 (1, e) = (1, y) ∧
      image A B C D s5 (1, f) = (1, z) := by
  let B := c - b
  let D := c - a
  let A := -B * a
  let C := -D * b
  have hB : B ≠ 0 := sub_ne_zero.mpr hbc.symm
  have hD : D ≠ 0 := sub_ne_zero.mpr hac.symm
  have hDet : A * D - B * C ≠ 0 := by
    have factor : A * D - B * C = B * D * (b - a) := by dsimp [A, C]; ring
    rw [factor]
    exact mul_ne_zero (mul_ne_zero hB hD) (sub_ne_zero.mpr hab.symm)
  let s := fun t : K => (B * (t - a))⁻¹
  let u := fun t : K => s t * (D * (t - b))
  have s_ne (t : K) (hat : a ≠ t) : s t ≠ 0 :=
    inv_ne_zero (mul_ne_zero hB (sub_ne_zero.mpr hat.symm))
  have coordinates (r t : K) :
      image A B C D r (1, t) = (r * (B * (t - a)), r * (D * (t - b))) := by
    apply Prod.ext <;> dsimp [image, A, C] <;> ring
  have ordinary (t : K) (hat : a ≠ t) : image A B C D (s t) (1, t) = (1, u t) := by
    rw [coordinates]
    apply Prod.ext
    · exact inv_mul_cancel₀ (mul_ne_zero hB (sub_ne_zero.mpr hat.symm))
    · rfl
  let r := (D * (a - b))⁻¹
  have hr : r ≠ 0 := inv_ne_zero (mul_ne_zero hD (sub_ne_zero.mpr hab))
  refine ⟨A, B, C, D, r, s b, s c, s d, s e, s f, u d, u e, u f,
    hDet, hr, s_ne b hab, s_ne c hac, s_ne d had, s_ne e hae, s_ne f haf,
    ?_, ?_, ?_, ordinary d had, ordinary e hae, ordinary f haf⟩
  · rw [coordinates]
    apply Prod.ext
    · simp
    · exact inv_mul_cancel₀ (mul_ne_zero hD (sub_ne_zero.mpr hab))
  · rw [ordinary b hab]
    simp [u]
  · rw [ordinary c hac]
    have hc : u c = 1 := by
      change (B * D)⁻¹ * (D * B) = 1
      rw [mul_comm D B, inv_mul_cancel₀ (mul_ne_zero hB hD)]
    rw [hc]

end SexticNormalize


namespace HomogeneousSix

variable {R : Type*} [CommRing R]

def bracket (a b : R × R) : R := a.1 * b.2 - a.2 * b.1

def changeCoords (A B C D s : R) (a : R × R) : R × R :=
  (s * (A * a.1 + B * a.2), s * (C * a.1 + D * a.2))

theorem bracket_change (A B C D s t : R) (a b : R × R) :
    bracket (changeCoords A B C D s a) (changeCoords A B C D t b) =
      s * t * (A * D - B * C) * bracket a b := by
  simp only [bracket, changeCoords]
  ring

def quint (a b c d e : R × R) : R :=
  SexticGrid.cycleSum (bracket a b) (bracket a c) (bracket a d) (bracket a e) (bracket b c)
    (bracket b d) (bracket b e) (bracket c d) (bracket c e) (bracket d e)

def star (a b c d e f : R × R) : R :=
  bracket a b * bracket a c * bracket a d * bracket a e * bracket a f * quint b c d e f

def boundary (a b c d e f : R × R) : R :=
  star a b c d e f ^ 3 +
  star b a c d e f ^ 3 +
  star c a b d e f ^ 3 +
  star d a b c e f ^ 3 +
  star e a b c d f ^ 3 +
  star f a b c d e ^ 3

theorem quint_change (A B C D s t u v w : R) (a b c d e : R × R) :
    quint (changeCoords A B C D s a) (changeCoords A B C D t b) (changeCoords A B C D u c)
      (changeCoords A B C D v d) (changeCoords A B C D w e) =
      (s * t * u * v * w) ^ 4 * (A * D - B * C) ^ 10 * quint a b c d e := by
  simp only [quint, bracket_change]
  generalize A * D - B * C = h
  unfold SexticGrid.cycleSum
  ring

theorem star_change (A B C D s t u v w k : R) (a b c d e f : R × R) :
    star (changeCoords A B C D s a) (changeCoords A B C D t b) (changeCoords A B C D u c)
      (changeCoords A B C D v d) (changeCoords A B C D w e) (changeCoords A B C D k f) =
      (s * t * u * v * w * k) ^ 5 * (A * D - B * C) ^ 15 * star a b c d e f := by
  simp only [star, bracket_change, quint_change]
  generalize A * D - B * C = h
  ring

theorem boundary_change (A B C D s t u v w k : R) (a b c d e f : R × R) :
    boundary (changeCoords A B C D s a) (changeCoords A B C D t b) (changeCoords A B C D u c)
      (changeCoords A B C D v d) (changeCoords A B C D w e) (changeCoords A B C D k f) =
      (s * t * u * v * w * k) ^ 15 * (A * D - B * C) ^ 45 * boundary a b c d e f := by
  simp only [boundary, star_change]
  generalize A * D - B * C = h
  ring

def chord (a b : R × R) : R × R × R :=
  (a.1 * b.1, a.1 * b.2 + a.2 * b.1, a.2 * b.2)

def determinant (r s t : R × R × R) : R :=
  r.1 * (s.2.1 * t.2.2 - s.2.2 * t.2.1) - r.2.1 * (s.1 * t.2.2 - s.2.2 * t.1) +
    r.2.2 * (s.1 * t.2.1 - s.2.1 * t.1)

def factor (a b c d e f : R × R) : R := determinant (chord a b) (chord c d) (chord e f)

theorem factor_brackets (a b c d e f : R × R) :
    factor a b c d e f =
      bracket a e * bracket b c * bracket d f + bracket a d * bracket b f * bracket c e := by
  simp only [factor, determinant, chord, bracket]
  ring

def three (a b c d e f : R × R) : R :=
  factor a b c d e f * factor a b c e d f * factor a b c f d e

def matchingProduct (a b c d e f : R × R) : R :=
  three a b c d e f *
  three a c b d e f *
  three a d b c e f *
  three a e b c d f *
  three a f b c d e

theorem factor_change (A B C D s t u v w k : R) (a b c d e f : R × R) :
    factor (changeCoords A B C D s a) (changeCoords A B C D t b) (changeCoords A B C D u c)
      (changeCoords A B C D v d) (changeCoords A B C D w e) (changeCoords A B C D k f) =
      (s * t * u * v * w * k) ^ 1 * (A * D - B * C) ^ 3 * factor a b c d e f := by
  simp only [factor_brackets, bracket_change]
  generalize A * D - B * C = h
  ring

theorem three_change (A B C D s t u v w k : R) (a b c d e f : R × R) :
    three (changeCoords A B C D s a) (changeCoords A B C D t b) (changeCoords A B C D u c)
      (changeCoords A B C D v d) (changeCoords A B C D w e) (changeCoords A B C D k f) =
      (s * t * u * v * w * k) ^ 3 * (A * D - B * C) ^ 9 * three a b c d e f := by
  simp only [three, factor_change]
  generalize A * D - B * C = h
  ring

theorem matchingProduct_change (A B C D s t u v w k : R) (a b c d e f : R × R) :
    matchingProduct (changeCoords A B C D s a) (changeCoords A B C D t b) (changeCoords A B C D u c)
      (changeCoords A B C D v d) (changeCoords A B C D w e) (changeCoords A B C D k f) =
      (s * t * u * v * w * k) ^ 15 * (A * D - B * C) ^ 45 * matchingProduct a b c d e f := by
  simp only [matchingProduct, three_change]
  generalize A * D - B * C = h
  ring

theorem frame_boundary (x y z : R) :
    boundary (0,1) (1,0) (1,1) (1,x) (1,y) (1,z) = SexticGrid.clearedBoundary x y z := by
  simp [boundary, star, quint, bracket, SexticGrid.clearedBoundary, neg_sub]

theorem frame_factor (m a b c d : R) :
    factor (0,1) (1,m) (1,a) (1,b) (1,c) (1,d) = (a-m)*(b-m) - (c-m)*(d-m) := by
  simp only [factor, determinant, chord]
  ring

theorem frame_three (m a b c d : R) :
    three (0,1) (1,m) (1,a) (1,b) (1,c) (1,d) = SexticGrid.threeMatchings m a b c d := by
  simp only [three, frame_factor, SexticGrid.threeMatchings]

theorem frame_matching (x y z : R) :
    matchingProduct (0,1) (1,0) (1,1) (1,x) (1,y) (1,z) = SexticGrid.matchingProduct x y z := by
  simp only [matchingProduct, frame_three, SexticGrid.matchingProduct]

theorem finite_identity {K : Type*} [Field K]
    (frameEq : ∀ x y z : K, SexticGrid.clearedBoundary x y z = 192 * SexticGrid.matchingProduct x y z)
    (a b c d e f : K) (hab : a ≠ b) (hac : a ≠ c) (hbc : b ≠ c)
    (had : a ≠ d) (hae : a ≠ e) (haf : a ≠ f) :
    boundary (1,a) (1,b) (1,c) (1,d) (1,e) (1,f) =
      192 * matchingProduct (1,a) (1,b) (1,c) (1,d) (1,e) (1,f) := by
  obtain ⟨A,B,C,D,s,t,u,v,w,k,x,y,z,hM,hs,ht,hu,hv,hw,hk,h0,h1,h2,h3,h4,h5⟩ :=
    SexticNormalize.normalizes a b c d e f hab hac hbc had hae haf
  change changeCoords A B C D s (1,a) = (0,1) at h0
  change changeCoords A B C D t (1,b) = (1,0) at h1
  change changeCoords A B C D u (1,c) = (1,1) at h2
  change changeCoords A B C D v (1,d) = (1,x) at h3
  change changeCoords A B C D w (1,e) = (1,y) at h4
  change changeCoords A B C D k (1,f) = (1,z) at h5
  have hb := boundary_change A B C D s t u v w k (1,a) (1,b) (1,c) (1,d) (1,e) (1,f)
  have hf := matchingProduct_change A B C D s t u v w k (1,a) (1,b) (1,c) (1,d) (1,e) (1,f)
  rw [h0,h1,h2,h3,h4,h5,frame_boundary] at hb
  rw [h0,h1,h2,h3,h4,h5,frame_matching] at hf
  let weight := (s*t*u*v*w*k)^15 * (A*D-B*C)^45
  have hn : weight ≠ 0 := by simp [weight, hs, ht, hu, hv, hw, hk, hM]
  apply mul_left_cancel₀ hn
  have he := frameEq x y z
  rw [hb, hf] at he
  calc
    _ = 192 * (weight * matchingProduct (1,a) (1,b) (1,c) (1,d) (1,e) (1,f)) := he
    _ = _ := by ring

theorem rational_finite (a b c d e f : ℚ) (hab : a ≠ b) (hac : a ≠ c) (hbc : b ≠ c)
    (had : a ≠ d) (hae : a ≠ e) (haf : a ≠ f) :
    boundary (1,a) (1,b) (1,c) (1,d) (1,e) (1,f) =
      192 * matchingProduct (1,a) (1,b) (1,c) (1,d) (1,e) (1,f) :=
  finite_identity SexticGrid.rational_frame_identity a b c d e f hab hac hbc had hae haf

end HomogeneousSix


/-! Conditional bridge from the six-point formula to the positive seven-point
identity. The classification of binary sextic invariants and the six-point
formula itself are upstream inputs. No nonzero constant is cancelled after
reducing the integer polynomial to a ring of positive characteristic. -/

namespace AlgebraicDeletion

variable {R : Type*} [CommRing R]

/-- Vandermonde with the factor later minus earlier for each pair. -/
def vand : List R → R
  | [] => 1
  | a :: xs => (xs.map (fun x => x - a)).prod * vand xs

private theorem reverseStar (a : R) (xs : List R) :
    (xs.map (fun x => x - a)).prod =
      (-1 : R) ^ xs.length * (xs.map (fun x => a - x)).prod := by
  induction xs with
  | nil => simp
  | cons b xs ih =>
    simp only [List.map_cons, List.prod_cons, List.length_cons, pow_succ]
    rw [ih]
    ring

/-- Removing an inserted point moves past precisely the suffix factors.
This division-free equality also holds at repeated points. -/
theorem vand_insert (a : R) (pre post : List R) :
    vand (pre ++ a :: post) =
      (-1 : R) ^ post.length * ((pre ++ post).map (fun x => a - x)).prod *
        vand (pre ++ post) := by
  induction pre with
  | nil =>
    simp only [List.nil_append, vand]
    rw [reverseStar]
  | cons b xs ih =>
    simp only [List.cons_append, vand, List.map_append, List.map_cons,
      List.prod_append, List.prod_cons] at ih ⊢
    rw [ih]
    ring

/-- Clear the seven denominators simultaneously. The six-point equality
is used seven times through hSix. The alternating boundary hBoundary is
the identity proved for arbitrary five-argument functions in
DeletionBoundary.lean. Signs are encoded by Fin 7, starting with +. -/
theorem positive_of_boundary {K : Type*} [Field K] [CharZero K]
    (v : K) (small d f b : Fin 7 → K)
    (hVand : ∀ i, d i * small i = (-1 : K) ^ i.val * v)
    (hSix : ∀ i, small i ^ 3 * b i = 192 * f i)
    (hBoundary : ∑ i, (-1 : K) ^ i.val * b i = 0) :
    ∑ i, d i ^ 3 * f i = 0 := by
  have h : (192 : K) * (∑ i, d i ^ 3 * f i) = 0 := by
    calc
      (192 : K) * (∑ i, d i ^ 3 * f i) =
          ∑ i, d i ^ 3 * (192 * f i) := by
            rw [Finset.mul_sum]
            apply Finset.sum_congr rfl
            intro i hi
            ring
      _ = ∑ i, v ^ 3 * ((-1 : K) ^ i.val * b i) := by
            apply Finset.sum_congr rfl
            intro i hi
            have hs : ((-1 : K) ^ i.val) ^ 3 = (-1 : K) ^ i.val := by
              fin_cases i <;> norm_num
            calc
              d i ^ 3 * (192 * f i) = (d i * small i) ^ 3 * b i := by
                rw [← hSix i]
                ring
              _ = v ^ 3 * ((-1 : K) ^ i.val * b i) := by
                rw [hVand i, mul_pow, hs]
                ring
      _ = 0 := by rw [← Finset.mul_sum, hBoundary, mul_zero]
  exact (mul_eq_zero.mp h).resolve_left (by norm_num)

/-- On lists, alternating deletion of all positions can be written by
summing the first deletion and subtracting the boundary on the tail. -/
def boundary {X : Type*} (h : List X → R) (xs : List X) : R :=
  match xs with
  | [] => 0
  | a :: ys => h ys - boundary (fun zs => h (a :: zs)) ys

private theorem boundary_sub {X : Type*} (h k : List X → R) (xs : List X) :
    boundary (fun ys => h ys - k ys) xs = boundary h xs - boundary k xs := by
  induction xs generalizing h k with
  | nil => simp [boundary]
  | cons a xs ih =>
    simp only [boundary]
    rw [ih (fun ys => h (a :: ys)) (fun ys => k (a :: ys))]
    abel

theorem boundary_twice {X : Type*} (h : List X → R) (xs : List X) :
    boundary (boundary h) xs = 0 := by
  induction xs generalizing h with
  | nil => rfl
  | cons a xs ih =>
    change boundary h xs -
      boundary (fun ys => h ys - boundary (fun zs => h (a :: zs)) ys) xs = 0
    rw [boundary_sub, ih]
    abel

def seven {X : Type*} (x : Fin 7 → X) : List X :=
  [x 0, x 1, x 2, x 3, x 4, x 5, x 6]

def face {X : Type*} (x : Fin 7 → X) (i : Fin 7) : List X :=
  (seven x).take i.val ++ (seven x).drop (i.val + 1)

def differenceProduct (x : Fin 7 → R) (i : Fin 7) : R :=
  ((face x i).map (fun y => x i - y)).prod

private theorem face_boundary {X : Type*} (h : List X → R) (x : Fin 7 → X) :
    (∑ i : Fin 7, (-1 : R) ^ i.val * h (face x i)) = boundary h (seven x) := by
  simp [Fin.sum_univ_succ, face, seven, boundary] <;> ring

private theorem face_vand (x : Fin 7 → R) (i : Fin 7) :
    differenceProduct x i * vand (face x i) = (-1 : R) ^ i.val * vand (seven x) := by
  have h := vand_insert (x i) ((seven x).take i.val) ((seven x).drop (i.val + 1))
  have hlist : (seven x).take i.val ++ x i :: (seven x).drop (i.val + 1) = seven x := by
    fin_cases i <;> rfl
  have hsign : (-1 : R) ^ ((seven x).drop (i.val + 1)).length = (-1 : R) ^ i.val := by
    fin_cases i <;> norm_num [seven]
  rw [hlist, hsign] at h
  change vand (seven x) = (-1 : R) ^ i.val * differenceProduct x i * vand (face x i) at h
  have hpair : (-1 : R) ^ i.val * (-1 : R) ^ i.val = 1 := by
    fin_cases i <;> norm_num
  calc
    _ = ((-1 : R) ^ i.val * (-1 : R) ^ i.val) *
          (differenceProduct x i * vand (face x i)) := by rw [hpair, one_mul]
    _ = _ := by rw [h]; ring

/-- On a specific septuple only the six-point formula at its seven faces
is assumed. No distinctness and no cancellation of a Vandermonde is needed
for this implication. Take H to be the cube of the quintet function. -/
theorem positive_seven {K : Type*} [Field K] [CharZero K]
    (x : Fin 7 → K) (F H : List K → K)
    (hSix : ∀ i, vand (face x i) ^ 3 * boundary H (face x i) = 192 * F (face x i)) :
    ∑ i, differenceProduct x i ^ 3 * F (face x i) = 0 := by
  apply positive_of_boundary (vand (seven x)) (fun i => vand (face x i))
    (differenceProduct x) (fun i => F (face x i)) (fun i => boundary H (face x i))
  · exact face_vand x
  · exact hSix
  · rw [face_boundary]
    exact boundary_twice H (seven x)

/-- An integer polynomial zero after coefficient extension to Q vanishes
on all tuples over every commutative ring, including characteristics 2,3. -/
theorem specialize_integer_polynomial {ι S : Type*} [CommRing S]
    (p : MvPolynomial ι ℤ)
    (hq : MvPolynomial.map (Int.castRingHom ℚ) p = 0) (x : ι → S) :
    MvPolynomial.eval₂Hom (Int.castRingHom S) x p = 0 := by
  have hinj : Function.Injective (Int.castRingHom ℚ) := by
    intro a b hab
    change (a : ℚ) = (b : ℚ) at hab
    exact_mod_cast hab
  have hp : p = 0 := by
    apply MvPolynomial.map_injective (Int.castRingHom ℚ) hinj
    simpa using hq
  simp [hp]

/-- Apply positive_seven in the rational function field on seven generic
parameters. This last descent step specializes the resulting integral
polynomial identity even when 192 vanishes in the target ring. -/
theorem specialize_from_fraction_field {S : Type*} [CommRing S]
    (p : MvPolynomial (Fin 7) ℤ) (x : Fin 7 → S)
    (hq : algebraMap (MvPolynomial (Fin 7) ℚ) (FractionRing (MvPolynomial (Fin 7) ℚ))
      (MvPolynomial.map (Int.castRingHom ℚ) p) = 0) :
    MvPolynomial.eval₂Hom (Int.castRingHom S) x p = 0 := by
  refine specialize_integer_polynomial p ?_ x
  apply IsFractionRing.injective (MvPolynomial (Fin 7) ℚ) (FractionRing (MvPolynomial (Fin 7) ℚ))
  simpa using hq

abbrev Integral := MvPolynomial (Fin 7) ℤ
abbrev RationalCoeffs := MvPolynomial (Fin 7) ℚ
abbrev RationalFunctions := FractionRing RationalCoeffs

noncomputable def coefficientLift : Integral →+* RationalFunctions :=
  (algebraMap RationalCoeffs RationalFunctions).comp (MvPolynomial.map (Int.castRingHom ℚ))

noncomputable def genericPoints (i : Fin 7) : RationalFunctions :=
  coefficientLift (MvPolynomial.X i)

private theorem map_differenceProduct {S : Type*} [CommRing S] (φ : R →+* S)
    (x : Fin 7 → R) (i : Fin 7) :
    φ (differenceProduct x i) = differenceProduct (fun j => φ (x j)) i := by
  fin_cases i <;> simp [differenceProduct, face, seven]

/-- Take f i to be the integral matching product on the i-th deletion.
One six-point identity on each generic deletion suffices to specialize the
actual positive weighted sum into every commutative ring. -/
theorem universal_positive_seven {S : Type*} [CommRing S]
    (f : Fin 7 → Integral) (H : List RationalFunctions → RationalFunctions)
    (hSix : ∀ i, vand (face genericPoints i) ^ 3 * boundary H (face genericPoints i) =
      192 * coefficientLift (f i)) (x : Fin 7 → S) :
    MvPolynomial.eval₂Hom (Int.castRingHom S) x
      (∑ i, differenceProduct (fun j : Fin 7 => (MvPolynomial.X j : Integral)) i ^ 3 * f i) = 0 := by
  apply specialize_from_fraction_field
  change coefficientLift (∑ i, differenceProduct
    (fun j : Fin 7 => (MvPolynomial.X j : Integral)) i ^ 3 * f i) = 0
  simp only [map_sum, map_mul, map_pow, map_differenceProduct]
  apply positive_of_boundary (vand (seven genericPoints)) (fun i => vand (face genericPoints i))
    (differenceProduct genericPoints) (fun i => coefficientLift (f i))
    (fun i => boundary H (face genericPoints i))
  · exact face_vand genericPoints
  · exact hSix
  · rw [face_boundary]
    exact boundary_twice H (seven genericPoints)

end AlgebraicDeletion


/-! Clear the cubed Vandermonde in alternating deletion of a list. A
deletion term becomes the positive cube of the product of outward
differences (other minus deleted) times the numerator on that face. -/

namespace ClearFaceDenominators

open AlgebraicDeletion

variable {K : Type*} [Field K]

private theorem product_ne (a : K) (xs : List K) (h : a ∉ xs) :
    (xs.map (fun x => x - a)).prod ≠ 0 := by
  induction xs with
  | nil => simp
  | cons b xs ih =>
    simp only [List.mem_cons, not_or] at h
    exact mul_ne_zero (sub_ne_zero.mpr (fun hb => h.1 hb.symm)) (ih h.2)

theorem vand_ne (xs : List K) (h : xs.Nodup) : vand xs ≠ 0 := by
  induction xs with
  | nil => simp [vand]
  | cons a xs ih =>
    obtain ⟨ha, hx⟩ := List.nodup_cons.mp h
    exact mul_ne_zero (product_ne a xs ha) (ih hx)

private theorem delete_nodup (a : K) (pre post : List K)
    (h : (pre ++ a :: post).Nodup) : (pre ++ post).Nodup := by
  induction pre with
  | nil => exact (List.nodup_cons.mp h).2
  | cons b pre ih =>
    simp only [List.cons_append, List.nodup_cons] at h ⊢
    refine ⟨?_, ih h.2⟩
    intro hb
    apply h.1
    rcases List.mem_append.mp hb with hh | hh
    · exact List.mem_append.mpr (Or.inl hh)
    · exact List.mem_append.mpr (Or.inr (List.mem_cons_of_mem _ hh))

private theorem vand_forward (a : K) (pre post : List K) :
    vand (pre ++ a :: post) = (-1 : K) ^ pre.length *
      ((pre ++ post).map (fun x => x - a)).prod * vand (pre ++ post) := by
  induction pre with
  | nil => simp [vand]
  | cons b xs ih =>
    simp only [List.cons_append, vand, List.map_append, List.map_cons,
      List.prod_append, List.prod_cons, List.length_cons, pow_succ] at ih ⊢
    rw [ih]
    ring

def cubeQuotient (J : List K → K) (xs : List K) : K :=
  (J xs / vand xs) ^ 3

def star (J : List K → K) (a : K) (face : List K) : K :=
  (face.map (fun x => x - a)).prod * J face

def cleared (J : List K → K) (pre post : List K) : K :=
  match post with
  | [] => 0
  | a :: xs => star J a (pre ++ xs) ^ 3 + cleared J (pre ++ [a]) xs

private theorem one_face (J : List K → K) (a : K) (pre post : List K)
    (h : (pre ++ a :: post).Nodup) :
    ((-1 : K) ^ pre.length * vand (pre ++ a :: post) ^ 3) *
        cubeQuotient J (pre ++ post) = star J a (pre ++ post) ^ 3 := by
  have hv := vand_ne _ (delete_nodup a pre post h)
  have hs : ((-1 : K) ^ pre.length) ^ 2 = 1 := by
    rw [← pow_mul, Nat.mul_comm, pow_mul]
    simp
  have hr : vand (pre ++ a :: post) * (J (pre ++ post) / vand (pre ++ post)) =
      (-1 : K) ^ pre.length * star J a (pre ++ post) := by
    rw [vand_forward]
    unfold star
    field_simp [hv] <;> ring
  unfold cubeQuotient
  rw [mul_assoc, ← mul_pow, hr, mul_pow]
  calc
    _ = (((-1 : K) ^ pre.length) ^ 2) ^ 2 * star J a (pre ++ post) ^ 3 := by ring
    _ = _ := by rw [hs]; simp

private theorem clear_with_prefix (J : List K → K) (pre post : List K)
    (h : (pre ++ post).Nodup) :
    ((-1 : K) ^ pre.length * vand (pre ++ post) ^ 3) *
      boundary (fun ys => cubeQuotient J (pre ++ ys)) post = cleared J pre post := by
  induction post generalizing pre with
  | nil => simp [boundary, cleared]
  | cons a post ih =>
    have tailEq := ih (pre ++ [a]) (by simpa [List.append_assoc] using h)
    have first := one_face J a pre post h
    simp only [List.append_assoc, List.cons_append, List.nil_append,
      List.length_append, List.length_cons, List.length_nil, Nat.add_zero, pow_succ] at tailEq
    simp only [boundary, cleared]
    rw [← first, ← tailEq]
    ring

theorem clear_all (J : List K → K) (xs : List K) (h : xs.Nodup) :
    vand xs ^ 3 * boundary (cubeQuotient J) xs = cleared J [] xs := by
  simpa using clear_with_prefix J [] xs h

end ClearFaceDenominators


/-! Identification of the rational five-point cochain with the finite
affine chart of the homogeneous six-point boundary. -/

namespace SixBoundary

variable {K : Type*} [Field K]

def numerator : List K → K
  | [a, b, c, d, e] => HomogeneousSix.quint (1,a) (1,b) (1,c) (1,d) (1,e)
  | _ => 0

def H : List K → K := ClearFaceDenominators.cubeQuotient numerator

theorem affine_boundary (a b c d e f : K) (hn : [a,b,c,d,e,f].Nodup) :
    AlgebraicDeletion.vand [a,b,c,d,e,f] ^ 3 *
      AlgebraicDeletion.boundary H [a,b,c,d,e,f] =
        HomogeneousSix.boundary (1,a) (1,b) (1,c) (1,d) (1,e) (1,f) := by
  unfold H
  rw [ClearFaceDenominators.clear_all _ _ hn]
  simp [ClearFaceDenominators.cleared, ClearFaceDenominators.star,
    numerator, HomogeneousSix.boundary, HomogeneousSix.star, HomogeneousSix.bracket,
    mul_assoc, add_assoc]

end SixBoundary


namespace SevenConic

open AlgebraicDeletion

/-- The fifteen determinant factors from the six retained affine parameters. -/
def sixProduct {R : Type*} [CommRing R] : List R → R
  | [a,b,c,d,e,f] => HomogeneousSix.matchingProduct (1,a) (1,b) (1,c) (1,d) (1,e) (1,f)
  | _ => 0

def deletedProduct {R : Type*} [CommRing R] (x : Fin 7 → R) (i : Fin 7) : R :=
  sixProduct (face x i)

private theorem map_factor {R S : Type*} [CommRing R] [CommRing S] (φ : R →+* S)
    (a b c d e f : R) :
    φ (HomogeneousSix.factor (1,a) (1,b) (1,c) (1,d) (1,e) (1,f)) =
      HomogeneousSix.factor (1,φ a) (1,φ b) (1,φ c) (1,φ d) (1,φ e) (1,φ f) := by
  simp [HomogeneousSix.factor, HomogeneousSix.determinant, HomogeneousSix.chord]

private theorem map_three {R S : Type*} [CommRing R] [CommRing S] (φ : R →+* S)
    (a b c d e f : R) :
    φ (HomogeneousSix.three (1,a) (1,b) (1,c) (1,d) (1,e) (1,f)) =
      HomogeneousSix.three (1,φ a) (1,φ b) (1,φ c) (1,φ d) (1,φ e) (1,φ f) := by
  simp only [HomogeneousSix.three, map_mul, map_factor]

private theorem map_matching {R S : Type*} [CommRing R] [CommRing S] (φ : R →+* S)
    (a b c d e f : R) :
    φ (HomogeneousSix.matchingProduct (1,a) (1,b) (1,c) (1,d) (1,e) (1,f)) =
      HomogeneousSix.matchingProduct (1,φ a) (1,φ b) (1,φ c) (1,φ d) (1,φ e) (1,φ f) := by
  simp only [HomogeneousSix.matchingProduct, map_mul, map_three]

theorem map_deletedProduct {R S : Type*} [CommRing R] [CommRing S] (φ : R →+* S)
    (x : Fin 7 → R) (i : Fin 7) :
    φ (deletedProduct x i) = deletedProduct (fun j => φ (x j)) i := by
  fin_cases i <;> exact map_matching φ _ _ _ _ _ _

private theorem map_starProduct {R S : Type*} [CommRing R] [CommRing S] (φ : R →+* S)
    (x : Fin 7 → R) (i : Fin 7) :
    φ (differenceProduct x i) = differenceProduct (fun j => φ (x j)) i := by
  fin_cases i <;> simp [differenceProduct, face, seven]

theorem genericPoints_injective : Function.Injective genericPoints := by
  intro i j hij
  have h : (MvPolynomial.X i : RationalCoeffs) = MvPolynomial.X j := by
    apply IsFractionRing.injective RationalCoeffs RationalFunctions
    simpa only [AlgebraicDeletion.genericPoints, AlgebraicDeletion.coefficientLift,
      RingHom.comp_apply, MvPolynomial.map_X] using hij
  by_contra hn
  let g : Fin 7 → ℚ := fun k => if k = i then 0 else 1
  have he := congrArg (MvPolynomial.eval g) h
  simpa [g, Ne.symm hn] using he

private theorem six_on_face {K : Type*} [Field K] (x : Fin 7 → K) (hin : Function.Injective x)
    (i : Fin 7) : vand (face x i) ^ 3 * AlgebraicDeletion.boundary SixBoundary.H (face x i) =
    192 * deletedProduct x i := by
  have onSix (a b c d e f : K) (hn : [a,b,c,d,e,f].Nodup) :
      vand [a,b,c,d,e,f] ^ 3 * AlgebraicDeletion.boundary SixBoundary.H [a,b,c,d,e,f] =
        192 * sixProduct [a,b,c,d,e,f] := by
    rw [SixBoundary.affine_boundary a b c d e f hn]
    apply HomogeneousSix.finite_identity SexticGrid.ring_frame_identity
    all_goals simp at hn; tauto
  fin_cases i <;> apply onSix <;> simp [hin.eq_iff] <;> decide

/-- A polynomial identity for concrete matching products, valid even at repeated labels. -/
theorem seven_identity {R : Type*} [CommRing R] (x : Fin 7 → R) :
    ∑ i : Fin 7, differenceProduct x i ^ 3 * deletedProduct x i = 0 := by
  let X : Fin 7 → Integral := fun i => MvPolynomial.X i
  have hSix (i : Fin 7) :
      vand (face genericPoints i) ^ 3 * AlgebraicDeletion.boundary SixBoundary.H (face genericPoints i) =
        192 * coefficientLift (deletedProduct X i) := by
    rw [map_deletedProduct]
    exact six_on_face genericPoints genericPoints_injective i
  have h := universal_positive_seven (deletedProduct X) SixBoundary.H hSix x
  simpa only [X, map_sum, map_mul, map_pow, map_starProduct, map_deletedProduct,
    MvPolynomial.eval₂Hom_X'] using h

/-- If the other six deletions each have a vanishing determinant, so does this deletion. -/
theorem six_implies_seven {K : Type*} [Field K] (x : Fin 7 → K) (hin : Function.Injective x)
    (i : Fin 7) (h : ∀ j, j ≠ i → deletedProduct x j = 0) : deletedProduct x i = 0 := by
  classical
  have hn : differenceProduct x i ≠ 0 := by
    fin_cases i <;> simp [differenceProduct, face, seven, mul_ne_zero, sub_ne_zero, hin.eq_iff] <;> decide
  have he := seven_identity x
  rw [Finset.sum_eq_single i] at he
  · exact (mul_eq_zero.mp he).resolve_left (pow_ne_zero 3 hn)
  · intro j _ hji
    simp [h j hji]
  · simp

end SevenConic


/- Verified baseline S-01372 by @ecdlp-lead. Apache-2.0. The original import is consolidated above. -/


namespace ConicIncidence

/-- The fifteen perfect matchings of `Fin 6`, listed as sequences `(a,b,c,d,e,f)` meaning pairs `{a,b},{c,d},{e,f}`. -/
def mt : Fin 15 → Fin 6 → Fin 6 := ![
  ![0,1,2,3,4,5], ![0,1,2,4,3,5], ![0,1,2,5,3,4],
  ![0,2,1,3,4,5], ![0,2,1,4,3,5], ![0,2,1,5,3,4],
  ![0,3,1,2,4,5], ![0,3,1,4,2,5], ![0,3,1,5,2,4],
  ![0,4,1,2,3,5], ![0,4,1,3,2,5], ![0,4,1,5,2,3],
  ![0,5,1,2,3,4], ![0,5,1,3,2,4], ![0,5,1,4,2,3]]

/-- `i` and `j` are the two members of one of the three pairs of matching `k`. -/
def Part (k : Fin 15) (i j : Fin 6) : Prop :=
  (i = mt k 0 ∧ j = mt k 1) ∨ (i = mt k 1 ∧ j = mt k 0) ∨
  (i = mt k 2 ∧ j = mt k 3) ∨ (i = mt k 3 ∧ j = mt k 2) ∨
  (i = mt k 4 ∧ j = mt k 5) ∨ (i = mt k 5 ∧ j = mt k 4)

instance (k : Fin 15) (i j : Fin 6) : Decidable (Part k i j) := by unfold Part; infer_instance

theorem mt_valid : ∀ k : Fin 15, Function.Bijective (mt k) := by decide


private def secondStart (p : Fin 6) : Fin 6 := if p = 1 then 2 else 1

private theorem secondStart_ne : ∀ p : Fin 6, secondStart p ≠ 0 ∧ secondStart p ≠ p := by
  decide

private theorem matching_prefix : ∀ p b : Fin 6,
    p ≠ 0 → b ≠ 0 → b ≠ p → b ≠ secondStart p →
    ∃ k : Fin 15, mt k 0 = 0 ∧ mt k 1 = p ∧ mt k 2 = secondStart p ∧ mt k 3 = b := by
  decide

private theorem last_index : ∀ a : Fin 6, a ≠ 0 → a ≠ 1 → a ≠ 2 → a ≠ 3 → a ≠ 4 → a = 5 := by
  decide

private theorem matching_of_two_pairs (k : Fin 15) (σ : Fin 6 → Fin 6)
    (hinv : ∀ i, σ (σ i) = i) (hfix : ∀ i, σ i ≠ i)
    (h01 : σ (mt k 0) = mt k 1) (h23 : σ (mt k 2) = mt k 3) :
    ∀ i, Part k i (σ i) := by
  have h10 : σ (mt k 1) = mt k 0 := by simpa only [h01] using hinv (mt k 0)
  have h32 : σ (mt k 3) = mt k 2 := by simpa only [h23] using hinv (mt k 2)
  have hinj : Function.Injective σ := by
    intro a b hab
    simpa only [hinv] using congrArg σ hab
  have hne {a b : Fin 6} (hab : σ (mt k a) = mt k b) (ha : a ≠ 4) :
      σ (mt k 4) ≠ mt k b := by
    intro h
    exact ha ((mt_valid k).1 (hinj (hab.trans h.symm)))
  obtain ⟨a, ha⟩ := (mt_valid k).2 (σ (mt k 4))
  have ha0 : a ≠ 0 := fun h => hne (a := 1) (b := 0) h10 (by decide) (ha.symm.trans (congrArg (mt k) h))
  have ha1 : a ≠ 1 := fun h => hne (a := 0) (b := 1) h01 (by decide) (ha.symm.trans (congrArg (mt k) h))
  have ha2 : a ≠ 2 := fun h => hne (a := 3) (b := 2) h32 (by decide) (ha.symm.trans (congrArg (mt k) h))
  have ha3 : a ≠ 3 := fun h => hne (a := 2) (b := 3) h23 (by decide) (ha.symm.trans (congrArg (mt k) h))
  have ha4 : a ≠ 4 := fun h => hfix _ (ha.symm.trans (congrArg (mt k) h))
  have h45 : σ (mt k 4) = mt k 5 := ha.symm.trans (congrArg (mt k) (last_index a ha0 ha1 ha2 ha3 ha4))
  have h54 : σ (mt k 5) = mt k 4 := by simpa only [h45] using hinv (mt k 4)
  intro i
  obtain ⟨b, rfl⟩ := (mt_valid k).2 i
  unfold Part
  fin_cases b
  · exact Or.inl ⟨rfl, h01⟩
  · exact Or.inr (Or.inl ⟨rfl, h10⟩)
  · exact Or.inr (Or.inr (Or.inl ⟨rfl, h23⟩))
  · exact Or.inr (Or.inr (Or.inr (Or.inl ⟨rfl, h32⟩)))
  · exact Or.inr (Or.inr (Or.inr (Or.inr (Or.inl ⟨rfl, h45⟩))))
  · exact Or.inr (Or.inr (Or.inr (Or.inr (Or.inr ⟨rfl, h54⟩))))

theorem mt_cover (σ : Fin 6 → Fin 6) (hinv : ∀ i, σ (σ i) = i) (hfix : ∀ i, σ i ≠ i) :
    ∃ k : Fin 15, ∀ i, Part k i (σ i) := by
  let a := secondStart (σ 0)
  have ha0 : a ≠ 0 := (secondStart_ne (σ 0)).1
  have hap : a ≠ σ 0 := (secondStart_ne (σ 0)).2
  have hinj : Function.Injective σ := by
    intro x y hxy
    simpa only [hinv] using congrArg σ hxy
  have hb0 : σ a ≠ 0 := by
    intro hb
    exact hap (hinj (hb.trans (hinv 0).symm))
  have hbp : σ a ≠ σ 0 := fun h => ha0 (hinj h)
  obtain ⟨k, hk0, hk1, hk2, hk3⟩ := matching_prefix (σ 0) (σ a) (hfix 0) hb0 hbp (hfix a)
  refine ⟨k, matching_of_two_pairs k σ hinv hfix ?_ ?_⟩
  · rw [hk0, hk1]
  · rw [hk2, hk3]


/-- The involution of `Fin 6` swapping the members of each pair of matching `k`. -/
def sg (k : Fin 15) (i : Fin 6) : Fin 6 :=
  if i = mt k 0 then mt k 1 else if i = mt k 1 then mt k 0 else
  if i = mt k 2 then mt k 3 else if i = mt k 3 then mt k 2 else
  if i = mt k 4 then mt k 5 else if i = mt k 5 then mt k 4 else i

theorem sg_inv : ∀ k i, sg k (sg k i) = i := by decide
theorem sg_fix : ∀ k i, sg k i ≠ i := by decide
theorem sg_part : ∀ k i, Part k i (sg k i) := by decide
theorem part_unique : ∀ k i j j', Part k i j → Part k i j' → j = j' := by decide
theorem part_symm : ∀ k i j, Part k i j → Part k j i := by decide

section Geometry

variable {K : Type*} [Field K]

/-- Value at the center `(X:Y:Z)` of the secant through the conic points with homogeneous parameters
`(s:t)` and `(u:v)`; the secant has coefficient vector `(t v, -(s v + t u), s u)`. -/
def inc (s t u v X Y Z : K) : K := t * v * X - (s * v + t * u) * Y + s * u * Z

theorem inc_symm (s t u v X Y Z : K) : inc s t u v X Y Z = inc u v s t X Y Z := by
  unfold inc; ring

theorem inc_scale (l m s t u v X Y Z : K) :
    inc (l * s) (l * t) (m * u) (m * v) X Y Z = l * m * inc s t u v X Y Z := by
  unfold inc; ring

/-- The secant evaluated at a conic point `(r^2 : r q : q^2)`. -/
theorem inc_conic (s t u v r q : K) :
    inc s t u v (r ^ 2) (r * q) (q ^ 2) = (t * r - s * q) * (v * r - u * q) := by
  unfold inc; ring

theorem cross_zero {s t u v r q : K} (hr : r ≠ 0 ∨ q ≠ 0)
    (h1 : t * r - s * q = 0) (h2 : v * r - u * q = 0) : s * v - t * u = 0 := by
  rcases hr with hr | hq
  · have h : (s * v - t * u) * r = 0 := by linear_combination s * h2 - u * h1
    rcases mul_eq_zero.mp h with h | h
    · exact h
    · exact absurd h hr
  · have h : (s * v - t * u) * q = 0 := by linear_combination t * h2 - v * h1
    rcases mul_eq_zero.mp h with h | h
    · exact h
    · exact absurd h hq

/-- Every nonzero point of the conic `X Z = Y^2` is a scalar multiple of some `(r^2, r q, q^2)`. -/
theorem conic_param {X Y Z : K} (h : X * Z = Y ^ 2) (hO : ¬ (X = 0 ∧ Y = 0 ∧ Z = 0)) :
    ∃ r q c : K, (r ≠ 0 ∨ q ≠ 0) ∧ X = c * r ^ 2 ∧ Y = c * (r * q) ∧ Z = c * q ^ 2 := by
  by_cases hX : X = 0
  · have hY : Y = 0 := by
      have : Y ^ 2 = 0 := by rw [← h, hX]; ring
      exact pow_eq_zero_iff (two_ne_zero) |>.mp this
    have hZ : Z ≠ 0 := fun hZ => hO ⟨hX, hY, hZ⟩
    exact ⟨0, 1, Z, Or.inr one_ne_zero, by rw [hX]; ring, by rw [hY]; ring, by ring⟩
  · refine ⟨X, Y, X⁻¹, Or.inl hX, ?_, ?_, ?_⟩
    · field_simp
    · field_simp
    · field_simp; linear_combination h

/-- Secant vector of the pair `{i, j}`. -/
def chordVec (s t : Fin 6 → K) (i j : Fin 6) : Fin 3 → K :=
  ![t i * t j, -(s i * t j + t i * s j), s i * s j]

theorem chordVec_dot (s t : Fin 6 → K) (i j : Fin 6) (X Y Z : K) :
    chordVec s t i j ⬝ᵥ ![X, Y, Z] = inc (s i) (t i) (s j) (t j) X Y Z := by
  simp [chordVec, inc, dotProduct, Fin.sum_univ_three]
  ring

/-- Matrix whose rows are the secant vectors of the three pairs `{a,b}`, `{c,d}`, `{e,f}`. -/
def chordMat (s t : Fin 6 → K) (a b c d e f : Fin 6) : Matrix (Fin 3) (Fin 3) K :=
  Matrix.of ![chordVec s t a b, chordVec s t c d, chordVec s t e f]

/-- Homogeneous parameters of six pairwise distinct points of the projective line. -/
def Distinct6 (s t : Fin 6 → K) : Prop := ∀ i j, i ≠ j → s i * t j - t i * s j ≠ 0

/-- Pair lemma, every field: the determinant of three secants vanishes iff the secants meet in a point
off the conic (distinctness of the endpoints of two of the pairs is all that is used). -/
theorem pair_lemma (s t : Fin 6 → K) (hd : Distinct6 s t) (a b c d e f : Fin 6)
    (hac : a ≠ c) (had : a ≠ d) (hbc : b ≠ c) (hbd : b ≠ d) :
    (chordMat s t a b c d e f).det = 0 ↔
      ∃ X Y Z : K, X * Z - Y ^ 2 ≠ 0 ∧ inc (s a) (t a) (s b) (t b) X Y Z = 0 ∧
        inc (s c) (t c) (s d) (t d) X Y Z = 0 ∧ inc (s e) (t e) (s f) (t f) X Y Z = 0 := by
  have hmul : ∀ v : Fin 3 → K, (chordMat s t a b c d e f).mulVec v =
      ![chordVec s t a b ⬝ᵥ v, chordVec s t c d ⬝ᵥ v, chordVec s t e f ⬝ᵥ v] := by
    intro v
    funext i
    fin_cases i <;> rfl
  have hv : ∀ v : Fin 3 → K, v = ![v 0, v 1, v 2] := by
    intro v; funext i; fin_cases i <;> rfl
  constructor
  · intro hdet
    obtain ⟨v, hv0, hvm⟩ := Matrix.exists_mulVec_eq_zero_iff.mpr hdet
    rw [hmul, hv v] at hvm
    simp only [chordVec_dot] at hvm
    have h1 : inc (s a) (t a) (s b) (t b) (v 0) (v 1) (v 2) = 0 := congrFun hvm 0
    have h2 : inc (s c) (t c) (s d) (t d) (v 0) (v 1) (v 2) = 0 := congrFun hvm 1
    have h3 : inc (s e) (t e) (s f) (t f) (v 0) (v 1) (v 2) = 0 := congrFun hvm 2
    refine ⟨v 0, v 1, v 2, ?_, h1, h2, h3⟩
    intro hoff
    have hoff' : v 0 * v 2 = v 1 ^ 2 := by linear_combination hoff
    have hnz : ¬ (v 0 = 0 ∧ v 1 = 0 ∧ v 2 = 0) := by
      rintro ⟨e0, e1, e2⟩
      apply hv0
      funext i; fin_cases i <;> simp [e0, e1, e2]
    obtain ⟨r, q, m, hrq, hX, hY, hZ⟩ := conic_param hoff' hnz
    have hc : m ≠ 0 := by
      rintro rfl
      exact hnz ⟨by simpa using hX, by simpa using hY, by simpa using hZ⟩
    have hline : ∀ x y : Fin 6, inc (s x) (t x) (s y) (t y) (v 0) (v 1) (v 2) = 0 →
        (t x * r - s x * q) * (t y * r - s y * q) = 0 := by
      intro x y h
      rw [hX, hY, hZ] at h
      have : inc (s x) (t x) (s y) (t y) (m * r ^ 2) (m * (r * q)) (m * q ^ 2) =
          m * inc (s x) (t x) (s y) (t y) (r ^ 2) (r * q) (q ^ 2) := by unfold inc; ring
      rw [this, inc_conic] at h
      rcases mul_eq_zero.mp h with h | h
      · exact absurd h hc
      · exact h
    have e1 := hline a b h1
    have e2 := hline c d h2
    have key : ∀ x y : Fin 6, x ≠ y → t x * r - s x * q = 0 → t y * r - s y * q = 0 → False := by
      intro x y hxy hx hy
      exact hd x y hxy (cross_zero hrq hx hy)
    rcases mul_eq_zero.mp e1 with e1 | e1 <;> rcases mul_eq_zero.mp e2 with e2 | e2
    · exact key a c hac e1 e2
    · exact key a d had e1 e2
    · exact key b c hbc e1 e2
    · exact key b d hbd e1 e2
  · rintro ⟨X, Y, Z, hoff, h1, h2, h3⟩
    apply Matrix.exists_mulVec_eq_zero_iff.mp
    refine ⟨![X, Y, Z], ?_, ?_⟩
    · intro h0
      apply hoff
      have e0 := congrFun h0 0
      have e1 := congrFun h0 1
      have e2 := congrFun h0 2
      simp at e0 e1 e2
      rw [e0, e1, e2]; ring
    · rw [hmul]
      simp only [chordVec_dot]
      funext i
      fin_cases i <;> simp [h1, h2, h3]

/-- Determinant attached to the `k`-th of the fifteen matchings. -/
def detK (s t : Fin 6 → K) (k : Fin 15) : K :=
  (chordMat s t (mt k 0) (mt k 1) (mt k 2) (mt k 3) (mt k 4) (mt k 5)).det

/-- The geometric incidence statement: some partition of the six points into three pairs has its three
secants meeting at a point off the conic (hence nonzero). -/
def Concurrent (s t : Fin 6 → K) : Prop :=
  ∃ σ : Fin 6 → Fin 6, (∀ i, σ (σ i) = i) ∧ (∀ i, σ i ≠ i) ∧
    ∃ X Y Z : K, X * Z - Y ^ 2 ≠ 0 ∧ ∀ i, inc (s i) (t i) (s (σ i)) (t (σ i)) X Y Z = 0

theorem detK_iff (s t : Fin 6 → K) (hd : Distinct6 s t) (k : Fin 15) :
    detK s t k = 0 ↔ ∃ X Y Z : K, X * Z - Y ^ 2 ≠ 0 ∧
      ∀ i j, Part k i j → inc (s i) (t i) (s j) (t j) X Y Z = 0 := by
  have hinj := (mt_valid k).1
  have hac : mt k 0 ≠ mt k 2 := fun h => absurd (hinj h) (by decide)
  have had : mt k 0 ≠ mt k 3 := fun h => absurd (hinj h) (by decide)
  have hbc : mt k 1 ≠ mt k 2 := fun h => absurd (hinj h) (by decide)
  have hbd : mt k 1 ≠ mt k 3 := fun h => absurd (hinj h) (by decide)
  unfold detK
  rw [pair_lemma s t hd _ _ _ _ _ _ hac had hbc hbd]
  constructor
  · rintro ⟨X, Y, Z, hoff, h1, h2, h3⟩
    refine ⟨X, Y, Z, hoff, ?_⟩
    intro i j hij
    unfold Part at hij
    rcases hij with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩
    · exact h1
    · rw [inc_symm]; exact h1
    · exact h2
    · rw [inc_symm]; exact h2
    · exact h3
    · rw [inc_symm]; exact h3
  · rintro ⟨X, Y, Z, hoff, h⟩
    exact ⟨X, Y, Z, hoff, h _ _ (by unfold Part; simp), h _ _ (by unfold Part; simp),
      h _ _ (by unfold Part; simp)⟩

/-- End-to-end theorem over every field: for six pairwise distinct points of the projective line given by
arbitrary homogeneous representatives `(s i : t i)` (infinity is `(1 : 0)`), the product of the fifteen
matching determinants vanishes iff for some partition into three pairs the three secants of the conic
`X Z = Y^2` meet at a point off the conic. -/
theorem main (s t : Fin 6 → K) (hd : Distinct6 s t) :
    (∏ k : Fin 15, detK s t k) = 0 ↔ Concurrent s t := by
  rw [Finset.prod_eq_zero_iff]
  constructor
  · rintro ⟨k, -, hk⟩
    obtain ⟨X, Y, Z, hoff, h⟩ := (detK_iff s t hd k).mp hk
    exact ⟨sg k, sg_inv k, sg_fix k, X, Y, Z, hoff, fun i => h i _ (sg_part k i)⟩
  · rintro ⟨σ, hinv, hfix, X, Y, Z, hoff, h⟩
    obtain ⟨k, hk⟩ := mt_cover σ hinv hfix
    refine ⟨k, Finset.mem_univ k, (detK_iff s t hd k).mpr ⟨X, Y, Z, hoff, ?_⟩⟩
    intro i j hij
    have : σ i = j := part_unique k i _ _ (hk i) hij
    rw [← this]; exact h i


end Geometry
end ConicIncidence

/- A bridge between the two matching-product interfaces. -/

namespace SevenPlaneCenters

open scoped BigOperators

variable {K : Type*} [Field K]

private theorem chordDet_eq_factor (s t : Fin 6 → K) (a b c d e f : Fin 6) :
    (ConicIncidence.chordMat s t a b c d e f).det =
      HomogeneousSix.factor (s a, t a) (s b, t b) (s c, t c) (s d, t d) (s e, t e) (s f, t f) := by
  rw [Matrix.det_fin_three]
  simp [ConicIncidence.chordMat, ConicIncidence.chordVec, HomogeneousSix.factor,
    HomogeneousSix.determinant, HomogeneousSix.chord]
  all_goals ring

set_option maxRecDepth 4000 in
theorem matchingProduct_eq_prod_determinants (s t : Fin 6 → K) :
    (∏ k : Fin 15, ConicIncidence.detK s t k) =
      HomogeneousSix.matchingProduct (s 0, t 0) (s 1, t 1) (s 2, t 2)
        (s 3, t 3) (s 4, t 4) (s 5, t 5) := by
  simp only [Fin.prod_univ_succ, Fin.prod_univ_zero, ConicIncidence.detK, chordDet_eq_factor,
    HomogeneousSix.matchingProduct, HomogeneousSix.three, ConicIncidence.mt, mul_assoc, mul_one]
  all_goals rfl

theorem matchingProduct_zero_iff_concurrent (s t : Fin 6 → K) (h : ConicIncidence.Distinct6 s t) :
    HomogeneousSix.matchingProduct (s 0, t 0) (s 1, t 1) (s 2, t 2)
        (s 3, t 3) (s 4, t 4) (s 5, t 5) = 0 ↔ ConicIncidence.Concurrent s t := by
  rw [← matchingProduct_eq_prod_determinants]
  exact ConicIncidence.main s t h

end SevenPlaneCenters


-- Append after the licensed S-01360 definitions and theorems.

namespace HomogeneousSeven

def deletedPairs {R : Type*} [CommRing R] (x : Fin 7 → R × R) (i : Fin 7) : R :=
  HomogeneousSix.matchingProduct (x (i.succAbove 0)) (x (i.succAbove 1))
    (x (i.succAbove 2)) (x (i.succAbove 3)) (x (i.succAbove 4)) (x (i.succAbove 5))

theorem deletedPairs_affine {R : Type*} [CommRing R] (x : Fin 7 → R) (i : Fin 7) :
    deletedPairs (fun j => (1, x j)) i = SevenConic.deletedProduct x i := by
  fin_cases i <;> first | rfl | simp [deletedPairs, SevenConic.deletedProduct,
    SevenConic.sixProduct, AlgebraicDeletion.face, AlgebraicDeletion.seven, Fin.succAbove]

private def mapPair {R S : Type*} [CommRing R] [CommRing S] (φ : R →+* S) (a : R × R) :
    S × S := (φ a.1, φ a.2)

private theorem map_factor {R S : Type*} [CommRing R] [CommRing S] (φ : R →+* S)
    (a b c d e f : R × R) :
    φ (HomogeneousSix.factor a b c d e f) = HomogeneousSix.factor (mapPair φ a) (mapPair φ b)
      (mapPair φ c) (mapPair φ d) (mapPair φ e) (mapPair φ f) := by
  simp only [HomogeneousSix.factor, HomogeneousSix.determinant, HomogeneousSix.chord,
    mapPair, map_add, map_sub, map_mul]

private theorem map_deletedPairs {R S : Type*} [CommRing R] [CommRing S]
    (φ : R →+* S) (x : Fin 7 → R × R) (i : Fin 7) :
    φ (deletedPairs x i) = deletedPairs (fun j => mapPair φ (x j)) i := by
  simp only [deletedPairs, HomogeneousSix.matchingProduct, HomogeneousSix.three,
    map_mul, map_factor]

private def faceScale {R : Type*} [CommRing R] (l : Fin 7 → R) (i : Fin 7) : R :=
  l (i.succAbove 0) * l (i.succAbove 1) * l (i.succAbove 2) *
    l (i.succAbove 3) * l (i.succAbove 4) * l (i.succAbove 5)

private theorem deletedPairs_shear {R : Type*} [CommRing R] (T : R)
    (l : Fin 7 → R) (x : Fin 7 → R × R) (i : Fin 7) :
    deletedPairs (fun j => HomogeneousSix.changeCoords 1 T 0 1 (l j) (x j)) i =
      faceScale l i ^ 15 * deletedPairs x i := by
  simp only [deletedPairs, faceScale, HomogeneousSix.matchingProduct_change,
    mul_one, mul_zero, sub_zero, one_pow]

private theorem chart_transfer {K L : Type*} [Field K] [Field L]
    (φ : K →+* L) (T : L) (x : Fin 7 → K × K)
    (hd : ∀ i j, i ≠ j → HomogeneousSix.bracket (x i) (x j) ≠ 0)
    (hden : ∀ j, φ (x j).1 + T * φ (x j).2 ≠ 0)
    (i : Fin 7) (h : ∀ j, j ≠ i → deletedPairs x j = 0) : deletedPairs x i = 0 := by
  classical
  let z : Fin 7 → L × L := fun j => mapPair φ (x j)
  let l : Fin 7 → L := fun j => ((z j).1 + T * (z j).2)⁻¹
  let t : Fin 7 → L := fun j => l j * (z j).2
  have hl (j : Fin 7) : l j ≠ 0 := inv_ne_zero (hden j)
  have hn (j : Fin 7) : HomogeneousSix.changeCoords 1 T 0 1 (l j) (z j) = (1, t j) := by
    have hh : ((z j).1 + T * (z j).2) ≠ 0 := hden j
    simp [HomogeneousSix.changeCoords, t, l, hh]
  have hti : Function.Injective t := by
    intro a b hab
    by_contra habne
    have hb : HomogeneousSix.bracket (z a) (z b) ≠ 0 := by
      intro hb0
      apply hd a b habne
      apply φ.injective
      simpa only [HomogeneousSix.bracket, z, mapPair, map_sub, map_mul, map_zero] using hb0
    have hc := HomogeneousSix.bracket_change 1 T 0 1 (l a) (l b) (z a) (z b)
    have hbr : HomogeneousSix.bracket (1, t a) (1, t b) = 0 := by
      simp [HomogeneousSix.bracket, hab]
    simp only [hn a, hn b, hbr, mul_one, mul_zero, sub_zero] at hc
    exact (mul_ne_zero (mul_ne_zero (hl a) (hl b)) hb) hc.symm
  have hnormal (j : Fin 7) : SevenConic.deletedProduct t j =
      faceScale l j ^ 15 * φ (deletedPairs x j) := by
    rw [← deletedPairs_affine t j, map_deletedPairs φ x j]
    have he : (fun a => (1, t a)) =
        (fun a => HomogeneousSix.changeCoords 1 T 0 1 (l a) (z a)) :=
      funext (fun a => (hn a).symm)
    rw [he]
    exact deletedPairs_shear T l z j
  have hi := SevenConic.six_implies_seven t hti i (fun j hj => by
    rw [hnormal, h j hj, map_zero, mul_zero])
  have hscale : faceScale l i ^ 15 ≠ 0 := by
    apply pow_ne_zero
    simp [faceScale, mul_eq_zero, hl]
  rw [hnormal] at hi
  have hmap := (mul_eq_zero.mp hi).resolve_left hscale
  exact φ.injective (by simpa only [map_zero] using hmap)

-- K is embedded into K(T) as the constant polynomials.
private noncomputable def constants (K : Type*) [Field K] : K →+* FractionRing (Polynomial K) :=
  (algebraMap (Polynomial K) (FractionRing (Polynomial K))).comp Polynomial.C

private noncomputable def parameter (K : Type*) [Field K] : FractionRing (Polynomial K) :=
  algebraMap (Polynomial K) (FractionRing (Polynomial K)) Polynomial.X

private theorem denominator_ne_zero {K : Type*} [Field K] (a b : K)
    (hab : a ≠ 0 ∨ b ≠ 0) : constants K a + parameter K * constants K b ≠ 0 := by
  intro h
  have hp : Polynomial.C a + Polynomial.X * Polynomial.C b = 0 := by
    apply IsFractionRing.injective (Polynomial K) (FractionRing (Polynomial K))
    simpa only [constants, parameter, RingHom.comp_apply, map_add, map_mul, map_zero] using h
  have ha := congrArg (fun p : Polynomial K => p.coeff 0) hp
  have hb := congrArg (fun p : Polynomial K => p.coeff 1) hp
  have ha0 : a = 0 := by simpa [Polynomial.coeff_add] using ha
  have hcoef : (Polynomial.X * Polynomial.C b).coeff 1 = b := calc
    _ = (Polynomial.C b).coeff 0 := Polynomial.coeff_X_mul (Polynomial.C b) 0
    _ = b := by simp
  have hb0 : b = 0 := by simpa [Polynomial.coeff_add, hcoef] using hb
  exact hab.elim (fun h => h ha0) (fun h => h hb0)

theorem six_implies_seven {K : Type*} [Field K] (x : Fin 7 → K × K)
    (hd : ∀ i j, i ≠ j → HomogeneousSix.bracket (x i) (x j) ≠ 0)
    (i : Fin 7) (h : ∀ j, j ≠ i → deletedPairs x j = 0) : deletedPairs x i = 0 := by
  classical
  refine chart_transfer (constants K) (parameter K) x hd ?_ i h
  intro j
  apply denominator_ne_zero
  by_contra hn
  have ha : (x j).1 = 0 := by by_contra ha; exact hn (Or.inl ha)
  have hb : (x j).2 = 0 := by by_contra hb; exact hn (Or.inr hb)
  obtain ⟨k, hk⟩ := exists_ne j
  exact hd j k hk.symm (by simp [HomogeneousSix.bracket, ha, hb])

end HomogeneousSeven



namespace SevenPlaneCenters

abbrev PlanePoint (K : Type*) := K × K × K

variable {K : Type*} [Field K]

def scale (c : K) (p : PlanePoint K) : PlanePoint K :=
  (c * p.1, c * p.2.1, c * p.2.2)

def planeInc (p q center : PlanePoint K) : K :=
  p.1 * (q.2.1 * center.2.2 - q.2.2 * center.2.1) -
    p.2.1 * (q.1 * center.2.2 - q.2.2 * center.1) +
    p.2.2 * (q.1 * center.2.1 - q.2.1 * center.1)

def Off (p : PlanePoint K) : Prop := p.1 * p.2.2 - p.2.1 ^ 2 ≠ 0

def Nonzero (p : PlanePoint K) : Prop := ¬ (p.1 = 0 ∧ p.2.1 = 0 ∧ p.2.2 = 0)

def Conic (p : PlanePoint K) : Prop := p.1 * p.2.2 = p.2.1 ^ 2

def ProjectivelyDifferent (p q : PlanePoint K) : Prop := ∀ c : K, scale c p ≠ q

def DeletionAt (p : Fin 7 → PlanePoint K) (i : Fin 7) (center : PlanePoint K) : Prop :=
  Off center ∧ ∃ σ : Fin 6 → Fin 6, (∀ a, σ (σ a) = a) ∧ (∀ a, σ a ≠ a) ∧
    ∀ a, planeInc (p (i.succAbove a)) (p (i.succAbove (σ a))) center = 0

def conicParam (s t : K) : PlanePoint K := (s ^ 2, s * t, t ^ 2)

theorem off_nonzero {p : PlanePoint K} (h : Off p) : Nonzero p := by
  intro hp
  rcases hp with ⟨hX, hY, hZ⟩
  exact h (by simp [hX, hY, hZ])

theorem conic_parameter (p : PlanePoint K) (hp : Conic p) (hn : Nonzero p) :
    ∃ s t c : K, (s ≠ 0 ∨ t ≠ 0) ∧ c ≠ 0 ∧ p = scale c (conicParam s t) := by
  rcases p with ⟨X, Y, Z⟩
  change X * Z = Y ^ 2 at hp
  change ¬ (X = 0 ∧ Y = 0 ∧ Z = 0) at hn
  by_cases hX : X = 0
  · have hYprod : Y * Y = 0 := by simpa [hX, pow_two] using hp.symm
    have hY : Y = 0 := (mul_eq_zero.mp hYprod).elim id id
    have hZ : Z ≠ 0 := fun h => hn ⟨hX, hY, h⟩
    refine ⟨0, 1, Z, Or.inr one_ne_zero, hZ, ?_⟩
    simp [scale, conicParam, hX, hY]
  · refine ⟨X, Y, X⁻¹, Or.inl hX, inv_ne_zero hX, ?_⟩
    simp only [scale, conicParam, Prod.mk.injEq]
    refine ⟨?_, ?_, ?_⟩
    · rw [pow_two, ← mul_assoc, inv_mul_cancel₀ hX, one_mul]
    · rw [← mul_assoc, inv_mul_cancel₀ hX, one_mul]
    · rw [← hp, ← mul_assoc, inv_mul_cancel₀ hX, one_mul]

theorem planeInc_swap (p q center : PlanePoint K) :
    planeInc q p center = -planeInc p q center := by
  unfold planeInc
  ring

theorem planeInc_scale_center (c : K) (p q center : PlanePoint K) :
    planeInc p q (scale c center) = c * planeInc p q center := by
  simp only [planeInc, scale]
  ring

theorem planeInc_param (s t u v c d : K) (center : PlanePoint K) :
    planeInc (scale c (conicParam s t)) (scale d (conicParam u v)) center =
    c * d * (s * v - t * u) *
      (t * v * center.1 - (s * v + t * u) * center.2.1 + s * u * center.2.2) := by
  simp only [planeInc, scale, conicParam]
  ring

private theorem parameters_of_zero_bracket {s t u v : K}
    (hn : s ≠ 0 ∨ t ≠ 0) (h : s * v - t * u = 0) :
    ∃ c : K, u = c * s ∧ v = c * t := by
  by_cases hs : s = 0
  · have ht := hn.resolve_left (fun h => h hs)
    have htu : t * u = 0 := by simpa [hs] using h
    have hu := (mul_eq_zero.mp htu).resolve_left ht
    refine ⟨v / t, ?_, ?_⟩
    · simp [hs, hu]
    · rw [div_mul_cancel₀ _ ht]
  · refine ⟨u / s, ?_, ?_⟩
    · rw [div_mul_cancel₀ _ hs]
    · have hmul := sub_eq_zero.mp h
      calc
        v = (s * v) / s := (mul_div_cancel_left₀ v hs).symm
        _ = (t * u) / s := by rw [hmul]
        _ = (u / s) * t := by rw [mul_div_assoc, mul_comm t (u / s)]

theorem bracket_ne_of_projective (s t u v c d : K) (hn : s ≠ 0 ∨ t ≠ 0)
    (hc : c ≠ 0) (hd : ProjectivelyDifferent (scale c (conicParam s t)) (scale d (conicParam u v))) :
    s * v - t * u ≠ 0 := by
  intro h
  obtain ⟨a, hu, hv⟩ := parameters_of_zero_bracket hn h
  have hscale : d * a ^ 2 / c * c = d * a ^ 2 := div_mul_cancel₀ _ hc
  apply hd (d * a ^ 2 / c)
  rw [hu, hv]
  simp only [scale, conicParam, Prod.mk.injEq]
  refine ⟨?_, ?_, ?_⟩
  · rw [← mul_assoc, hscale]
    ring
  · rw [← mul_assoc, hscale]
    ring
  · rw [← mul_assoc, hscale]
    ring

private theorem parameter_inc_implies_on_conic {s t u v a b X Y Z : K}
    (hn : s ≠ 0 ∨ t ≠ 0) (hbr : u * b - v * a ≠ 0)
    (h1 : t * v * X - (s * v + t * u) * Y + s * u * Z = 0)
    (h2 : t * b * X - (s * b + t * a) * Y + s * a * Z = 0) :
    X * Z - Y ^ 2 = 0 := by
  let l := t * X - s * Y
  let m := s * Z - t * Y
  have h1' : v * l + u * m = 0 := by
    calc
      _ = t * v * X - (s * v + t * u) * Y + s * u * Z := by dsimp [l, m]; ring
      _ = 0 := h1
  have h2' : b * l + a * m = 0 := by
    calc
      _ = t * b * X - (s * b + t * a) * Y + s * a * Z := by dsimp [l, m]; ring
      _ = 0 := h2
  have hlprod : (u * b - v * a) * l = 0 := by
    calc
      _ = u * (b * l + a * m) - a * (v * l + u * m) := by ring
      _ = 0 := by simp [h1', h2']
  have hmprod : (u * b - v * a) * m = 0 := by
    calc
      _ = b * (v * l + u * m) - v * (b * l + a * m) := by ring
      _ = 0 := by simp [h1', h2']
  have hl := (mul_eq_zero.mp hlprod).resolve_left hbr
  have hm := (mul_eq_zero.mp hmprod).resolve_left hbr
  rcases hn with hs | ht
  · have hprod : s * (X * Z - Y ^ 2) = 0 := by
      calc
        _ = X * m + Y * l := by dsimp [l, m]; ring
        _ = 0 := by simp [hl, hm]
    exact (mul_eq_zero.mp hprod).resolve_left hs
  · have hprod : t * (X * Z - Y ^ 2) = 0 := by
      calc
        _ = Z * l + Y * m := by dsimp [l, m]; ring
        _ = 0 := by simp [hl, hm]
    exact (mul_eq_zero.mp hprod).resolve_left ht

theorem no_two_secant_partners {p q r center : PlanePoint K}
    (hp : Conic p) (hq : Conic q) (hr : Conic r)
    (hnp : Nonzero p) (hnq : Nonzero q) (hnr : Nonzero r)
    (hpq : ProjectivelyDifferent p q) (hpr : ProjectivelyDifferent p r)
    (hqr : ProjectivelyDifferent q r)
    (h1 : planeInc p q center = 0) (h2 : planeInc p r center = 0) : ¬ Off center := by
  intro hOff
  obtain ⟨s, t, c, hn, hc, hp'⟩ := conic_parameter p hp hnp
  obtain ⟨u, v, d, hnu, hd, hq'⟩ := conic_parameter q hq hnq
  obtain ⟨a, b, e, _, he, hr'⟩ := conic_parameter r hr hnr
  subst p
  subst q
  subst r
  have hbr1 := bracket_ne_of_projective s t u v c d hn hc hpq
  have hbr2 := bracket_ne_of_projective s t a b c e hn hc hpr
  have hbr3 := bracket_ne_of_projective u v a b d e hnu hd hqr
  rw [planeInc_param] at h1 h2
  have h1' := (mul_eq_zero.mp h1).resolve_left (mul_ne_zero (mul_ne_zero hc hd) hbr1)
  have h2' := (mul_eq_zero.mp h2).resolve_left (mul_ne_zero (mul_ne_zero hc he) hbr2)
  exact hOff (parameter_inc_implies_on_conic hn hbr3 h1' h2')

theorem deletion_centers_distinct (p : Fin 7 → PlanePoint K)
    (hp : ∀ a, Conic (p a)) (hn : ∀ a, Nonzero (p a))
    (hd : Pairwise fun a b => ProjectivelyDifferent (p a) (p b))
    {i j : Fin 7} (hij : i ≠ j) {centerI centerJ : PlanePoint K}
    (hI : DeletionAt p i centerI) (hJ : DeletionAt p j centerJ) :
    ProjectivelyDifferent centerI centerJ := by
  intro c hc
  subst centerJ
  obtain ⟨hOffI, σI, _, hFixI, hIncI⟩ := hI
  obtain ⟨hOffJ, σJ, _, hFixJ, hIncJ⟩ := hJ
  have hc' : c ≠ 0 := by
    intro hz
    exact hOffJ (by simp [hz, scale])
  obtain ⟨a, ha⟩ := Fin.exists_succAbove_eq hij
  let b := j.succAbove (σJ a)
  have hbi : b ≠ i := by
    intro hb
    apply hFixJ a
    exact Fin.succAbove_right_injective (hb.trans ha.symm)
  have hji : planeInc (p (j.succAbove a)) (p (j.succAbove (σJ a))) centerI = 0 := by
    have hprod := hIncJ a
    rw [planeInc_scale_center] at hprod
    exact (mul_eq_zero.mp hprod).resolve_left hc'
  have hib : planeInc (p i) (p b) centerI = 0 := by
    change planeInc (p i) (p (j.succAbove (σJ a))) centerI = 0
    simpa only [ha] using hji
  have hbiInc : planeInc (p b) (p i) centerI = 0 := by
    rw [planeInc_swap, hib, neg_zero]
  obtain ⟨v, hv⟩ := Fin.exists_succAbove_eq hbi
  let w := i.succAbove (σI v)
  have hbw : planeInc (p b) (p w) centerI = 0 := by
    change planeInc (p b) (p (i.succAbove (σI v))) centerI = 0
    simpa only [hv] using hIncI v
  have hwi : w ≠ i := Fin.succAbove_ne i (σI v)
  have hbw' : b ≠ w := by
    intro hEq
    apply hFixI v
    exact Fin.succAbove_right_injective (hEq.symm.trans hv.symm)
  exact no_two_secant_partners (hp b) (hp i) (hp w) (hn b) (hn i) (hn w)
    (hd hbi) (hd hbw') (hd hwi.symm) hbiInc hbw hOffI

end SevenPlaneCenters


namespace SevenCentersExample

open SevenPlaneCenters

abbrev F := ZMod 13
instance primeThirteen : Fact (Nat.Prime 13) := ⟨by decide⟩

def label : Fin 7 → F := ![0, 1, 2, 3, 4, 5, 9]
def point (i : Fin 7) : PlanePoint F := (1, label i, label i ^ 2)

def center : Fin 7 → PlanePoint F :=
  ![(1, 10, 0), (1, 12, 10), (1, 7, 11), (1, 11, 5),
    (1, 6, 6), (1, 8, 3), (0, 1, 5)]

-- Each row uses indices of the six points left after the specified deletion.
def partner : Fin 7 → Fin 6 → Fin 6 :=
  ![![5, 3, 4, 1, 2, 0], ![2, 5, 0, 4, 3, 1], ![5, 4, 3, 2, 1, 0],
    ![3, 2, 1, 0, 5, 4], ![1, 0, 4, 5, 2, 3], ![2, 3, 0, 1, 5, 4],
    ![5, 4, 3, 2, 1, 0]]

theorem point_conic : ∀ i, Conic (point i) := by
  unfold Conic
  decide

theorem point_nonzero : ∀ i, Nonzero (point i) := by
  unfold Nonzero
  decide

theorem points_different : ∀ i j, i ≠ j → ProjectivelyDifferent (point i) (point j) := by
  unfold ProjectivelyDifferent
  decide

theorem centers_different : ∀ i j, i ≠ j → ProjectivelyDifferent (center i) (center j) := by
  unfold ProjectivelyDifferent
  decide

theorem centers_nonzero : ∀ i, Nonzero (center i) := by
  unfold Nonzero
  decide

theorem centers_off : ∀ i, Off (center i) := by
  unfold Off
  decide

theorem partner_properties :
    ∀ i a, partner i (partner i a) = a ∧ partner i a ≠ a := by decide

theorem secants : ∀ (i : Fin 7) (a : Fin 6),
    planeInc (point (i.succAbove a)) (point (i.succAbove (partner i a))) (center i) = 0 := by
  decide

theorem seven_explicit : ∀ i, DeletionAt point i (center i) := by
  intro i
  exact ⟨centers_off i, partner i, fun a => (partner_properties i a).1,
    fun a => (partner_properties i a).2, secants i⟩

theorem six_input :
    ∃ w : Fin 7, ∀ i, i ≠ w → ∃ c, DeletionAt point i c := by
  exact ⟨6, fun i _ => ⟨center i, seven_explicit i⟩⟩

end SevenCentersExample


namespace SevenPlaneCenters

variable {K : Type*} [Field K]

set_option maxHeartbeats 2000000 in
/-- Six successful deletions of seven actual conic points give seven witnesses over the input field.
The seven center representatives are nonzero and pairwise nonproportional. -/
theorem seven_distinct_centers (p : Fin 7 → PlanePoint K)
    (hconic : ∀ i, Conic (p i)) (hnonzero : ∀ i, Nonzero (p i))
    (hdiff : ∀ i j, i ≠ j → ProjectivelyDifferent (p i) (p j))
    (missing : Fin 7) (hsix : ∀ i, i ≠ missing → ∃ z, DeletionAt p i z) :
    ∃ centers : Fin 7 → PlanePoint K,
      (∀ i, Nonzero (centers i) ∧ DeletionAt p i (centers i)) ∧
      ∀ i j, i ≠ j → ProjectivelyDifferent (centers i) (centers j) := by
  classical
  choose s t c hst hc hparam using (fun i => conic_parameter (p i) (hconic i) (hnonzero i))
  let coords : Fin 7 → K × K := fun i => (s i, t i)
  have hbracket (i j : Fin 7) (hij : i ≠ j) : HomogeneousSix.bracket (coords i) (coords j) ≠ 0 := by
    change s i * t j - t i * s j ≠ 0
    apply bracket_ne_of_projective (s i) (t i) (s j) (t j) (c i) (c j) (hst i) (hc i)
    rw [← hparam i, ← hparam j]
    exact hdiff i j hij
  have hline (i j : Fin 7) (hij : i ≠ j) (z : PlanePoint K) :
      planeInc (p i) (p j) z = 0 ↔
        ConicIncidence.inc (s i) (t i) (s j) (t j) z.1 z.2.1 z.2.2 = 0 := by
    rw [hparam i, hparam j, planeInc_param]
    change c i * c j * (s i * t j - t i * s j) *
      ConicIncidence.inc (s i) (t i) (s j) (t j) z.1 z.2.1 z.2.2 = 0 ↔ _
    have hscale : c i * c j * (s i * t j - t i * s j) ≠ 0 :=
      mul_ne_zero (mul_ne_zero (hc i) (hc j)) (hbracket i j hij)
    exact ⟨fun h => (mul_eq_zero.mp h).resolve_left hscale, fun h => by rw [h, mul_zero]⟩
  have hdeletion (i : Fin 7) : HomogeneousSeven.deletedPairs coords i = 0 ↔ ∃ z, DeletionAt p i z := by
    have hd : ConicIncidence.Distinct6 (fun j => s (i.succAbove j)) (fun j => t (i.succAbove j)) := by
      intro a b hab
      exact hbracket _ _ (fun h => hab (Fin.succAbove_right_injective h))
    have hinter : HomogeneousSeven.deletedPairs coords i = 0 ↔
        ConicIncidence.Concurrent (fun j => s (i.succAbove j)) (fun j => t (i.succAbove j)) :=
      matchingProduct_zero_iff_concurrent _ _ hd
    rw [hinter]
    constructor
    · rintro ⟨σ, hinv, hfix, X, Y, Z, hoff, hinc⟩
      refine ⟨(X,Y,Z), hoff, σ, hinv, hfix, ?_⟩
      intro a
      apply (hline _ _ (fun h => hfix a (Fin.succAbove_right_injective h).symm) (X,Y,Z)).mpr
      exact hinc a
    · rintro ⟨z, hoff, σ, hinv, hfix, hinc⟩
      refine ⟨σ, hinv, hfix, z.1, z.2.1, z.2.2, hoff, ?_⟩
      intro a
      exact (hline _ _ (fun h => hfix a (Fin.succAbove_right_injective h).symm) z).mp (hinc a)
  have hseventh : HomogeneousSeven.deletedPairs coords missing = 0 :=
    HomogeneousSeven.six_implies_seven coords hbracket missing (fun i hi => (hdeletion i).mpr (hsix i hi))
  have hfull (i : Fin 7) : ∃ z, DeletionAt p i z := by
    by_cases hi : i = missing
    · subst i
      exact (hdeletion missing).mp hseventh
    · exact hsix i hi
  have hd : Pairwise (fun a b => ProjectivelyDifferent (p a) (p b)) := by
    intro a b hab
    exact hdiff a b hab
  choose centers hcenter using hfull
  refine ⟨centers, ?_, ?_⟩
  · intro i
    exact ⟨off_nonzero (hcenter i).1, hcenter i⟩
  · intro i j hij
    exact deletion_centers_distinct p hconic hnonzero hd hij (hcenter i) (hcenter j)

end SevenPlaneCenters

namespace SevenCentersExample

theorem six_imply_seven_over_F13 : ∃ centers : Fin 7 → SevenPlaneCenters.PlanePoint F,
    (∀ i, SevenPlaneCenters.Nonzero (centers i) ∧ SevenPlaneCenters.DeletionAt point i (centers i)) ∧
    ∀ i j, i ≠ j → SevenPlaneCenters.ProjectivelyDifferent (centers i) (centers j) := by
  obtain ⟨missing, hsix⟩ := six_input
  exact SevenPlaneCenters.seven_distinct_centers point point_conic point_nonzero points_different missing hsix

end SevenCentersExample
