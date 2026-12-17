import Mathlib

namespace SexticGrid

-- Each cycle begins at vertex a. The first neighbor precedes the last.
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

-- Coordinates are (1,t) at finite points and (0,1) at infinity.
-- For a chord (infinity,m) the row is (0,1,m). With remaining rows
-- from (a,b) and (c,d), its determinant is (a-m)(b-m)-(c-m)(d-m).
def threeMatchings {R : Type*} [CommRing R] (m a b c d : R) : R :=
  let A := a - m
  let B := b - m
  let C := c - m
  let D := d - m
  (A * B - C * D) * (A * C - B * D) * (A * D - B * C)

def matchingProduct {R : Type*} [CommRing R] (x y z : R) : R :=
  threeMatchings 0 1 x y z * threeMatchings 1 0 x y z * threeMatchings x 0 1 y z *
  threeMatchings y 0 1 x z * threeMatchings z 0 1 x y

-- Index order (infinity,0,1,x,y,z). In the Vandermonde V_n, [ij] is
-- oriented from the smaller index to the larger. Thus
-- (-1)^i * (V_6 / V_{5,omit i})^3 = (product_{j != i} [ij])^3.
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

-- The twelve undirected Hamilton cycles of five points, using squared brackets.
def quint (a b c d e : R × R) : R :=
  SexticGrid.cycleSum (bracket a b) (bracket a c) (bracket a d) (bracket a e) (bracket b c)
    (bracket b d) (bracket b e) (bracket c d) (bracket c e) (bracket d e)

def star (a b c d e f : R × R) : R :=
  bracket a b * bracket a c * bracket a d * bracket a e * bracket a f * quint b c d e f

-- Putting the deleted point first in every incident bracket absorbs the alternating sign.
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

-- Partner b of endpoint a is fixed. The remaining four endpoints have three matchings.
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
