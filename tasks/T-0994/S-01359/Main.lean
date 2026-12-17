import Mathlib

namespace ProjectiveEight

-- Finite x in 0..60 represents (x:1); 61 represents (1:0).
def chord (x y : Nat) : Nat × Nat × Nat :=
  if x = 61 then (0, 1, y) else if y = 61 then (0, 1, x) else (1, x + y, x * y)

def concurrent (r s t : Nat × Nat × Nat) : Bool :=
  let (a, b, c) := r
  let (d, e, f) := s
  let (g, h, k) := t
  (a * e * k + b * f * g + c * d * h) % 61 == (a * f * h + b * d * k + c * e * g) % 61

-- With one chord fixed, there are three ways to pair the other four points.
def pairAvoids (a b c d e f : Nat) : Bool :=
  let ab := chord a b
  !(concurrent ab (chord c d) (chord e f) ||
    concurrent ab (chord c e) (chord d f) ||
    concurrent ab (chord c f) (chord d e))

def avoidsSix : List Nat → Bool
  | [a, b, c, d, e, f] =>
      pairAvoids a b c d e f && pairAvoids a c b d e f && pairAvoids a d b c e f &&
      pairAvoids a e b c d f && pairAvoids a f b c d e
  | _ => false

def firstSet : List Nat := [61, 0, 1, 2, 3, 12, 25, 27]
def secondSet : List Nat := [61, 0, 1, 2, 5, 14, 18, 46]

theorem eight_distinct : firstSet.Nodup ∧ secondSet.Nodup ∧ firstSet.length = 8 ∧ secondSet.length = 8 := by decide

theorem first_avoids : (firstSet.sublistsLen 6).all avoidsSix = true := by decide
theorem second_avoids : (secondSet.sublistsLen 6).all avoidsSix = true := by decide

-- Each mask selects a sublist of the original eight points, in their given order.
def selectMask : List Nat → Nat → List Nat
  | [], _ => []
  | x :: xs, m =>
      if m % 2 = 1 then x :: selectMask xs (m / 2) else selectMask xs (m / 2)

theorem selectMask_sublist (xs : List Nat) (m : Nat) : (selectMask xs m).Sublist xs := by
  induction xs generalizing m with
  | nil => exact List.Sublist.slnil
  | cons x xs ih =>
    simp only [selectMask]
    split
    · exact (ih (m / 2)).cons_cons x
    · exact (ih (m / 2)).cons x

def firstMasks : List Nat := [
  0, 0, 0, 0, 31, 87, 31, 47, 59, 55, 61, 47, 0, 47, 59,
  94, 61, 87, 59, 55, 55, 31, 47, 55, 47, 0, 55, 0, 107, 62,
  47, 31, 31, 31, 59, 59, 55, 61, 55, 94, 55, 55, 103, 31, 59,
  59, 55, 55, 79, 62, 55, 47, 62, 55, 47, 93, 91, 61, 31, 93,
  31, 0]

def secondMasks : List Nat := [
  0, 0, 0, 62, 107, 0, 61, 47, 31, 47, 31, 91, 87, 55, 0,
  47, 31, 61, 0, 79, 59, 93, 31, 31, 87, 79, 47, 31, 47, 47,
  59, 55, 59, 31, 31, 47, 59, 31, 55, 31, 59, 62, 62, 87, 79,
  59, 0, 31, 47, 47, 61, 87, 87, 47, 62, 59, 91, 55, 31, 61,
  31, 0]

def blocked (xs masks : List Nat) (x : Nat) : Bool :=
  if x ∈ xs then true else
    let five := selectMask xs (masks.getD x 0)
    five.length == 5 && !avoidsSix (x :: five)

theorem first_blocked : (List.range 62).all (blocked firstSet firstMasks) = true := by decide
theorem second_blocked : (List.range 62).all (blocked secondSet secondMasks) = true := by decide

theorem certified_nonextension {xs masks : List Nat}
    (h : (List.range 62).all (blocked xs masks) = true) {x : Nat} (hx : x < 62) (hn : x ∉ xs) :
    ∃ five : List Nat, five.Sublist xs ∧ five.length = 5 ∧ avoidsSix (x :: five) = false := by
  have hc := List.all_eq_true.mp h x (List.mem_range.mpr hx)
  refine ⟨selectMask xs (masks.getD x 0), selectMask_sublist _ _, ?_⟩
  simpa [blocked, hn] using hc

theorem first_nonextension {x : Nat} (hx : x < 62) (hn : x ∉ firstSet) :
    ∃ five : List Nat, five.Sublist firstSet ∧ five.length = 5 ∧ avoidsSix (x :: five) = false :=
  certified_nonextension first_blocked hx hn

theorem second_nonextension {x : Nat} (hx : x < 62) (hn : x ∉ secondSet) :
    ∃ five : List Nat, five.Sublist secondSet ∧ five.length = 5 ∧ avoidsSix (x :: five) = false :=
  certified_nonextension second_blocked hx hn

end ProjectiveEight


namespace ConicFrame

structure BinaryMatrix (R : Type*) where
  a : R
  b : R
  c : R
  d : R

@[ext] structure ChordRow (R : Type*) where
  x : R
  y : R
  z : R

variable {R : Type*} [CommRing R]

def binaryDet (A : BinaryMatrix R) : R := A.a * A.d - A.b * A.c

def act (A : BinaryMatrix R) (p : R × R) : R × R :=
  (A.a * p.1 + A.b * p.2, A.c * p.1 + A.d * p.2)

/-- Line coefficients for the conic parametrization (s²,st,t²). -/
def chord (p q : R × R) : ChordRow R :=
  ⟨p.2 * q.2, -(p.1 * q.2 + p.2 * q.1), p.1 * q.1⟩

/-- The degree-two action in the signed chord basis. -/
def rowAction (A : BinaryMatrix R) (L : ChordRow R) : ChordRow R :=
  ⟨A.d ^ 2 * L.x - A.c * A.d * L.y + A.c ^ 2 * L.z,
   -(2 * A.b * A.d) * L.x + (A.a * A.d + A.b * A.c) * L.y -
     2 * A.a * A.c * L.z,
   A.b ^ 2 * L.x - A.a * A.b * L.y + A.a ^ 2 * L.z⟩

def rowDet (L M N : ChordRow R) : R :=
  L.x * (M.y * N.z - M.z * N.y) -
  L.y * (M.x * N.z - M.z * N.x) +
  L.z * (M.x * N.y - M.y * N.x)

theorem chord_transform (A : BinaryMatrix R) (p q : R × R) :
    chord (act A p) (act A q) = rowAction A (chord p q) := by
  apply ChordRow.ext <;> dsimp [chord, act, rowAction] <;> ring

theorem determinant_scale (A : BinaryMatrix R) (L M N : ChordRow R) :
    rowDet (rowAction A L) (rowAction A M) (rowAction A N) =
      binaryDet A ^ 3 * rowDet L M N := by
  dsimp [rowDet, rowAction, binaryDet]
  ring

/-- A nonsingular change of homogeneous parameters preserves vanishing of the
    three-chord determinant. Distinct endpoints give the projective chords. -/
theorem chord_determinant_vanishes_iff {K : Type*} [Field K] (A : BinaryMatrix K)
    (invertible : binaryDet A ≠ 0) (p₁ q₁ p₂ q₂ p₃ q₃ : K × K) :
    rowDet (chord (act A p₁) (act A q₁)) (chord (act A p₂) (act A q₂))
      (chord (act A p₃) (act A q₃)) = 0 ↔
      rowDet (chord p₁ q₁) (chord p₂ q₂) (chord p₃ q₃) = 0 := by
  simp only [chord_transform, determinant_scale]
  constructor
  · intro h
    exact (mul_eq_zero.mp h).resolve_left (pow_ne_zero 3 invertible)
  · intro h
    rw [h, mul_zero]

end ConicFrame


namespace OrbitDistinction

def bracket {F : Type*} [CommRing F] (a b : F × F) : F := a.1 * b.2 - a.2 * b.1

-- For four distinct projective points, these three products have sum zero.
-- Two are equal precisely for a harmonic quadruple (cross-ratio -1, 2 or 1/2).
def harmonicValue {F : Type*} [CommRing F] (a b c d : F × F) : F :=
  let x := bracket a b * bracket c d
  let y := bracket a c * bracket d b
  let z := bracket a d * bracket b c
  (x - y) * (y - z) * (z - x)

private theorem flip {F : Type*} [CommRing F] (a b : F × F) : bracket a b = - bracket b a := by
  unfold bracket
  ring

-- The adjacent transpositions generate all permutations of four points.
theorem adjacent_swaps {F : Type*} [CommRing F] (a b c d : F × F) :
    harmonicValue b a c d = harmonicValue a b c d ∧
    harmonicValue a c b d = harmonicValue a b c d ∧
    harmonicValue a b d c = harmonicValue a b c d := by
  refine ⟨?_, ?_, ?_⟩ <;>
    simp only [harmonicValue, flip b a, flip d a, flip c b, flip d b, flip d c] <;> ring

def changeCoords {F : Type*} [CommRing F] (A B C D scale : F) (x : F × F) : F × F :=
  (scale * (A * x.1 + B * x.2), scale * (C * x.1 + D * x.2))

private theorem bracket_change {F : Type*} [CommRing F] (A B C D s t : F) (x y : F × F) :
    bracket (changeCoords A B C D s x) (changeCoords A B C D t y) =
      s * t * (A * D - B * C) * bracket x y := by
  simp only [bracket, changeCoords]
  ring

-- Each point may use a different homogeneous representative after the same invertible map.
theorem harmonic_invariant {F : Type*} [Field F] {A B C D s t u v : F} (a b c d : F × F)
    (hm : A * D - B * C ≠ 0) (hs : s ≠ 0) (ht : t ≠ 0) (hu : u ≠ 0) (hv : v ≠ 0) :
    harmonicValue (changeCoords A B C D s a) (changeCoords A B C D t b)
      (changeCoords A B C D u c) (changeCoords A B C D v d) = 0 ↔ harmonicValue a b c d = 0 := by
  have h : harmonicValue (changeCoords A B C D s a) (changeCoords A B C D t b)
      (changeCoords A B C D u c) (changeCoords A B C D v d) =
      (s * t * u * v * (A * D - B * C) ^ 2) ^ 3 * harmonicValue a b c d := by
    simp only [harmonicValue, bracket_change]
    generalize A * D - B * C = det
    ring
  rw [h]
  simp [mul_eq_zero, hm, hs, ht, hu, hv]

def firstSet : List (ZMod 61 × ZMod 61) :=
  [(1,0), (0,1), (1,1), (2,1), (3,1), (12,1), (25,1), (27,1)]

def secondSet : List (ZMod 61 × ZMod 61) :=
  [(1,0), (0,1), (1,1), (2,1), (5,1), (14,1), (18,1), (46,1)]

def harmonicQuartet : List (ZMod 61 × ZMod 61) → Bool
  | [a, b, c, d] => decide (harmonicValue a b c d = 0)
  | _ => false

def harmonicCount (points : List (ZMod 61 × ZMod 61)) : Nat :=
  ((points.sublistsLen 4).filter harmonicQuartet).length

theorem first_harmonic_count : harmonicCount firstSet = 5 := by decide
theorem second_harmonic_count : harmonicCount secondSet = 3 := by decide

theorem different_counts : harmonicCount firstSet ≠ harmonicCount secondSet := by
  rw [first_harmonic_count, second_harmonic_count]
  decide

end OrbitDistinction
