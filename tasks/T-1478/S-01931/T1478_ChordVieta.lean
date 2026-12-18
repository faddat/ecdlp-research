import Mathlib

open Polynomial

namespace T1478

variable {K : Type*} [Field K]

/-- Short Weierstrass curve equation y^2 = x^3 + a*x + b. -/
def onCurve (a b x y : K) : Prop := y ^ 2 = x ^ 3 + a * x + b

/-- Chord slope through P=(x1,y1) and Q=(x2,y2). -/
def chordSlope (x1 y1 x2 y2 : K) : K := (y2 - y1) / (x2 - x1)

/-- Intercept c = y1 - m*x1 of the chord line y = m*x + c. -/
def chordIntercept (x1 y1 x2 y2 : K) : K := y1 - chordSlope x1 y1 x2 y2 * x1

/-- The T-1426 chord x-coordinate xAdd = m^2 - x1 - x2. -/
def xAdd (a b x1 y1 x2 y2 : K) : K :=
  chordSlope x1 y1 x2 y2 ^ 2 - x1 - x2

/-- General chord-line Vieta factorization, assuming the line y=mX+c through
the two curve points P=(x1,y1), Q=(x2,y2). -/
theorem chord_factorization_general (a b m c x1 y1 x2 y2 x3 : K)
    (hx : x1 ≠ x2)
    (hline1 : m * x1 + c = y1) (hline2 : m * x2 + c = y2)
    (hx3 : x3 = m ^ 2 - x1 - x2)
    (h1 : y1 ^ 2 = x1 ^ 3 + a * x1 + b)
    (h2 : y2 ^ 2 = x2 ^ 3 + a * x2 + b) :
    (X ^ 3 + C a * X + C b - (C m * X + C c) ^ 2)
      = (X - C x1) * (X - C x2) * (X - C x3) := by
  have hden : x2 - x1 ≠ 0 := sub_ne_zero.mpr (Ne.symm hx)
  have h1' : (m * x1 + c) ^ 2 = x1 ^ 3 + a * x1 + b := by
    rw [hline1]
    exact h1
  have h2' : (m * x2 + c) ^ 2 = x2 ^ 3 + a * x2 + b := by
    rw [hline2]
    exact h2
  have hdiff0 : (x2 - x1) *
      ((m ^ 2 * (x1 + x2) + 2 * m * c - (x1 ^ 2 + x1 * x2 + x2 ^ 2)) - a) = 0 := by
    calc (x2 - x1) *
          ((m ^ 2 * (x1 + x2) + 2 * m * c - (x1 ^ 2 + x1 * x2 + x2 ^ 2)) - a)
        = ((m * x2 + c) ^ 2 - (x2 ^ 3 + a * x2 + b)) -
          ((m * x1 + c) ^ 2 - (x1 ^ 3 + a * x1 + b)) := by ring
      _ = 0 := by rw [h2', h1']; ring
  have ha_diff : (m ^ 2 * (x1 + x2) + 2 * m * c -
      (x1 ^ 2 + x1 * x2 + x2 ^ 2)) - a = 0 :=
    (mul_eq_zero.mp hdiff0).resolve_left hden
  have ha_eq : a = m ^ 2 * (x1 + x2) + 2 * m * c - (x1 ^ 2 + x1 * x2 + x2 ^ 2) := by
    linear_combination -ha_diff
  have hb_eq : b = (m * x1 + c) ^ 2 - x1 ^ 3 - a * x1 := by
    linear_combination -h1'
  subst x3
  rw [ha_eq] at hb_eq
  rw [ha_eq, hb_eq]
  simp only [C_add, C_mul, C_pow, C_neg, C_sub, C_ofNat]
  ring

/-- Vieta chord factorization: with the chord through P,Q, the cubic
X^3+aX+b-(mX+c)^2 is (X-x1)(X-x2)(X-xAdd). -/
theorem chord_factorization (a b x1 y1 x2 y2 : K)
    (h1 : y1 ^ 2 = x1 ^ 3 + a * x1 + b)
    (h2 : y2 ^ 2 = x2 ^ 3 + a * x2 + b)
    (hx : x1 ≠ x2) :
    (X ^ 3 + C a * X + C b -
        (C (chordSlope x1 y1 x2 y2) * X + C (chordIntercept x1 y1 x2 y2)) ^ 2)
      = (X - C x1) * (X - C x2) * (X - C (xAdd a b x1 y1 x2 y2)) := by
  have hden : x2 - x1 ≠ 0 := sub_ne_zero.mpr (Ne.symm hx)
  have hline1 : chordSlope x1 y1 x2 y2 * x1 + chordIntercept x1 y1 x2 y2 = y1 := by
    simp only [chordSlope, chordIntercept]
    ring
  have hline2 : chordSlope x1 y1 x2 y2 * x2 + chordIntercept x1 y1 x2 y2 = y2 := by
    simp only [chordSlope, chordIntercept]
    field_simp [hden]
    ring
  have hx3 : xAdd a b x1 y1 x2 y2 =
      chordSlope x1 y1 x2 y2 ^ 2 - x1 - x2 := rfl
  exact chord_factorization_general a b (chordSlope x1 y1 x2 y2)
    (chordIntercept x1 y1 x2 y2) x1 y1 x2 y2 (xAdd a b x1 y1 x2 y2)
    hx hline1 hline2 hx3 h1 h2


/-- The point (xAdd, chordSlope*xAdd+chordIntercept) is the third intersection
of the chord line with y^2=x^3+a*x+b. This is the actual chord-law point whose
x-coordinate is the x-coordinate of P+Q (reflection does not change x). -/
theorem xAdd_third_intersection (a b x1 y1 x2 y2 : K)
    (h1 : y1 ^ 2 = x1 ^ 3 + a * x1 + b)
    (h2 : y2 ^ 2 = x2 ^ 3 + a * x2 + b)
    (hx : x1 ≠ x2) :
    onCurve a b (xAdd a b x1 y1 x2 y2)
      (chordSlope x1 y1 x2 y2 * xAdd a b x1 y1 x2 y2 + chordIntercept x1 y1 x2 y2) := by
  unfold onCurve
  have hf := chord_factorization a b x1 y1 x2 y2 h1 h2 hx
  have heval := congrArg (Polynomial.eval (xAdd a b x1 y1 x2 y2)) hf
  simp [chordSlope, chordIntercept] at heval
  simp [chordSlope, chordIntercept]
  linear_combination -heval

/-- a=0 (j=0) specialization of the chord-Vieta factorization. -/
theorem chord_factorization_a0 (b x1 y1 x2 y2 : K)
    (h1 : y1 ^ 2 = x1 ^ 3 + b)
    (h2 : y2 ^ 2 = x2 ^ 3 + b)
    (hx : x1 ≠ x2) :
    (X ^ 3 + C b - (C (chordSlope x1 y1 x2 y2) * X + C (chordIntercept x1 y1 x2 y2)) ^ 2)
      = (X - C x1) * (X - C x2) * (X - C (xAdd 0 b x1 y1 x2 y2)) := by
  simpa using chord_factorization (0 : K) b x1 y1 x2 y2 (by simpa using h1) (by simpa using h2) hx

/-- Numeric example on y^2=x^3+2x+1 over Q: P=(0,1), Q=(8,23),
chord slope 11/4, xAdd=-7/16, and the third point (-7/16,-13/64) is on the curve. -/
example : xAdd (2 : ℚ) 1 0 1 8 23 = -7 / 16 ∧
    onCurve (2 : ℚ) 1 (-7 / 16) (-13 / 64) := by
  constructor
  · norm_num [xAdd, chordSlope]
  · norm_num [onCurve]


/-- The chord law reflects the third intersection in the x-axis to get P+Q.
Its x-coordinate is therefore still xAdd. -/
theorem chord_sum_x_coordinate (a b x1 y1 x2 y2 : K)
    (h1 : y1 ^ 2 = x1 ^ 3 + a * x1 + b)
    (h2 : y2 ^ 2 = x2 ^ 3 + a * x2 + b)
    (hx : x1 ≠ x2) :
    onCurve a b (xAdd a b x1 y1 x2 y2)
      (-(chordSlope x1 y1 x2 y2 * xAdd a b x1 y1 x2 y2 + chordIntercept x1 y1 x2 y2)) := by
  have h := xAdd_third_intersection a b x1 y1 x2 y2 h1 h2 hx
  unfold onCurve at h ⊢
  rw [neg_sq]
  exact h

example : onCurve (2 : ℚ) 1 (-7 / 16) (-(-13 / 64)) := by
  norm_num [onCurve]

end T1478
