import Mathlib

namespace RigidityCenter

/-- In coordinates (s², st, t²), a trace-zero matrix [a b; c -a]
    sends each parameter (s,t) to (a*s+b*t,c*s-a*t). Its paired
    chord coefficients pair to zero with the center (-b,a,c),
    whose conic determinant is nonzero. The identities hold in
    characteristic two as well. -/
theorem trace_zero_center {K : Type*} [Field K] (a b c : K)
    (invertible : a * (-a) - b * c ≠ 0) :
    (-b) * c - a ^ 2 ≠ 0 ∧
      ∀ s t : K,
        (t * (c * s - a * t)) * (-b) -
        (s * (c * s - a * t) + t * (a * s + b * t)) * a +
        (s * (a * s + b * t)) * c = 0 := by
  constructor
  · intro on_conic
    apply invertible
    calc
      a * (-a) - b * c = (-b) * c - a ^ 2 := by ring
      _ = 0 := on_conic
  · intro s t
    ring

end RigidityCenter
