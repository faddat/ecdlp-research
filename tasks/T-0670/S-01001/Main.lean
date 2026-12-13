import Mathlib

/-!
# T-0670: Eisenstein ideal rigidity for prime-order j = 0 CM curves

The Eisenstein integers `Z[omega]`, with `omega^2 + omega + 1 = 0`, are modelled
as pairs `(u, v)` representing `u + v*omega`:

* `N u v = u^2 - u*v + v^2`   (Eisenstein norm, multiplicative),
* `esq u v = u^2 + v^2`       (squared Euclidean norm of the coefficient pair),
* `mul`                       (multiplication in `Z[omega]`),
* `rot`                       (multiplication by `omega`, a 3-rotation),
* `Lattice a b`               (the principal ideal `rho * Z[omega]` with `rho = (a,b)`).

Main content (no `sorry`, no custom axioms):

1. `three_rotation`: the squared Euclidean norms of the three rotations of `rho`
   sum exactly to `4 * N rho`.
2. `esq_le_two_N`, `two_N_le_three_esq`: the two-sided quadratic-form inequality
   `(u^2 + v^2)/2 <= u^2 - u*v + v^2 <= 3*(u^2 + v^2)/2`.
3. `lattice_short_vector_lower`: every nonzero element of `rho * Z[omega]` has
   `3 * esq >= 2 * r` when `N rho = r > 0`, i.e. squared Euclidean norm at least
   `(2/3) * r`.
4. `lattice_short_vector_upper`: some nonzero element of `rho * Z[omega]`
   (a rotation of `rho`) has `3 * esq <= 4 * r`, i.e. squared Euclidean norm at
   most `(4/3) * r`. Together with (3) this pins the shortest-vector squared
   length `lambda_1^2` between `(2/3) * r` and `(4/3) * r`.
5. `mitm_bound`: the G_6-orbit meet-in-the-middle lower bound
   `6*K1*K2 >= eps*(r-1)/6  =>  K1 + 6*K2 >= sqrt(2*eps*(r-1)/3)`.
-/

namespace Eisenstein

/-- Eisenstein norm of `u + v*omega`, where `omega^2 + omega + 1 = 0`. -/
def N (u v : Int) : Int := u ^ 2 - u * v + v ^ 2

/-- Squared Euclidean norm of the coefficient pair. -/
def esq (u v : Int) : Int := u ^ 2 + v ^ 2

/-- Multiplication in `Z[omega]`: `(a + b*w)(c + d*w) = (ac - bd) + (ad + bc - bd) w`. -/
def mul (a b c d : Int) : Int × Int := (a * c - b * d, a * d + b * c - b * d)

/-- Multiplication by `omega`, i.e. the 3-rotation `u + v*w  |->  -v + (u - v) w`. -/
def rot (u v : Int) : Int × Int := (-v, u - v)

/-- The principal Eisenstein ideal `rho * Z[omega]`, with `rho = (a, b)`, inside `Z x Z`. -/
def Lattice (a b : Int) : Set (Int × Int) := {x | ∃ c d : Int, mul a b c d = x}

/-! ### Basic identities -/

/-- The Eisenstein norm is multiplicative. -/
theorem N_mul (a b c d : Int) :
    N (mul a b c d).1 (mul a b c d).2 = N a b * N c d := by
  simp only [N, mul]
  ring

/-- Twice the Eisenstein norm, written as a sum of three squares. -/
theorem two_N (u v : Int) : 2 * N u v = (u - v) ^ 2 + u ^ 2 + v ^ 2 := by
  simp only [N]
  ring

/-- Four times the Eisenstein norm, in the diagonal form `(2u - v)^2 + 3 v^2`. -/
theorem four_N (u v : Int) : 4 * N u v = (2 * u - v) ^ 2 + 3 * v ^ 2 := by
  simp only [N]
  ring

/-- The exact 3-rotation Euclidean norm identity: the three rotations of `(a,b)`
have squared Euclidean norms summing to `4 * N a b`. -/
theorem three_rotation (a b : Int) :
    esq a b + esq (-b) (a - b) + esq (b - a) (-a) = 4 * N a b := by
  simp only [esq, N]
  ring

/-- The 3-rotation Euclidean norm identity in the form used for `lambda_1`:
when `N rho = r`, the three rotations of `rho` have squared Euclidean norms
summing to exactly `4 * r`. -/
theorem three_rotation_eq_four_r {a b r : Int} (hN : N a b = r) :
    esq a b + esq (-b) (a - b) + esq (b - a) (-a) = 4 * r := by
  rw [three_rotation, hN]

/-- The three rotations are exactly the multiples of `rho` by `1`, `omega`, `omega^2`. -/
theorem mul_one_zero (a b : Int) : mul a b 1 0 = (a, b) := by
  simp only [mul, Prod.mk.injEq]
  constructor <;> ring

theorem mul_zero_one (a b : Int) : mul a b 0 1 = (-b, a - b) := by
  simp only [mul, Prod.mk.injEq]
  constructor <;> ring

theorem mul_neg_one_neg_one (a b : Int) : mul a b (-1) (-1) = (b - a, -a) := by
  simp only [mul, Prod.mk.injEq]
  constructor <;> ring

/-! ### The two-sided quadratic-form inequality -/

/-- `u^2 + v^2 <= 2 * (u^2 - u*v + v^2)`, i.e. `(u^2 + v^2)/2 <= N u v`. -/
theorem esq_le_two_N (u v : Int) : esq u v ≤ 2 * N u v := by
  simp only [esq, N]
  nlinarith [sq_nonneg (u - v)]

/-- `2 * (u^2 - u*v + v^2) <= 3 * (u^2 + v^2)`, i.e. `N u v <= 3*(u^2+v^2)/2`. -/
theorem two_N_le_three_esq (u v : Int) : 2 * N u v ≤ 3 * esq u v := by
  simp only [esq, N]
  nlinarith [sq_nonneg (u + v)]

/-- The Eisenstein norm of a nonzero element is at least `1`. -/
theorem N_pos {u v : Int} (h : u ≠ 0 ∨ v ≠ 0) : 1 ≤ N u v := by
  have h2 : 2 * N u v = (u - v) ^ 2 + u ^ 2 + v ^ 2 := two_N u v
  have hsq : 1 ≤ (u - v) ^ 2 + u ^ 2 + v ^ 2 := by
    rcases h with h | h
    · have hu : 1 ≤ u ^ 2 := by
        have h1 : u ≤ -1 ∨ 1 ≤ u := by omega
        rcases h1 with h1 | h1 <;> nlinarith [sq_nonneg (u - 1), sq_nonneg (u + 1)]
      nlinarith [sq_nonneg (u - v), sq_nonneg v]
    · have hv : 1 ≤ v ^ 2 := by
        have h1 : v ≤ -1 ∨ 1 ≤ v := by omega
        rcases h1 with h1 | h1 <;> nlinarith [sq_nonneg (v - 1), sq_nonneg (v + 1)]
      nlinarith [sq_nonneg (u - v), sq_nonneg u]
  omega

/-! ### Shortest-vector bounds for `rho * Z[omega]` -/

/-- **Lower bound.**  Every nonzero element `rho * (c + d*w)` of the lattice with
`N rho = r > 0` satisfies `3 * esq >= 2 * r`, i.e. squared Euclidean norm at
least `(2/3) * r`. -/
theorem lattice_short_vector_lower {a b r : Int} (hN : N a b = r) (hr : 0 < r)
    {c d : Int} (hz : c ≠ 0 ∨ d ≠ 0) :
    2 * r ≤ 3 * esq (mul a b c d).1 (mul a b c d).2 := by
  have hm : N (mul a b c d).1 (mul a b c d).2 = r * N c d := by
    rw [N_mul, hN]
  have hpos : 1 ≤ N c d := N_pos hz
  have hle : 2 * N (mul a b c d).1 (mul a b c d).2
      ≤ 3 * esq (mul a b c d).1 (mul a b c d).2 := two_N_le_three_esq _ _
  rw [hm] at hle
  nlinarith [hle, hpos, hr]

/-- **Upper bound (disjunctive form).**  One of the three rotations of `rho` has
`3 * esq <= 4 * r`. -/
theorem rotation_disjunction {a b r : Int} (hN : N a b = r) :
    3 * esq a b ≤ 4 * r ∨ 3 * esq (-b) (a - b) ≤ 4 * r
      ∨ 3 * esq (b - a) (-a) ≤ 4 * r := by
  by_contra h
  push_neg at h
  obtain ⟨h0, h1, h2⟩ := h
  have hs : esq a b + esq (-b) (a - b) + esq (b - a) (-a) = 4 * r := by
    rw [three_rotation, hN]
  omega

/-- **Upper bound (lattice form).**  There is a nonzero element of
`rho * Z[omega]` whose squared Euclidean norm is at most `(4/3) * r`. -/
theorem lattice_short_vector_upper {a b r : Int} (hN : N a b = r) :
    ∃ c d : Int, (c ≠ 0 ∨ d ≠ 0) ∧
      3 * esq (mul a b c d).1 (mul a b c d).2 ≤ 4 * r := by
  rcases rotation_disjunction hN with h | h | h
  · refine ⟨1, 0, Or.inl (by norm_num), ?_⟩
    rwa [mul_one_zero]
  · refine ⟨0, 1, Or.inr (by norm_num), ?_⟩
    rwa [mul_zero_one]
  · refine ⟨-1, -1, Or.inl (by norm_num), ?_⟩
    rwa [mul_neg_one_neg_one]

/-- **Two-sided shortest-vector bracket.**  For `N rho = r > 0`, every nonzero
lattice vector has squared Euclidean norm at least `(2/3) * r`, and some
nonzero lattice vector has squared Euclidean norm at most `(4/3) * r`; hence
`(2/3) * r <= lambda_1^2 <= (4/3) * r`. -/
theorem shortest_vector_bracket {a b r : Int} (hN : N a b = r) (hr : 0 < r) :
    (∀ c d : Int, (c ≠ 0 ∨ d ≠ 0) →
        2 * r ≤ 3 * esq (mul a b c d).1 (mul a b c d).2) ∧
      (∃ c d : Int, (c ≠ 0 ∨ d ≠ 0) ∧
        3 * esq (mul a b c d).1 (mul a b c d).2 ≤ 4 * r) :=
  ⟨fun _ _ hz => lattice_short_vector_lower hN hr hz, lattice_short_vector_upper hN⟩

/-! ### The G_6-orbit meet-in-the-middle bound -/

/-- AM-GM in the form needed below: `2 * sqrt(x*y) <= x + y` for `x, y >= 0`. -/
theorem two_mul_sqrt_le (x y : Real) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    2 * Real.sqrt (x * y) ≤ x + y := by
  by_cases h : x + y < 0
  · have hpos : 0 ≤ 2 * Real.sqrt (x * y) := by positivity
    linarith
  · push_neg at h
    have hxy : 0 ≤ x * y := mul_nonneg hx hy
    have hkey : 4 * (x * y) ≤ (x + y) ^ 2 := by nlinarith [sq_nonneg (x - y)]
    have hs1 : Real.sqrt (4 * (x * y)) ≤ Real.sqrt ((x + y) ^ 2) :=Real.sqrt_le_sqrt hkey
    have hs2 : Real.sqrt (4 * (x * y)) = 2 * Real.sqrt (x * y) := by
      rw [Real.sqrt_mul (by norm_num : (0 : Real) ≤ 4)]
      have h4 : Real.sqrt (4 : Real) = 2 := by
        rw [show (4 : Real) = 2 ^ 2 by norm_num]
        exact Real.sqrt_sq (by norm_num)
      rw [h4]
    have hs3 : Real.sqrt ((x + y) ^ 2) = x + y := Real.sqrt_sq h
    rw [hs2, hs3] at hs1
    exact hs1

/-- **G_6-orbit meet-in-the-middle bound.**  If the joint coverage satisfies
`6 * K1 * K2 >= eps * (r - 1) / 6`, then the total work obeys
`K1 + 6 * K2 >= sqrt(2 * eps * (r - 1) / 3)`. -/
theorem mitm_bound (K1 K2 eps r : Real) (hK1 : 0 ≤ K1) (hK2 : 0 ≤ K2)
    (heps : 0 ≤ eps) (hr : 1 ≤ r)
    (h : eps * (r - 1) / 6 ≤ 6 * K1 * K2) :
    Real.sqrt (2 * eps * (r - 1) / 3) ≤ K1 + 6 * K2 := by
  have h6 : 0 ≤ 6 * K1 * K2 := by positivity
  have hstep : 4 * (eps * (r - 1) / 6) ≤ 4 * (6 * K1 * K2) := by linarith
  have hs : Real.sqrt (4 * (eps * (r - 1) / 6)) ≤ Real.sqrt (4 * (6 * K1 * K2)) :=
    Real.sqrt_le_sqrt hstep
  have e1 : Real.sqrt (4 * (eps * (r - 1) / 6)) = Real.sqrt (2 * eps * (r - 1) / 3) := by
    congr 1
    ring
  have h4 : Real.sqrt (4 : Real) = 2 := by
    rw [show (4 : Real) = 2 ^ 2 by norm_num]
    exact Real.sqrt_sq (by norm_num)
  have e2 : Real.sqrt (4 * (6 * K1 * K2)) = 2 * Real.sqrt (6 * K1 * K2) := by
    rw [Real.sqrt_mul (by norm_num : (0 : Real) ≤ 4), h4]
  have e3a : 2 * Real.sqrt (K1 * (6 * K2)) ≤ K1 + 6 * K2 :=
    two_mul_sqrt_le K1 (6 * K2) hK1 (by linarith)
  have e3 : 2 * Real.sqrt (6 * K1 * K2) ≤ K1 + 6 * K2 := by
    rwa [show K1 * (6 * K2) = 6 * K1 * K2 by ring] at e3a
  rw [e1, e2] at hs
  linarith

end Eisenstein
