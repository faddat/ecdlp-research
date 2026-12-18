import Mathlib

namespace T1447

/-- F_1063 is represented by canonical residues mod 1063. -/
def MOD : Nat := 1063
def RORD : Nat := 1129

/-- Curve E: y^2 = x^3 + 3 over F_1063 (j=0, prime order r=1129). -/
def onCurve (x y : Nat) : Prop :=
  (y * y) % MOD = (x * x * x + 3) % MOD

/-- For a chord slope s, the usual affine addition formulas
    x3 = s^2 - x1 - x2, y3 = s*(x1-x3) - y1, written modulo 1063. -/
def xAddNat (x1 x2 s : Nat) : Nat := (s * s + 2 * MOD - x1 - x2) % MOD
def yAddNat (x1 y1 x3 s : Nat) : Nat := (s * (x1 + MOD - x3) + MOD - y1) % MOD

/-- The slope condition (y2-y1) = s*(x2-x1) mod 1063. -/
def slopeOK (x1 y1 x2 y2 s : Nat) : Prop :=
  (s * (x2 + MOD - x1)) % MOD = (y2 + MOD - y1) % MOD

/-- The G6 quotient coordinate u = x^3. -/
def u (x : Nat) : Nat := (x * x * x) % MOD

/-- Two admissible unordered pairs {P,Q1} and {P,Q2} with the same
    (u(P),u(Q),u(P-Q))=(1,292,681) but different u(P+Q)=506 vs 870.
    The slopes are explicit witnesses for the affine chord formulas. -/
theorem u_differential_addition_counterexample :
    onCurve 1 2 ∧ onCurve 828 362 ∧ onCurve 266 364 ∧ onCurve 87 994 ∧
    onCurve 183 362 ∧ onCurve 883 699 ∧ onCurve 462 44 ∧
    1 ≠ 828 ∧ 1 ≠ 183 ∧ 828 ≠ 183 ∧
    slopeOK 1 2 828 362 557 ∧
    xAddNat 1 828 557 = 87 ∧ yAddNat 1 2 87 557 = 994 ∧
    slopeOK 1 2 828 (MOD - 362) 488 ∧
    xAddNat 1 828 488 = 266 ∧ yAddNat 1 2 266 488 = 364 ∧
    slopeOK 1 2 183 362 551 ∧
    xAddNat 1 183 551 = 462 ∧ yAddNat 1 2 462 551 = 44 ∧
    slopeOK 1 2 183 (MOD - 362) 1061 ∧
    xAddNat 1 183 1061 = 883 ∧ yAddNat 1 2 883 1061 = 699 ∧
    u 828 = u 183 ∧ u 266 = u 883 ∧ u 87 ≠ u 462 := by
  norm_num [onCurve, xAddNat, yAddNat, slopeOK, u, MOD]

end T1447
