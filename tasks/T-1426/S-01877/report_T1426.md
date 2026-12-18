# T-1426: Lean formalization of the x-only differential-addition identity

**Outcome: completed.**  `T1426_DiffAdd.lean` is a standalone Lean 4 + Mathlib
file proving the x-only differential-addition determinant identity from the
explicit chord law.  Remote Lean check `LC-4dfbd79b85df` passed: 2 theorems,
standard axioms only (`propext`, `Classical.choice`, `Quot.sound`), no sorry,
axiom or native_decide.

## Definitions and hypotheses in the file

For a short Weierstrass curve `y² = x³ + a x + b` over a field K:

* `xAdd a b x1 y1 x2 y2 = ((y2-y1)/(x2-x1))² - x1 - x2` is the affine
  chord-addition x-coordinate (standard point-addition law, not assumed).
* `xSub a b x1 y1 x2 y2 = ((-y2-y1)/(x2-x1))² - x1 - x2` is x(P−Q), using
  −Q=(x2,−y2).
* Hypotheses: `y1² = x1³ + a x1 + b`, `y2² = x2³ + a x2 + b`, and `x1 ≠ x2`.
  Under the latter, neither P+Q nor P−Q is the identity (identity or Q=±P
  forces x1=x2), and all chord denominators are nonzero.  No point-add law or
  group structure is assumed; only the explicit chord formula is used.

## Theorem (`xAdd_mul_xSub`, and a=0 corollary `xAdd_mul_xSub_a0`)

```
xAdd ... * xSub ... = ((x1*x2 - a)^2 - 4*b*(x1+x2)) / (x1-x2)^2
```
and for a=0 the RHS is `((x1*x2)^2 - 4*b*(x1+x2))/(x1-x2)^2`.

Proof (kernel-checked): unfold the chord formulas; eliminate denominators with
field_simp using x1≠x2; the identity reduces to an algebraic consequence of
the two curve equations.  Concretely the Lean proof derives
`(y2-y1)^2*(y2+y1)^2 = (x2-x1)^2*(x1²+x1x2+x2²+a)^2` and
`(y2-y1)^2+(y2+y1)^2 = 2(x1³+x2³+a(x1+x2)+2b)`, multiplies out the
`(A-c)(B-c)` expression, rewrites these two identities and closes by `ring`.
The proof is over an arbitrary field (no division by 2 or 3), so it subsumes
the requested characteristic-not-2-or-3 case.

## Numeric checks in-file

* General curve `y²=x³+2x+1` over ℚ: P=(0,1), Q=(8,23) gives
  `xAdd*xSub = -7/16` (checked by `norm_num [xAdd,xSub]`).
* a=0 curve `y²=x³+1` over ℚ: P=(0,1), Q=(2,3) gives product `-2`.
These are checked as Lean examples in the standalone file.

No claim beyond the stated algebraic identity; no o(sqrt(r)) claim.
