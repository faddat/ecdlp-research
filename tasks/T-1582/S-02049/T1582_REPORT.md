# T-1582: negation-orbit canonical representative uniqueness (Lean 4)

**Outcome: completed.** `T1582_NegOrbit.lean` is standalone Lean 4 + Mathlib. Remote check **LC-f2b0015adb7b** accepted **5 named theorems** plus a p=7 kernel example, with only the standard axioms `propext`, `Classical.choice`, `Quot.sound`; no sorry/admit/native_decide and no asymptotic claim.

## Assumptions
`G` is a finite additive abelian group (the elliptic-curve group `E(F_p)` written additively, so negation is inversion), with `Odd (Fintype.card G)`. An elliptic curve group of odd prime order r satisfies this; primality is not otherwise used, so the result holds for every finite additive abelian group of odd order. No group-law implementation is needed beyond Mathlib's additive-group lemmas.

## Proved results
* `neg_eq_self_iff`: `-x = x ↔ x = 0`. Forward direction: `-x=x` gives `2 • x = 0`, so `addOrderOf x ∣ 2` and `addOrderOf x ∣ |G|`; since |G| is odd the gcd is 1, hence `addOrderOf x = 1` and x=0. Thus the exceptional case x=-x is exactly the zero element.
* `mem_negOrbit`: `y ∈ negOrbit x ↔ y=x ∨ y=-x` for `negOrbit x = {x,-x}`; `negOrbit_zero`: the exceptional orbit of 0 is the singleton `{0}`.
* `negOrbit_card_eq_two`: for every x≠0, `(negOrbit x).card = 2` (x and -x are distinct by `neg_eq_self_iff`, then `Finset.card_pair`).
* `existsUnique_sign_true`: for any Boolean sign `sign : G → Bool` satisfying `sign(-x) ≠ sign(x)` for every x≠0, every nonzero negation orbit contains **exactly one** representative with `sign=true`. Proof: if sign x is true, x is the unique choice and -x has the opposite sign; otherwise sign(-x) is true and is the unique choice. This is the sign-defined transversal/half-set uniqueness statement.
* Finite example: in the additive group ZMod 7 (card 7), `negOrbit 1` has cardinal 2 (kernel checked).
