# T-1474: Lean 4 Pollard-rho collision algebra and group-module version

**Outcome: completed.** `T1474_Collision.lean` is standalone Lean 4 + Mathlib.
Remote Lean check **LC-c2e148944857** accepted 11 theorems with standard axioms
only (`propext`, `Classical.choice`, `Quot.sound` or none), no sorry, axiom,
or native_decide.

## ZMod r scalar statements (copied/independently rechecked from the T-1450 development)
For prime r and a,b,a',b',n : ZMod r:
* `recover_unique`: a+b*n=a'+b'*n and b≠b' imply n=(a-a')/(b'-b) and uniqueness over all solutions.
* `degenerate_all_iff` / `degenerate_collision_iff`: if b=b', collision is equivalent to a=a'; all n work iff a=a', otherwise no n.
* `sign_collision` and `negation_collision`: the ε-sign variant and the ε=-1 negation case.
* Three numeric examples in ZMod 101 checked by decide.

## Group-side statement under explicit scalar-action hypotheses
`G` is an additive commutative group and a `Module (ZMod r) G` (explicitly stated;
no EC group formalization is assumed). The extra hypothesis is
`hfree : ∀ a b : ZMod r, a • P = b • P → a = b` (faithful scalar action on P):
* `group_recover`: from `Q=n•P`, the collision
  `a1•P + b1•Q = a2•P + b2•Q`, and `b1≠b2`, prove
  `n=(a1-a2)/(b2-b1)` and uniqueness: any m satisfying Q=m•P and the same
  collision equals n.
* `group_degenerate_none`: if b1=b2, a1≠a2, and Q=n•P, the collision has no solution.
* `group_degenerate_all`: if b1=b2 and a1=a2, the collision equality holds for every n.
Proofs normalize `b•(n•P)=(b*n)•P`, add the scalar multiples via `add_smul`, and
apply `hfree` to get the ZMod scalar collision, then use `recover_unique`.
No asymptotic or o(sqrt(r)) claim is made.
