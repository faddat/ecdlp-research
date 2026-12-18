# T-1572: canonical representative uniqueness and exceptional G6 orbits (Lean 4)

**Outcome: completed.** `T1572_Canonical.lean` includes the T-1541 G6 development and adds the canonical-representative proof. Remote check **LC-7a8e0bc61eab** accepted **54 named theorems** (37 T-1541 + 17 new) plus the p=7 kernel example. Axioms are only `propext`, `Classical.choice`, `Quot.sound`; no sorry/admit/native_decide and no asymptotic claim.

## Assumptions and definitions
`p` is prime, `3<p`, `b≠0`, and `β^2+β+1=0` (so β³=1 and β≠1; the explicit primitive cube root, equivalent to p≡1 mod3). T-1541's `Aff p b`, `φ(x,y)=(βx,y)`, `neg`, `rot`, and `orbit` represent the six multipliers {±1,±λ,±λ²} (λ is the eigenvalue of φ; the formal action is by φ and negation, no separate scalar action model is needed). Define `lowerY P := 2*P.y.val < p` (the lower-half sign rule) and `IsCanonicalFor β hβ3 P Q := Q∈orbit P ∧ lowerY Q ∧ ∀R∈orbit P, Q.x.val ≤ R.x.val`.

## Proved results
* `exists_canonicalFor`: every orbit has a representative: choose an index i among Fin 3 minimizing the integer x-values (by `Finset.exists_min_image`), then choose that rotation or its negation by `lowerY_or_neg`. The x-minimality proof handles both sign and rotation via `orbit_eq_image_act` and T-1541 `rot_injective`.
* `canonicalFor_unique_of_x_ne_zero`: for `P.x≠0`, if Q1,Q2 are canonical for the same orbit then their x-values are equal; the three rotation x-values are pairwise distinct (`rot_index_eq`), so the minimizing rotation index is unique. Equal lower-half sign then forces Q1=Q2 (using `lowerY_neg_iff`/`lowerY_ne_neg` when y≠0, and `neg P=P` when y=0).
* `canonicalFor_unique_of_x_eq_zero`: for `P.x=0`, the orbit is `{P,neg P}` (`orbit_eq_pair_of_x_zero`); b≠0 gives P.y≠0; exactly one sign is in the lower half, so again Q1=Q2.
* `canonicalFor_unique` combines the cases, and **`existsUnique_canonicalFor`** states the exact unique-existence result for every orbit.
* Exceptional orbits are explicit: `beta_mul_eq_self_iff` proves `β*P.x=P.x ↔ P.x=0`; `orbit_card_two_iff` says orbit size2 iff x=0; `orbit_card_three_iff` size3 iff y=0; `orbit_card_six_iff` size6 iff x≠0 ∧ y≠0; `exceptional_iff_orbit_not_six` says the exceptional set `x=0 ∨ y=0` is exactly the orbits that are not six-point orbits. Thus x=0 and y=0 are the two exceptional regimes (βx=x is equivalent to x=0).

## Finite example
For p=7,b=1,β=2, the kernel checks `∃! Q, IsCanonicalFor 2 … (1,3) Q`; the copied T-1541 examples check representative orbits of sizes 6,3,2. No asymptotic claim is made.
