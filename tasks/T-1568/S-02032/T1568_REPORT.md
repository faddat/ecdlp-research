# T-1568: G6 orbit partition and #E(F_p)=1+6A+3B+2C (Lean 4)

**Outcome: completed.** `T1568_OrbitCount.lean` is standalone Lean 4 + Mathlib, includes the T-1541 G6 orbit development verbatim, and adds the orbit-count identity. Remote check **LC-c72f2ed29d8e** accepted **51 named theorems** (37 from T-1541 + 14 new ones) and the kernel-checked p=7 examples. Axioms are only `propext`, `Classical.choice`, `Quot.sound`; no sorry/axiom/native_decide, no asymptotic claim.

## Hypotheses and setup
`p : Nat` is prime with `3 < p`; `b : ZMod p` is nonzero; `β : ZMod p` satisfies `β^2+β+1=0` (explicit primitive cube root, equivalent to p≡1 mod3). The T-1541 definitions `Aff p b`, `u P = P.x^3`, `phi`, `neg` and `orbit β (beta_cube hβ) P` are reused. `uFiber b u0 = {P : Aff p b | u P = u0}` (with a Fintype instance for Aff obtained by equivalence with on-curve pairs). `A,B,C` count the u-fibers of sizes 6,3,2 respectively.

## Proved partition and count
1. `uFiber_eq_orbit`: for every affine P, `uFiber (u P) = orbit P` by T-1541's `u_eq_iff_mem_orbit`. Hence every nonempty fiber is exactly one G6 orbit and different nonempty fibers (different u) are disjoint orbits.
2. `uFiber_card_cases`: every fiber has cardinal exactly 0, 2, 3 or 6 (T-1541 `orbit_card_two/three/six`: x=0 and y≠0 gives 2; y=0 gives 3 with b≠0; x≠0,y≠0 gives 6). There are no other cases because b≠0 forbids (0,0).
3. `affine_card_eq_sum_uFiber`: the affine set is partitioned by u, so `|Aff| = Σ_u |uFiber u|`.
4. `affine_card_orbit_count`:
   `|Aff p b| = 6A + 3B + 2C`.
   Proof: by the case classification each fiber cardinal equals its 0/2/3/6 indicator sum; sum over u and use the indicator-sum lemma.
5. `pointCount_orbit_count`:
   `|Aff p b| + 1 = 1 + 6A + 3B + 2C`
   (the +1 is the point at infinity, i.e. the projective count).
   `pointCount_congruence`: `#E(F_p) % 6 = (1 + 3B + 2C) % 6`.
6. `yZero_mem_iff_fiber_three` gives P.y=0 iff its u-fiber has size3; summing these fibers gives
   `yZeroPoints_card_eq_three_B : #(y=0 points) = 3B`, and `B_eq_yZero_div_three : B = #(y=0)/3`.
   Analogously `xZero_mem_iff_fiber_two`, `xZeroPoints_card_eq_two_C : #(x=0)=2C`, and `C_eq_xZero_div_two : C = #(x=0)/2`.

## Finite examples
Over p=7,b=1,β=2 the kernel `decide` checks `A=B=C=1`, `#(y=0)=3`, `#(x=0)=2`, and `|Aff|+1 = 12`. Indeed `1+6·1+3·1+2·1=12`, and 12%6=6%6=0. The copied T-1541 examples also check representative orbits of sizes 6, 3 and 2.
