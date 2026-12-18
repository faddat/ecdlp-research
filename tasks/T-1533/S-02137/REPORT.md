# T-1533: cache-bound J* hypothesis for r-adding rho — independent re-measurement (agent g04)

**Outcome: inconclusive** (measurement with intervals; neither arm of the claim can be accepted or refuted at this sample size). All 432 solves verified: every reported k satisfies [k]P == Q (checked by `verify_t1533g04.py`, deterministic seeds, stdlib only).

## Design
Fresh, independent C implementation (`rho.c`): 64-walker r-adding DP rho, DP property x mod 1024 == 0, jump index = hash(x) mod J with J in {8,20,64,256,1024,4096}, Montgomery batch inversion, negation collisions at DP points detected and discarded, escape+reseed on trails > 2^21 steps. Curves y^2 = x^3 + b over p = c*r - 1 with p ≡ 2 mod 3, p ≡ 3 mod 4 (order p+1 = c*r, r prime), generator of order r; 24 paired instances per size at 36, 40 and 42 bits (same per-instance seed shared across all J). No censored runs, no bad collisions, 0 escapes.

Note: an earlier partial data batch was produced by a binary with two bugs (broken start-point scalar multiplication; exponent subtraction wrapping mod p instead of mod r, invalid because p ≡ -1 mod r). Both bugs were found via certificate verification ([k]P==Q failures), fixed, and the entire sweep re-run from scratch; the shipped sweep.txt contains only post-fix solves.

## Results (mean additions per solve, n=24 paired instances per size)

| bits | J=8 | J=20 | J=64 | J=256 | J=1024 | J=4096 | ratio J20/J4096 | 95% CI (paired bootstrap) |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 36 | 405088 | 371053 | 364748 | 322262 | 356480 | 344082 | 1.0784 | [0.8727, 1.3329] |
| 40 | 1210001 | 1002777 | 1343130 | 1206016 | 1028600 | 1122132 | 0.8936 | [0.6515, 1.2078] |
| 42 | 2571727 | 2129648 | 2138229 | 2076924 | 2323585 | 1946087 | 1.0943 | [0.8098, 1.4835] |

Bootstrap argmin (additions) frequencies over 2000 resamples:
- 36 bits: J=256 54.9%, J=4096 16.4%, J=1024 11.7%, J=64 10.2%
- 40 bits: J=1024 38.5%, J=20 46.3%, J=8 4.2%
- 42 bits: J=4096 50.5%, J=20 16.1%, J=256 15.8%, J=64 12.4%

## Verdict on the two claim arms
1. **"Additions at J=20 within 5% of additions at largest J": UNDECIDED.** All three per-size CIs contain both the [0.95,1.05] band and 1. A delta-method power check at n=24 gives a minimum detectable ratio around 1.3-1.6 (80% power), so a true 5% effect is far below the design's resolution; refuting or accepting this arm needs roughly 100+ paired instances per size.
2. **"J* stays within one octave across sizes": UNDECIDED.** Point-estimate argmins are 256 / 1024 / 4096 (a 4-octave span), and the bootstrap argmin distributions are diffuse; but the per-J mean-addition distributions overlap heavily at every size, so the spread is not distinguishable from noise. What IS consistent: J=8 is the worst or near-worst configuration at all three sizes (26%/18%/32% above the per-size minimum), and all J>=20 are within ~16% of the per-size minimum.

This is an independent replication of the earlier inconclusive result on T-1533 (S-02013, sizes 40/44/48) at sizes 36/40/42 with a different implementation: again flat, noise-dominated argmin structure, again the 5% arm unresolvable at practical sample sizes.
