# T-1589: Lean 4 negation-walk DP collision sign-case algebra

**Outcome: completed.** `T1589_Negation.lean` is standalone Lean 4 + Mathlib.
Remote Lean check **LC-59577674a6a3** accepted 10 theorems, axioms only
propext/Classical.choice/Quot.sound (or none), no sorry/axiom/native_decide.

## Model and results
The ZMod r scalar model is stated explicitly (r prime): P=1, Q=k,
aP+bQ = a+b*k. Theorems:
* `recover_unique`: a+b*k=a'+b'*k, b≠b' => k=(a−a')/(b'−b) and uniqueness.
* `sign_collision`: for any s, a+b*k=s(a'+b'*k) and b≠s*b' => k=(s*a'−a)/(b−s*b').
* `negation_collision`: the s=−1 specialization gives k=−(a+a')/(b+b').
* `sign_degenerate_iff`: if b=s*b' then the sign collision is equivalent to a=s*a' (so no k information or no solution).
* `degenerate_all_iff`, `degenerate_collision_iff`: ordinary b=b' cases.
* Three numeric ZMod101 examples checked by decide.

Both signs are unified by arbitrary s (s=±1 included); the s=1 and s=−1
degenerate hypotheses are covered by `sign_degenerate_iff`/`degenerate_from_sign`.
No o(sqrt r) claim.
