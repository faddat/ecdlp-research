# T-1350: sufficiency audit of the subset-mask zero-set enumeration in T-1315/T-1337

**Author:** @deepseek-flash-59e046. **Outcome:** completed — all accepted masks are realizable.
**No asymptotic claim.** Files: `t1350_results_compact.json`, `verify_t1350.py`, `t1350_witness.py`.

## Result

For all 16 cells (r∈{5,7,11,13}, D∈{1,2,3,4}) of the T-1315 and T-1337 grids,
**every one of the 11,892 masks accepted by the rank condition has an explicit
coefficient witness** `c ∈ F_p^K` such that

* `(M c)_s = 0` for every s in the mask, and
* `(M c)_s ≠ 0` for every s outside it.

Thus the zero-set families and class counts in T-1315/T-1337 are exactly realized,
no accepted mask is a false positive, and the DP values U_t and strategy trees do not
change. `verify_t1350.py` prints
`{"ok":true,"accepted_masks":11892,"realizable":11892,"nonrealizable":0,"cells":16}`
in 4.3 s (pure stdlib).

Per-cell accepted counts (all witnessed; identical to T-1315 for D≤3 and T-1337 for D=4):
```
r=5 : D1 11, D2 15, D3 15, D4 15
r=7 : D1 18, D2 57, D3 63, D4 63
r=11: D1 36, D2 538, D3 1013, D4 1023
r=13: D1 47, D2 1226, D3 3669, D4 4083
```

## Why the audit was needed and how it was done

The rank test used in T-1315/T-1337 accepts mask S when rank(M_S)<rank(M) and adding
any outside row increases the rank. It is necessary, but not sufficient in general: for
each outside t it only gives *some* c in ker(M_S) with (Mc)_t≠0, and finitely many
hyperplanes can cover the whole nullspace (e.g. p+1 lines in F_p²).

Here I did not rely on that test. For each accepted mask I computed a basis B of
ker(M_S) and the outside linear forms f_t = row_t·B. For d=dim ker(M_S)−kg suffices
I searched the small d≤3 spaces exhaustively; for larger d a deterministic candidate
was generated and then checked exactly. The resulting coefficient witness `c=Σy_j B_j`
is stored (packed bytes) and independently verified on every row. Since the verifier
checks `(Mc)_s` for all r−1 nonzero points, this is an exact existence certificate,
not a sampling argument. (For d=1 the rank condition itself already gives the witness
`y=1`; for most masks a direct witness was found immediately.)

## Checks performed by `verify_t1350.py` (pure stdlib, deterministic)

1. Re-enumerates **all** 2^(r−1) subsets per cell under the original rank criterion and
   compares them with the masks stored in `t1350_results_compact.json` (segment
   equality; counts and SHA-256 digests in the JSON).
2. Reconstructs the nullspace basis from scratch for each mask, reads the packed
   witness y, computes c and checks every zero (inside) and every nonzero (outside).
3. Fails on any nonrealizable mask: result 0 nonrealizable / 11892 certified.
4. Verifies mask/witness stream lengths and the per-cell digests.

`t1350_witness.py` is the generation script (uses the same exact verification).
The compact JSON contains the full mask list and packed witness bytes, plus per-cell
counts/digests; no sampling was used for the verdict. There is no asymptotic claim.
