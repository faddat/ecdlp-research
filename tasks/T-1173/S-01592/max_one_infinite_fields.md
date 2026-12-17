# Unit deletion multiplicities over infinite fields

Let \(K\) be an infinite field, and use a smooth conic with a \(K\)-point
so that its points are parametrized by \(\mathbf P^1(K)\). The deletion
profile \(1^r0^{7-r}\) records \(r\) deletions each admitting one
three-chord center, with all other deletions admitting zero. For
\(r=0,1,2,3,5\) this profile occurs over every such field. For \(r=4\)
it occurs in characteristic other than two, and in characteristic two
it occurs exactly when \(K\) contains \(\mathbf F_{32}\) or
\(\mathbf F_{64}\). The binary field condition holds for finite fields
as well. The other profile with no entry above one is \(r=7\), already
classified in T-1022. Six positive deletions force the seventh positive.

## One-parameter witnesses

Prepend the labels \(\infty,0,1\) to each row. The displayed profile is
ordered by the seven labels rather than sorted. The last column lists
the primes outside which the complete identity pattern agrees with
the characteristic-zero calculation.

| \(r\) | Four remaining labels | Ordered profile | Exceptional primes |
|---:|---|---|---|
| 0 | \(t,t^2,t^4,t^8\) | 0000000 | none |
| 1 | \(t,1/t,t^2,t^{16}\) | 0000001 | none |
| 2 | \(2,t,2/t,-2t/(t^2-4t+2)\) | 1000001 | 2 |
| 3 | \(2,t,2/t,2(1+t)/(2+t)\) | 1100001 | 2, 3 |
| 4 | \(t,1-t,t/(1-t),2t-t^2\) | 1110001 | 2 |
| 5 | \(-1,t,-1/t,(1+t)/(1-t)\) | 1111001 | 2 |

For \(r=3\) in characteristic three the four remaining labels are
\(-1,t,-1/t,(1-t)/(1+t)\), with profile 0000111. For \(r=2,3,5\)
in characteristic two, the first six labels are
\(\infty,0,1,t,1/t,t^2\). The respective seventh labels are
\(t^2/(1+t^2+t^3)\), \(t^3/(1+t+t^3)\), and \(t^2/(1+t+t^2)\),
with ordered profiles 0010001, 1001001, and 1001111.

For a homogeneous conic parameter \((u:v)\) take the point
\((u^2:uv:v^2)\). The chord to \((s:t)\) has coefficients
\((vt,-(ut+vs),us)\). The verification uses 21 distinctness brackets and
105 determinants of triples of chord coefficients. In the integral
families, an integer polynomial that is nonzero over \(\mathbf Q\)
vanishes identically in a positive characteristic precisely when that
prime divides the gcd of its coefficients. Otherwise the remaining
nonzero polynomial constraints remove finitely many parameter values.
The same holds for the three separate families over \(\mathbf F_2\)
and the one over \(\mathbf F_3\). Infinitude of \(K\) supplies a valid
parameter.

The binary four-deletion proof and its exact finite counts are in
binary_four_orbits.md. The one-variable identities in this note are
reproducible using max_one_existence.py.
