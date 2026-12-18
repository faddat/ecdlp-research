# Large-order cores of two three-chord matchings

The two colors label two distinct centers. Let \(h,g\) be their conic involutions and suppose that the order of \(gh\) is larger than the support size \(n\). The selected graph has three edges of each color. Its components with edges are alternating paths, together with a possible common chord, which is an edge of both colors. A full alternating cycle would have twice the order of \(gh\) as its length and cannot fit on the support. A path is recorded by its color word, modulo reversal, preserving the names of the colors.

The following are all the color-preserving types. Every indicated center has exactly three chords at a generic point.

| Common chord | Alternating paths | Centers |
|---|---|---:|
| no | `B B B R R R` | 2 |
| no | `B B R R RB` | 2 |
| no | `B B R RBR` | 2 |
| no | `B BRB R R` | 2 |
| no | `B R RB RB` | 2 |
| no | `B R RBRB` | 2 |
| no | `B RB RBR` | 2 |
| no | `B RBRBR` | 2 |
| no | `BRB R RB` | 2 |
| no | `BRB RBR` | 2 |
| no | `BRBRB R` | 2 |
| no | `RB RB RB` | 2 |
| no | `RB RBRB` | 2 |
| no | `RBRBRB` | 2 |
| yes | `B B R R` | 2 |
| yes | `B R RB` | 2 |
| yes | `B RBR` | 2 |
| yes | `BRB R` | 2 |
| yes | `RB RB` | 3 |
| yes | `RBRB` | 2 |

If color swapping is allowed, the two lists have 11 and 5 types. In the exceptional three-center type the two paths can be parametrized by \(x,1/x,ax\) and \(y,1/y,ay\). The third matching is \((0,\infty),(x,ay),(y,ax)\); its involution is \(t\mapsto axy/t\).

## Exact identity certificate

Over an algebraic closure, choose the fixed points of \(gh\) as \(0,\infty\), so that the normal form is \(h(t)=1/t\), \(g(t)=a/t\). Indeed, \(h\) conjugates the product to its inverse and exchanges its eigenpoints. Use an independent variable as the first point on each path. The rest of the path then consists of explicitly determined Laurent monomials in \(a\) and that variable. When the common chord is present, its endpoints are \(0,\infty\). Points in unused singleton components can be given independent variables. A matching using such a point cannot be identically concurrent, because the other two chords determine a center and hence at most one possible partner of the point in its chord.

The program tests the chord determinant for each of the 15 matchings of each six-subset of the core. It groups concurrent matchings that share two chord edges. Two such chords determine the center, and all triples from the same center are connected by replacements of one edge. The verifier checks that each resulting group is the set of all triples drawn from its full collection of chord edges. Every nonzero determinant has integer content 1, so a change of characteristic creates no new identity in \(a\) and the seed variables.

There are also no additional identities in the seed variables on specializing \(a\) to a value of order greater than four. For each nonzero determinant, group its terms by their seed exponents and remove the invertible powers of \(a\) from the resulting coefficient polynomials. A coefficient that becomes \(1\) excludes a vanishing specialization. The other cases give 52 distinct coefficient systems. Over \(\mathbb Q[a]\) the radical of every common gcd divides \(a\prod_{d=1}^4(a^d-1)\). Bézout computations involve only denominators \(1,2,3,4,5\). For characteristics \(2,3,5\), a direct modular gcd check gives the same radical bound. This certifies the table uniformly whenever the product order exceeds \(n\).

## Contribution to the \(q^{-2}\) count

Write \((n)_m=n(n-1)\cdots(n-m+1)\), and let \(k\) be the number of path components in a row of the table. The row uses \(6+k\) core vertices. Its coefficient in the ordered-pair incidence probability at \(q^{-2}\) is
\[
(n)_{6+k}\,\frac{2^{-s-o}}{\prod_w m_w!}.
\]
Here \(s\) is 1 when the common chord is selected, \(o\) is the number of paths of odd length, and \(m_w\) is the multiplicity of each path word. A prescribed starting color gives \(q+O_n(1)\) choices for each directed path. On an odd-length path, both orientations have that starting color, giving the factor \(1/2\). The multiplicity factorials remove the order of identical components. A common chord is possible only for the split torus, which contributes half the leading ordered-pair count. Pair placements with a bounded product order or accidental determinant zero are lower order within the large-order path count.

The following weights sum the coefficients after removing the factor \((n)_{6+k}\).

| \(k\) | Two centers | Three centers |
|---:|---:|---:|
| 1 | \(3/2\) | 0 |
| 2 | \(2\) | \(1/4\) |
| 3 | \(25/24\) | 0 |
| 4 | \(25/128\) | 0 |
| 5 | \(1/64\) | 0 |
| 6 | \(1/2304\) | 0 |

The probability contribution for center number \(j\) is obtained by dividing the ordered-pair coefficient by \(j(j-1)\). In the three-center type the other two products have ratios \(xy\) and \(axy\), which also have large order generically. Its contribution to the probability of three centers is \((n)_8/(24q^2)\). Small-order strata with a full cycle have their own contributions.

```sh
python work/conic_two_matching_cores.py
```

The JSON records the center chord sets, the determinant contents, the checks for specialization of \(a\), and the ordered-pair weights.
