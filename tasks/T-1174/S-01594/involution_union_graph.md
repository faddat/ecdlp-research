# Union of two projective involution matchings

Let `h,g` be distinct nonidentity involutions in `PGL_2(F_q)` on `P^1(F_q)`. Give the pairs of `h` the color red and the pairs of `g` the color blue. Exclude loops at fixed points and retain both colors on a shared edge. Set `r=hg`, let `d` be the projective order of `r`, and write `f_h,f_g,f_r` for their numbers of rational fixed points. In particular `d>=2`.

## Components of the colored graph

The graph on the fixed set of `r` is one shared edge if `r` is split semisimple, empty if `r` is nonsplit semisimple, and one isolated vertex if `r` is unipotent. Set `u=1` in the unipotent case and `u=0` elsewhere.

The other components are alternating paths on `d` vertices and alternating cycles on `2d` vertices. The numbers and colors of the paths are as follows.

| Condition | Number of paths | Red edges in each | Blue edges in each |
|---|---:|---:|---:|
| `d` odd, one endpoint fixed by each involution | `f_h-u=f_g-u` | `(d-1)/2` | `(d-1)/2` |
| `d` even, both endpoints fixed by `h` | `(f_h-u)/2` | `d/2-1` | `d/2` |
| `d` even, both endpoints fixed by `g` | `(f_g-u)/2` | `d/2` | `d/2-1` |

If `P` is the applicable total number of paths, there are `(q+1-f_r-dP)/(2d)` alternating cycles. Each cycle has `d` edges of each color.

Indeed, `h r h = r^(-1)` and `g=h r`. Every orbit of `r` outside its fixed set has length `d`. For a semisimple transformation every nonidentity power has the same two geometric fixed points, and for a unipotent transformation the order is prime. The involution `h` either exchanges two length-`d` orbits of `r` or preserves one. In the first case the two orbits together are connected and every vertex has one incident edge of each color, giving one alternating cycle. On a preserved orbit choose the cyclic indices so `r(i)=i+1`. Then `h(i)=a-i` and `g(i)=a-i-1` modulo `d` for some `a`. If `d` is odd the equations `2i=a` and `2i=a-1` each have one solution, giving endpoints of opposite missing colors. If `d` is even precisely one of the equations has solutions and it has two, giving both endpoints of the same missing color. The orbit is connected because moves by `h` and `g` generate it and removing loops does not change connectivity.

On the fixed set of `r`, the maps `h` and `g` coincide. In the unipotent case they fix its unique point. In the semisimple case `h` swaps the two geometric fixed points. For `d>2`, preserving both would make `h` commute with `r`. For `d=2`, preserving both would put `h` in the pointwise torus where the only nonidentity involution is `r`, forcing `g=1`. If both fixed points are rational they therefore give a shared edge.

## Multiplicities among ordered pairs

Write `G=q(q^2-1)`. For split semisimple products take `N=q-1`, and for nonsplit semisimple products take `N=q+1`. For each divisor `d>1` of `N` there are `G phi(d)/2` ordered pairs `(h,g)` with product of that type and of order `d`. Here `phi` is the Euler totient. Put `m=N/d`. The breakdown per fixed product `r` is

| Field and order condition | Possible pairs `(f_h,f_g)` | Number of each type per `r` |
|---|---|---:|
| characteristic two | `(1,1)` | `N` |
| odd characteristic, even `m` | `(0,0)` and `(2,2)` | `N/2` |
| odd characteristic, odd `m` | `(0,2)` and `(2,0)` | `N/2` |

To see this in the split case, put the eigenpoints at zero and infinity, and work on the cyclic set `F_q^*`. Then `r(x)=a x` for an element `a` of order `d`, `h(x)=b/x`, and `g(x)=(b/a)/x`, with exactly one reversing involution for each `b`. In the nonsplit case identify the projective points with `F_(q^2)^*/F_q^*` by viewing `F_(q^2)` as a two-dimensional vector space. The torus consists of multiplications by classes in that quotient. The normalizer maps interchanging the geometric eigenpoints are represented by `x -> b x^q`, which is `[x] -> [b]/[x]` on the quotient because `x^(q+1)` is in `F_q^*`. This gives the same cyclic formulas. In an odd-order torus the square root is unique, so both fixed counts equal 1. In an even-order torus each square has two square roots and exactly half the elements are squares. The element `a` is a square precisely when `d` divides `N/2`. This yields the table.

Each split torus is specified by its unordered pair of rational eigenpoints, so there are `q(q+1)/2` such tori. Each nonsplit torus is specified by its conjugate pair of geometric eigenpoints in the quadratic extension, so there are `q(q-1)/2` such tori. In both cases each torus contributes `phi(d)` products of order `d`, and each product admits the `N` reversing choices just counted.

For a unipotent product, choose its unique fixed point to be infinity and normalize `r(t)=t+1`. There are `q^2-1` nonidentity unipotents since each rational fixed point has `q-1` nonidentity translations. A reversing map has affine multiplier `-1`.

- In odd characteristic the reversors are `h(t)=-t+b` for all `b in F_q`, and both involutions are split. There are `G` ordered pairs in total. The graph has one isolate, one path on `p` vertices, and `(q-p)/(2p)` cycles on `2p` vertices.
- In characteristic two the reversors are `h(t)=t+b` with `b` outside `{0,1}` so that both involutions are nonidentity. There are `(q^2-1)(q-2)` ordered pairs in total. Each such pair gives one isolate and `q/4` alternating squares. There is no unipotent-product pair at `q=2`.

For an unordered-pair statistic invariant under interchanging the two colors, sum the ordered classes and divide by two.

## Subset transfer check

Weight a selected vertex by `z`, a red edge with both endpoints selected by `a`, and a blue edge with both endpoints selected by `b`. The isolate and shared-edge factors are `1+z` and `1+2z+z^2ab`. For an edge with weight `w`, use the matrix with entry `z^j w^(i j)` at row `i` and column `j`, where both indices lie in `{0,1}`. A path factor is the row `(1,z)`, the edge matrices in order, and the column `(1,1)^T`. An alternating cycle factor on `2d` vertices is the trace of the `d`th power of the product of the red and blue edge matrices. Taking terms of vertex degree `n` and both edge degrees at least three counts the `n`-subsets on which both involutions are witnesses.

Run `python work/involution_union_graph.py --max-q 29` to check the predicted colored-component histogram by enumerating every ordered pair of involutions in each prime-power order through 29. The independent computation takes matrix-induced permutations, traverses the actual colored graph, and determines product order from permutation cycles. Run the same script with `--field Q` for the predicted histogram at a single field order.
