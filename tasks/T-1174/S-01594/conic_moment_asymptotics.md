# Leading second factorial moment for a fixed support size

Let `S` be a uniformly chosen `n`-point subset of a nonsingular conic over `F_q`, where `n>=6` is fixed. Let `X` count the distinct off-conic centers that give at least three disjoint pairs of points of `S`. Put `c=n-6` and define

```text
B_k(c) = [x^k y^k] ((1+(x+y)/2)/(1-xy))^c.
```

As `q` tends to infinity through prime powers, the second factorial moment is

```text
E[X(X-1)] = (n!/(n-6)!) q^(-2) ·
  (B_3(c) + B_2(c)/2 + 1/6 + [q odd]/8 + c/4 + c(c-1)/16)
  + O_n(q^(-3)).
```

The coefficient is positive for every `n>=6`. The two parities of `q` have the stated different coefficients, with no further dependence on `q mod 4`. For `E[binom(X,2)]`, divide the formula by two. An explicit evaluation of `B_k` for `c>=1` is

```text
B_k(c) = sum_{j=0}^{min(k,floor(c/2))}
    binom(c,2j) binom(2j,j) binom(c+k-j-1,k-j) / 4^j.
```

Also `B_2(0)=B_3(0)=0`. The term `j` in the sum chooses `j` red-heavy and `j` blue-heavy runs with an odd number of edges. For example, the leading coefficients of the second factorial moment for `n=6,7,8` are respectively `210,10290,169680` in odd characteristic and `120,9660,167160` in characteristic two.

## Counting selected runs

The center-involution correspondence identifies `X(X-1)` with the number of ordered distinct pairs `(h,g)` whose red and blue matchings each have at least three edges inside `S`. Write `d` for the order of `hg`. The graph decomposition and the number of pairs of each type are given in `involution_union_graph.md`. Away from the possible isolated vertex or shared edge of the product, its components are alternating paths on `d` vertices and alternating cycles on `2d` vertices. The number of path endpoints is bounded independently of `q`.

Suppose `S` selects `e` edges of both colors in total, with a fully selected shared edge counted as two. Let `j` be the number of fully selected alternating cycles and let `t` be the number of selected vertices among the possible isolate or shared edge that do not belong to a fully selected shared edge. The ordinary selected components are runs and full alternating cycles. If the shared edge is selected fully, deduct two vertices and two colored edges before computing the number of runs. A run has one more vertex than edge and a full cycle has equally many. Therefore the number of runs is `n-e-t`. Each run or full cycle of bounded size has `O_n(q)` placements, and the isolate and shared-edge vertices have prescribed locations. For fixed values of these statistics the count is

```text
O_n(q^(n-e-t+j)).
```

In particular `e>=6`. This simple bound limits the leading contribution to the cases counted below.

## Products of order greater than n

No whole alternating cycle can be selected in this range. The terms of highest order use exactly three red and three blue edges and have no isolated product-fixed vertex or singly selected shared-edge endpoint. Their vertex count forces exactly `c` ordinary runs, with or without a fully selected shared edge. If the shared edge is selected, the runs need only two edges of each color.

For a prescribed length, choose a direction along each alternating component. An odd number of vertices in a run gives equal red and blue edge counts and `q+O_n(1)` placements. An even number of vertices gives one more edge of its starting color and `q/2+O_n(1)` placements for each starting color. The estimates are uniform in `d>n`. Cycles offer an equal number of starting vertices of both colors and the finitely many path endpoints remove only `O_n(1)` possible starts. A singleton also has `q+O(1)` placements.

Thus a run has the normalized edge enumerator

```text
sum_{k>=0} (xy)^k + (x+y)/2 sum_{k>=0} (xy)^k.
```

For an ordered choice of `c` runs the leading placement counts multiply. Overlap or adjacency of any two runs constrains one start to `O_n(1)` choices once the other is fixed, so deleting these configurations only changes the error by `O_n(q^(c-1))`. Every admissible selection has `c!` orders of its runs. The resulting count per pair is `q^c B_3(c)/c!`, with an extra `q^c B_2(c)/c!` when the product is split. Each leading term has error `O_n(q^(c-1))`. At `c=0` these contributions are exactly zero.

The number of ordered pairs in this range is `q^4+O_n(q^3)`. The split products account for `q^4/2+O_n(q^3)`, from summing `q(q^2-1) phi(d)/2` over `d>1` dividing `q-1` and omitting the bounded orders. The resulting coefficient of `q^(n-2)/c!` in the raw ordered incidence count is `B_3(c)+B_2(c)/2`.

## Products of bounded order

Each fixed order `d` contributes `O_n(q^3)` ordered pairs. If no full cycle is selected, the run bound gives a contribution `O_n(q^(n-3))`. Two or more full cycles also have that bound, since `e-j>=3j>=6`. With a single full cycle of length at least eight, `e-j>=7`. The only leading cases consequently use one full alternating square or hexagon, exactly six colored edges in total, and no selected product-fixed vertices except a complete shared edge.

For `d=3`, an entire hexagon gives the three edges of each color. There are `q/6+O(1)` hexagons per pair. For each one, the other `c` vertices can be selected independently to leading term `q^c/c!`. The number of ordered pairs of order three is `q(q^2-1)`. In characteristic three these are the unipotent products, and otherwise exactly one of the two semisimple tori has order divisible by three. Thus the raw coefficient in units of `q^(n-2)/c!` is `1/6`.

For `d=2`, there are `q/4+O(1)` alternating squares. One entire square supplies two red and two blue edges. The choices that supply the remaining edges are listed below. A prescribed bounded subgraph leaves `q^k/k!+O_n(q^(k-1))` ways to choose `k` further vertices with no additional induced edges. Their adjacency can forbid only `O_n(1)` choices per already prescribed vertex. For `k=0` the count is one.

| How to supply one edge of each color | Extra vertices | Leading placements after choosing the square | Raw coefficient in units of `q^(n-2)/c!` |
|---|---:|---|---:|
| Fully selected shared edge | 2 | 1 | `[q odd]/8` |
| Three-vertex run on another square | 3 | `q` | `c/4` |
| Red and blue edges on two different squares | 4 | `q^2/4` | `c(c-1)/16` |

For the first row in odd characteristic exactly `q(q^2-1)/2` ordered pairs have split product of order two. Characteristic two has no split product of order two. For the other rows the number of order-two pairs is `q^3+O(q^2)` in both parities. The run of length two on a square can start at any of its four positions, and the red and blue edges each have `q/2+O(1)` choices across the squares. Selecting a red and blue edge on the same square uses a three-vertex run and is counted in the middle row. A path component on two vertices has only one edge and choosing it costs an additional power of `q` compared with choosing an edge on any square. The rows requiring extra vertices are absent when `n<7` or `n<8`, respectively.

The remaining raw ordered incidence count is `O_n(q^(n-3))` by the run bound and the bounded number of orders at most `n`. Division by `binom(q+1,n)=q^n/n!+O_n(q^(n-1))` gives the claimed remainder.

The `n=6,7` coefficients agree with the exact two-matching charts. The transfer calculation in `conic_general_center_moments.py` also gives the predicted leading behavior at `n=8,9,10,12` in characteristic two and in odd fields of both residues modulo four, up to field order 16384.
