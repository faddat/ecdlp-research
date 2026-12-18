# Leading center counts from pairs of small product order

Let `S` be a uniformly chosen `n`-point subset of a nonsingular conic over `F_q`, where `n>=6` is fixed. Let `X` count the distinct projective involutions supplying at least three disjoint chord pairs in `S). Put `c=n-6). A support belongs to the small-order event if some two of its witnessing involutions have product of order 2 or 3.

The contribution of the small-order event to the distribution of `X` has the following coefficients in units of `(n!/c!) q^(-2)`, with error `O_n(q^(-3))`.

| Total centers | Odd characteristic | Characteristic two |
|---:|---|---|
| 2 | `1/16 + c(c-1)/32` | `c(c-1)/32` |
| 3 | `1/36 + c/24` | `1/36` |
| 7 | `0` | `c/168` |
| All other totals | `0` | `0` |

In the generic configurations responsible for this table, every pair of witnessing involutions has small product order. The table therefore counts unmarked supports directly. For seven-point supports it gives all 350 units of the odd `P(X=3)` coefficient, and all 140 units of `P(X=3)` and 30 units of `P(X=7)` in characteristic two.

## Marked supports

Order the marked pair as `(h,g)` with colors red and blue, and write `d` for the order of `hg`. The alternating components are those of `involution_union_graph.md`. The counting bound in `conic_moment_asymptotics.md` shows that among orders 2 and 3, the leading configurations select one full alternating cycle and exactly three edges of each color in total. With no full cycle, at least six edges each cost a power of `q`. Selecting two full cycles already costs at least six powers even after allowing one placement factor for each cycle. There are only `O(q^3)` ordered pairs of each small order, so these other cases contribute `O_n(q^(n-3))` raw incidences. Bounded path components and selected isolated product-fixed points have the same lower-order effect.

The possible cores and their raw ordered incidence coefficients in units of `q^(n-2)/c!` are as follows.

| Product order | Core | Size | Raw ordered coefficient |
|---:|---|---:|---|
| 2 | One square and the shared edge | 6 | `[q odd]/8` |
| 2 | One square and one three-vertex run on another square | 7 | `c/4` |
| 2 | One square and separate red and blue edges on two other squares | 8 | `c(c-1)/16` |
| 3 | One complete hexagon | 6 | `1/6` |

There are `q^3+O(q^2)` ordered pairs of order 2, and `q(q^2-1)` of order 3. Each pair of order 2 has `q/4+O(1)` squares. Odd characteristic provides `q(q^2-1)/2` ordered pairs with split product of order 2, and each has one shared edge. There is no shared edge for order 2 in characteristic two. Once the full square is chosen, there are `q+O(1)` placements of a three-vertex run. For the distinct edges there are `q/2+O(1)` red choices and `q/2+O(1)` blue choices, and placing them on the same square removes only `O(q)` pairs of choices. For order 3 there are `q/6+O(1)` hexagons. For a core of size `s`, the generic number of filler choices is `q^(n-s)/(n-s)!+O_n(q^(n-s-1))` when `n>=s`, and the empty filler is unique. A row is absent when the core is larger than `n`.

Generically every center has all of its matched triples of chords in the core. For any proposed additional matching involving a filler, fix all labels except that filler. The two chords avoiding the filler have distinct endpoints and meet off the conic. The prescribed mate of the filler and this center determine at most one possible filler position. Summing over the bounded number of choices of pairs and endpoints gives `O_n(q^(n-s-1))` exceptional filler choices per core when `n>s`. This also excludes additional chords belonging to centers that already witness the core.

## Generic centers on the cores

For the square with a shared edge, the graph gives a six-set with two concurrent matchings sharing a chord. For the full hexagon, the dihedral group of order six acts regularly on the six vertices and its three reflections give three matchings. In either case the locus of six-sets with at least four centers consists only of the possible rational projective orbits of `T4,T6,T10` from the six-point classification. There are `O(q^3)` such sets, each with a bounded number of marked pairs. These exceptional cores yield only `O_n(q^(n-3))` full incidences. Thus the generic shared-edge core has exactly two centers and the generic hexagon has exactly three.

In odd characteristic choose geometric coordinates making `h(x)=-x` and `g(x)=1/x`. To obtain them, put the two eigenpoints of `h` at zero and infinity. Since `h` and `g` commute and are distinct, `g` exchanges those eigenpoints and is of the form `a/x`. A further scaling over the algebraic closure makes `a=1`. The two larger cores have the coordinates

```text
square and run       x,-x,1/x,-1/x, y,-y,1/y
square and two edges x,-x,1/x,-1/x, y,-y, z,1/z.
```

In characteristic two the two commuting involutions share a unique fixed point. Put it at infinity and scale the translations to `h(x)=x+1` and `g(x)=x+a`, with `a` outside `{0,1}`. Translate one vertex of the full square to zero. The two cores now have the coordinates

```text
square and run       0,1,a,1+a, b,b+1,b+a
square and two edges 0,1,a,1+a, b,b+1, z,z+a.
```

The certificate `conic_small_order_profiles.py` checks all 105 or 420 matching tests using sparse integer polynomials in the homogeneous coordinates. It takes the content of each determinant, meaning the greatest common divisor of its integer coefficients, and compares the cross products of the candidate centers. No nonzero content in the odd models has an odd prime divisor. Thus the identity counts in those models apply in every odd characteristic.

| Core | Characteristic | Determinant content histogram | Generic centers |
|---|---|---|---:|
| Square and run | odd | `0:3, 1:86, 2:14, 4:2` | 3 |
| Square and two edges | odd | `0:2, 1:383, 2:34, 4:1` | 2 |
| Square and run | two | `0:1, 1:98, 2:6` | 7 |
| Square and two edges | two | `1:418, 2:2` | 2 |

Every generic center listed in the certificate has one matching of three chords in its core. In the odd square-and-run core the three centers are `h,g,hg`: the product pairs the endpoints of the run and provides the other pairing of the full square. In the binary square-and-run core the support is the additive subspace generated over `F_2` by `1,a,b`, with one point removed. Its seven nonzero translations each give three pairs. The two-edge cores have just the two marked centers.

### A geometric identity test on the larger cores

The determinant counts can also be proved directly for every fixed full square. Write its vertices as a regular orbit of the four-group `{1,h,g,hg}`. In a matching using just two labels off the square, if they are paired to each other their moving chord stays in the pencil of the four-group involution that relates them. The other two chords have a fixed intersection, so concurrency is an identity only if that intersection is the pencil center. If each moving label instead pairs to a square vertex, specialize the first moving label to one vertex of the fixed chord on the other two square vertices. Two of the chords then meet at that vertex. The third chord cannot contain it, because the mate involution moves every square vertex. If that third chord specializes to a tangent, its tangent point is also a different vertex and the assertion still holds.

On the core with two independent moving pairs, a matching using only one label from either pair cannot be an identity by the unique-partner argument. After the preceding two-label test, the remaining case uses both moving pairs and two square vertices. If a pair is matched internally, the two other chords must meet at its fixed pencil center for all values of the other parameter. If both pairs are internal this forces their pencil centers to coincide. If only one pair is internal, a varying chord through a fixed square vertex would have to pass through the fixed off-conic center for all parameter values. Both are impossible. If neither pair is internal and the two square vertices are joined, one moving chord can be specialized to pass through the first square vertex. The other moving chord cannot then contain that vertex. If the two square vertices are not joined, they attach to different moving pairs. Specialize the moving label paired to the first square vertex to equal the second square vertex. The first two chords meet there and the third chord misses it. This leaves only the marked centers.

On the run core, the moving labels are `y,h(y),g(y)`. Any two are related by a four-group involution and the two-label test gives its center. In a matching using all three moving labels, if two are joined internally then the other two square vertices not joined to the third moving label are also joined internally. Specialize the third moving label to one endpoint of the internal square chord. The cross chord meets the square chord there. The internal moving chord connects the images of that endpoint under two distinct nonidentity four-group elements and misses it.

It remains to consider three cross chords. Index the four-group by `0,1,2,3` under binary addition, with `h=1` and `g=2`. Index the square by taking the square mate of the first moving label as vertex 0. For the other two moving labels there are six ordered choices of distinct square mates. Except for `(1,2)`, the following specializations exhibit two chords meeting at a square vertex absent from the third chord.

| Square mates of the three moving labels | Specialized vertex of `y` | Specialized chords |
|---|---:|---|
| `0,1,3` | 2 | `02,13,03` |
| `0,2,1` | 1 | `01,02,13` |
| `0,2,3` | 2 | `02,23,03` |
| `0,3,1` | 1 | `01,03,13` |
| `0,3,2` | 1 | `01,03,23` |

In the remaining assignment specialize `y` to vertex 0. The chords become the three distinct tangents at vertices 0, 1 and 2. In odd characteristic the tangent equation through a given center is a binary quadratic with at most two projective roots. Three roots would force all its coefficients to vanish, including the middle coefficient because 2 is nonzero. Thus this determinant is also a nonidentity. In characteristic two the remaining assignment gives the translation from vertex 0 to `y`. This yields one new center for each of the four choices of vertex 0, completing the list of seven binary centers without a polynomial enumeration.

## Uniformity over finite fields

Fix a pair and an ordinary square. The geometric identity tests above show that every unwanted matching determinant is nonzero as a polynomial of bounded degree in the remaining one or two moving parameters. For an odd pair the normalized parameters range over a set of at most `q+1` elements in the algebraic closure, even if the simultaneous normalization requires an extension. A nonzero polynomial of bounded degree on an `r`-fold Cartesian grid drawn from this set vanishes at only `O(q^(r-1))` choices. The bound also applies in the binary affine coordinates. Thus the loss is `O(1)` run choices or `O(q)` distinct-edge choices for each square. With `O(q)` squares per pair and the generic filler count, exceptional cores give `O_n(q^(n-3))` full marked incidences.

On each generic core, the full list of centers closes the marking calculation. On the shared-edge and distinct-edge cores there is only one unordered pair. On the hexagon every ordered pair of its three reflections has order 3 and recovers the hexagon. In the odd square-and-run core every pair generates the same four-group and recovers the same kind of component. In the binary square-and-run core any two nonzero translations span a two-dimensional subspace whose two cosets meet the punctured three-dimensional subspace in four and three points. Thus every ordered pair has the square-and-run form. The respective divisors of the ordered counts are `2`, `6`, or `42` according to the number of centers. Dividing by these marking counts and by `binom(q+1,n)` gives the displayed probability table.
