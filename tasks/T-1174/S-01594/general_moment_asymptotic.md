# Second factorial moment at a fixed chord threshold

Fix n,r≥1. For a uniform n-subset of the q+1 rational conic points let X count distinct involutions with at least r disjoint two-cycles entirely inside the support. Write M=E[X(X−1)]. The following estimates concern q→∞ through prime powers. Constants in the error terms may depend on n,r. A falling factorial (n)_j equals zero for j>n.

## Exponents

1. If n<2r, M=0.
2. If n≥2r+1, the exponent of q in M is

       max(4−2r, 3−2r+floor(r/2)).

3. If n=2r, r≥2, and either q is odd or r is even, the exponent is 3−2r+floor(r/2). At n=2,r=1 one has the exact identity M=(q−1)(q−2).
4. If n=2r, q is even and r≥3 is odd, use the set of choices

       (s=0, d>1 dividing gcd(r,q²−1)),   (s=1, d>1 dividing gcd(r−1,q−1)).

   If it is empty, the moment is zero. Otherwise set c=max((r−s)/d) over these choices. The exponent is 3−2r+c. For example, r=5 gives zero at q=2^m for odd m and exponent −6 for even m.

An asserted exponent e means upper and lower bounds by positive constants times q^e, uniform on the stated subsequence for sufficiently large q.

## Proof of exponents

Fix an ordered pair of distinct involutions with product of order d. Take precisely r witnessed edges of each color as certificates. Their union has alternating paths, complete alternating 2d-cycles, and possibly one double edge where the two colored edges coincide. If there are u open path components and c complete 2d-cycles, their vertex count is 2r+u. There are O(q) choices for each path or cycle once its length is specified: a starting vertex and the first color determine the rest. The shared double edge, if chosen, has only one placement. Thus for this fixed pair the sum of certificate probabilities is O(q^(c−2r)). A support offers at most binomial(floor(n/2),r)² certificates, so bounded multiplicities preserve a power lower bound.

There are Θ(q⁴) pairs of order greater than any fixed cutoff. Pairs of any fixed admissible order are O(q³). Large orders cannot supply a full cycle, while any order gives c≤floor(r/2). For n≥2r+1, a connected alternating path of length 2r provides the large-order lower bound. After excluding O(n) vertices near endpoints or small exceptional components, there are Θ(q) starting vertices. For d=2 there are Θ(q³) pairs and q/4+O(1) full squares per pair. If r is even choose r/2 squares. If r is odd choose floor(r/2) squares and a three-vertex path in another square. Fill the remaining support vertices freely. These constructions attain both upper bounds when there is room for the open path.

At n=2r, paths in a certificate are impossible and every selected vertex must be matched by both involutions. The support comprises whole cycles and possibly the double edge. If L is the number of 2d-cycles and s records whether the split shared edge is used, the exact number for a fixed pair is

    Σ_s [d divides r−s] · binomial(L,(r−s)/d),

with s=0 always permitted and s=1 additionally permitted only for split product. Order two now suffices for even r in all characteristics and for odd r in odd characteristic, since odd fields have split involutory products. In even characteristic order two has no shared edge. For odd r the two divisibility cases in part 4 are therefore exhaustive. Each eligible fixed odd d gives Θ(q³) pairs and L=q/(2d)+O_r(1) available cycles. When r=1 any two given points are interchanged by exactly q−1 projective involutions, yielding the stated boundary identity.

## Leading coefficients

For r≥4 in parts 2 and 3 of the theorem, let k=floor(r/2). The leading term is q^(3−2r+k) times B, where

    B = (n)_(2r)/(4^k k!)                                        for even r,
    B = ([q odd]·(n)_(2r)/2 + (n)_(2r+1) + (n)_(2r+2)/4)/(4^k k!)  for odd r.

The error is O(q^(3−2r+k−1)). Order two alone permits k full cycles at this exponent. There are q³+O(q²) pairs in total; split order-two products contribute q³/2+O(q²) pairs in odd characteristic. Choose k full squares. When r is odd the residual red and blue edge can be the split shared edge (one choice), a three-vertex path of one further square (q+O(1) choices), or edges of two different squares (q²/4+O(q) choices). Short exceptional path components have O(1) edges and do not contribute to this leading count. Other selected vertices may create extra edges or complete a partial square only at a relative O(1/q) cost: each extra adjacency either constrains a free vertex to one of O_n(1) images or two free vertices to be neighbors. This also bounds the overcount from multiple certificates. Any additional isolated adjacency of the support forces at least one such constraint.

In case 4 the coefficient at the claimed exponent is

    (2r)!/c! · Σ_(maximizing s,d) φ(d)/(2(2d)^c).

This follows directly from the exact boundary formula and the number q(q²−1)φ(d)/2 of ordered pairs with each admissible semisimple product. Its relative error is O(1/q).

For r=1 the leading coefficient is binomial(n,2)² at exponent two. For r=2 or 3 both bounded and large orders contribute at exponent 4−2r. The large-order coefficient is

    A_r = Σ_(s=0,1) 2^(−s) · Σ_(u≥0) (n)_(2r+u)
              · [x^(r−s) y^(r−s) z^u] exp(zP(x,y)),
    P(x,y) = (xy+(x+y)/2)/(1−xy).

Indeed the term s=1 uses the shared edge, present in half the large-order pairs to leading order. Each remaining path of positive even length with j red and j blue edges has q+O_n(1) placements by starting at its red end. An odd path has either j+1 red and j blue edges or vice versa, with q/2+O_n(1) placements of each type. Choose disjoint, mutually nonadjacent such paths and divide by factorials for equal components, giving the exponential. Unplanned adjacencies change the count by one lower power; take product order greater than 2n to rule out accidental closure within any single path. Orders at most 2n with no complete cycles together have one fewer power of q.

For r=2 add B=(n)_4/4 to A₂. For r=3 add the odd-r square expression B above with k=1, and also (n)_6/6 for the one complete hexagon at product order 3. In characteristic three these products are unipotent, and otherwise they occur in the unique semisimple torus whose order is divisible by 3. In either case there are q³+O(q²) pairs. The small-r formulas remain valid at n=2r, where A₂ or A₃ vanishes.

The implementation general_moment_asymptotic.py calculates the exponents and coefficients. It verified the minimal-support formula against the transfer-matrix enumeration for 64 triples (q,n,r), confirmed the r=1 simplification, and recovered the known coefficients 10290 at odd q and 9660 at even q for n=7,r=3.
