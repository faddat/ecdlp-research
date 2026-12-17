# Exact binary center-count distributions on even supports

Let \(q=2^m\) and choose a uniform \(2r\)-element subset \(S\) of
\(\mathbf P^1(\mathbf F_q)\). Let \(R_r\) count off-conic centers with
\(r\) secants whose endpoints belong to \(S\). There is a closed raw
histogram for every \(2r\leq q+1\).

## Odd \(r\)

Every center counted by \(R_r\) gives an involution in the projective
stabilizer \(H\) of \(S\), because \(r\) chords cover all \(2r\) labels.
Conversely a nonidentity involution of \(\operatorname{PGL}_2\) in
characteristic two has one rational fixed point, so its permutation on
an even support has no fixed points. Every involution in \(H\) therefore
counts toward \(R_r\).

A 2-subgroup of \(\operatorname{PGL}_2(\mathbf F_q)\) fixes a rational
point since its rational projective line has odd cardinality. In
coordinates at this fixed point the 2-subgroup is affine. Its multiplier
map is trivial because \(\mathbf F_q^\times\) has odd order. Thus it
consists of translations and acts freely on every other rational point.
If \(S\) has \(2r\) elements with \(r\) odd, its stabilizer has Sylow
2-subgroups of order at most two.

If \(H\) contains two involutions, its Sylow 2-subgroups have order two.
The sign of the left regular action of an involution is odd, since
it is a product of \(|H|/2\) transpositions. The kernel \(K\) of the sign
homomorphism is a normal subgroup of odd order, and \(|K|>1\).
To see that \(K\) is cyclic, consider its action over the algebraic
closure. Every nonidentity element is semisimple and fixes exactly two
points. For an orbit of points with nontrivial stabilizer, write \(m_i\)
for that stabilizer's order. Counting point-element incidences gives

\[
 \sum_i (1-1/m_i)=2(1-1/|K|).
\]

Because each \(m_i\) is odd and at least three, and \(|K|\geq3\), there
must be exactly two such orbits. Both stabilizers therefore have order
\(|K|\). Hence \(K\) fixes two geometric points and lies in a multiplicative
torus, whose finite subgroups are cyclic. The whole \(H\) preserves the
eigenpoint pair by normality, and the involutions swap its two points.
It follows that \(H\) is dihedral of order \(2c\), where \(c=|K|\)
is odd and \(R_r=c\). The torus is split or nonsplit over \(\mathbf F_q\),
so \(c\mid q-1\) or \(c\mid q+1\), respectively.

Let \(B_d\) be the number of ordered pairs of distinct qualifying centers
with product of exact order \(d>1\), summed over all \(2r\)-sets.
In characteristic two the two torus order divisibilities are disjoint
for \(d>1\). If the product is split put \(f=2\), otherwise put \(f=0\).
Its colored graph has one path of length \(d\) vertices and
\(L=(q+1-f-d)/(2d)\) cycles of size \(2d\). There is a shared edge when
\(f=2\). The only supports that qualify at both centers consist of
whole cycles and, in the split case, optionally that shared edge.
Consequently, for \(G=q(q^2-1)\),

\[
 B_d=\frac{G\varphi(d)}2
 \left([d\mid r]\binom{L}{r/d}
       +[f=2][d\mid r-1]\binom{L}{(r-1)/d}\right).
\]

Write \(N_c\) for the raw count with \(R_r=c\). In a dihedral
stabilizer of order \(2c\), an ordered pair of involutions has product
of order \(d>1\) in exactly \(c\varphi(d)\) ways if \(d\mid c\).
It follows that \(B_d/\varphi(d)=\sum_{d\mid c}cN_c\).
Invert by descending divisibility, or apply Möbius inversion. The
counts at one and zero come from the first numerator
\((q^2-1)\binom{q/2}{r}\) and from the total \(\binom{q+1}{2r}\).
For \(r=1\) every two-point support has exactly \(q-1\) centers.

## Eight-point supports

Take \(r=4\). If two qualifying involutions commute, their four-element
group consists of translations in a common affine coordinate. A
stable eight-set is the union of two cosets of this group and is
itself a coset of a three-dimensional binary vector space \(W\).
Every projective self-map of this coset is affine in the same
coordinate. To see it, translate the support to \(W\) and use its
root polynomial \(L(t)=\prod_{w\in W}(t-w)\), which is additive by
induction on a basis of \(W\). Thus \(L'\) is a nonzero constant.
For \(g(t)=(at+b)/(ct+d)\) preserving \(W\), equality of the
homogeneous zero divisors gives

\[
 L(g(t))=\lambda L(t)/(ct+d)^8 .
\]

Differentiation in characteristic two then forces \((ct+d)^6\) to be
constant, hence \(c=0\). The only affine involutions are translations.
There are exactly seven of them that preserve \(W\), so \(R_4=7\).
Choose their unique common fixed label, the three-space, and one
of its cosets. This yields \(N_7=G(q-2)(q-4)/1344\).

If at least two qualifying involutions occur and none commute, the
stabilizer again has Sylow 2-subgroups of order two and is dihedral.
An odd product order \(d>1\) can occur only when \(d\mid4\) for pure
cycles or \(d\mid3\) for a shared edge and full cycles. Thus
\(d=3\) and the product is split, so the stabilizer has order six
and \(R_4=3\). There are \(G\) ordered center pairs of that type if
\(3\mid q-1\), and each has \((q-4)/6\) choices of the full
six-cycle adjoining its shared edge. Dividing by the six ordered
pairs per support yields \(N_3=[3\mid q-1]G(q-4)/36\).
The only other possible \(R_4\) values are zero and one, obtained
from the first incidence numerator and total exactly as above.

For \(q=16,r=4\) the counts at \(0,1,3,7\) are
\(12240,10200,1360,510\). For \(q=16,r=5\) the counts at \(0,1,5\)
are \(6800,12240,408\).

## Supports with \(r\equiv2\bmod4\)

The largest possible Sylow 2-subgroup of the stabilizer now has order
four. A stabilizer with Sylow 2-subgroups of order two is handled by the
dihedral count above. Suppose the Sylow 2-subgroups have order four and
put \(N=|H|\). Each such subgroup has a unique rational fixed label.
At this label the point stabilizer has order \(4g\), where \(g\) divides
three because it acts freely on the three nonzero translation vectors.
Every nonidentity involution fixes exactly one label, and a label with
involutions belongs to exactly one Sylow 2-subgroup. Thus there are
\(3N/(4g)\) involutions and a single orbit of points with even
stabilizers. All remaining nontrivial point stabilizers over the
algebraic closure have odd order \(m_i\geq3\). Counting fixed points of
this group action gives

\[
\sum_i (1-1/m_i)=1-\frac{1}{2g}-\frac2N.
\]

For \(g=1\) this forces \(N=4\). For \(g=3\) it forces a single odd
stabilizer orbit of order \(m_i=3\) or \(5\), and \(N=12\) or \(60\),
respectively. The first two resulting group orders have three
commuting involutions each. For \(N=60\) there are fifteen involutions
and five labels with even stabilizers. Set one of those labels to
infinity and normalize two of the other four to zero and one.
The four-element affine translation group acts transitively on the
other four labels, and its multipliers include a primitive cube root
of unity. Thus those four labels comprise the subfield \(\mathbf F_4\),
and \(H=\operatorname{PGL}_2(\mathbf F_4)\) by the three-point
determination of projectivities. This also proves conjugacy over the
given field and implies \(\mathbf F_q\) contains \(\mathbf F_4\).

The normalizer preserves the same five labels and is therefore \(H\).
The unique tame orbit has twelve points, namely
\(\mathbf P^1(\mathbf F_{16})\setminus\mathbf P^1(\mathbf F_4)\).
Indeed a nonidentity order-five element fixes two such labels, and
their orbit has size twelve. In the rational point set, one can select
that orbit only when \(\mathbf F_q\) contains \(\mathbf F_{16}\).
The other rational orbits outside the five special labels and the
optional tame orbit are free of size 60. An even support cannot select
the five labels. The number \(A\) of supports with the order-60
stabilizer is thus \(G/60\) times the number of ways to select enough
free orbits and optionally the tame orbit to get \(2r\) labels.
Such a support has a unique stabilizer of order 60 by the above
classification.

Each order-60 stabilizer has respectively \(30,60,120\) ordered
distinct involution pairs of product orders \(2,3,5\), by the
projective involution table over \(\mathbf F_4\). Subtract \(60A\)
and \(120A\) from \(B_3,B_5\) before the dihedral inversion.
The commuting pair incidence is
\((q^2-1)(q-2)\binom{q/4}{r/2}\). After removing \(30A\), divide by six
to count the remaining supports with three involutions in the
order-four and order-twelve groups. Add \(A\) supports at \(R_r=15\)
and then recover the counts at zero and one. For example, at
\(q=16,r=6\) the counts at \(0,3,15\) are \(4080,2040,68\).

## General stabilizer classification

The same fixed-point argument works for each Sylow 2-subgroup order
\(u=2^h\geq4\). It is a translation group after normalizing its unique
fixed point. Every point with an even stabilizer is the unique fixed
point of one Sylow 2-subgroup, so these points form a single orbit.
Its stabilizer has order \(ug\) with \(g\mid u-1\). Write \(C=N/(ug)\)
for the orbit size, where \(N=|H|\). There are \((u-1)C\) involutions
and, by the incidence count,

\[
 \sum_i(1-1/m_i)=1-\frac{u-2}{ug}-\frac2N .
\]

All \(m_i\) are the orders of odd stabilizers and are at least three.
If \(g=1\), this forces \(N=u\). If \(g>1\), the right side is at
least \(1-1/g\) and less than one, so there is exactly one \(m_i\),
say \(v\). The identity becomes \(v=ugC/((u-2)C+2)\).
If \(C=1\), the full stabilizer is affine. If \(C>1\), then
\(g<v<ug/(u-2)\). Both \(g,v\) are odd, so \(v\geq g+2\).
This forces \(g=u-1\), \(v=u+1\), \(C=u+1\), and \(N=u(u^2-1)\).

Normalize the wild orbit by sending three of its labels to
\(\infty,0,1\). The \(u\) translation vectors then give the finite
labels of that orbit. They contain \(1\) and are preserved by the
multiplier group of order \(u-1\). The nonzero vectors are exactly
that multiplier group, so adjoining zero gives a subfield
\(\mathbf F_u\). The stabilizer is \(\operatorname{PGL}_2(\mathbf F_u)\)
because the images of three labels determine each projectivity.
We have thus reduced all stabilizers with at least two involutions
to the dihedral types above, affine types with at least four
translations, and projective groups over subfields of order at
least four.

## Counting the exact stabilizers

Put \(G_u=u(u^2-1)\). A fixed copy of
\(\operatorname{PGL}_2(\mathbf F_u)\) has a wild orbit of size \(u+1\),
a tame orbit of size \(u(u-1)\), and free orbits. The tame orbit is
\(\mathbf P^1(\mathbf F_{u^2})\setminus\mathbf P^1(\mathbf F_u)\),
as seen from fixed points of a generator of a nonsplit torus.
It is rational exactly when \(2h\mid m\). Let \(C_u\) count the
\(2r\)-sets stable under that copy. The odd wild orbit must be omitted.
If the tame orbit is rational, choose whether to include it and
select the remaining number of points by whole free orbits.
Otherwise choose only whole free orbits.

The normalizer of the subfield group preserves its wild orbit,
so its order is \(G_u\). The same normalization inside a larger
subfield \(\mathbf F_w\) shows that the number of copies of the
\(u\)-group in that \(w\)-group is \(G_w/G_u\) when the smaller field
embeds, and zero otherwise. Counting the pairs of a support and a
subfield subgroup it is stable under gives

\[
 (G_q/G_u)C_u = \sum_{h\mid k\mid m}(G_{2^k}/G_u)N_k ,
\]

where \(N_k\) counts supports whose full stabilizer is a subfield
group with parameter \(2^k\). Recover \(N_k\) in descending order.
The center count of this stabilizer is \(2^{2k}-1\).

For \(h\geq2\), count the supports stable under a translation
group of order \(2^h\), with its fixed rational point marked.
The total is

\[
 (q+1){m\brack h}_2\binom{q/2^h}{2r/2^h}
\]

when \(2^h\mid2r\), and zero otherwise. A support with affine
stabilizer of translation size \(2^k\) appears
\({k\brack h}_2\) times. A support with subfield stabilizer of
parameter \(2^k\) appears \((2^k+1){k\brack h}_2\) times. Subtract
the known subfield counts and invert the remaining triangular
system. The affine center count is \(2^k-1\), since a nonidentity
affine involution in characteristic two is a translation.

Finally remove the subfield contributions from the semisimple
ordered incidence of product order \(d>1\). A subfield stabilizer
of parameter \(u\) contributes \(G_u\varphi(d)/2\) when \(d\)
divides \(u-1\) or \(u+1\), and zero otherwise. The remaining
marked counts are precisely the dihedral incidence system.
Add the three stabilizer contributions at each center count
and recover \(R_r=0,1\) from the total and the first moment.

## Reproduction

Run python3 conic_binary_even_supports.py. The main routine checks
the first two moments against the independent transfer calculation
at 28 field-threshold combinations. For an exact raw histogram
use --field 16 --threshold 5, for example.
