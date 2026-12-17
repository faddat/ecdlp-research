# Exact projective stabilizer census in characteristic two

For \(q=2^m\) and every \(0\leq n\leq q+1\), one can count the
\(n\)-sets of the rational projective line by their exact stabilizer
type. Write \(G_u=u(u^2-1)\) for the group order over a subfield
\(\mathbf F_u\). The types are subfield projective groups, dihedral
groups of twice odd order, affine groups with a translation subgroup
and odd multiplier order, and the cyclic groups of odd order.
The trivial stabilizer is the cyclic type of order one.

The classification with Sylow 2-order at least four follows from the
fixed-point count in conic_binary_even_supports.md. This argument
depends on the order of the Sylow subgroup and works at any support
size. A group of odd order is cyclic by the two-fixed-point incidence
identity. For Sylow 2-order two, the sign of the left regular action
gives a normal odd-order subgroup. It is cyclic, and the whole group
preserves its eigenpoint pair when it is nontrivial. Thus this case
is either dihedral or a single involution, which is an affine group
of translation order two and multiplier order one. For each type,
count pairs consisting of a support and a subgroup that preserves
it, and subtract supports of larger exact stabilizer types.

## Subfield and dihedral groups

For a subfield group over \(u\) there is one rational orbit of size
\(u+1\), a geometric orbit of size \(u(u-1)\) which is rational if
\(\mathbf F_{u^2}\subset\mathbf F_q\), and free rational orbits of size
\(G_u\). Thus a preserved support is a union of any of these orbits.
There are \(G_q/G_u\) copies of the group, with \(G_w/G_u\) inside a
subfield group over \(w\) when the smaller field embeds. Descending
inclusion of subfields gives the exact counts.

A dihedral group \(D_c\) of order \(2c\), \(c>1\) odd, normalizes
a torus of size \(M=q-1\) or \(q+1\) and there is exactly one
orbit of size \(c\) outside the eigenpoint pair. In the split case
the eigenpoint pair is also a rational orbit, of size two. There are
\((M-c)/(2c)\) free rational orbits of size \(2c\). On the quotient
of the regular torus orbit by \(c\) rotations, the reflection fixes
one coset because the quotient has odd order. This proves the claimed
orbit sizes. Each \(D_c\) is self-normalizing since the square of a
torus element belongs to its rotation subgroup if and only if the
element does. There are \(G_q/(2c)\) copies globally, \(t/c\) inside
\(D_t\) if \(c\mid t\), and \(G_u/(2c)\) inside a subfield group
if \(c\mid u-1\) or \(c\mid u+1\). These counts permit subtraction of
subfield groups and descending inversion over the odd rotation orders.

## Affine and odd cyclic groups

For an affine subgroup of translation order \(u=2^e\) and multiplier
order \(g\), put \(k=\operatorname{ord}_g(2)\) when \(g>1\) and put
\(k=1\) when \(g=1\). Its translations form an
\(\mathbf F_{2^k}\)-subspace. For \(g>1\), a multiplier complement
determines one distinguished coset of this translation subgroup, and
the affine subgroup includes the entire complement for that coset.
The rational orbit sizes are one for the common fixed point, \(u\)
for the distinguished coset, and \(ug\) for the other orbits.
For \(g=1\) all affine cosets have size \(u\).

Inside a larger affine group with translation order \(v=2^h\) and
multiplier order divisible by \(g\), there are
\({h/k\brack e/k}_{2^k}\) choices of the translation subspace, and a
further factor \(v/u\) for the distinguished coset when \(g>1\).
Globally apply this count with \(v=q\) and multiply by \(q+1\) for
the possible fixed point. Inside a subfield group apply it with
\(v\) the subfield order and multiply by \(v+1\) for its wild labels.
Only the affine type of order two lies inside an odd dihedral group.
It occurs \(c\) times in \(D_c\). After these subtractions, descend
first by translation order and then by multiplier order.

An odd cyclic subgroup of order \(c>1\) belongs to one torus.
If the torus is split it fixes its two eigenpoints individually;
the remaining rational orbits have size \(c\). If the torus is
nonsplit all rational orbits have size \(c\). The normalizer is
the torus normalizer, so the number of copies is \(G_q/(2M)\).
Inside a subfield group compute the torus size over that subfield,
since a nonsplit torus can become split after extension. A
dihedral group contributes one subgroup when \(c\) divides its
rotation order. An affine group with multiplier order divisible by
\(c\) contributes one such subgroup for each of its \(u\) possible
fixed points of a multiplier complement. Subtract these contributions
and descend over the cyclic orders. The remaining sets have trivial
stabilizer.

For \(q=16,n=6\), the type counts are \(10\,200\) affine stabilizers of
order two, \(1\,360\) dihedral stabilizers of order six, and \(816\)
cyclic stabilizers of order five. Complementation gives exactly the
same histogram at \(n=11\). Over the four binary fields of orders
\(2,4,8,16\), exhaustive projective orbit enumeration checks all
\(131\,624\) subsets and agrees with every entry. The separate
binary even-support census counts centers covering the entire
support. For odd \(n\), a center that supplies \((n-1)/2\) chords
need not preserve the support, so the stabilizer histogram records
the stabilizers themselves.

Run python3 conic_binary_stabilizer_distribution.py to reproduce
the exhaustive comparison, or use --field 16 --size 6 to return
one raw stabilizer histogram.
