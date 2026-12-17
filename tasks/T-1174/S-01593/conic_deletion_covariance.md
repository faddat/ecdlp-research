# Covariance of two different one-point deletions

Take a uniformly ordered support of \(2r+1\) different conic points over
\(\mathbf F_q\). For each label \(i\), let \(D_i\) count centers whose
\(r\) chords cover the support with label \(i\) removed. The two
coordinates \(D_i,D_j\) with \(i\ne j\) have the following leading
covariances for small \(r\).

| \(r\) | Fields | Leading covariance |
|---:|---|---:|
| 1, 2 | all | identically zero |
| 3 | all | \(-15q^{-2}\) |
| 4 | odd \(q\) | \(-1995q^{-4}\) |
| 4 | even \(q\) | \(-2625q^{-4}\) |
| 5 | all | \(11340q^{-5}\) |
| 6 | odd \(q\) | \(623700q^{-7}\) |
| 6 | \(q=2^m\) with \(m\) even | \(-33544665q^{-8}\) |
| 6 | \(q=2^m\) with \(m\) odd | \(-48180825q^{-8}\) |

For \(r=1\), one chord contains exactly \(q-1\) off-conic points. For
\(r=2\), the three pairings of four points give three distinct
intersections. Thus \(D_i\) is constant in both cases.

## Exact count

Consider the colored graph of a fixed ordered pair of different
involutions. Suppose each color supplies \(r\) edges inside the
selected support and the two unmatched vertices are distinct.
The induced graph has one path, with its endpoints unmatched in
opposite colors. Its size is \(2t+1\geq3\). All other selected
components are complete alternating cycles and, possibly, the entire
shared edge. If the product order is \(d\), the full graph has \(L\)
cycles of size \(2d\) and \(P\) paths of size \(d\). Let \(s\) indicate
inclusion of the shared edge and \(j\) count the complete cycles.
The equation is \(r-s=jd+t\) with \(1\leq t\leq d-1\). Quotient and
remainder determine \(j,t\) for each allowed choice of \(s\). The
number of supports for this pair and choice equals

\[
 2dL\binom{L-1}{j}
 +P\max(d-2t,0)\binom Lj .
\]

The first term chooses the run on a cycle and the other complete
cycles. The second chooses a contiguous run in a path and all complete
cycles. When \(L=0\) the first term is zero. Sum over the ordered pair
types and divide by \(\binom{q+1}{2r+1}(2r+1)2r\) for
\(\mathbb E[D_iD_j]\). Each ordered pair and support determines its
ordered pair of missing labels uniquely. The mean is supplied by the
one-center count for a \(2r\)-set, with \(r\) pairs and no spare vertices.

Only product orders at most \(2r\) need separate calculation. For a
higher order \(d\), there are no complete selected cycles and the
path-window count on the whole graph is
\(q+1-\#\operatorname{Fix}(hg)-2(r-s)P\). The average number \(P\) of
paths over either semisimple product type is one, from the involution
fixed-point table. Thus one can aggregate the entire tail in each
torus by the divisor sum \(\sum_{d\mid M}\varphi(d)=M\). The
unipotent product contributes one separate type. This evaluates the
covariance without factoring \(q-1\) or \(q+1\).

## Leading coefficient and signs

A fixed product order \(d\) has \(L=q/(2d)+O_r(1)\). A selected
configuration with \(j\geq1\) contributes

\[
(2r-1)!\,\frac{w}{(2d)^j j!}q^{3-2r+j}
\]

to leading order. Here \(w=\varphi(d)/2\) for each type of torus
containing the product and \(w=1\) for a unipotent product. A split
product contributes at either choice of \(s\). Other product types
have \(s=0\). Products of order greater than \(2r\) have total
weight \(q^4+O_r(q^3)\), with half to leading order in each of the
two semisimple types. They give a coefficient
\(\frac32(2r-1)!\) at \(q^{4-2r}\) in the joint moment. Subtract the
squared mean, with coefficient \(((2r-1)!!)^2\) at that power.
The remainder after the leading power in each fixed residue pattern
is a factor \(O_r(q^{-1})\) smaller in absolute order.

For every odd \(r\geq5\), choosing \(d=2,s=0\) gives \(j\geq2\) in
all characteristics and eventually positive covariance. Every even
\(r\geq6\) in odd characteristic admits \(d=2,s=1\), giving the same
sign. In characteristic two and even \(r\geq8\) with \(3\nmid r\),
use \(d=3,s=0\). For \(r\geq12\) divisible by six, the covariance in
binary fields has both signs on infinite subsequences. For even
extension degree \(m\), \(d=3\) is split and \(s=1\) gives \(j\geq2\).
For odd prime \(m>r\), a semisimple small order \(d<r\) has
\(\operatorname{ord}_d(2)\mid2m\) and
\(\operatorname{ord}_d(2)<m\), so \(d>1\) implies \(d=3\). That type
is nonsplit and has remainder zero. The only leading contribution is
the generic term less the squared mean, which is strictly negative.
Indeed the ratio \(\frac32(2r-1)!/((2r-1)!!)^2\) equals one at
\(r=2\) and is multiplied by \(2r/(2r+1)\) when \(r\) rises by one.

## Signs at every finite field for three more thresholds

| \(r\) | Zero | Negative | Positive |
|---:|---|---|---|
| 4 | \(q=8,9\) | all other admissible \(q\) | none |
| 5 | \(q=11\) | \(q=13,17,19\) | \(q=16\) and all admissible \(q\geq23\) |
| 6 | \(q=13\) | all binary fields and odd \(q<61\) other than 13 and 49 | \(q=49\) and odd \(q\geq61\) |

Let \(I\) be the one-deletion incidence numerator for the \(2r\)-sets
and \(J\) the raw ordered distinct-deletion incidence numerator for
the \((2r+1)\)-sets. The sign of the covariance is the sign of

\[
 J(q)\binom{q+1}{2r}-2r(q+1-2r)I(q)^2.
\]

For each fixed pattern of low product orders and characteristic type,
this is a polynomial in \(q\). The divisibilities \(d\mid q\pm1\),
the fixed-point type selection, and all path and cycle formulas for
\(d\leq2r\) are determined by \(q\) modulo the least common multiple of
\(2,4,\dots,4r\). The contribution of a unipotent product in
characteristic above \(2r\) is the same symbolic polynomial in every
such characteristic. In small characteristic the finite sequence of
powers of the characteristic modulo this common multiple gives all
patterns. For large characteristic it suffices to test the unit
residues. Each summand defining \(J\) has degree at most
\(\max(5,4+\lfloor(r-1)/2\rfloor)\), since a bounded product order
contributes at most \(\lfloor(r-1)/2\rfloor\) full cycles and a
single path window. The claimed numerator therefore has degree at
most \(2r+\max(5,4+\lfloor(r-1)/2\rfloor)\).

Interpolate the numerator exactly on an arithmetic progression in
each pattern, with one additional value checking the degree bound
in the reproduction. For \(q\geq128\), every coefficient at
\(q=128+x\) has the claimed weak sign and the constant term has the
strict sign. There are 129, 240 and 702 patterns for \(r=4,5,6\),
respectively. The remaining fields below 128 are evaluated directly
in 109 cases. These certify the displayed signs for all admissible
finite fields.

## Reproduction

Run python3 conic_deletion_covariance.py. The independent projective
incidence oracle checks 34 finite-field and threshold pairs. The
program also contrasts exact rational results with the displayed
asymptotics in 16 cases over fields of orders \(2^{18}\), \(2^{19}\),
\(3^{12}\), and \(5^9\).
Run python3 conic_covariance_sign_certificate.py for the finite-field
sign table.
