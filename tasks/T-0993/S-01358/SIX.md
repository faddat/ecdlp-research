# Stabilizers of six points on a conic over a finite field

Let \(K=\mathbb F_q\). Identify \(\mathbb P^1(K)\) with the points of the
conic \(X_0X_2=X_1^2\) by sending \(t\) to \((1:t:t^2)\) and \(\infty\)
to \((0:0:1)\). A six-point set \(A\) is **admissible** if no partition
of \(A\) into three pairs gives three concurrent chords. Its stabilizer
is the subgroup of \(\mathrm{PGL}_2(K)\) preserving \(A\) as a set.

**Theorem.** A six-point set is admissible if and only if its stabilizer
has odd order. Each admissible set has either trivial stabilizer or cyclic
stabilizer of order \(5\). A set of the latter type exists precisely when
\(q\equiv1\bmod5\), and all such sets form one projective orbit. A
representative is \(A_0=\{0\}\cup\mu_5(K)\), where
\(\mu_5(K)=\{t\in K^\times:t^5=1\}\).

## Prior classifications

In odd characteristic this exceptional geometric orbit appears in the
classification of reduced automorphism groups of genus-two curves. The
reduced group acts on the six branch points of the hyperelliptic cover.
Shaska and Völklein identify \(y^2=x(x^5-1)\) as the case with reduced
group \(C_5\) and no elliptic involutions. They also treat the translation
case in characteristic \(5\) and the two three-point orbits in characteristic
\(3\). Their classification works over an algebraically closed field of
characteristic different from \(2\). [Shaska and Völklein, §3.2, pp. 9–11](https://arxiv.org/pdf/math/0107142#page=9)

For \(q=2^m\) the groups \(\mathrm{PSL}_2(q)\) and \(\mathrm{PGL}_2(q)\)
coincide. Li and Shen studied the orbits of this group on all six-point
subsets. Their stabilizer results imply that a stabilizer whose order is
divisible by \(5\) has order \(5\), and one whose order is divisible
by \(3\) has order \(6\). The proof below derives the finite-field statement
directly from the chord criterion in every characteristic. [Li and Shen, *Discrete Mathematics* 308 (2008), 3061–3072](https://doi.org/10.1016/j.disc.2007.08.030) [Summary of the stabilizer results, Lemma 4.4.3](https://research.manchester.ac.uk/files/160455933/FULL_TEXT.PDF#page=59)

## The chord criterion

Three chords with pairwise disjoint endpoints are concurrent if and only
if one projective involution exchanges the endpoints of each chord. For
finite parameters the condition is the vanishing of the determinant with
rows \((1,u+v,uv)\), one row for each pair \(\{u,v\}\). A common linear
relation between the columns says that
\(auv+b(u+v)+c=0\) holds for each pair. The coefficient matrix of this
symmetric bilinear equation is nonsingular. In the rank-one case each
pair would have to contain the same point. Thus \(b^2-ac\ne0\), and
\(u\mapsto-(bu+c)/(au+b)\) exchanges each pair. Conversely this relation
gives the common point of the three chords. In homogeneous coordinates
the criterion also covers \(\infty\) and is invariant under projective
changes of parameter. [Nagy and Weiner, §6](https://arxiv.org/html/2610.28541v1#S6) [Feneux, Neri and Santonastaso, Definition 2.4 and Lemma 2.5](https://arxiv.org/html/2612.07795v1#S2.SS2)

In applying the criterion we may choose coordinates over \(\overline K\).
An element of \(\mathrm{PGL}_2(\overline K)\) carrying three distinct
\(K\)-points to three \(K\)-points is defined over \(K\). Indeed, it agrees
on the three points with the unique element of \(\mathrm{PGL}_2(K)\)
having the prescribed images.

## Possible stabilizer orders

The stabilizer acts faithfully on the six points, since a projectivity
fixing three distinct points is the identity. Its order therefore divides
\(6!\), whose prime divisors are \(2,3,5\).

**An element of order two.** An involution \(h\) fixes an even number of
points of \(A\) and at most two points of the projective line. If it fixes
none in \(A\), it exchanges three disjoint pairs. In characteristic \(2\)
this is the only possibility, since a nonidentity projective involution
has just one geometric eigenline. If \(h\) fixes two points of \(A\), the
characteristic is odd. Taking these points to \(0,\infty\) gives \(h(t)=-t\)
and \(A=\{0,\infty,u,-u,v,-v\}\). Then \(t\mapsto uv/t\) exchanges
\(0,\infty\), \(u,v\), and \(-u,-v\). In both cases the set is
inadmissible. Conversely, every forbidden partition gives a stabilizing
involution by the chord criterion. Cauchy's theorem now proves that
admissibility is equivalent to odd stabilizer order.

**An element of order three.** Such an element has two orbits of length
\(3\) on \(A\), since a nonidentity projectivity cannot fix three points.
In characteristic different from \(3\), diagonalization over \(\overline K\)
gives \(h(t)=rt\) with \(r\) a primitive cube root of unity. Let
\(u\) and \(v\) represent the two orbits. The involution
\(t\mapsto uv/t\) exchanges \(ur^j\) and \(vr^{-j}\) for \(j=0,1,2\).
In characteristic \(3\) the unipotent normal form is \(h(t)=t+1\), and
\(t\mapsto u+v-t\) exchanges \(u+j\) and \(v-j\) for each \(j\in\mathbb F_3\).
Both cases give a forbidden partition.

**An element of order five.** For an admissible set with nontrivial
stabilizer, Cauchy's theorem leaves \(5\) as the only possible prime
divisor of its order. Since \(25\nmid6!\), the stabilizer is cyclic of
order \(5\). A generator \(h\) fixes one point of \(A\) and acts in a
five-cycle on the other points.

In characteristic \(5\), send the fixed point to \(\infty\). The resulting
affine map of order \(5\) is a nonidentity translation. Scaling makes its
increment \(1\), and translating a point of the five-cycle to \(0\)
gives \(A=\mathbb P^1(\mathbb F_5)\). The involution \(t\mapsto2/t\)
exchanges three pairs on this set, since \(2\) is a nonsquare in
\(\mathbb F_5\).

In characteristic different from \(5\), \(h\) has two distinct geometric
fixed points. One lies in \(A\) and is rational over \(K\). Its companion
is rational as well, since the fixed points form a quadratic divisor
defined over \(K\). Taking the fixed point of \(A\) to \(0\) and the
other to \(\infty\) gives \(h(t)=rt\), where \(r\in K^\times\) has order
\(5\). This requires \(q\equiv1\bmod5\). Scaling a point of the five-cycle
to \(1\) gives \(A=A_0\).

## Verification of the exceptional orbit

Conversely, let \(r\in K\) be a primitive fifth root of unity. Scaling by
a power of \(r\) takes any partition of \(A_0\) to one in which \(0\) is
paired with \(1\). There are three pairings of \(r,r^2,r^3,r^4\) to check.

For \((r,r^2)\) and \((r^3,r^4)\), the determinant whose first row is
\((1,1,0)\) equals
\[
D(r)=(r+r^2-1)r^2-(r^3+r^4-1)r^3
    =r(r-1)(r^2+3r+1).
\]
Put \(\alpha=r+r^{-1}\) and \(\beta=r^2+r^{-2}\). The fifth cyclotomic
relation gives \(\alpha+\beta=-1\) and \(\alpha\beta=-1\).
Consequently \(r^2+3r+1=r(\alpha+3)\) and
\((\alpha+3)(\beta+3)=5\). Since the characteristic differs from \(5\),
\(D(r)\ne0\).

For \((r,r^3)\) and \((r^2,r^4)\), replacing \(r\) by \(r^2\) in the
previous calculation and exchanging the last two rows gives
\(-D(r^2)\ne0\). For \((r,r^4)\) and \((r^2,r^3)\), both pair products
are \(1\), so the determinant is \(\alpha-\beta\). Its square is
\((\alpha+\beta)^2-4\alpha\beta=5\), also nonzero. These polynomial
identities apply in characteristic \(2\) as well. Hence \(A_0\) is
admissible and its stabilizer consists of the multiplications by
\(\mu_5(K)\).

## Independent finite checks

The enumeration constructs all admissible six-point sets containing
\(\infty,0,1\). To partition them into orbits it sends each of the
\(6\cdot5\cdot4=120\) ordered triples of a representative to
\((\infty,0,1)\). If this gives \(m\) distinct normalized sets, the
stabilizer has order \(120/m\). Each image has exactly one inducing map
for each element of the stabilizer, by composition. This computes the
following orbit counts independently of the stabilizer theorem. Over
\(\mathbb F_{16}\) the program also checks all \(\binom{17}{6}=12\,376\)
sets for a vanishing determinant among the fifteen chord partitions.
[Reproducible census](extension_fields.py)

| \(q\) | Admissible six-point sets on \(\mathbb P^1(\mathbb F_q)\) | Orbits with trivial stabilizer | Orbits with stabilizer \(C_5\) |
|---:|---:|---:|---:|
| 16 | 816 | 0 | 1 |
| 25 | 109,200 | 7 | 0 |
| 27 | 196,560 | 10 | 0 |
| 32 | 589,248 | 18 | 0 |
