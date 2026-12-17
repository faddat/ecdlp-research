# A symbolic proof of the seven-point deletion identity

For six ordered parameters let \(F\) be the product over their fifteen
perfect matchings of the determinants with rows \((1,u+v,uv)\). Order the
three rows by the smaller index in each pair. For seven ordered parameters
\(X=(x_0,\ldots,x_6)\), let \(X_{\hat i}\) denote deletion of entry \(i\),
with the induced order, and put \(D_i=\prod_{j\ne i}(x_i-x_j)\). We prove
the identity over \(\mathbb Z\)
\[
                 \sum_{i=0}^6 D_i^3 F(X_{\hat i})=0.
\]
The matching factorization of the degree-15 sextic invariant is classical.
[Castravet and Tevelev, Remark 9.3](https://pure.mpg.de/pubman/item/item_3121437_2/component/file_3121438/Castravet_hypertrees_oa_2013.pdf#page=45)

## Alternating deletion and the sextic invariant

Work first over \(\mathbb C\). Represent a projective point by a nonzero
column \(p_i\) and put \([ij]=\det(p_i,p_j)\). Write
\(V_n=\prod_{i<j}[ij]\). For \(p_i=(1,x_i)\) this gives
\([ij]=x_j-x_i\). For any alternating function \(f\) of \(n\) distinct
points define
\[
        (\delta f)(X)=\sum_{i=0}^{n}(-1)^i f(X_{\hat i}).
\]
The result is alternating, and \(\delta^2 f=0\) because each double
deletion occurs twice with opposite signs.

We use two entries of the classical Hilbert series of the invariant ring
of a binary sextic over \(\mathbb C\),
\[
        \frac{1+t^{15}}{(1-t^2)(1-t^4)(1-t^6)(1-t^{10})}.
\]
There are no invariants of degree \(5\), and those of degree \(15\) form a
one-dimensional vector space. In root coordinates, a symmetric,
\(\mathrm{SL}_2\)-invariant polynomial of homogeneous degree \(d\) in
each of the six columns is a degree-\(d\) invariant of the binary sextic.
Indeed, on the monic affine chart write the symmetric polynomial in the
six elementary symmetric functions. The bound \(d\) in each root gives
total degree at most \(d\) in those functions by the usual leading-term
reduction for symmetric polynomials. Homogenizing with the leading
coefficient of the sextic gives the assertion.
[Binary sextic Hilbert series](https://aeb.win.tue.nl/math/invar.html)

The matching product \(F\) is symmetric. Under an adjacent transposition
of two indices the matchings permute. A determinant changes row order
only when both transposed indices are the smaller ends of distinct pairs.
If \(m\) indices lie beyond the second transposed index, there are
\(m(m-1)\) choices of their ordered partners, and the remaining two indices
are then paired. Thus the product of all row signs is positive. Reversing
the ends of a pair preserves the row.

In homogeneous coordinates each row is the coefficient vector of the
product of two binary linear factors, up to a fixed change of basis.
Each matching determinant is therefore \(\mathrm{SL}_2\)-invariant and
has degree one in each column. Each determinant is a nonzero polynomial,
as one can choose three independent binary quadratics with distinct
roots, for instance \(z(z-1),(z-2)(z-3),(z-4)(z-5)\).
It follows that \(F\) spans the degree-\(15\) space and that
\(F/V_6^3\) is an alternating projective invariant.

## A function on five points

For five ordered columns define
\[
       J=\sum_C\prod_{\{i,j\}\in C}[ij]^2,\qquad h=J/V_5,
\]
where \(C\) runs through the twelve undirected Hamilton cycles of the
complete graph on the five indices. Each vertex occurs in two edges of
each cycle, so both \(J\) and \(V_5\) have degree four in each column.
Each transforms by the tenth power of the determinant of a common
\(\mathrm{GL}_2\) change. Hence \(h\) is a projectively invariant
alternating rational function on distinct ordered points.

The rational function \(V_6\,\delta h\) is a polynomial, since every
\(V_5(X_{\hat i})\) divides \(V_6(X)\). It is symmetric,
\(\mathrm{SL}_2\)-invariant and of degree five in each column. The
degree-\(5\) part of the sextic invariant ring vanishes, giving
\(\delta h=0\). The same reasoning with cubes shows that
\(V_6^3\,\delta(h^3)\) is a symmetric invariant of degree fifteen.

To see that the latter invariant is nonzero, evaluate on the ordered
six-point set consisting of \(0\) followed by the five complex fifth
roots of unity in cyclic order. Write \(w_i=(-1)^ih(X_{\hat i})\).
Multiplication by a primitive fifth root induces an even five-cycle on
the six points. It therefore preserves the oriented values \(w_i\) and
permutes the five indices of the roots transitively. More explicitly, a
permutation \(\sigma\) has induced sign
\((-1)^{i+\sigma(i)}\mathrm{sgn}(\sigma)\) on the ordered complements of
\(i\) and \(\sigma(i)\). Thus \(w_0=a\) and \(w_1=\cdots=w_5=b\).
Since \(\delta h=0\), we have \(a+5b=0\).

Here \(a=h(\mu_5)\ne0\). A Möbius map takes the unit circle to the real
projective line, with its pole chosen away from the five roots. At the
resulting five distinct finite real parameters every summand of \(J\) is
a product of strictly positive squares and \(V_5\ne0\). It follows that
\[
             \delta(h^3)(X)=a^3+5b^3=\frac{24}{25}a^3\ne0.
\]
By the dimension in degree \(15\), we conclude
\(V_6^3\,\delta(h^3)=cF\) for a nonzero constant \(c\).

## The seven signs and change of characteristic

Dividing by \(V_6^3\) and applying \(\delta\) shows that
\(\delta(F/V_6^3)=0\). At seven distinct finite parameters,
\[
 \frac{V_7(X)}{V_6(X_{\hat i})}
 =\prod_{j<i}(x_i-x_j)\prod_{j>i}(x_j-x_i)=(-1)^iD_i.
\]
Multiplication by \(V_7^3\) gives the claimed sum with a positive sign
for every term. The expression is an integer-coefficient polynomial and
vanishes at all distinct complex parameters. Those tuples are Zariski
dense, so every integer coefficient is zero. Reduction gives the identity
in every characteristic, including \(2,3,5\).

## Normalization check

The sign and scale for the conventions above are \(c=192\). For
\(X=(0,1,2,3,4,6)\), the signed values \(w_i\) are
\[
\left(\frac{2887}{90},-25,\frac{1681}{30},-\frac{2203}{45},
      \frac{289}{10},-\frac{775}{18}\right).
\]
Here \(V_6=207360\), \(F=942930947777495040\), and
\(V_6^3\sum_i w_i^3/F=192\). The script evaluates the same ratio on
a second sextuple with exact rational arithmetic. The proof of the
identity above needs only the nonvanishing of \(c\).
[Independent normalization check](deletion_constant.py)
