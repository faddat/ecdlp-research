# Exact complement moments without a transfer matrix

Take \(q=2^m\) and omit a uniform \(2a\)-set \(T\) from the rational
projective line. Assume \(2a<q\), so the remaining support has at least
three labels. Write \(R\) for the number of centers with the largest
possible number of disjoint chords in the remaining support. If an
involution has fixed point \(f\) and \(e_T\) chords internal to \(T\),
its qualification condition is \(e_T+[f\in T]\geq a\).
Thus it either pairs all labels of \(T\), or it fixes one selected label
and pairs all but one of the other labels of \(T\).

Let \(G=q(q^2-1)\) and \(N=\binom{q+1}{2a}\). The raw first incidence is

\[
 I_1=(q^2-1)(2a+1)\binom{q/2}{a}.
\]

For each center, select \(a\) full chords, or its fixed label, \(a-1\)
chords and one nonfixed unpaired label. The latter count equals
\((q-2a+2)\binom{q/2}{a-1}=2a\binom{q/2}{a}\).
The formula also holds at \(a=0\).

## Semisimple product of odd order \(d>1\)

The colored graph has \(L=(q+1-2\epsilon-d)/(2d)\) cycles of size \(2d\),
one odd path of \(d\) vertices, and a shared edge when \(\epsilon=1\)
(split product). The fixed labels are the opposite endpoints of the
path. For each allowed \(s\in\{0,\epsilon\}\), let \(s\) record selection
of the entire shared edge and put \(b=a-s\). Terms with \(b<0\) vanish.
Let \(\binom{L}{j}=0\) for \(j>L\).

| Selected fixed labels and path | Condition | Number |
|---|---|---:|
| Neither endpoint is selected | \(b=jd\) | \(\binom Lj\) |
| One endpoint is selected, or both are on separate runs | \(b=jd+t,\ 1\le 2t\le d-1,\ t\ge 1\) | \((2t+1)\binom Lj\) |
| The whole odd path and a proper odd run on a cycle | \(b=(d+1)/2+jd+t,\ 0\le t\le d-1\) | \(2dL\binom{L-1}j\) |

The first line follows from both colors pairing the entire complement.
With just one selected fixed label, exactly one run can be present.
It must start at that end of the odd path and contain \(2t\) vertices.
There are two choices of color for that end. With both selected fixed
labels on separate runs, they must exhaust the two run components.
The two positive lengths sum to \(2t\), and their parities agree.
This gives \(2t-1\) choices. The two runs fit with a gap precisely
when \(2t\le d-1\).

With the whole odd path, the second run is odd and can be any of the
\(2d\) runs of the prescribed length on an unused cycle. There is one
additional split case. The second run may be a single endpoint of the
shared edge. This contributes \(2\binom Lj\) when
\(a=(d+1)/2+jd\). These cases exhaust configurations because each
selected run uses two unmatched color incidences, and each color
has exactly two unmatched incidences when its fixed point is selected.

## Unipotent product

There are \(L=q/4\) squares and a common isolated fixed label.
If that label is omitted from \(T\), select \(a/2\) full squares,
which requires even \(a\). If it is selected, choose \(j=\lfloor(a-1)/2\rfloor\)
full squares and an unused square containing a single vertex for odd
\(a\) or three consecutive vertices for even \(a\). The raw count for
this pair, for \(a\geq1\), is

\[
[2\mid a]\binom{L}{a/2}+4L\binom{L-1}{\lfloor(a-1)/2\rfloor}.
\]

To aggregate, a semisimple product of order \(d\mid q\mp1\) has
\(G\varphi(d)/2\) ordered distinct center pairs. The unipotent product
has \((q^2-1)(q-2)\) pairs. For semisimple orders \(d>2a\) the fixed-pair
count is \(2a+1+\epsilon(2a-1)\). This follows from the second table
line and the shared-edge selection. At \(a=1,s=1\) the first table
line contributes one, agreeing with the same formula.
Aggregate all large orders with
\(\sum_{d\mid M}\varphi(d)=M\), separately for \(M=q-1,q+1\).
The resulting raw second incidence \(I_2\) evaluates with no
factorization of \(q-1\) or \(q+1\) and no support enumeration.
Divide by \(N\) for \(\mathbb E[R(R-1)]\).

## Sharp asymptotics at fixed complement size

For \(a\geq3\), write \(k=\lfloor a/2\rfloor\). Then

\[
\mathbb E[R(R-1)]
=\frac{(2a)!}{4^k k!}
\begin{cases}
2a+1 & a\ \text{even},\\
1 & a\ \text{odd}
\end{cases}
q^{3-2a+\lceil a/2\rceil}
+O_a(q^{2-2a+\lceil a/2\rceil}).
\]

For even \(a=2k\), the two unipotent terms have leading count
\(q^k/(4^k k!)\) and \(4kq^k/(4^k k!)\) per pair.
For odd \(a=2k+1\), only the second term is available and its leading count
is \(q^{k+1}/(4^k k!)\). Multiply by \((q^2-1)(q-2)\) and divide by \(N\).
Semisimple orders at most \(2a\) contribute at most
\(O_a(q^{3+\lfloor(a+1)/3\rfloor})\) raw incidences. In the first two
table lines the degree in \(q\) is at most \(\lfloor a/d\rfloor\).
In the third line it is at most
\(1+\lfloor(a-(d+1)/2)/d\rfloor\), maximized at \(d=3\).
The split extra term has smaller degree. Higher semisimple orders
contribute \(O_a(q^4)\). Both bounds are at least one power smaller
than \(q^{3+\lceil a/2\rceil}\) for \(a\geq3\).

For \(a=0,1,2\), the distribution is constant at \(q^2-1\),
\(3(q-1)\) and \(15\), respectively. The leading second moments are
\(q^4\), \(9q^2\) and \(210\). The first two nonconstant examples
have leading terms \(180/q\) for six omitted labels and
\(11340/q^3\) for eight omitted labels.

Run python3 conic_complement_closed_moments.py. The independent
transfer and histogram checks confirm 45 combinations of field
order and complement size.
