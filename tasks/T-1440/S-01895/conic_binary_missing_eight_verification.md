# Eight-point complements in binary fields

Let \(T\) be an eight-point complement, \(S=\mathbb P^1(\mathbb F_q)\setminus T\), and \(r=q/2-4\), for binary \(q\ge16\). The independent enumeration gives the following histograms for the number \(R\) of centers with \(r\) chords on \(S\).

| \(R\) | \(q=16\) | \(q=32\) |
|---:|---:|---:|
| 0 | 0 | 3,470,016 |
| 1 | 0 | 6,383,520 |
| 2 | 0 | 2,618,880 |
| 3 | 0 | 1,145,760 |
| 5 | 16,320 | 81,840 |
| 7 | 510 | 184,140 |
| 9 | 3,400 | 0 |
| 11 | 4,080 | 0 |

For \(q=16\), all 24,310 complements and their surviving supports were checked directly by line incidence in the plane. For \(q=32\), the program checked all 142,506 complements containing the standard frame \(0,1,\infty\). It also computed survivor incidences directly for a deterministic sample of 555 of those frames. The normalized joint counts are scaled by \(q(q^2-1)/(8\cdot7\cdot6)\).

## Complement identity

Write \(X_4(T)\) for the number of centers with four chords on \(T\). For \(f\in T\), send \(f\) to infinity, and write \(U\) for the remaining seven affine points. Let \(z_f\) count the nonzero translations with three paired chords on \(U\). Then
\[
R=X_4(T)+\sum_{f\in T}z_f .
\]

An ordinary center with \(k_T\) chords on \(T\) and fixed conic point \(f\) survives with exactly \(r\) chords if \(k_T+\mathbf 1_{f\in T}=4\). The two cases give the two terms in the formula. Equivalently, the second term sums over the seven-point faces \(T\setminus\{g\}\), counting only the centers with three chords whose fixed point lies on that face. The fixed-point condition is essential.

If translation by \(d\) leaves \(g\) unpaired in \(U\), then \(d=\sum U+g\) by summing the three pairs. This gives at most seven candidate translations per \(f\). The successful translations together with zero form an additive subspace \(H\). Indeed, for nonzero \(d\), the size of \(U\mathbin{\triangle}(U+d)\) is congruent to 2 modulo 4, while the triangle inequality bounds the size for the sum of two successful translations by 4. If \(h=|H|>1\), summing the differences over \(H\) gives \(\sum n(h-n)=h-1\), where \(n\) is the occupation size of an \(H\)-coset. Thus exactly one coset is partially occupied, by either one or \(h-1\) points. If \(h=4\), the seven points consist of one full coset and three points of another. They form an affine three-space with a point removed, with seven successful translations. Therefore \(h=4\) is impossible and \(z_f\in\{0,1,7\}\). The last case occurs exactly for an affine three-space with one point removed.

The program compares these chart counts at every enumerated complement with an independent test using its chords and each center's fixed point. The raw joint counts of \(X_4\), \(\sum_f z_f\), and the sorted local translation multiplicities are included in `conic_binary_missing_eight_verify.json`.

The general per-support evaluator also agreed with an independent direct plane count on 437 deterministic samples over \(q=8,16,32,64\), including all allowed even complement sizes for \(q\le32\) and complements through size 62 for \(q=64\).

## Marked chart and its multiplicity

Mark one of the \(Z_8=\sum_f z_f\) center witnesses on \(T\). Its fixed point is \(f\), and its three chords on \(T\) determine three pairs and one nonfixed singleton. Select one of the six paired endpoints and send \(f\), that endpoint, and its mate to \(\infty,0,1\), respectively. The unique normalizing projectivity takes the marked involution to translation by 1. The other two pairs can be ordered in two ways and oriented independently, giving \(6\cdot2\cdot2^2=48\) chart objects per mark. The remaining singleton has coordinate \(c\). Thus a raw \(x,z\) bin with \(z>0\) is the corresponding chart count multiplied by \(|\operatorname{PGL}_2(\mathbb F_q)|/(48z)\).

In the chart \((\infty,0,1,a,a+1,b,b+1,c)\), start with the seven old labels and count their chords at each center obtained by intersecting two disjoint old chords. A center with three old chords and an old fixed point contributes to \(Z_8\) for every new label. A center with two old chords and an old fixed point contributes to \(Z_8\) at the two new partners of the uncovered nonfixed labels. A center with three old chords and a fixed point outside the old labels contributes to \(Z_8\) when the fixed point is added, and to \(X_4\) when the partner of the unique uncovered old label is added. Every listed new label lies outside the old set, and the two candidates in each case are distinct. These cases exhaust the possibilities because adding one label adds at most one chord at a given center.

The marked verifier compared the whole old-center rule with direct chord incidence at 210, 2,730, and 26,970 canonical chart parameter triples for \(q=16,32,64\), respectively. Each canonical choice represents eight orientations of the two remaining pairs. The resulting raw counts agree with the independent complement census for \(q=16,32\). For \(q=64\) the positive-\(Z_8\) joint counts are

| \(X_4\) | \(Z_8\) | Number of complements |
|---:|---:|---:|
| 0 | 1 | 941,391,360 |
| 0 | 2 | 77,837,760 |
| 0 | 3 | 3,144,960 |
| 0 | 7 | 6,814,080 |
| 1 | 2 | 11,793,600 |
| 7 | 56 | 4,680 |

If at least three labels of \(T\) have \(z_f=7\), then \(T\) is projectively equivalent to the affine copy of the subfield \(\mathbb F_8\). To see this, send one good label to infinity and translate the missing affine point to zero. This writes \(T=\{\infty\}\cup V^\times\) for a three-dimensional additive space \(V\). For any other label \(f\) with \(z_f=7\), inversion about \(f\) gives the seven points of \(W\setminus\{f^{-1}\}\), with \(W=\{0\}\cup(V^\times)^{-1}\). They lie in a linear three-space since they contain zero. Two such spaces share six points and hence coincide, proving that \(W\) is additive. Scale \(V\) so that \(1\in V\). For \(x\in V\setminus\{0,1\}\), the element \(1+x^{-1}\) is nonzero and belongs to \(W\). Inverting it and adding 1 yields \((x+1)^{-1}\in V\). Thus \(V\) is closed under inversion. If \(a,b\in V^\times\) and \(ab\ne1\), inverting \(a^{-1}+(b^{-1}+a)^{-1}\) shows that \(a+a^2b\in V\). Hence \(a^2b\in V\) in all cases. Squaring is then a bijection of \(V\), so \(V\) is a subfield. Its size is eight. This model has \(Z_8=56\), and its stabilizer is the affine group on \(\mathbb F_8\), of order \(56\). Its seven nontrivial translations give \(X_4=7\). The orbit over \(\mathbb F_{64}\) has \(262080/56=4680\) members.

```sh
python work/conic_binary_missing_eight_verify.py
python work/conic_binary_missing_eight_verify.py --compare-evaluator
python work/conic_binary_missing_eight_marked_verify.py
```
