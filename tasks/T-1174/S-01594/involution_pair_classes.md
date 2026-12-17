# Products of distinct involutions on a finite projective line

Let G = q(q²−1) be the order of PGL₂(F_q). Denote split semisimple, nonsplit semisimple and unipotent types by S, N and U, respectively. Split and nonsplit elements have two and zero rational fixed points. A nonidentity unipotent has one rational fixed point.

## Ordered pairs (h,g)

Write x=hg and suppose x is semisimple. Put ε=+1 when x is split and ε=−1 when it is nonsplit, and put n=q−ε. For each divisor d>1 of n, the number of ordered pairs with x of this type and order d is G φ(d)/2.

- For odd q and d dividing n/2, half of these pairs have type (S,S) and half (N,N).
- For odd q and d not dividing n/2, half have type (S,N) and half (N,S).
- For even q all have type (U,U).

For x unipotent the order is the characteristic p. There are G ordered pairs at odd q, all (S,S). At even q there are (q²−1)(q−2) ordered pairs, all (U,U). No other cases occur. In particular identity products are excluded.

For a fixed h of type η=+1 (split) or η=−1 (nonsplit) in odd characteristic, the number for each semisimple product case (ε,d) is (q−η)φ(d)/2. Its g-type is already determined by the rule above. There are a further 2(q−1) unipotent-product partners if h is split and zero if h is nonsplit. For h in even characteristic the corresponding counts are qφ(d)/2 in each semisimple product case and q−2 in the unipotent case.

## Derivation

A semisimple product x determines an unordered pair of eigenpoints, rational or quadratic-conjugate according to ε. Its torus T has order n. The number of such pairs is G/(2n): this is q(q+1)/2 for rational pairs, or q(q−1)/2 for quadratic pairs. In a cyclic torus there are φ(d) elements of order d. This counts x without duplication since a nonidentity semisimple element determines its two eigenpoints, including at d=2.

For fixed x the possible first involutions satisfy hxh⁻¹=x⁻¹, and g=hx. Every element interchanging the eigenpoints acts on T by inversion, is itself an involution, and gives a distinct admissible g. There are n such h. An element fixing each eigenpoint lies in T and commutes with x, so can only contribute if d=2. In that case the only involution in T is x itself and it would give g=1. This proves the total count for each type and d.

In the split model T acts by multiplication and each interchanging element has form z↦k/z. At odd q it is split exactly when k is square, so the two types split that coset into two equal parts. In the nonsplit model the vector space is F_(q²), with T=F_(q²)*/F_q*. The interchanging maps have form z↦u·z^q, and square as linear operators to Norm(u) times the identity. The quotient's squareclass map u↦Norm(u) mod squares is surjective, since the finite-field norm is surjective and scaling u by a base-field element changes its norm by a square. Thus again each half-coset gives one type. Replacing h by hx changes its reflection parameter by the torus parameter of x or its inverse. Hence h and g have the same type precisely if x lies in the square subgroup of the cyclic torus, equivalently d divides n/2.

All nonidentity unipotents are conjugate to z↦z+1, and number (q+1)(q−1). A reversing h must fix ∞ and must have affine slope −1. At odd q all q choices z↦−z+b work and both factors are split. At even q the two excluded translations have b=0 or 1; each of the other q−2 choices works. Finally, division by the conjugacy-class size of h gives the fixed-h statements.

The complete table sums to q²(q²−1) for odd q and (q²−1)(q²−2) for even q, as required by the number of involutions. The standalone counting routine counts(q,p) in involution_pair_classes.py only uses divisor arithmetic. The independent small-field test enumerates every trace-zero projectivity and composes every ordered pair as permutations; it verifies each table entry at q=2,3,4,5,7,8,9,11,13,16.

## Simultaneous conjugacy of an ordered pair

When d>2 is semisimple, any element centralizing both factors lies in the centralizer T of the product. It must commute with the first reflection, so it lies in T[2], of order gcd(2,n). Each simultaneous-conjugacy orbit has size G/gcd(2,n), and there are φ(d)·gcd(2,n)/2 such orbits for the specified product type and order. For d=2 in odd characteristic, the centralizer of the product is the full dihedral normalizer. Its reflection stabilizer under conjugation has order four; the two ordered-pair orbits each have size G/4. For a unipotent product the affine translations centralize the product. They act transitively and freely on the reversing factors in odd characteristic, giving one global orbit of size G. In even characteristic they fix every reversing translation, so there are q−2 orbits, each of size G/q.
