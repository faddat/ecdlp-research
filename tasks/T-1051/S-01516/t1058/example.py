"""Worked example: hand-chosen cubic -2x^3-2x^2y-2x^2-2xy^2-2xy-2x-y^3-2y^2-y-2 = 0 (chain only; p = 11 toy modulus)."""
from fractions import Fraction as Fr
from xedni import lift_xedni_info, MONS
lifted = [(-2, 2), (-1, 0), (0, -2)]
res = lift_xedni_info((11, 0, 0), lifted, seed=1, cubic=[-2, -2, -2, -2, -2, -2, -1, -2, -1, -2], base=0)
ch = res['chain']
print("monomials", MONS); print("cubic", res['cubic'])
print("P0 =", lifted[0], " t0 =", ch.t0, " R =", ch.R)
print("C1", [str(c) for c in ch.C1], "B2", [str(c) for c in ch.B2], "A3", [str(c) for c in ch.A3])
print("D(t) low->high", [str(c) for c in ch.D])
print("a =", ch.a, " d1..d4 =", ch.d1, ch.d2, ch.d3, ch.d4, " beta =", ch.beta, " L =", ch.L)
print("c3,c2,c1,c0 =", ch.c3, ch.c2, ch.c1, ch.c0)
print("A =", res['A'], " B =", res['B'])
for p_, im in zip(lifted, res['images']): print(p_, "->", None if im is None else (str(im[0]), str(im[1])))
