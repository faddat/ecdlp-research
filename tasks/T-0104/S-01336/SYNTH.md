# T-0104 synthesis: j=0 CM measurements of R10-R12 (no sub-square-root claim)

All numbers are toy-size measurements (24-48 bits) on certified prime-order curves y^2=x^3+b, p=2^k-c.

1. G6 class walk (T-0950, S-01329). Memoryless confluent escape of cycles up to length 6 gives c = ops/sqrt(r) = 0.54, 0.60, 0.71, 0.93 at 24, 28, 32, 36 bits at the default DP density (ideal 0.512). The raw 2-cycle incidence of the plain map is 0.74-0.99 per visited state without escape. Waste at default density grows with k (0.02, 0.09, 0.22, 0.45) and disappears with shorter trails; with start cost charged, tuned G6 beats tuned G2 by 1.96, 2.08, 2.78 (28, 32, 36 bits, CIs about +-0.5). phi-twisted steps do not change this.
2. Multi-target (T-0949, S-01328). Solving all M targets costs M^0.63-0.66 times the single-target cost (exponent 1/2 excluded); the measured ratio to the ideal sqrt(M r/6) rises from 1.3-1.5 at M=1 to 2.3-2.8 at M=32; reusable DP tables break even at M of 2-11.
3. Structured secrets on the same curves (R12: T-0970, T-0971, T-0972). Kangaroo constant 1.9-3.3 sqrt(w) on intervals, exact low-Hamming-weight split cost formula with crossover against rho at h about m/4, and a Lean 4 counting bound (C(t,2)+1)/|S| for any known secret set.

Open: curve-to-curve variance (one curve per size), explanation of the residual efficiency loss of the G6 walk beyond cycles at M>1.
