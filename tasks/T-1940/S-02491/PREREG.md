# T-1940 pre-registration

Written and fixed before the grid ran. The predictions below are stated so that the measurement
can contradict them.

## Design, fixed in advance

Order-6 class walk, A = 6, on the 10 certified j = 0 curves at 40 bits of S-02482 with the same
150 targets each, 1500 instances. J = 256, 16 walkers, detection lags 2 to 4, escape window 4,
trail cap 8*2^DB per walker. DB in {7, 10, 12, 14}. Censor cap fixed at 30*sqrt(r/6) additions
for every cell, because a cap that moved with DB would itself distort the tail. Primary arm is
the index+1 escape, whose leading cost is free of x = 2^DB/(A*J) (T-1660, T-1658), so every
change with DB has to come from the additive end-game term. The random-different escape is the
control, where the leading term itself grows as sqrt(1+x).

End-game share expected per cell in the primary arm, taking the term as kappa*w*2^DB with
kappa in 0.43 to 0.70 from S-02413 and the leading cost c*sqrt(r/6) with c about 1.0 from
S-02482:

    DB =  7   x = 0.083   term   2.8k to  4.6k    share  0.7% to  1.1%
    DB = 10   x = 0.667   term  22.0k to 35.8k    share  5.4% to  8.7%
    DB = 12   x = 2.67    term  88.1k to  143k    share   21% to   35%
    DB = 14   x = 10.7    term   352k to  573k    share   86% to  140%

## Predictions

P1. A pure Rayleigh, scale fitted from the sample mean, passes the bootstrapped KS test at
    DB = 7 and fails it by DB = 14 in the primary arm.

P2. A shifted Rayleigh, T = s*Rayleigh + d with two fitted parameters, passes at every DB.

P3. The fitted shift d grows in proportion to 2^DB, and the implied coefficient
    kappa = d/(w*2^DB) lies inside 0.43 to 0.70 at every DB where d is resolved.

P4. The smallest observed cost in a cell is at least the fitted shift d, and rises with it.
    This is the one signature that needs no fitting: an additive term truncates the lower tail.

## What would falsify the additive account

If the pure Rayleigh fails while the fitted d is consistent with zero, the deviation is not an
additive shift and the current end-game accounting is wrong in form rather than in coefficient.
If d is resolved but kappa falls outside 0.43 to 0.70 by more than the interval, the coefficient
does not transfer from the S-02413 setting to this one.

If the pure Rayleigh passes at every DB including 14, there is no distributional signature of
the end-game term at all, and the term can only ever be measured from ratios.
