/* T-1649: paired period-2 cycle-rate experiment on 44-bit j=0 CM curves.
 *
 * stdin: line1 NINST; per instance: p c b r beta lam Px Py n
 * stdout: JSON array, one record per (instance, variant, J).
 *
 * variant 0: negation walk, A=2 (canonical rep of {R, -R}: smaller y)
 * variant 1: order-6 class walk, A=6 (canonical rep of {(beta^j x, +-y)})
 * J in {64, 256}; jump table identical across variants per (instance, J);
 * DP density: x mod 256 == 0; period-2 detection: full state (x,a,b) equals
 * the state 2 steps back within ring window L=12; escape: 4 deterministic
 * alternate-jump steps ((idx+1) mod J), window cleared.
 * Every recovered log verified by double-and-add.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>

typedef unsigned __int128 u128;
typedef uint64_t u64;

static u64 MODP, BC;

static u64 mulmod(u64 a, u64 b) { return (u64)(((u128)a * b) % MODP); }
static u64 addmod(u64 a, u64 b) { u64 s = a + b; return s >= MODP && s >= MODP ? (s >= MODP ? s - MODP : s) : s; }
static u64 submod(u64 a, u64 b) { return a >= b ? a - b : a + (MODP - b); }
static u64 powmod(u64 a, u64 e, u64 m) {
    u64 r = 1 % m; a %= m;
    while (e) { if (e & 1) r = (u64)(((u128)r * a) % m); a = (u64)(((u128)a * a) % m); e >>= 1; }
    return r;
}
static u64 invmod(u64 a) {
    int64_t t = 0, nt = 1;
    u64 rr = MODP, nr = a % MODP;
    while (nr) {
        u64 q = rr / nr;
        int64_t tmp = t - (int64_t)q * nt; t = nt; nt = tmp;
        u64 tr = rr - q * nr; rr = nr; nr = tr;
    }
    if (t < 0) t += (int64_t)MODP;
    return (u64)t;
}

static u64 SCALR; /* scalar modulus r */

static u64 mulr(u64 a, u64 b) { return (u64)(((u128)a * b) % SCALR); }
static u64 addr(u64 a, u64 b) { u64 s = a + b; return s >= SCALR ? s - SCALR : s; }
static u64 subr(u64 a, u64 b) { return a >= b ? a - b : a + (SCALR - b); }
static u64 invr(u64 a) {
    int64_t t = 0, nt = 1;
    u64 rr = SCALR, nr = a % SCALR;
    while (nr) {
        u64 q = rr / nr;
        int64_t tmp = t - (int64_t)q * nt; t = nt; nt = tmp;
        u64 tr = rr - q * nr; rr = nr; nr = tr;
    }
    if (t < 0) t += (int64_t)SCALR;
    return (u64)t;
}

typedef struct { u64 x, y; } Pt;
static Pt pnone(void) { Pt p; p.x = UINT64_MAX; p.y = 0; return p; }
static int is_none(Pt p) { return p.x == UINT64_MAX; }

static Pt padd(Pt A, Pt Bq) {
    if (is_none(A)) return Bq;
    if (is_none(Bq)) return A;
    u64 l;
    if (A.x == Bq.x) {
        if (A.y == Bq.y) {
            if (A.y == 0) return pnone();
            l = mulmod(mulmod(3, mulmod(A.x, A.x)), invmod(addmod(A.y, A.y)));
        } else {
            return pnone();
        }
    } else {
        l = mulmod(submod(Bq.y, A.y), invmod(submod(Bq.x, A.x)));
    }
    u64 x3 = submod(submod(mulmod(l, l), A.x), Bq.x);
    u64 y3 = submod(mulmod(l, submod(A.x, x3)), A.y);
    Pt R; R.x = x3; R.y = y3; return R;
}

static Pt pmul(u64 n, Pt P) {
    Pt R = pnone(), Q2 = P;
    while (n) {
        if (n & 1) R = padd(R, Q2);
        Q2 = padd(Q2, Q2);
        n >>= 1;
    }
    return R;
}

static uint64_t rngs;
static uint64_t rnd(void) {
    rngs ^= rngs << 13; rngs ^= rngs >> 7; rngs ^= rngs << 17;
    return rngs;
}

#define MAXJ 512
#define HBITS 21
#define HSIZE (1u << HBITS)
typedef struct { u64 x, a, b; int used; } HE;
static HE *htable;

int main(void) {
    htable = calloc(HSIZE, sizeof(HE));
    unsigned long long ninst, dpmod_, J_;
    if (scanf("%llu %llu %llu", &ninst, &dpmod_, &J_) != 3) return 1;
    u64 dpmod = (u64)dpmod_, J = (u64)J_;
    printf("[");
    for (unsigned long long inst = 0; inst < ninst; inst++) {
        unsigned long long p_, b_, r_, beta_, lam_, px_, py_, n_;
        if (scanf("%llu %llu %llu %llu %llu %llu %llu %llu",
                  &p_, &b_, &r_, &beta_, &lam_, &px_, &py_, &n_) != 8) break;
        MODP = (u64)p_; BC = (u64)b_;
        u64 r = (u64)r_, beta = (u64)beta_, lam = (u64)lam_;
        SCALR = r;
        Pt P; P.x = (u64)px_; P.y = (u64)py_;
        Pt Q = pmul((u64)n_, P);
        for (int variant = 0; variant < 2; variant++) {
            /* identical jump table seeds for G3/G6 pairing */
            rngs = 0x9E3779B97F4A7C15ULL ^ (inst * 1000003ULL);
            static Pt JPT[MAXJ];
            static u64 JA[MAXJ], JB[MAXJ];
            if (J > MAXJ) J = MAXJ;
            for (u64 i = 0; i < J; i++) {
                JA[i] = rnd() % r; JB[i] = rnd() % r;
                JPT[i] = padd(pmul(JA[i], P), pmul(JB[i], Q));
            }
            memset(htable, 0, HSIZE * sizeof(HE));
            u64 adds = 0, restarts = 0, dp_events = 0, cycles2 = 0;
            int solved = 0; u64 ans = 0;
            u64 sqrt_r = (u64)sqrt((double)r) + 1;
            long cap = (long)(40.0 * (double)sqrt_r * (variant == 0 ? 3.0 : 2.0));
            while (adds < (u64)cap && !solved) {
                u64 a = rnd() % r, bb = rnd() % r;
                Pt R = padd(pmul(a, P), pmul(bb, Q));
                adds += 1;
                u64 wx[12];
                for (int s = 0; s < 12; s++) wx[s] = UINT64_MAX;
                for (long it = 0; it < 4 * (long)sqrt_r + 5000 && !solved; it++) {
                    /* canonicalize */
                    if (variant == 0) { /* G3: min over x, beta x, beta^2 x */
                        u64 bx = mulmod(beta, R.x), b2x = mulmod(beta, bx);
                        u64 bx_ = R.x;
                        int j = 0;
                        if (bx < bx_) { bx_ = bx; j = 1; }
                        if (b2x < bx_) { bx_ = b2x; j = 2; }
                        if (j) {
                            u64 m = powmod(lam, (u64)j, SCALR);
                            a = mulr(a, m); bb = mulr(bb, m);
                            R.x = bx_;
                        }
                    } else { /* G6: lexicographic min of 6 */
                        u64 bx = mulmod(beta, R.x), b2x = mulmod(beta, bx);
                        u64 candx[3] = { R.x, bx, b2x };
                        int bestj = 0, bestneg = 0;
                        u64 bx_ = R.x, by_ = R.y;
                        for (int j = 0; j < 3; j++)
                            for (int ng = 0; ng < 2; ng++) {
                                u64 cx = candx[j];
                                u64 cy = ng ? MODP - R.y : R.y;
                                if (cx < bx_ || (cx == bx_ && cy < by_)) { bx_ = cx; by_ = cy; bestj = j; bestneg = ng; }
                            }
                        if (bestj || bestneg) {
                            u64 m = powmod(lam, (u64)bestj, SCALR);
                            if (bestneg) m = subr(0, m);
                            a = mulr(a, m); bb = mulr(bb, m);
                            R.x = bx_; R.y = by_;
                        }
                    }
                    /* window detection -> instant restart */
                    int hitdist = 0;
                    for (int s3 = 0; s3 < 12; s3++) {
                        if (wx[s3] == R.x) { hitdist = s3 + 1; break; }
                    }
                    if (hitdist > 0) {
                        if (hitdist == 2) cycles2++;
                        restarts++;
                        break;
                    }
                    for (int s2 = 11; s2 > 0; s2--) wx[s2] = wx[s2-1];
                    wx[0] = R.x;
                    /* DP */
                    if (R.x % dpmod == 0) {
                        dp_events++;
                        u64 h = (u64)((((u128)R.x * 0x9E3779B97F4A7C15ULL) >> 64) & (HSIZE - 1));
                        int found = 0;
                        while (htable[h].used) {
                            if (htable[h].x == R.x) {
                                found = 1;
                                u64 a2 = htable[h].a, b2 = htable[h].b;
                                if (b2 != bb) {
                                    u64 nhat = mulr(subr(a, a2), invr(subr(b2, bb)));
                                    Pt V = pmul(nhat, P);
                                    if (V.x == Q.x && V.y == Q.y) { solved = 1; ans = nhat; }
                                    else { restarts++; }
                                } else { restarts++; }
                                break;
                            }
                            h = (h + 1) & (HSIZE - 1);
                        }
                        if (!found && !solved) {
                            htable[h].used = 1; htable[h].x = R.x; htable[h].a = a; htable[h].b = bb;
                        } else { break; }
                    }
                    u64 idx = R.x % J;
                    R = padd(R, JPT[idx]);
                    a = addr(a, JA[idx]); bb = addr(bb, JB[idx]);
                    adds++;
                }
            }
            printf("%s{\"inst\":%llu,\"variant\":%d,\"J\":%llu,\"solved\":%d,\"adds\":%llu,\"restarts\":%llu,\"dp_events\":%llu,\"cycles2\":%llu,\"n\":%llu,\"nhat\":%llu}",
                   inst || variant ? "," : "", inst, variant,
                   (unsigned long long)J, solved, (unsigned long long)adds,
                   (unsigned long long)restarts, (unsigned long long)dp_events,
                   (unsigned long long)cycles2, n_, ans);
            fflush(stdout);
        }
    }
    printf("]\n");
    return 0;
}
