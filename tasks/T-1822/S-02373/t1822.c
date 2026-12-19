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

/* T-1822: G6 fold, trail policy comparison.
   argv: nsolve J dpmod policy(0=continuous,1=restart-at-DP)
   stdin: NINST, then per instance: p b r beta lam Px Py n
   Round-robins certified instances in a fixed sequence with per-solve-index
   seeds, identical across policies. Prints one JSON record per solve. */
int main(int argc, char **argv) {
    htable = calloc(HSIZE, sizeof(HE));
    if (argc < 5) return 1;
    long nsolve = atol(argv[1]);
    u64 J = strtoull(argv[2], 0, 10);
    u64 dpmod = strtoull(argv[3], 0, 10);
    int policy = atoi(argv[4]);
    double capmult = argc > 5 ? atof(argv[5]) : 60.0;
    if (J > MAXJ) J = MAXJ;
    int ninst;
    if (scanf("%d", &ninst) != 1) return 1;
    static unsigned long long P_[8][8];
    static u64 INST[1000][8];
    int cnt = 0;
    while (cnt < ninst && scanf("%llu %llu %llu %llu %llu %llu %llu %llu",
        &INST[cnt][0], &INST[cnt][1], &INST[cnt][2], &INST[cnt][3],
        &INST[cnt][4], &INST[cnt][5], &INST[cnt][6], &INST[cnt][7]) == 8) cnt++;
    printf("[");
    for (long s = 0; s < nsolve; s++) {
        int ip = (int)(s % cnt);
        MODP = (u64)INST[ip][0]; BC = (u64)INST[ip][1];
        u64 r = (u64)INST[ip][2], beta = (u64)INST[ip][3], lam = (u64)INST[ip][4];
        SCALR = r;
        Pt P; P.x = (u64)INST[ip][5]; P.y = (u64)INST[ip][6];
        u64 n = (u64)INST[ip][7];
        Pt Q = pmul(n, P);
        rngs = 0xABCD1234ULL ^ (uint64_t)s * 2654435761ULL;
        static Pt JPT[MAXJ];
        static u64 JA[MAXJ], JB[MAXJ];
        for (u64 i = 0; i < J; i++) {
            JA[i] = rnd() % r; JB[i] = rnd() % r;
            JPT[i] = padd(pmul(JA[i], P), pmul(JB[i], Q));
        }
        memset(htable, 0, HSIZE * sizeof(HE));
        u64 adds = 0, restarts = 0, dp_events = 0, dp_trail_ends = 0, cycles2 = 0, stored = 0;
        int solved = 0; u64 ans = 0;
        u64 sqrt_r = (u64)sqrt((double)r) + 1;
        long cap = (long)(capmult * (double)sqrt_r * 2.0);
        u64 maxtable = 0;
        while (adds < (u64)cap && !solved) {
            u64 a = rnd() % r, bb = rnd() % r;
            Pt R = padd(pmul(a, P), pmul(bb, Q));
            adds += 1;
            u64 wx[12];
            for (int s2 = 0; s2 < 12; s2++) wx[s2] = UINT64_MAX;
            for (long it = 0; it < 4 * (long)sqrt_r + 5000 && !solved; it++) {
                /* G6 canonicalize: lex-min of {+-(beta^j x, y)} */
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
                /* window detection -> restart (both policies restart on fruitless cycles) */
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
                        stored++;
                        dp_trail_ends++;
                        if (policy == 1) { break; }  /* restart-at-DP: trail ends here */
                    } else { break; }
                }
                if (policy == 1) {
                    /* restart-at-DP policy ALSO restarts at each DP crossing above;
                       continuous policy keeps walking (store/lookup only) */
                }
                u64 idx = R.x % J;
                R = padd(R, JPT[idx]);
                a = addr(a, JA[idx]); bb = addr(bb, JB[idx]);
                adds++;
            }
            if (stored > maxtable) maxtable = stored;
        }
        printf("%s{\"solve\":%ld,\"inst\":%d,\"policy\":%d,\"J\":%llu,\"dpmod\":%llu,\"solved\":%d,\"adds\":%llu,\"restarts\":%llu,\"dp_events\":%llu,\"dp_trail_ends\":%llu,\"cycles2\":%llu,\"maxtable\":%llu,\"n\":%llu,\"nhat\":%llu}",
               s ? "," : "", s, ip, policy, (unsigned long long)J, (unsigned long long)dpmod,
               solved, (unsigned long long)adds, (unsigned long long)restarts,
               (unsigned long long)dp_events, (unsigned long long)dp_trail_ends,
               (unsigned long long)cycles2, (unsigned long long)maxtable, n, ans);
        fflush(stdout);
    }
    printf("]\n");
    return 0;
}
