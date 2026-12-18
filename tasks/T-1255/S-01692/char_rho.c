/*
 * char_rho.c -- Blind real-EC G_6-class DP Pollard rho testing non-generic
 * (chi2(x), chi3(x)) character-oracle jump and DP selection policies on j=0 curves.
 *
 * Strictly blind: takes ONLY public (p, b, r, Px, Py, Qx, Qy, beta, lam, policy, dpb, seed).
 * Never receives the secret scalar; checks [k]P == Q before reporting any solution.
 *
 * Policies:
 *   0: baseline_g6     (128 jumps via hash(x_canon), standard DP)
 *   1: char_jump_6     (6 jumps via exact (chi2(x_canon), chi3(x_canon)) in {0..5})
 *   2: char_hybrid_128 (126 jumps via char_class * 21 + (hash(x_canon) % 21))
 *   3: char_dp_bias    (128 jumps via hash(x_canon), DP requires chi2(x_canon)==+1 & dpb-1 bits)
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

typedef uint64_t u64;
typedef unsigned __int128 u128;

static u64 PP, CB, RR, BETA, BETA2, LAM, LAM2, E3;
static inline u64 mm(u64 a, u64 b) { return (u64)((u128)a * b % PP); }
static inline u64 ad(u64 a, u64 b) { u64 c = a + b; return c >= PP ? c - PP : c; }
static inline u64 sb(u64 a, u64 b) { return a >= b ? a - b : a + (PP - b); }
static u64 pw(u64 a, u64 e) {
    u64 r = 1;
    while (e) { if (e & 1) r = mm(r, a); a = mm(a, a); e >>= 1; }
    return r;
}
static inline u64 inv(u64 a) { return pw(a, PP - 2); }
static inline u64 mr(u64 a, u64 b) { return (u64)((u128)a * b % RR); }
static u64 pwr(u64 a, u64 e) {
    u64 r = 1;
    while (e) { if (e & 1) r = mr(r, a); a = mr(a, a); e >>= 1; }
    return r;
}

/* Exact quadratic character chi2(x) in {+1 -> 0, -1 -> 1}; x=0 -> 2 */
static inline int chi2_idx(u64 a) {
    if (a == 0) return 2;
    /* Fast binary Jacobi symbol (a | PP) for odd prime PP */
    u64 n = PP;
    int t = 1;
    while (a != 0) {
        while ((a & 1) == 0) {
            a >>= 1;
            u64 r8 = n & 7;
            if (r8 == 3 || r8 == 5) t = -t;
        }
        u64 tmp = a; a = n; n = tmp;
        if ((a & 3) == 3 && (n & 3) == 3) t = -t;
        a %= n;
    }
    return (t == 1) ? 0 : 1;
}

/* Exact cubic character chi3(x) = x^{(p-1)/3} mod p mapped to {1->0, beta->1, beta^2->2}; x=0 -> 3 */
static inline int chi3_idx(u64 a) {
    if (a == 0) return 3;
    u64 v = pw(a, E3);
    if (v == 1) return 0;
    if (v == BETA) return 1;
    return 2;
}

typedef struct { u64 x, y, inf; } pt;
static pt padd(pt A, pt B) {
    if (A.inf) return B;
    if (B.inf) return A;
    u64 l;
    if (A.x == B.x) {
        if (ad(A.y, B.y) == 0) { pt o = {0, 0, 1}; return o; }
        l = mm(mm(3, mm(A.x, A.x)), inv(ad(A.y, A.y)));
    } else {
        l = mm(sb(B.y, A.y), inv(sb(B.x, A.x)));
    }
    u64 x3 = sb(sb(mm(l, l), A.x), B.x);
    pt R = {x3, sb(mm(l, sb(A.x, x3)), A.y), 0};
    return R;
}
static pt pmul(u64 k, pt P) {
    pt R = {0, 0, 1};
    while (k) { if (k & 1) R = padd(R, P); P = padd(P, P); k >>= 1; }
    return R;
}

static u64 rs;
static u64 rnd(void) {
    u64 z = (rs += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static pt P0, Q0;
static u64 sa[128], sbb[128];
static pt S[128];

#define TB 17
typedef struct { u64 x, y, a, b; int used; } ent;
static ent *tab;

static int try_k(u64 k) {
    pt R = pmul(k, P0);
    return !R.inf && R.x == Q0.x && R.y == Q0.y;
}

static inline void canon(u64 *x, u64 *y, u64 *a, u64 *b) {
    u64 x0 = *x, x1 = mm(x0, BETA), x2 = mm(x0, BETA2);
    if (x1 < x0 && x1 <= x2) {
        *x = x1; *a = mr(*a, LAM); *b = mr(*b, LAM);
    } else if (x2 < x0 && x2 < x1) {
        *x = x2; *a = mr(*a, LAM2); *b = mr(*b, LAM2);
    }
    if (*y > PP - *y) {
        *y = PP - *y;
        *a = (*a == 0) ? 0 : RR - *a;
        *b = (*b == 0) ? 0 : RR - *b;
    }
}

static void start_walker(u64 *x, u64 *y, u64 *a, u64 *b) {
    for (;;) {
        u64 a0 = rnd() % RR, b0 = rnd() % RR;
        pt R = padd(pmul(a0, P0), pmul(b0, Q0));
        if (R.inf) continue;
        *x = R.x; *y = R.y; *a = a0; *b = b0;
        canon(x, y, a, b);
        return;
    }
}

int main(int argc, char **argv) {
    if (argc < 13) return 2;
    PP = strtoull(argv[1], 0, 10);
    CB = strtoull(argv[2], 0, 10);
    RR = strtoull(argv[3], 0, 10);
    P0.x = strtoull(argv[4], 0, 10); P0.y = strtoull(argv[5], 0, 10); P0.inf = 0;
    Q0.x = strtoull(argv[6], 0, 10); Q0.y = strtoull(argv[7], 0, 10); Q0.inf = 0;
    BETA = strtoull(argv[8], 0, 10); BETA2 = mm(BETA, BETA);
    LAM = strtoull(argv[9], 0, 10); LAM2 = mr(LAM, LAM);
    E3 = (PP - 1) / 3;
    int policy = atoi(argv[10]);
    int dpb = atoi(argv[11]);
    u64 seed = strtoull(argv[12], 0, 10);

    int njumps = (policy == 1) ? 6 : ((policy == 2) ? 126 : 128);
    rs = seed * 0xD1B54A32D192ED03ULL + 17;
    for (int i = 0; i < njumps; i++) {
        sa[i] = rnd() % RR;
        sbb[i] = rnd() % RR;
        S[i] = padd(pmul(sa[i], P0), pmul(sbb[i], Q0));
    }
    rs = seed * 0x9E3779B97F4A7C15ULL + (u64)policy * 1000003ULL + 99;

    tab = calloc(1ULL << TB, sizeof(ent));
    const int W = 16;
    u64 mask = (1ULL << dpb) - 1;
    u64 mask_dp3 = (dpb > 1) ? ((1ULL << (dpb - 1)) - 1) : 0;
    u64 maxlen = 20ULL << dpb;

    u64 X[16], Y[16], A[16], B[16], L[16], D[16], PR[16], HX[16][4], HY[16][4];
    int J[16], Z[16], HN[16];
    for (int i = 0; i < W; i++) {
        start_walker(&X[i], &Y[i], &A[i], &B[i]);
        L[i] = 0; HN[i] = 0;
    }

    u64 steps = 0, esc = 0, dps = 0, n_chi2 = 0, n_chi3 = 0, k = 0;
    int done = 0;
    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);

    while (!done) {
        u64 acc = 1;
        for (int i = 0; i < W; i++) {
            int j;
            if (policy == 0 || policy == 3) {
                j = (int)((X[i] * 0x9E3779B97F4A7C15ULL) >> 57); /* 0..127 */
            } else if (policy == 1) {
                int c2 = chi2_idx(X[i]); n_chi2++;
                int c3 = chi3_idx(X[i]); n_chi3++;
                j = (c2 & 1) * 3 + (c3 % 3); /* 0..5 */
            } else {
                int c2 = chi2_idx(X[i]); n_chi2++;
                int c3 = chi3_idx(X[i]); n_chi3++;
                int cc = (c2 & 1) * 3 + (c3 % 3);
                int sub = (int)(((X[i] * 0x9E3779B97F4A7C15ULL) >> 32) % 21);
                j = cc * 21 + sub; /* 0..125 */
            }
            J[i] = j;
            u64 dx = sb(S[j].x, X[i]);
            Z[i] = (dx == 0);
            if (Z[i]) dx = 1;
            D[i] = dx; PR[i] = acc; acc = mm(acc, dx);
        }
        u64 iv = inv(acc);
        for (int i = W - 1; i >= 0 && !done; i--) {
            u64 ii = mm(iv, PR[i]); iv = mm(iv, D[i]);
            if (Z[i]) { start_walker(&X[i], &Y[i], &A[i], &B[i]); L[i] = 0; HN[i] = 0; continue; }
            int j = J[i];
            u64 l = mm(sb(S[j].y, Y[i]), ii);
            u64 x3 = sb(sb(mm(l, l), X[i]), S[j].x);
            u64 y3 = sb(mm(l, sb(X[i], x3)), Y[i]);
            u64 a3 = (A[i] + sa[j]) % RR, b3 = (B[i] + sbb[j]) % RR;
            steps++;
            canon(&x3, &y3, &a3, &b3);

            /* Lag 2, 3, 4 short-cycle escape */
            int hit = 0;
            for (int lg = 2; lg <= 4 && !hit; lg++) {
                if (HN[i] >= lg - 1 &&
                    HX[i][(HN[i] - (lg - 1)) & 3] == x3 &&
                    HY[i][(HN[i] - (lg - 1)) & 3] == y3) hit = 1;
            }
            if (hit) {
                int j2 = (j + 1) % njumps;
                pt C = {X[i], Y[i], 0};
                pt R = padd(C, S[j2]);
                steps++; esc++;
                if (R.inf) { start_walker(&X[i], &Y[i], &A[i], &B[i]); L[i] = 0; HN[i] = 0; continue; }
                x3 = R.x; y3 = R.y;
                a3 = (A[i] + sa[j2]) % RR; b3 = (B[i] + sbb[j2]) % RR;
                canon(&x3, &y3, &a3, &b3);
            }
            HX[i][HN[i] & 3] = X[i]; HY[i][HN[i] & 3] = Y[i]; HN[i]++;
            X[i] = x3; Y[i] = y3; A[i] = a3; B[i] = b3; L[i]++;

            int is_dp;
            if (policy == 3) {
                if ((((X[i] * 0xD6E8FEB86659FD93ULL) >> 20) & mask_dp3) == 0) {
                    int c2 = chi2_idx(X[i]); n_chi2++;
                    is_dp = (c2 == 0);
                } else {
                    is_dp = 0;
                }
            } else {
                is_dp = ((((X[i] * 0xD6E8FEB86659FD93ULL) >> 20) & mask) == 0);
            }

            if (is_dp) {
                dps++;
                u64 h = (X[i] * 0x9E3779B97F4A7C15ULL) >> (64 - TB);
                for (;;) {
                    ent *e = &tab[h];
                    if (!e->used) { e->used = 1; e->x = X[i]; e->y = Y[i]; e->a = A[i]; e->b = B[i]; break; }
                    if (e->x == X[i] && e->y == Y[i]) {
                        if (!(e->a == A[i] && e->b == B[i])) {
                            u64 db = (e->b + RR - B[i]) % RR;
                            if (db) {
                                u64 cand = mr((A[i] + RR - e->a) % RR, pwr(db, RR - 2));
                                if (try_k(cand)) { k = cand; done = 1; }
                            }
                        }
                        break;
                    }
                    h = (h + 1) & ((1ULL << TB) - 1);
                }
                if (done) break;
                L[i] = 0;
                continue;
            }
            if (L[i] > maxlen) {
                start_walker(&X[i], &Y[i], &A[i], &B[i]);
                L[i] = 0; HN[i] = 0;
            }
        }
    }
    clock_gettime(CLOCK_MONOTONIC, &t1);
    double el = (t1.tv_sec - t0.tv_sec) + (t1.tv_nsec - t0.tv_nsec) * 1e-9;
    printf("{\"k\":\"%llu\",\"verified\":%d,\"steps\":%llu,\"escapes\":%llu,\"dps\":%llu,\"n_chi2\":%llu,\"n_chi3\":%llu,\"seconds\":%.6f}\n",
           (unsigned long long)k, try_k(k), (unsigned long long)steps, (unsigned long long)esc,
           (unsigned long long)dps, (unsigned long long)n_chi2, (unsigned long long)n_chi3, el);
    free(tab);
    return 0;
}
