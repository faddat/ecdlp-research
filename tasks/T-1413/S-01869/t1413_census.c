/*
 * T-1413 (T-0104:R29): Exhaustive tabulation of 16-, 18-, 20-, and 22-bit prime-order
 * j=0 curves (p = 7 mod 12), selecting exactly one canonical representative per G_6 orbit
 * (n_rep = min_{k in {0,1,2}} {+-lambda^k n mod r}, exact count (r-1)/6) to eliminate
 * mirror-induced miscalibration. Computes 9 features x 6 targets = 54 exact contingency
 * tables per curve (216 total), planted 5%-bias positive control, PRNG negative control,
 * and certifies 1,000 random table entries per curve by independent double-and-add.
 */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>

typedef unsigned __int128 u128;

typedef struct {
    int bits;
    uint64_t p, b, r, px, py;
} CurveSpec;

static const CurveSpec CURVES[4] = {
    {16, 57367,   5, 57847,   3, 5901},
    {18, 229507,  3, 229423,  1, 229505},
    {20, 917659,  7, 919423,  4, 710187},
    {22, 3670483, 3, 3672619, 1, 3670481},
};

static inline uint64_t sm64(uint64_t *s) {
    uint64_t z = (*s += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static inline uint64_t pow_mod(uint64_t a, uint64_t e, uint64_t m) {
    uint64_t r = 1;
    a %= m;
    while (e) {
        if (e & 1) r = (u128)r * a % m;
        a = (u128)a * a % m;
        e >>= 1;
    }
    return r;
}

static inline uint64_t inv_egcd(uint64_t a, uint64_t p) {
    uint64_t u = a, v = p, x1 = 1, x2 = 0;
    while (u != 1 && v != 1) {
        while ((u & 1) == 0) { u >>= 1; x1 = (x1 & 1) ? ((x1 + p) >> 1) : (x1 >> 1); }
        while ((v & 1) == 0) { v >>= 1; x2 = (x2 & 1) ? ((x2 + p) >> 1) : (x2 >> 1); }
        if (u >= v) { u -= v; x1 = (x1 >= x2) ? (x1 - x2) : (x1 + p - x2); }
        else        { v -= u; x2 = (x2 >= x1) ? (x2 - x1) : (x2 + p - x1); }
    }
    return (u == 1) ? x1 : x2;
}

typedef struct { uint64_t x, y; int inf; } Pt;

static inline Pt ec_add(Pt P, Pt Q, uint64_t p) {
    if (P.inf) return Q;
    if (Q.inf) return P;
    uint64_t lam;
    if (P.x == Q.x) {
        if ((P.y + Q.y) % p == 0) return (Pt){0, 0, 1};
        uint64_t num = (3ULL * P.x % p) * P.x % p;
        uint64_t den = (2ULL * P.y) % p;
        lam = num * inv_egcd(den, p) % p;
    } else {
        uint64_t num = (Q.y >= P.y) ? (Q.y - P.y) : (Q.y + p - P.y);
        uint64_t den = (Q.x >= P.x) ? (Q.x - P.x) : (Q.x + p - P.x);
        lam = num * inv_egcd(den, p) % p;
    }
    uint64_t x3 = (lam * lam % p + 2 * p - P.x - Q.x) % p;
    uint64_t dx = (P.x >= x3) ? (P.x - x3) : (P.x + p - x3);
    uint64_t y3 = (lam * dx % p + p - P.y) % p;
    return (Pt){x3, y3, 0};
}

static Pt ec_mul(uint64_t k, Pt P, uint64_t p) {
    Pt R = {0, 0, 1}, Q = P;
    while (k) {
        if (k & 1) R = ec_add(R, Q, p);
        Q = ec_add(Q, Q, p);
        k >>= 1;
    }
    return R;
}

static uint64_t find_cube_root(uint64_t m) {
    for (uint64_t g = 2; g < m; g++) {
        uint64_t w = pow_mod(g, (m - 1) / 3, m);
        if (w != 1) return w;
    }
    return 0;
}

#define N_FEATS 11  /* 9 real features + planted_5pct + neg_ctrl */
#define N_TARGS 6
static const char *FEAT_NAMES[N_FEATS] = {
    "chi3_x", "chi3_y", "x3_mod3", "x3_lsb", "x_parity", "x_mod3",
    "g6_x_rank", "g6_y_sign", "g6_pos6", "planted_5pct", "neg_ctrl"
};
static const int FEAT_K[N_FEATS] = {3, 3, 3, 2, 2, 3, 3, 2, 6, 2, 2};

static const char *TARG_NAMES[N_TARGS] = {
    "n_mod2", "n_mod3", "n_mod6", "n_mod7", "n_top1", "n_top2"
};
static const int TARG_K[N_TARGS] = {2, 3, 6, 7, 2, 4};

int main(void) {
    printf("{\n  \"feat_names\": [");
    for (int f = 0; f < N_FEATS; f++) printf("%s\"%s\"", f ? "," : "", FEAT_NAMES[f]);
    printf("],\n  \"feat_k\": [");
    for (int f = 0; f < N_FEATS; f++) printf("%s%d", f ? "," : "", FEAT_K[f]);
    printf("],\n  \"targ_names\": [");
    for (int t = 0; t < N_TARGS; t++) printf("%s\"%s\"", t ? "," : "", TARG_NAMES[t]);
    printf("],\n  \"targ_k\": [");
    for (int t = 0; t < N_TARGS; t++) printf("%s%d", t ? "," : "", TARG_K[t]);
    printf("],\n  \"curves\": [\n");

    for (int ci = 0; ci < 4; ci++) {
        CurveSpec c = CURVES[ci];
        uint64_t p = c.p, b = c.b, r = c.r;
        Pt P = {c.px, c.py, 0};

        uint64_t beta = find_cube_root(p);
        uint64_t beta2 = (u128)beta * beta % p;
        uint64_t lam = find_cube_root(r);
        Pt phiP = {(u128)beta * P.x % p, P.y, 0};
        Pt lP = ec_mul(lam, P, p);
        if (lP.x != phiP.x || lP.y != phiP.y) {
            lam = (u128)lam * lam % r;
            lP = ec_mul(lam, P, p);
            assert(lP.x == phiP.x && lP.y == phiP.y);
        }
        uint64_t lam2 = (u128)lam * lam % r;

        /* Exhaustively tabulate all [n]P for n = 1..r-1 */
        uint32_t *tx = (uint32_t *)malloc((size_t)r * sizeof(uint32_t));
        uint32_t *ty = (uint32_t *)malloc((size_t)r * sizeof(uint32_t));
        assert(tx && ty);
        Pt cur = P;
        for (uint64_t n = 1; n < r; n++) {
            tx[n] = (uint32_t)cur.x;
            ty[n] = (uint32_t)cur.y;
            cur = ec_add(cur, P, p);
        }
        assert(cur.inf); /* proves exact order r! */

        /* Certify 1,000 random entries by independent double-and-add & save samples */
        uint64_t cs = 0x14130000ULL + (uint64_t)c.bits;
        uint64_t samp_n[1000], samp_x[1000], samp_y[1000];
        for (int i = 0; i < 1000; i++) {
            uint64_t n = 1 + (sm64(&cs) % (r - 1));
            Pt chk = ec_mul(n, P, p);
            assert(!chk.inf && chk.x == tx[n] && chk.y == ty[n]);
            samp_n[i] = n; samp_x[i] = chk.x; samp_y[i] = chk.y;
        }

        /* Compute exact contingency tables over the (r-1)/6 canonical G_6 orbit representatives:
         * n is canonical iff n == min(n, r-n, lam*n%r, r-(lam*n%r), lam2*n%r, r-(lam2*n%r)). */
        uint64_t counts[N_FEATS][N_TARGS][6][7];
        memset(counts, 0, sizeof(counts));

        uint64_t n_orbits = 0;
        uint64_t exp3 = (p - 1) / 3;
        uint64_t half_p = p / 2;
        uint64_t rng = 0x1413C000ULL + (uint64_t)c.bits;
        /* Precompute median threshold of n_rep (approx (1 - 0.5^(1/6)) * r ~ 0.1091 * r)
         * Use fixed exact algebraic threshold r/8 for n_top1 and 4 bins of r/16 for n_top2 */
        uint64_t thr1 = r / 8;

        for (uint64_t n = 1; n < r; n++) {
            uint64_t a0 = n, b0 = r - n;
            uint64_t a1 = (u128)lam * n % r, b1 = r - a1;
            uint64_t a2 = (u128)lam2 * n % r, b2 = r - a2;
            uint64_t mn = a0;
            if (b0 < mn) mn = b0;
            if (a1 < mn) mn = a1;
            if (b1 < mn) mn = b1;
            if (a2 < mn) mn = a2;
            if (b2 < mn) mn = b2;
            if (n != mn) continue;
            n_orbits++;

            uint64_t x = tx[n], y = ty[n];
            assert(x != 0 && y != 0);

            /* 9 real curve features */
            uint64_t cx_v = pow_mod(x, exp3, p);
            int f_chi3_x = (cx_v == 1) ? 0 : ((cx_v == beta) ? 1 : 2);
            uint64_t cy_v = pow_mod(y, exp3, p);
            int f_chi3_y = (cy_v == 1) ? 0 : ((cy_v == beta) ? 1 : 2);

            uint64_t x3 = (u128)x * x % p * x % p;
            int f_x3_mod3 = (int)(x3 % 3);
            int f_x3_lsb  = (int)(x3 & 1);
            int f_x_par   = (int)(x & 1);
            int f_x_mod3  = (int)(x % 3);

            uint64_t xb1 = (u128)x * beta % p;
            uint64_t xb2 = (u128)x * beta2 % p;
            int f_g6_xrank = (x > xb1) + (x > xb2);
            int f_g6_ysign = (y > half_p) ? 1 : 0;
            int f_g6_pos6  = 2 * f_g6_xrank + f_g6_ysign;

            /* 6 targets from canonical n_rep */
            int t_vals[N_TARGS];
            t_vals[0] = (int)(n % 2);
            t_vals[1] = (int)(n % 3);
            t_vals[2] = (int)(n % 6);
            t_vals[3] = (int)(n % 7);
            t_vals[4] = (n >= thr1) ? 1 : 0;
            int tb = (int)((n * 16ULL) / r);
            if (tb > 3) tb = 3;
            t_vals[5] = tb;

            /* Planted 5% bias positive control: P(feat == n%2) = 0.525 (exact 5% advantage = 2*0.525 - 1 = 0.05) */
            uint64_t rv1 = sm64(&rng) % 1000ULL;
            int f_planted = (rv1 < 525ULL) ? t_vals[0] : (1 - t_vals[0]);
            /* Independent PRNG negative control */
            int f_neg = (int)(sm64(&rng) & 1ULL);

            int f_vals[N_FEATS] = {
                f_chi3_x, f_chi3_y, f_x3_mod3, f_x3_lsb, f_x_par, f_x_mod3,
                f_g6_xrank, f_g6_ysign, f_g6_pos6, f_planted, f_neg
            };
            for (int f = 0; f < N_FEATS; f++) {
                int fv = f_vals[f];
                for (int t = 0; t < N_TARGS; t++) {
                    counts[f][t][fv][t_vals[t]]++;
                }
            }
        }
        assert(n_orbits * 6 == r - 1);

        printf("    {\n");
        printf("      \"bits\": %d, \"p\": %llu, \"b\": %llu, \"r\": %llu, \"P\": [%llu, %llu], \"beta\": %llu, \"lambda\": %llu, \"n_orbits\": %llu,\n",
               c.bits, (unsigned long long)p, (unsigned long long)b, (unsigned long long)r,
               (unsigned long long)P.x, (unsigned long long)P.y, (unsigned long long)beta,
               (unsigned long long)lam, (unsigned long long)n_orbits);
        printf("      \"samples_1000\": [");
        for (int i = 0; i < 1000; i++) {
            printf("%s[%llu,%llu,%llu]", i ? "," : "", (unsigned long long)samp_n[i],
                   (unsigned long long)samp_x[i], (unsigned long long)samp_y[i]);
        }
        printf("],\n      \"tables\": {\n");
        for (int f = 0; f < N_FEATS; f++) {
            printf("        \"%s\": {", FEAT_NAMES[f]);
            for (int t = 0; t < N_TARGS; t++) {
                printf("%s\"%s\": [", t ? "," : "", TARG_NAMES[t]);
                for (int i = 0; i < FEAT_K[f]; i++) {
                    printf("%s[", i ? "," : "");
                    for (int j = 0; j < TARG_K[t]; j++) {
                        printf("%s%llu", j ? "," : "", (unsigned long long)counts[f][t][i][j]);
                    }
                    printf("]");
                }
                printf("]");
            }
            printf("}%s\n", f < N_FEATS - 1 ? "," : "");
        }
        printf("      }\n    }%s\n", ci < 3 ? "," : "");
        free(tx); free(ty);
    }
    printf("  ]\n}\n");
    return 0;
}
