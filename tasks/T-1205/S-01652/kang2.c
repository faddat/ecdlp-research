/* kang2.c -- all-state basic / four-kangaroo benchmark (T-1205).
 * Written from scratch following the textbook pseudorandom-walk definitions:
 *   basic:  GPR10 Pollard lambda, one tame + one wild walk, mean jump sqrt(W)/2
 *   four :  Pollard's four-kangaroo (2 tame, wildP at Q and wildN at -Q,
 *           even jumps, tame start 3W/10 and +1).
 * No code is executed from any submission or third-party repository.
 * Curve: I-005 (r ~ 2^55.8) so W <= 2^36 is far below r.
 */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#include <unistd.h>
#include "i005_params.h"

static uint64_t MODV, AV, BV, ORDV, INVPV, R2V, ONE_M;
static uint64_t PXM, PYM, INV2R;
static uint64_t WV, N1V;
static double SW;
static double MSCALE = 1.0;

static inline uint64_t addm(uint64_t a, uint64_t b) {
    uint64_t s = a + b;
    if (s < a || s >= MODV) s -= MODV;
    return s;
}
static inline uint64_t subm(uint64_t a, uint64_t b) {
    return (a >= b) ? (a - b) : (a + (MODV - b));
}
static inline uint64_t dblm(uint64_t a) { return addm(a, a); }
static inline uint64_t mont_mul(uint64_t a, uint64_t b) {
    unsigned __int128 t = (unsigned __int128)a * b;
    uint64_t m = (uint64_t)t * INVPV;
    unsigned __int128 mn = (unsigned __int128)m * MODV;
    uint64_t lo = (uint64_t)t + (uint64_t)mn;
    uint64_t carry = (lo < (uint64_t)t) ? 1 : 0;
    unsigned __int128 hi = (unsigned __int128)(t >> 64) + (mn >> 64) + carry;
    if (hi >= MODV) hi -= MODV;
    return (uint64_t)hi;
}
static inline uint64_t to_mont(uint64_t x) { return mont_mul(x, R2V); }
static inline uint64_t from_mont(uint64_t x) { return mont_mul(x, 1); }
static uint64_t mpow(uint64_t base, uint64_t e) {
    uint64_t res = ONE_M;
    while (e) {
        if (e & 1) res = mont_mul(res, base);
        base = mont_mul(base, base);
        e >>= 1;
    }
    return res;
}

typedef struct { uint64_t X, Y, Z; } Jac;
typedef struct { uint64_t x, y; } Aff;

static Jac jdouble(Jac P) {
    if (P.Z == 0) return (Jac){0, 0, 0};
    uint64_t X = P.X, Y = P.Y, Z = P.Z;
    uint64_t XX = mont_mul(X, X), YY = mont_mul(Y, Y);
    uint64_t YYYY = mont_mul(YY, YY), ZZ = mont_mul(Z, Z);
    uint64_t t = addm(X, YY); t = mont_mul(t, t);
    t = subm(subm(t, XX), YYYY);
    uint64_t S = addm(t, t);
    uint64_t ZZ2 = mont_mul(ZZ, ZZ);
    uint64_t M = addm(addm(addm(XX, XX), XX), mont_mul(AV, ZZ2));
    uint64_t TT = subm(mont_mul(M, M), addm(S, S));
    uint64_t X3 = TT;
    uint64_t Y3 = subm(mont_mul(M, subm(S, TT)), dblm(dblm(dblm(YYYY))));
    uint64_t u = addm(Y, Z); u = mont_mul(u, u);
    uint64_t Z3 = subm(subm(u, YY), ZZ);
    return (Jac){X3, Y3, Z3};
}
static Jac jmadd_aff(Jac P, uint64_t x2, uint64_t y2) {
    if (P.Z == 0) return (Jac){x2, y2, ONE_M};
    uint64_t X = P.X, Y = P.Y, Z = P.Z;
    uint64_t Z1Z1 = mont_mul(Z, Z);
    uint64_t U2 = mont_mul(x2, Z1Z1);
    uint64_t S2 = mont_mul(mont_mul(y2, Z), Z1Z1);
    uint64_t H = subm(U2, X);
    if (H == 0) {
        if (S2 == Y) return jdouble(P);
        return (Jac){0, 0, 0};
    }
    uint64_t HH = mont_mul(H, H);
    uint64_t I = dblm(dblm(HH));
    uint64_t Jc = mont_mul(H, I);
    uint64_t rr = dblm(subm(S2, Y));
    uint64_t V = mont_mul(X, I);
    uint64_t X3 = subm(subm(mont_mul(rr, rr), Jc), dblm(V));
    uint64_t Y3 = subm(mont_mul(rr, subm(V, X3)), dblm(mont_mul(Y, Jc)));
    uint64_t u = addm(Z, H); u = mont_mul(u, u);
    uint64_t Z3 = subm(subm(u, Z1Z1), HH);
    return (Jac){X3, Y3, Z3};
}
static int jac_to_aff(Jac P, Aff *out) {
    if (P.Z == 0) return 0;
    uint64_t zi = mpow(P.Z, MODV - 2);
    uint64_t zi2 = mont_mul(zi, zi);
    out->x = mont_mul(P.X, zi2);
    out->y = mont_mul(P.Y, mont_mul(zi2, zi));
    return 1;
}
static Jac jac_mul_aff(uint64_t k) {
    Jac R = {0, 0, 0};
    if (k == 0) return R;
    int high = 63 - __builtin_clzll(k);
    for (int i = high; i >= 0; --i) {
        R = jdouble(R);
        if ((k >> i) & 1ULL) R = jmadd_aff(R, PXM, PYM);
    }
    return R;
}
static inline uint64_t mulmod_r(uint64_t a, uint64_t b) {
    return (uint64_t)(((unsigned __int128)a * b) % ORDV);
}
static inline uint64_t add_r(uint64_t a, uint64_t b) {
    uint64_t s = a + b;
    if (s >= ORDV) s -= ORDV;
    return s;
}
static inline uint64_t sub_r(uint64_t a, uint64_t b) {
    return (a >= b) ? (a - b) : (a + ORDV - b);
}
static uint64_t splitmix(uint64_t *s) {
    uint64_t z = (*s += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}
static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

/* affine P + affine Q (both Montgomery); returns 0 if result is infinity */
static int aff_add(uint64_t *x, uint64_t *y, uint64_t ax, uint64_t ay) {
    uint64_t xx = *x, yy = *y;
    uint64_t dx = subm(xx, ax);
    uint64_t lam;
    if (dx == 0) {
        if (yy != ay) return 0;               /* P = -Q, infinity */
        uint64_t num = addm(addm(addm(mont_mul(xx, xx), mont_mul(xx, xx)),
                                 mont_mul(xx, xx)), AV);
        uint64_t den = dblm(yy);
        if (den == 0) return 0;
        lam = mont_mul(num, mpow(den, MODV - 2));
    } else {
        lam = mont_mul(subm(yy, ay), mpow(dx, MODV - 2));
    }
    uint64_t x3 = subm(subm(mont_mul(lam, lam), xx), ax);
    uint64_t y3 = subm(mont_mul(lam, subm(xx, x3)), yy);
    *x = x3; *y = y3;
    return 1;
}

static inline uint64_t mix64(uint64_t z) {
    z += 0x9e3779b97f4a7c15ULL;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

typedef struct { uint64_t x, y, d; } HE;  /* x=y=0 marks empty (not a curve point) */
static HE *htA, *htB, *htC;
static uint64_t HTCAP, HTMASK;

static inline HE *ht_find(HE *h, uint64_t x, uint64_t y) {
    uint64_t i = mix64(x ^ (y * 0x9e3779b97f4a7c15ULL)) & HTMASK;
    for (;;) {
        HE *e = &h[i];
        if (e->x == 0 && e->y == 0) return NULL;
        if (e->x == x && e->y == y) return e;
        i = (i + 1) & HTMASK;
    }
}
static inline void ht_put(HE *h, uint64_t x, uint64_t y, uint64_t d) {
    uint64_t i = mix64(x ^ (y * 0x9e3779b97f4a7c15ULL)) & HTMASK;
    for (;;) {
        HE *e = &h[i];
        if (e->x == 0 && e->y == 0) { e->x = x; e->y = y; e->d = d; return; }
        if (e->x == x && e->y == y) { e->d = d; return; }
        i = (i + 1) & HTMASK;
    }
}

/* jump tables: point for jump j*2 or j */
static Aff *K2J;
static uint64_t K2M2;

static Aff *K4J;
static uint64_t K4M2;

static void build_k2_table(uint64_t W) {
    K2M2 = (uint64_t)llround(sqrt((double)W) * MSCALE);
    if (K2M2 < 1) K2M2 = 1;
    K2J = calloc(K2M2, sizeof(Aff));
    for (uint64_t j = 1; j < K2M2; ++j) {
        Jac J = jac_mul_aff(j % ORDV);
        Aff A; jac_to_aff(J, &A);
        K2J[j] = A;
    }
    fprintf(stderr, "k2 table built: %llu pts\n", (unsigned long long)K2M2);
}
static void build_k4_table(uint64_t W) {
    double m = 0.375 * sqrt((double)W) / sqrt(2.0);
    K4M2 = (uint64_t)llround(2.0 * m * MSCALE);
    if (K4M2 < 1) K4M2 = 1;
    K4J = calloc(K4M2, sizeof(Aff));
    for (uint64_t j = 1; j < K4M2; ++j) {
        Jac J = jac_mul_aff((2 * j) % ORDV);
        Aff A; jac_to_aff(J, &A);
        K4J[j] = A;
    }
    fprintf(stderr, "k4 table built: %llu pts\n", (unsigned long long)K4M2);
}

static uint64_t g_k2_tt, g_k2_ww, g_k4_tt, g_k4_ww;

static int solve_k2(uint64_t n, uint64_t seed, uint64_t *steps_out) {
    memset(htA, 0, HTCAP * sizeof(HE));
    memset(htB, 0, HTCAP * sizeof(HE));
    uint64_t sc = sub_r(n % ORDV, N1V % ORDV);
    Aff Qc; { Jac J = jac_mul_aff(sc); jac_to_aff(J, &Qc); }
    uint64_t tx = PXM, ty = PYM, tdist = 1;
    uint64_t wx = Qc.x, wy = Qc.y, wdist = 0;
    uint64_t steps = 0;
    for (;;) {
        uint64_t j = splitmix(&seed) % K2M2;
        if (j == 0) j = 1;
        if (!aff_add(&tx, &ty, K2J[j].x, K2J[j].y)) { return -1; }
        tdist += j; steps++;
        HE *e = ht_find(htB, tx, ty);
        if (e) {
            uint64_t c = sub_r(tdist % ORDV, e->d);
            if (c == sc) { *steps_out = steps; return 1; }
        }
        if (ht_find(htA, tx, ty)) g_k2_tt++;
        ht_put(htA, tx, ty, tdist % ORDV);

        j = splitmix(&seed) % K2M2;
        if (j == 0) j = 1;
        if (!aff_add(&wx, &wy, K2J[j].x, K2J[j].y)) return -1;
        wdist += j; steps++;
        e = ht_find(htA, wx, wy);
        if (e) {
            uint64_t c = sub_r(e->d, wdist % ORDV);
            if (c == sc) { *steps_out = steps; return 1; }
        }
        if (ht_find(htB, wx, wy)) g_k2_ww++;
        ht_put(htB, wx, wy, wdist % ORDV);
    }
}

static uint64_t k4_check(uint64_t c, uint64_t sc) {
    return c == sc;
}

static int solve_k4(uint64_t n, uint64_t seed, uint64_t *steps_out) {
    memset(htA, 0, HTCAP * sizeof(HE));
    memset(htB, 0, HTCAP * sizeof(HE));
    memset(htC, 0, HTCAP * sizeof(HE));
    uint64_t sc = sub_r(n % ORDV, N1V % ORDV);
    Aff Qc; { Jac J = jac_mul_aff(sc); jac_to_aff(J, &Qc); }
    uint64_t t1d = (3 * WV) / 10, t2d = t1d + 1;
    uint64_t w1d = 0, w2d = 0;
    Aff T1, T2; { Jac J = jac_mul_aff(t1d % ORDV); jac_to_aff(J, &T1);
                  J = jac_mul_aff(t2d % ORDV); jac_to_aff(J, &T2); }
    uint64_t t1x = T1.x, t1y = T1.y, t2x = T2.x, t2y = T2.y;
    uint64_t w1x = Qc.x, w1y = Qc.y;
    uint64_t w2x = Qc.x, w2y = (Qc.y == 0) ? 0 : MODV - Qc.y;
    uint64_t steps = 0;
    for (;;) {
        uint64_t j = (splitmix(&seed) % K4M2); if (j == 0) j = 1; j *= 2;
        if (!aff_add(&t1x, &t1y, K4J[j / 2].x, K4J[j / 2].y)) return -1;
        t1d += j; steps++;
        HE *e = ht_find(htB, t1x, t1y);
        if (e && k4_check(sub_r(t1d % ORDV, e->d), sc)) { *steps_out = steps; return 1; }
        e = ht_find(htC, t1x, t1y);
        if (e && k4_check(sub_r(e->d, t1d % ORDV), sc)) { *steps_out = steps; return 1; }
        if (ht_find(htA, t1x, t1y)) g_k4_tt++;
        ht_put(htA, t1x, t1y, t1d % ORDV);

        j = (splitmix(&seed) % K4M2); if (j == 0) j = 1; j *= 2;
        if (!aff_add(&t2x, &t2y, K4J[j / 2].x, K4J[j / 2].y)) return -1;
        t2d += j; steps++;
        e = ht_find(htB, t2x, t2y);
        if (e && k4_check(sub_r(t2d % ORDV, e->d), sc)) { *steps_out = steps; return 1; }
        e = ht_find(htC, t2x, t2y);
        if (e && k4_check(sub_r(e->d, t2d % ORDV), sc)) { *steps_out = steps; return 1; }
        if (ht_find(htA, t2x, t2y)) g_k4_tt++;
        ht_put(htA, t2x, t2y, t2d % ORDV);

        j = (splitmix(&seed) % K4M2); if (j == 0) j = 1; j *= 2;
        if (!aff_add(&w1x, &w1y, K4J[j / 2].x, K4J[j / 2].y)) return -1;
        w1d += j; steps++;
        e = ht_find(htA, w1x, w1y);
        if (e && k4_check(sub_r(e->d, w1d % ORDV), sc)) { *steps_out = steps; return 1; }
        e = ht_find(htC, w1x, w1y);
        if (e && k4_check(mulmod_r(sub_r(e->d, w1d % ORDV), INV2R), sc)) { *steps_out = steps; return 1; }
        if (ht_find(htB, w1x, w1y)) g_k4_ww++;
        ht_put(htB, w1x, w1y, w1d % ORDV);

        j = (splitmix(&seed) % K4M2); if (j == 0) j = 1; j *= 2;
        if (!aff_add(&w2x, &w2y, K4J[j / 2].x, K4J[j / 2].y)) return -1;
        w2d += j; steps++;
        e = ht_find(htA, w2x, w2y);
        if (e && k4_check(sub_r(w2d % ORDV, e->d), sc)) { *steps_out = steps; return 1; }
        e = ht_find(htB, w2x, w2y);
        if (e && k4_check(mulmod_r(sub_r(w2d % ORDV, e->d), INV2R), sc)) { *steps_out = steps; return 1; }
        if (ht_find(htC, w2x, w2y)) g_k4_ww++;
        ht_put(htC, w2x, w2y, w2d % ORDV);
    }
}

int main(int argc, char **argv) {
    if (argc < 5) {
        fprintf(stderr, "usage: %s k2|k4 W target seed [outfile]\n", argv[0]);
        return 2;
    }
    MODV = P_MOD; ORDV = P_ORD; INVPV = P_INVP; R2V = P_R2;
    ONE_M = to_mont(1);
    AV = to_mont(P_A); BV = to_mont(P_B);
    PXM = to_mont(P_PX); PYM = to_mont(P_PY);
    INV2R = (ORDV + 1) / 2;
    WV = strtoull(argv[2], NULL, 0);
    N1V = WV / 2;
    SW = sqrt((double)WV);
    int target = atoi(argv[3]);
    uint64_t seed = strtoull(argv[4], NULL, 0);
    if (argc > 5) MSCALE = atof(argv[5]);
    int isk2 = strcmp(argv[1], "k2") == 0;

    HTCAP = 1;
    while (HTCAP < 12.0 * SW) HTCAP <<= 1;
    HTMASK = HTCAP - 1;
    htA = calloc(HTCAP, sizeof(HE));
    htB = calloc(HTCAP, sizeof(HE));
    htC = calloc(HTCAP, sizeof(HE));
    if (!htA || !htB || !htC) { fprintf(stderr, "calloc failed\n"); return 2; }
    if (isk2) build_k2_table(WV); else build_k4_table(WV);

    uint64_t *ns = malloc(target * sizeof(uint64_t));
    uint64_t *ss = malloc(target * sizeof(uint64_t));
    int ok = 0;
    double t0 = now_sec();
    uint64_t rs = seed * 1234567ULL + 42;
    for (int i = 0; i < target; ++i) {
        uint64_t n = splitmix(&rs) % WV;
        ns[i] = n;
        uint64_t st = 0;
        uint64_t ts = 123456789ULL * (i + 1) + seed;
        int r = isk2 ? solve_k2(n, ts, &st) : solve_k4(n, ts, &st);
        if (r != 1) { fprintf(stderr, "solve failed at %d r=%d\n", i, r); return 3; }
        ss[i] = st;
        if ((i + 1) % 10 == 0) fprintf(stderr, "%s W=%llu %d/%d elapsed %.1f\n",
                                       isk2 ? "k2" : "k4", (unsigned long long)WV,
                                       i + 1, target, now_sec() - t0);
    }
    double dt = now_sec() - t0;
    double sum = 0, sumsq = 0;
    for (int i = 0; i < target; ++i) { double v = ss[i] / SW; sum += v; sumsq += v * v; }
    double mean = sum / target;
    printf("{\"variant\":\"%s\",\"W\":%llu,\"sqrtW\":%.3f,\"mean_k\":%.4f,"
           "\"std_k\":%.4f,\"seconds\":%.2f,\"solves\":%d,\"tt\":%llu,\"ww\":%llu,"
           "\"trials\":[",
           isk2 ? "k2" : "k4", (unsigned long long)WV, SW, mean,
           sqrt(sumsq / target - mean * mean), dt, target,
           (unsigned long long)(isk2 ? g_k2_tt : g_k4_tt),
           (unsigned long long)(isk2 ? g_k2_ww : g_k4_ww));
    for (int i = 0; i < target; ++i)
        printf("%s[%llu,%llu]", i ? "," : "", (unsigned long long)ns[i], (unsigned long long)ss[i]);
    printf("]}\n");
    return 0;
}
