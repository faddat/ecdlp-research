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


/* ---- GR negation-map independent-sample algorithm (kangaroo-lab NegationMap) ---- */
static Aff *WINTAB;
static int WP;
static uint64_t g_gr_tt, g_gr_ww;

static void build_window(uint64_t W) {
    uint64_t lim = W / 2;
    int bits = 0; while ((lim >> bits) && bits < 63) bits++;
    WP = (bits + 11) / 12; if (WP < 1) WP = 1;
    WINTAB = calloc((size_t)WP * 4096, sizeof(Aff));
    for (int p = 0; p < WP; ++p) {
        for (uint64_t dig = 1; dig < 4096; ++dig) {
            uint64_t k = dig << (12 * p);
            Jac J = jac_mul_aff(k % ORDV);
            Aff A; jac_to_aff(J, &A);
            WINTAB[(size_t)p * 4096 + dig] = A;
        }
    }
    fprintf(stderr, "gr window built: WP=%d\n", WP);
}
static int window_point(uint64_t k, Aff *out) {
    Jac R = {0, 0, 0};
    for (int p = 0; p < WP; ++p) {
        uint64_t dig = (k >> (12 * p)) & 0xfffULL;
        if (dig) R = jmadd_aff(R, WINTAB[(size_t)p * 4096 + dig].x,
                               WINTAB[(size_t)p * 4096 + dig].y);
    }
    return jac_to_aff(R, out);
}

static int solve_gr(uint64_t n, uint64_t seed, uint64_t *samples_out,
                    uint64_t *negflag_out) {
    memset(htA, 0, HTCAP * sizeof(HE));
    memset(htB, 0, HTCAP * sizeof(HE));
    uint64_t sc = sub_r(n % ORDV, N1V % ORDV);
    Aff Qc; { Jac J = jac_mul_aff(sc); jac_to_aff(J, &Qc); }
    uint64_t samples = 0;
    uint64_t nsc = sub_r(0, sc);
    for (;;) {
        /* tame sample in [-N1, N1) */
        int64_t d = (int64_t)(splitmix(&seed) % WV) - (int64_t)N1V;
        if (d == 0) continue;
        uint64_t ad = (uint64_t)(d < 0 ? -d : d);
        Aff T;
        if (!window_point(ad, &T)) continue;
        if (d < 0) T.y = (T.y == 0) ? 0 : MODV - T.y;
        uint64_t dm = d >= 0 ? (uint64_t)d : ORDV - (uint64_t)(-d);
        /* negation-map representative: keep y <= p - y in Montgomery form */
        if (T.y > MODV - T.y) { T.y = MODV - T.y; dm = sub_r(0, dm); }
        samples++;
        HE *e = ht_find(htB, T.x, T.y);
        if (e) {
            uint64_t c = sub_r(dm, e->d);
            if (c == sc || c == nsc) { *samples_out = samples; return 1; }
        }
        if (ht_find(htA, T.x, T.y)) g_gr_tt++;
        ht_put(htA, T.x, T.y, dm);

        /* wild sample in [-N1/2, N1/2) */
        uint64_t half = N1V / 2;
        int64_t wd = (int64_t)(splitmix(&seed) % (2 * half + 1)) - (int64_t)half;
        if (wd == 0) continue;
        uint64_t wad = (uint64_t)(wd < 0 ? -wd : wd);
        uint64_t wdm = wd >= 0 ? (uint64_t)wd : ORDV - (uint64_t)(-wd);
        Aff W;
        if (!window_point(wad, &W)) continue;
        if (wd < 0) W.y = (W.y == 0) ? 0 : MODV - W.y;
        /* W <- W + Qc */
        Jac J = {W.x, W.y, ONE_M};
        J = jmadd_aff(J, Qc.x, Qc.y);
        if (!jac_to_aff(J, &W)) continue;
        if (W.y > MODV - W.y) { W.y = MODV - W.y; wdm = sub_r(0, wdm); }
        samples++;
        e = ht_find(htA, W.x, W.y);
        if (e) {
            uint64_t c = sub_r(e->d, wdm);
            if (c == sc || c == nsc) { *samples_out = samples; return 1; }
        }
        if (ht_find(htB, W.x, W.y)) g_gr_ww++;
        ht_put(htB, W.x, W.y, wdm);
    }
}

int main(int argc, char **argv) {
    if (argc < 4) {
        fprintf(stderr, "usage: %s W target seed [outfile]\n", argv[0]);
        return 2;
    }
    MODV = P_MOD; ORDV = P_ORD; INVPV = P_INVP; R2V = P_R2;
    ONE_M = to_mont(1);
    AV = to_mont(P_A); BV = to_mont(P_B);
    PXM = to_mont(P_PX); PYM = to_mont(P_PY);
    INV2R = (ORDV + 1) / 2;
    WV = strtoull(argv[1], NULL, 0);
    N1V = WV / 2;
    SW = sqrt((double)WV);
    int target = atoi(argv[2]);
    uint64_t seed = strtoull(argv[3], NULL, 0);

    HTCAP = 1;
    while (HTCAP < 12.0 * SW) HTCAP <<= 1;
    HTMASK = HTCAP - 1;
    htA = calloc(HTCAP, sizeof(HE));
    htB = calloc(HTCAP, sizeof(HE));
    if (!htA || !htB) { fprintf(stderr, "calloc failed\n"); return 2; }
    build_window(WV);

    uint64_t *ns = malloc(target * sizeof(uint64_t));
    uint64_t *ss = malloc(target * sizeof(uint64_t));
    double t0 = now_sec();
    uint64_t rs = seed * 1234567ULL + 42;
    for (int i = 0; i < target; ++i) {
        uint64_t n = splitmix(&rs) % WV;
        ns[i] = n;
        uint64_t st = 0, ng = 0;
        int r = solve_gr(n, 123456789ULL * (i + 1) + seed, &st, &ng);
        if (r != 1) { fprintf(stderr, "gr solve failed %d\n", i); return 3; }
        ss[i] = st;
        if ((i + 1) % 10 == 0) fprintf(stderr, "gr W=%llu %d/%d elapsed %.1f\n",
                                       (unsigned long long)WV, i + 1, target,
                                       now_sec() - t0);
    }
    double dt = now_sec() - t0;
    double sum = 0, sumsq = 0;
    for (int i = 0; i < target; ++i) { double v = ss[i] / SW; sum += v; sumsq += v * v; }
    double mean = sum / target;
    printf("{\"variant\":\"gr\",\"W\":%llu,\"sqrtW\":%.3f,\"mean_k\":%.4f,"
           "\"std_k\":%.4f,\"seconds\":%.2f,\"solves\":%d,\"tt\":%llu,\"ww\":%llu,"
           "\"trials\":[", (unsigned long long)WV, SW, mean,
           sqrt(sumsq / target - mean * mean), dt, target,
           (unsigned long long)g_gr_tt, (unsigned long long)g_gr_ww);
    for (int i = 0; i < target; ++i)
        printf("%s[%llu,%llu]", i ? "," : "", (unsigned long long)ns[i], (unsigned long long)ss[i]);
    printf("]}\n");
    return 0;
}
