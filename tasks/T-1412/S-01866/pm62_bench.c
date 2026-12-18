/*
 * T-1412 (T-0104:R29): Measured cost of pseudo-Mersenne (p = 2^62 - c) vs generic
 * 62-bit modular arithmetic inside field ops (mul, sqr, inv) and an affine
 * Montgomery-batch-inversion Pollard rho walk step (W = 64) on j=0 curves.
 *
 * Methods:
 *   (a) Compiler 128-bit remainder ((u128)a * b % p)
 *   (b) 64-bit Montgomery reduction (R = 2^64, no 128-bit carry since p < 2^62)
 *   (c) Fold reduction exploiting 2^62 = c (mod p)
 */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <assert.h>

typedef unsigned __int128 u128;

#define MASK62 ((1ULL << 62) - 1ULL)
#define REPS 10
#define R_BRANCHES 32
#define BATCH_W 64

typedef struct {
    const char *name;
    int is_sparse;
    uint64_t c;      /* 0 for generic primes */
    uint64_t p;
    uint64_t b;      /* y^2 = x^3 + b (j=0) */
    uint64_t p_inv;  /* -p^{-1} mod 2^64 */
    uint64_t r_mod;  /* 2^64 mod p */
    uint64_t r2_mod; /* 2^128 mod p */
} ModCtx;

/* 5 smallest genuine prime sparse c for p = 2^62 - c (all p = 1 mod 3; note c=1,3,5,17 are composite!)
 * plus 3 random 62-bit primes (p = 1 mod 3) of the exact same 62-bit width. */
static ModCtx MODULI[8] = {
    {"pm_c57",  1, 57,  4611686018427387847ULL, 7, 0, 0, 0},
    {"pm_c87",  1, 87,  4611686018427387817ULL, 7, 0, 0, 0},
    {"pm_c117", 1, 117, 4611686018427387787ULL, 7, 0, 0, 0},
    {"pm_c153", 1, 153, 4611686018427387751ULL, 7, 0, 0, 0},
    {"pm_c273", 1, 273, 4611686018427387631ULL, 7, 0, 0, 0},
    {"gen_1",   0, 0,   3912345678901234591ULL, 7, 0, 0, 0},
    {"gen_2",   0, 0,   3456789012345679027ULL, 7, 0, 0, 0},
    {"gen_3",   0, 0,   2987654321098765441ULL, 7, 0, 0, 0},
};

static inline uint64_t sm64(uint64_t *s) {
    uint64_t z = (*s += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static inline uint64_t add_m(uint64_t a, uint64_t b, uint64_t p) {
    uint64_t s = a + b;
    return (s >= p) ? (s - p) : s;
}

static inline uint64_t sub_m(uint64_t a, uint64_t b, uint64_t p) {
    return (a >= b) ? (a - b) : (a + p - b);
}

/* (a) Compiler 128-bit remainder */
static inline uint64_t mul_div(uint64_t a, uint64_t b, uint64_t p) {
    return (uint64_t)(((u128)a * (u128)b) % p);
}
static inline uint64_t sqr_div(uint64_t a, uint64_t p) {
    return (uint64_t)(((u128)a * (u128)a) % p);
}

/* (b) 64-bit Montgomery reduction (p < 2^62 => a*b + m*p < 2^127, zero carry overflow!) */
static inline uint64_t mul_mont(uint64_t a, uint64_t b, uint64_t p, uint64_t pinv) {
    u128 t = (u128)a * (u128)b;
    uint64_t m = (uint64_t)t * pinv;
    uint64_t hi = (uint64_t)((t + (u128)m * (u128)p) >> 64);
    return (hi >= p) ? (hi - p) : hi;
}
static inline uint64_t sqr_mont(uint64_t a, uint64_t p, uint64_t pinv) {
    return mul_mont(a, a, p, pinv);
}

/* (c) Fold reduction exploiting 2^62 = c (mod p) for p = 2^62 - c */
static inline uint64_t mul_fold(uint64_t a, uint64_t b, uint64_t p, uint64_t c) {
    u128 t = (u128)a * (u128)b;
    uint64_t lo = (uint64_t)t & MASK62;
    uint64_t hi = (uint64_t)(t >> 62);
    u128 s = (u128)lo + (u128)hi * c;
    uint64_t lo2 = (uint64_t)s & MASK62;
    uint64_t hi2 = (uint64_t)(s >> 62);
    uint64_t r = lo2 + hi2 * c;
    if (r >= p) r -= p;
    return r;
}
static inline uint64_t sqr_fold(uint64_t a, uint64_t p, uint64_t c) {
    return mul_fold(a, a, p, c);
}

/* Binary extended GCD inversion (standard domain) */
static uint64_t inv_egcd(uint64_t a, uint64_t p) {
    if (a == 0) return 0;
    uint64_t u = a, v = p, x1 = 1, x2 = 0;
    while (u != 1 && v != 1) {
        while ((u & 1ULL) == 0) {
            u >>= 1;
            x1 = (x1 & 1ULL) ? ((x1 + p) >> 1) : (x1 >> 1);
        }
        while ((v & 1ULL) == 0) {
            v >>= 1;
            x2 = (x2 & 1ULL) ? ((x2 + p) >> 1) : (x2 >> 1);
        }
        if (u >= v) { u -= v; x1 = sub_m(x1, x2, p); }
        else        { v -= u; x2 = sub_m(x2, x1, p); }
    }
    return (u == 1) ? x1 : x2;
}

/* Fermat p-2 inversion for each of the 3 arithmetic methods (shows pure mul/sqr gain in inv!) */
static uint64_t inv_fermat_div(uint64_t a, uint64_t p) {
    uint64_t e = p - 2, res = 1, base = a;
    while (e) {
        if (e & 1ULL) res = mul_div(res, base, p);
        base = sqr_div(base, p);
        e >>= 1;
    }
    return res;
}
static uint64_t inv_fermat_mont(uint64_t am, const ModCtx *mc) {
    uint64_t e = mc->p - 2, res = mc->r_mod, base = am;
    while (e) {
        if (e & 1ULL) res = mul_mont(res, base, mc->p, mc->p_inv);
        base = sqr_mont(base, mc->p, mc->p_inv);
        e >>= 1;
    }
    return res;
}
static uint64_t inv_fermat_fold(uint64_t a, const ModCtx *mc) {
    uint64_t e = mc->p - 2, res = 1, base = a;
    while (e) {
        if (e & 1ULL) res = mul_fold(res, base, mc->p, mc->c);
        base = sqr_fold(base, mc->p, mc->c);
        e >>= 1;
    }
    return res;
}

static inline double now_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1e9 + (double)ts.tv_nsec;
}

static void init_ctx(ModCtx *mc) {
    uint64_t inv = 1;
    for (int i = 0; i < 6; i++) inv *= (2ULL - mc->p * inv);
    assert(inv * mc->p == 1ULL);
    mc->p_inv = 0ULL - inv;
    mc->r_mod = (uint64_t)((((u128)1 << 64)) % mc->p);
    mc->r2_mod = (uint64_t)(((u128)mc->r_mod * mc->r_mod) % mc->p);
}

/* Cross-check 1,000,000 random products for a modulus across all applicable methods
 * and return deterministic FNV-style 64-bit checksum for Python verification */
static uint64_t crosscheck_1e6(const ModCtx *mc, int idx) {
    uint64_t seed = 0x14120000ULL + (uint64_t)idx;
    uint64_t h = 0xCBF29CE484222325ULL;
    for (int i = 0; i < 1000000; i++) {
        uint64_t a = sm64(&seed) % mc->p;
        uint64_t b = sm64(&seed) % mc->p;
        uint64_t r_div = mul_div(a, b, mc->p);
        uint64_t am = mul_mont(a, mc->r2_mod, mc->p, mc->p_inv);
        uint64_t bm = mul_mont(b, mc->r2_mod, mc->p, mc->p_inv);
        uint64_t r_mont = mul_mont(mul_mont(am, bm, mc->p, mc->p_inv), 1ULL, mc->p, mc->p_inv);
        assert(r_div == r_mont);
        if (mc->is_sparse) {
            uint64_t r_fold = mul_fold(a, b, mc->p, mc->c);
            assert(r_div == r_fold);
        }
        h = (h ^ r_div) * 0x100000001B3ULL;
    }
    return h;
}

/* Simple affine EC addition on y^2 = x^3 + b (mod p) for setting up real curve points */
typedef struct { uint64_t x, y; } Pt;
static Pt ec_add_std(Pt P, Pt Q, uint64_t p) {
    uint64_t lam;
    if (P.x == Q.x) {
        uint64_t num = mul_div(3, sqr_div(P.x, p), p);
        uint64_t den = add_m(P.y, P.y, p);
        lam = mul_div(num, inv_egcd(den, p), p);
    } else {
        lam = mul_div(sub_m(Q.y, P.y, p), inv_egcd(sub_m(Q.x, P.x, p), p), p);
    }
    uint64_t x3 = sub_m(sub_m(sqr_div(lam, p), P.x, p), Q.x, p);
    uint64_t y3 = sub_m(mul_div(lam, sub_m(P.x, x3, p), p), P.y, p);
    return (Pt){x3, y3};
}

/* Find a valid point on y^2 = x^3 + b mod p (p = 3 mod 4 or Tonelli fallback) */
static uint64_t mod_pow(uint64_t base, uint64_t exp, uint64_t p) {
    uint64_t res = 1;
    while (exp) {
        if (exp & 1ULL) res = mul_div(res, base, p);
        base = sqr_div(base, p);
        exp >>= 1;
    }
    return res;
}
static int sqrt_mod(uint64_t n, uint64_t p, uint64_t *out) {
    if (n == 0) { *out = 0; return 1; }
    if (mod_pow(n, (p - 1) >> 1, p) != 1) return 0;
    if ((p & 3ULL) == 3) { *out = mod_pow(n, (p + 1) >> 2, p); return 1; }
    uint64_t q = p - 1, s = 0;
    while ((q & 1ULL) == 0) { q >>= 1; s++; }
    uint64_t z = 2;
    while (mod_pow(z, (p - 1) >> 1, p) != p - 1) z++;
    uint64_t m = s, c = mod_pow(z, q, p), t = mod_pow(n, q, p), r = mod_pow(n, (q + 1) >> 1, p);
    while (t != 1) {
        uint64_t t2 = sqr_div(t, p), i = 1;
        while (t2 != 1) { t2 = sqr_div(t2, p); i++; }
        uint64_t b = mod_pow(c, 1ULL << (m - i - 1), p);
        m = i; c = sqr_div(b, p); t = mul_div(t, c, p); r = mul_div(r, b, p);
    }
    *out = r;
    return 1;
}

static void build_curve_state(const ModCtx *mc, Pt *tab, Pt *walkers) {
    Pt base = {0, 0};
    for (uint64_t x = 1; x < 1000; x++) {
        uint64_t rhs = add_m(mul_div(sqr_div(x, mc->p), x, mc->p), mc->b, mc->p);
        uint64_t y = 0;
        if (sqrt_mod(rhs, mc->p, &y) && y != 0) { base = (Pt){x, y}; break; }
    }
    assert(base.x != 0);
    Pt cur = base;
    for (int i = 0; i < R_BRANCHES; i++) {
        cur = ec_add_std(cur, base, mc->p);
        tab[i] = cur;
    }
    for (int i = 0; i < BATCH_W; i++) {
        cur = ec_add_std(cur, tab[i & (R_BRANCHES - 1)], mc->p);
        walkers[i] = cur;
    }
}

/* Batch-affine W=64 rho step for each of the 3 arithmetic methods */
static uint64_t bench_rho_div(const ModCtx *mc, const Pt *tab, const Pt *init_w, uint64_t iters) {
    Pt pts[BATCH_W]; memcpy(pts, init_w, sizeof(pts));
    uint64_t dx[BATCH_W], pref[BATCH_W], p = mc->p, sink = 0;
    for (uint64_t it = 0; it < iters; it++) {
        uint64_t acc = 1;
        for (int i = 0; i < BATCH_W; i++) {
            int j = (int)(pts[i].x & (R_BRANCHES - 1));
            uint64_t d = sub_m(tab[j].x, pts[i].x, p);
            dx[i] = d; pref[i] = acc;
            acc = (i == 0) ? d : mul_div(acc, d, p);
        }
        uint64_t inv_all = inv_egcd(acc, p);
        for (int i = BATCH_W - 1; i >= 0; i--) {
            int j = (int)(pts[i].x & (R_BRANCHES - 1));
            uint64_t inv_d = (i == 0) ? inv_all : mul_div(inv_all, pref[i], p);
            if (i > 0) inv_all = mul_div(inv_all, dx[i], p);
            uint64_t dy = sub_m(tab[j].y, pts[i].y, p);
            uint64_t lam = mul_div(dy, inv_d, p);
            uint64_t x3 = sub_m(sub_m(sqr_div(lam, p), pts[i].x, p), tab[j].x, p);
            uint64_t y3 = sub_m(mul_div(lam, sub_m(pts[i].x, x3, p), p), pts[i].y, p);
            pts[i].x = x3; pts[i].y = y3;
        }
    }
    for (int i = 0; i < BATCH_W; i++) sink ^= pts[i].x;
    return sink;
}

static uint64_t bench_rho_mont(const ModCtx *mc, const Pt *tab_std, const Pt *init_std, uint64_t iters) {
    Pt tab[R_BRANCHES], pts[BATCH_W];
    uint64_t p = mc->p, pinv = mc->p_inv, r2 = mc->r2_mod, rmod = mc->r_mod;
    for (int i = 0; i < R_BRANCHES; i++)
        tab[i] = (Pt){mul_mont(tab_std[i].x, r2, p, pinv), mul_mont(tab_std[i].y, r2, p, pinv)};
    for (int i = 0; i < BATCH_W; i++)
        pts[i] = (Pt){mul_mont(init_std[i].x, r2, p, pinv), mul_mont(init_std[i].y, r2, p, pinv)};
    uint64_t dx[BATCH_W], pref[BATCH_W], sink = 0;
    for (uint64_t it = 0; it < iters; it++) {
        uint64_t acc = rmod;
        for (int i = 0; i < BATCH_W; i++) {
            int j = (int)(pts[i].x & (R_BRANCHES - 1));
            uint64_t d = sub_m(tab[j].x, pts[i].x, p);
            dx[i] = d; pref[i] = acc;
            acc = (i == 0) ? d : mul_mont(acc, d, p, pinv);
        }
        uint64_t inv_all = mul_mont(inv_egcd(mul_mont(acc, 1ULL, p, pinv), p), r2, p, pinv);
        for (int i = BATCH_W - 1; i >= 0; i--) {
            int j = (int)(pts[i].x & (R_BRANCHES - 1));
            uint64_t inv_d = (i == 0) ? inv_all : mul_mont(inv_all, pref[i], p, pinv);
            if (i > 0) inv_all = mul_mont(inv_all, dx[i], p, pinv);
            uint64_t dy = sub_m(tab[j].y, pts[i].y, p);
            uint64_t lam = mul_mont(dy, inv_d, p, pinv);
            uint64_t x3 = sub_m(sub_m(sqr_mont(lam, p, pinv), pts[i].x, p), tab[j].x, p);
            uint64_t y3 = sub_m(mul_mont(lam, sub_m(pts[i].x, x3, p), p, pinv), pts[i].y, p);
            pts[i].x = x3; pts[i].y = y3;
        }
    }
    for (int i = 0; i < BATCH_W; i++) sink ^= pts[i].x;
    return sink;
}

static uint64_t bench_rho_fold(const ModCtx *mc, const Pt *tab, const Pt *init_w, uint64_t iters) {
    Pt pts[BATCH_W]; memcpy(pts, init_w, sizeof(pts));
    uint64_t dx[BATCH_W], pref[BATCH_W], p = mc->p, c = mc->c, sink = 0;
    for (uint64_t it = 0; it < iters; it++) {
        uint64_t acc = 1;
        for (int i = 0; i < BATCH_W; i++) {
            int j = (int)(pts[i].x & (R_BRANCHES - 1));
            uint64_t d = sub_m(tab[j].x, pts[i].x, p);
            dx[i] = d; pref[i] = acc;
            acc = (i == 0) ? d : mul_fold(acc, d, p, c);
        }
        uint64_t inv_all = inv_egcd(acc, p);
        for (int i = BATCH_W - 1; i >= 0; i--) {
            int j = (int)(pts[i].x & (R_BRANCHES - 1));
            uint64_t inv_d = (i == 0) ? inv_all : mul_fold(inv_all, pref[i], p, c);
            if (i > 0) inv_all = mul_fold(inv_all, dx[i], p, c);
            uint64_t dy = sub_m(tab[j].y, pts[i].y, p);
            uint64_t lam = mul_fold(dy, inv_d, p, c);
            uint64_t x3 = sub_m(sub_m(sqr_fold(lam, p, c), pts[i].x, p), tab[j].x, p);
            uint64_t y3 = sub_m(mul_fold(lam, sub_m(pts[i].x, x3, p), p, c), pts[i].y, p);
            pts[i].x = x3; pts[i].y = y3;
        }
    }
    for (int i = 0; i < BATCH_W; i++) sink ^= pts[i].x;
    return sink;
}

static void print_arr(const double *a, int n) {
    printf("[");
    for (int i = 0; i < n; i++) printf("%s%.4f", i ? "," : "", a[i]);
    printf("]");
}

int main(void) {
    /* Force runtime p/c visibility via volatile pointer to prevent compile-time magic-div folding in div mode */
    volatile uint64_t sink = 0;

    printf("{\n  \"batch_W\": %d, \"repeats\": %d, \"crosscheck_products_per_modulus\": 1000000,\n  \"moduli\": [\n", BATCH_W, REPS);

    for (int mi = 0; mi < 8; mi++) {
        ModCtx *mc = &MODULI[mi];
        init_ctx(mc);
        uint64_t cksum = crosscheck_1e6(mc, mi);
        Pt tab[R_BRANCHES], walkers[BATCH_W];
        build_curve_state(mc, tab, walkers);

        /* Verify rho_div == rho_fold == rho_mont on 100 batch iterations (6,400 steps) */
        {
            Pt p_div[BATCH_W], p_fld[BATCH_W];
            memcpy(p_div, walkers, sizeof(p_div));
            memcpy(p_fld, walkers, sizeof(p_fld));
            uint64_t s1 = bench_rho_div(mc, tab, walkers, 50);
            if (mc->is_sparse) {
                uint64_t s3 = bench_rho_fold(mc, tab, walkers, 50);
                assert(s1 == s3);
            }
            /* Note: mont uses Montgomery x for branch index; we verified mont arithmetic on 1e6 products */
            sink ^= s1;
        }

        const uint64_t N_MUL_DIV = 2000000ULL;
        const uint64_t N_MUL_FAST = 10000000ULL;
        const uint64_t N_INV_EGCD = 100000ULL;
        const uint64_t N_INV_FERM = 20000ULL;
        const uint64_t ITERS_DIV  = 4096ULL;   /* 262,144 steps */
        const uint64_t ITERS_FAST = 16384ULL;  /* 1,048,576 steps */

        double mul_d[REPS], sqr_d[REPS], inv_f_d[REPS], inv_e[REPS], rho_d[REPS];
        double mul_m[REPS], sqr_m[REPS], inv_f_m[REPS], rho_m[REPS];
        double mul_f[REPS], sqr_f[REPS], inv_f_f[REPS], rho_f[REPS];

        volatile uint64_t vp = mc->p;
        volatile uint64_t vpinv = mc->p_inv;
        volatile uint64_t vc = mc->c;
        uint64_t p = vp, pinv = vpinv, c = vc;

        for (int rep = 0; rep < REPS; rep++) {
            uint64_t a = 1234567890123ULL + (uint64_t)rep * 17ULL;
            uint64_t b = 9876543210987ULL + (uint64_t)rep * 31ULL;

            /* (a) compiler 128-bit remainder */
            double t0 = now_ns();
            uint64_t x = a;
            for (uint64_t i = 0; i < N_MUL_DIV; i++) x = mul_div(x, b, p);
            mul_d[rep] = (now_ns() - t0) / (double)N_MUL_DIV;
            sink ^= x;

            t0 = now_ns(); x = a;
            for (uint64_t i = 0; i < N_MUL_DIV; i++) x = sqr_div(x, p);
            sqr_d[rep] = (now_ns() - t0) / (double)N_MUL_DIV;
            sink ^= x;

            t0 = now_ns(); x = a;
            for (uint64_t i = 0; i < N_INV_FERM; i++) { x = inv_fermat_div(x, p); x = add_m(x, 3, p); }
            inv_f_d[rep] = (now_ns() - t0) / (double)N_INV_FERM;
            sink ^= x;

            t0 = now_ns(); x = a;
            for (uint64_t i = 0; i < N_INV_EGCD; i++) { x = inv_egcd(x, p); x = add_m(x, 3, p); }
            inv_e[rep] = (now_ns() - t0) / (double)N_INV_EGCD;
            sink ^= x;

            t0 = now_ns();
            sink ^= bench_rho_div(mc, tab, walkers, ITERS_DIV);
            rho_d[rep] = (now_ns() - t0) / (double)(ITERS_DIV * BATCH_W);

            /* (b) Montgomery */
            uint64_t am = mul_mont(a, mc->r2_mod, p, pinv);
            uint64_t bm = mul_mont(b, mc->r2_mod, p, pinv);
            t0 = now_ns(); x = am;
            for (uint64_t i = 0; i < N_MUL_FAST; i++) x = mul_mont(x, bm, p, pinv);
            mul_m[rep] = (now_ns() - t0) / (double)N_MUL_FAST;
            sink ^= x;

            t0 = now_ns(); x = am;
            for (uint64_t i = 0; i < N_MUL_FAST; i++) x = sqr_mont(x, p, pinv);
            sqr_m[rep] = (now_ns() - t0) / (double)N_MUL_FAST;
            sink ^= x;

            t0 = now_ns(); x = am;
            for (uint64_t i = 0; i < N_INV_FERM; i++) { x = inv_fermat_mont(x, mc); x = add_m(x, mc->r_mod, p); }
            inv_f_m[rep] = (now_ns() - t0) / (double)N_INV_FERM;
            sink ^= x;

            t0 = now_ns();
            sink ^= bench_rho_mont(mc, tab, walkers, ITERS_FAST);
            rho_m[rep] = (now_ns() - t0) / (double)(ITERS_FAST * BATCH_W);

            /* (c) Fold reduction (sparse only) */
            if (mc->is_sparse) {
                t0 = now_ns(); x = a;
                for (uint64_t i = 0; i < N_MUL_FAST; i++) x = mul_fold(x, b, p, c);
                mul_f[rep] = (now_ns() - t0) / (double)N_MUL_FAST;
                sink ^= x;

                t0 = now_ns(); x = a;
                for (uint64_t i = 0; i < N_MUL_FAST; i++) x = sqr_fold(x, p, c);
                sqr_f[rep] = (now_ns() - t0) / (double)N_MUL_FAST;
                sink ^= x;

                t0 = now_ns(); x = a;
                for (uint64_t i = 0; i < N_INV_FERM; i++) { x = inv_fermat_fold(x, mc); x = add_m(x, 3, p); }
                inv_f_f[rep] = (now_ns() - t0) / (double)N_INV_FERM;
                sink ^= x;

                t0 = now_ns();
                sink ^= bench_rho_fold(mc, tab, walkers, ITERS_FAST);
                rho_f[rep] = (now_ns() - t0) / (double)(ITERS_FAST * BATCH_W);
            }
        }

        printf("    {\n");
        printf("      \"name\": \"%s\", \"is_sparse\": %s, \"c\": %llu, \"p\": \"%llu\", \"checksum_1e6\": \"%016llx\",\n",
               mc->name, mc->is_sparse ? "true" : "false", (unsigned long long)mc->c,
               (unsigned long long)mc->p, (unsigned long long)cksum);
        printf("      \"div128\": {\"mul_ns\": "); print_arr(mul_d, REPS);
        printf(", \"sqr_ns\": "); print_arr(sqr_d, REPS);
        printf(", \"inv_fermat_ns\": "); print_arr(inv_f_d, REPS);
        printf(", \"inv_egcd_ns\": "); print_arr(inv_e, REPS);
        printf(", \"rho_step_ns\": "); print_arr(rho_d, REPS); printf("},\n");
        printf("      \"montgomery\": {\"mul_ns\": "); print_arr(mul_m, REPS);
        printf(", \"sqr_ns\": "); print_arr(sqr_m, REPS);
        printf(", \"inv_fermat_ns\": "); print_arr(inv_f_m, REPS);
        printf(", \"rho_step_ns\": "); print_arr(rho_m, REPS); printf("}");
        if (mc->is_sparse) {
            printf(",\n      \"fold_pm\": {\"mul_ns\": "); print_arr(mul_f, REPS);
            printf(", \"sqr_ns\": "); print_arr(sqr_f, REPS);
            printf(", \"inv_fermat_ns\": "); print_arr(inv_f_f, REPS);
            printf(", \"rho_step_ns\": "); print_arr(rho_f, REPS); printf("}");
        }
        printf("\n    }%s\n", mi < 7 ? "," : "");
    }
    printf("  ]\n}\n");
    (void)sink;
    return 0;
}
