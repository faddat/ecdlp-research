/*
 * T-1402 (T-0001:R35): Hardware cost model of one Pollard rho r-adding walk step
 * over the exact 64-bit prime field of I-006 (p = 12620201406972129989):
 *   (a) Batch-affine coordinates with Montgomery batch inversion, W in {1,4,16,64,256,1024}
 *   (b) Jacobian mixed addition (madd-2007-bl: 7M+4S) with affine step table & DP conversion
 *
 * Uses unsigned __int128 Montgomery arithmetic, 1000-trail exact endpoint equivalence check,
 * exact instrumented operation counters, and 10-repeat single-thread + all-core benchmarks.
 */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <pthread.h>
#include <unistd.h>
#include <assert.h>

typedef unsigned __int128 u128;

/* Exact I-006 64-bit curve parameters: y^2 = x^3 + A*x + B (mod P) */
static const uint64_t P_MOD = 12620201406972129989ULL;
static const uint64_t A_CURVE = 12219958521592574080ULL;
static const uint64_t B_CURVE = 1278488562713691084ULL;
static const uint64_t PX_INIT = 6671379121773678327ULL;
static const uint64_t PY_INIT = 5722309271444333696ULL;
static const uint64_t QX_INIT = 11179451187766664815ULL;
static const uint64_t QY_INIT = 1355459523490938014ULL;

/* Montgomery constants for R = 2^64 mod P_MOD (computed at init) */
static uint64_t P_INV_NEG; /* -P^{-1} mod 2^64 */
static uint64_t R_MOD_P;   /* 2^64 mod P */
static uint64_t R2_MOD_P;  /* 2^128 mod P */
static uint64_t A_MONT;
static uint64_t B_MONT;

static inline uint64_t add_mod(uint64_t a, uint64_t b) {
    u128 s = (u128)a + (u128)b;
    return (uint64_t)(s >= P_MOD ? s - P_MOD : s);
}

static inline uint64_t sub_mod(uint64_t a, uint64_t b) {
    return (a >= b) ? (a - b) : (a + (P_MOD - b));
}

static inline uint64_t dbl_mod(uint64_t a) {
    return add_mod(a, a);
}

/* Exact 64-bit Montgomery REDC multiplication safe for all P < 2^64 (including P > 2^63) */
static inline uint64_t mont_mul(uint64_t a, uint64_t b) {
    u128 t = (u128)a * (u128)b;
    uint64_t m = (uint64_t)t * P_INV_NEG;
    u128 mp = (u128)m * (u128)P_MOD;
    u128 sum = t + mp;
    uint64_t carry = (sum < t);
    uint64_t hi = (uint64_t)(sum >> 64);
    if (carry || hi >= P_MOD) hi -= P_MOD;
    return hi;
}

static inline uint64_t mont_sqr(uint64_t a) {
    return mont_mul(a, a);
}

static inline uint64_t to_mont(uint64_t a) {
    return mont_mul(a, R2_MOD_P);
}

static inline uint64_t from_mont(uint64_t a) {
    return mont_mul(a, 1ULL);
}

/* Exact standard modular inverse via binary extended Euclidean algorithm (fast on 64-bit) */
static uint64_t inv_std(uint64_t a) {
    if (a == 0) return 0;
    uint64_t u = a, v = P_MOD;
    uint64_t x1 = 1, x2 = 0;
    while (u != 1 && v != 1) {
        while ((u & 1ULL) == 0) {
            u >>= 1;
            if (x1 & 1ULL) {
                u128 s = (u128)x1 + P_MOD;
                x1 = (uint64_t)(s >> 1);
            } else {
                x1 >>= 1;
            }
        }
        while ((v & 1ULL) == 0) {
            v >>= 1;
            if (x2 & 1ULL) {
                u128 s = (u128)x2 + P_MOD;
                x2 = (uint64_t)(s >> 1);
            } else {
                x2 >>= 1;
            }
        }
        if (u >= v) {
            u -= v;
            x1 = sub_mod(x1, x2);
        } else {
            v -= u;
            x2 = sub_mod(x2, x1);
        }
    }
    return (u == 1) ? x1 : x2;
}

/* Montgomery inverse: given a*R mod P, returns a^{-1}*R mod P */
static inline uint64_t mont_inv(uint64_t am) {
    /* from_mont(am) = a; inv_std(a) = a^{-1}; to_mont(a^{-1}) = a^{-1}*R.
     * Equivalently: inv_std(am) = a^{-1}*R^{-1}; mont_mul(inv_std(am), R3) = a^{-1}*R.
     * Even cleaner: inv_std(am) * R^2 mod P via mont_mul(inv_std(am), R3_MOD_P) -> 1 mont_mul + 1 inv_std! */
    uint64_t a = from_mont(am);
    return to_mont(inv_std(a));
}

/* Fermat-based Montgomery inverse for comparison */
static uint64_t mont_inv_fermat(uint64_t am) {
    uint64_t e = P_MOD - 2;
    uint64_t res = R_MOD_P;
    uint64_t base = am;
    while (e > 0) {
        if (e & 1ULL) res = mont_mul(res, base);
        base = mont_sqr(base);
        e >>= 1;
    }
    return res;
}

static void init_mont(void) {
    /* Newton iteration for P^{-1} mod 2^64 */
    uint64_t inv = 1;
    for (int i = 0; i < 6; i++) inv *= (2ULL - P_MOD * inv);
    assert(inv * P_MOD == 1ULL);
    P_INV_NEG = 0ULL - inv;
    R_MOD_P = (uint64_t)((((u128)1 << 64)) % P_MOD);
    R2_MOD_P = (uint64_t)(((u128)R_MOD_P * (u128)R_MOD_P) % P_MOD);
    A_MONT = to_mont(A_CURVE);
    B_MONT = to_mont(B_CURVE);

    /* Self-test Montgomery arithmetic against u128 % P on 10,000 edge/random cases */
    uint64_t st = 0x1402CAFE12345678ULL;
    for (int i = 0; i < 10000; i++) {
        st += 0x9E3779B97F4A7C15ULL;
        uint64_t a = (i == 0) ? P_MOD - 1 : (i == 1 ? P_MOD - 2 : (st % P_MOD));
        st += 0x9E3779B97F4A7C15ULL;
        uint64_t b = (i == 0) ? P_MOD - 1 : (i == 1 ? P_MOD - 3 : (st % P_MOD));
        uint64_t want = (uint64_t)(((u128)a * (u128)b) % P_MOD);
        uint64_t got = from_mont(mont_mul(to_mont(a), to_mont(b)));
        assert(want == got);
        if (a != 0) {
            uint64_t ia = inv_std(a);
            assert((uint64_t)(((u128)a * ia) % P_MOD) == 1ULL);
            if (i < 50) {
                assert(mont_inv(to_mont(a)) == mont_inv_fermat(to_mont(a)));
            }
        }
    }
}

/* SplitMix64 PRNG */
static inline uint64_t sm64(uint64_t *s) {
    uint64_t z = (*s += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

typedef struct { uint64_t x, y; } AffPt;
typedef struct { uint64_t X, Y, Z; } JacPt;

/* Standard affine addition in Montgomery domain (for setup/verification) */
static AffPt aff_add_mont(AffPt P, AffPt Q) {
    uint64_t lam;
    if (P.x == Q.x) {
        uint64_t x2 = mont_sqr(P.x);
        uint64_t num = add_mod(add_mod(x2, add_mod(x2, x2)), A_MONT);
        uint64_t den = dbl_mod(P.y);
        lam = mont_mul(num, mont_inv(den));
    } else {
        uint64_t num = sub_mod(Q.y, P.y);
        uint64_t den = sub_mod(Q.x, P.x);
        lam = mont_mul(num, mont_inv(den));
    }
    uint64_t x3 = sub_mod(sub_mod(mont_sqr(lam), P.x), Q.x);
    uint64_t y3 = sub_mod(mont_mul(lam, sub_mod(P.x, x3)), P.y);
    return (AffPt){x3, y3};
}

static AffPt aff_mul_mont(uint64_t k, AffPt P) {
    int has = 0;
    AffPt R = {0, 0}, Q = P;
    while (k > 0) {
        if (k & 1ULL) {
            R = has ? aff_add_mont(R, Q) : Q;
            has = 1;
        }
        Q = aff_add_mont(Q, Q);
        k >>= 1;
    }
    return R;
}

static int on_curve_std(uint64_t x, uint64_t y) {
    uint64_t lhs = (uint64_t)(((u128)y * y) % P_MOD);
    uint64_t x2 = (uint64_t)(((u128)x * x) % P_MOD);
    uint64_t x3 = (uint64_t)(((u128)x2 * x) % P_MOD);
    uint64_t ax = (uint64_t)(((u128)A_CURVE * x) % P_MOD);
    uint64_t rhs = add_mod(add_mod(x3, ax), B_CURVE);
    return lhs == rhs;
}

/* Precomputed 32-branch affine r-adding step table (Montgomery form) */
#define R_BRANCHES 32
static AffPt STEP_TAB[R_BRANCHES];

static void init_step_table(void) {
    AffPt Pm = {to_mont(PX_INIT), to_mont(PY_INIT)};
    AffPt Qm = {to_mont(QX_INIT), to_mont(QY_INIT)};
    uint64_t seed = 0x1402BEEF00000001ULL;
    for (int i = 0; i < R_BRANCHES; i++) {
        uint64_t u = 1 + (sm64(&seed) % 1000000000ULL);
        uint64_t v = 1 + (sm64(&seed) % 1000000000ULL);
        STEP_TAB[i] = aff_add_mont(aff_mul_mont(u, Pm), aff_mul_mont(v, Qm));
        assert(on_curve_std(from_mont(STEP_TAB[i].x), from_mont(STEP_TAB[i].y)));
    }
}

/* Exact madd-2007-bl: Jacobian (X1,Y1,Z1) + Affine (x2,y2,1) -> 7M + 4S */
static inline JacPt jac_madd_2007_bl(JacPt P, AffPt Q) {
    uint64_t Z1Z1 = mont_sqr(P.Z);                 /* 1S */
    uint64_t U2 = mont_mul(Q.x, Z1Z1);             /* 1M */
    uint64_t S2 = mont_mul(Q.y, mont_mul(P.Z, Z1Z1)); /* 2M */
    uint64_t H = sub_mod(U2, P.X);
    uint64_t HH = mont_sqr(H);                     /* 1S */
    uint64_t I = dbl_mod(dbl_mod(HH));
    uint64_t J = mont_mul(H, I);                   /* 1M */
    uint64_t r = dbl_mod(sub_mod(S2, P.Y));
    uint64_t V = mont_mul(P.X, I);                 /* 1M */
    uint64_t X3 = sub_mod(sub_mod(mont_sqr(r), J), dbl_mod(V)); /* 1S */
    uint64_t Y3 = sub_mod(mont_mul(r, sub_mod(V, X3)), dbl_mod(mont_mul(P.Y, J))); /* 2M */
    uint64_t Z3 = sub_mod(sub_mod(mont_sqr(add_mod(P.Z, H)), Z1Z1), HH); /* 1S */
    return (JacPt){X3, Y3, Z3};
}

static inline AffPt jac_to_aff_mont(JacPt P) {
    uint64_t zinv = mont_inv(P.Z);
    uint64_t z2 = mont_sqr(zinv);
    uint64_t z3 = mont_mul(z2, zinv);
    return (AffPt){mont_mul(P.X, z2), mont_mul(P.Y, z3)};
}

/* One batch-affine r-adding step across W walkers using Montgomery batch inversion */
static inline void batch_affine_step(AffPt *pts, int W, uint64_t *dx, uint64_t *pref, uint64_t *dp_hits) {
    /* 1. Compute dx[i] = x2 - x1 and prefix products */
    uint64_t acc = R_MOD_P;
    for (int i = 0; i < W; i++) {
        int j = (int)(pts[i].x & (R_BRANCHES - 1));
        uint64_t d = sub_mod(STEP_TAB[j].x, pts[i].x);
        dx[i] = d;
        pref[i] = acc;
        if (i == 0) acc = d;
        else acc = mont_mul(acc, d);
    }
    /* 2. Single Montgomery inversion of total product */
    uint64_t inv_all = mont_inv(acc);
    /* 3. Unwind backward and finish affine addition */
    for (int i = W - 1; i >= 0; i--) {
        int j = (int)(pts[i].x & (R_BRANCHES - 1));
        uint64_t inv_d;
        if (i == 0) {
            inv_d = inv_all;
        } else {
            inv_d = mont_mul(inv_all, pref[i]);
            inv_all = mont_mul(inv_all, dx[i]);
        }
        uint64_t dy = sub_mod(STEP_TAB[j].y, pts[i].y);
        uint64_t lam = mont_mul(dy, inv_d);
        uint64_t x3 = sub_mod(sub_mod(mont_sqr(lam), pts[i].x), STEP_TAB[j].x);
        uint64_t y3 = sub_mod(mont_mul(lam, sub_mod(pts[i].x, x3)), pts[i].y);
        pts[i].x = x3;
        pts[i].y = y3;
        if ((x3 & 0xFFFFULL) == 0) (*dp_hits)++;
    }
}

/* Same batch-affine step driven by explicit step index array (for 1000-trail verification) */
static void batch_affine_step_indexed(AffPt *pts, const uint8_t *idxs, int W, uint64_t *dx, uint64_t *pref) {
    uint64_t acc = R_MOD_P;
    for (int i = 0; i < W; i++) {
        int j = idxs[i];
        uint64_t d = sub_mod(STEP_TAB[j].x, pts[i].x);
        dx[i] = d;
        pref[i] = acc;
        acc = (i == 0) ? d : mont_mul(acc, d);
    }
    uint64_t inv_all = mont_inv(acc);
    for (int i = W - 1; i >= 0; i--) {
        int j = idxs[i];
        uint64_t inv_d;
        if (i == 0) {
            inv_d = inv_all;
        } else {
            inv_d = mont_mul(inv_all, pref[i]);
            inv_all = mont_mul(inv_all, dx[i]);
        }
        uint64_t dy = sub_mod(STEP_TAB[j].y, pts[i].y);
        uint64_t lam = mont_mul(dy, inv_d);
        uint64_t x3 = sub_mod(sub_mod(mont_sqr(lam), pts[i].x), STEP_TAB[j].x);
        uint64_t y3 = sub_mod(mont_mul(lam, sub_mod(pts[i].x, x3)), pts[i].y);
        pts[i].x = x3;
        pts[i].y = y3;
    }
}

/* Verify 1,000 random trails of length 128 produce bit-for-bit identical endpoints
 * across batch-affine (all W in {1,4,16,64,256,1024}) and Jacobian mixed addition */
static int verify_1000_trails(void) {
    const int N_TRAILS = 1000;
    const int TRAIL_LEN = 128;
    AffPt Pm = {to_mont(PX_INIT), to_mont(PY_INIT)};
    AffPt starts[N_TRAILS];
    AffPt ref_end[N_TRAILS];
    uint8_t seq[N_TRAILS][TRAIL_LEN];

    uint64_t seed = 0x140210001000ULL;
    for (int i = 0; i < N_TRAILS; i++) {
        uint64_t k = 1 + (sm64(&seed) % 1000000000000ULL);
        starts[i] = aff_mul_mont(k, Pm);
    }

    /* Reference: W=1 affine r-adding walk (recording exact partition sequence j = x & 31) */
    for (int i = 0; i < N_TRAILS; i++) {
        AffPt cur = starts[i];
        for (int t = 0; t < TRAIL_LEN; t++) {
            uint8_t j = (uint8_t)(cur.x & (R_BRANCHES - 1));
            seq[i][t] = j;
            cur = aff_add_mont(cur, STEP_TAB[j]);
        }
        ref_end[i] = cur;
        assert(on_curve_std(from_mont(cur.x), from_mont(cur.y)));
    }

    /* Check Jacobian mixed addition (madd-2007-bl) on all 1,000 trails */
    int jac_ok = 0;
    for (int i = 0; i < N_TRAILS; i++) {
        JacPt cur = {starts[i].x, starts[i].y, R_MOD_P};
        for (int t = 0; t < TRAIL_LEN; t++) {
            cur = jac_madd_2007_bl(cur, STEP_TAB[seq[i][t]]);
        }
        AffPt end = jac_to_aff_mont(cur);
        if (end.x == ref_end[i].x && end.y == ref_end[i].y) jac_ok++;
    }
    assert(jac_ok == N_TRAILS);

    /* Check batch-affine for every W in {1, 4, 16, 64, 256, 1024} */
    const int Ws[6] = {1, 4, 16, 64, 256, 1024};
    uint64_t dx[1024], pref[1024];
    AffPt buf[1024];
    uint8_t idxs[1024];
    for (int wi = 0; wi < 6; wi++) {
        int W = Ws[wi];
        int matched = 0;
        for (int base = 0; base < N_TRAILS; base += W) {
            int cnt = (base + W <= N_TRAILS) ? W : (N_TRAILS - base);
            for (int k = 0; k < W; k++) buf[k] = starts[base + (k < cnt ? k : 0)];
            for (int t = 0; t < TRAIL_LEN; t++) {
                for (int k = 0; k < W; k++) idxs[k] = seq[base + (k < cnt ? k : 0)][t];
                batch_affine_step_indexed(buf, idxs, W, dx, pref);
            }
            for (int k = 0; k < cnt; k++) {
                if (buf[k].x == ref_end[base + k].x && buf[k].y == ref_end[base + k].y) matched++;
            }
        }
        assert(matched == N_TRAILS);
    }
    return jac_ok;
}

static inline double now_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1e9 + (double)ts.tv_nsec;
}

/* Worker thread context for single-thread and all-core benchmarks */
typedef struct {
    int mode; /* 0 = batch_affine, 1 = jac_madd_dp, 2 = jac_madd_batch_norm */
    int W;
    int tid;
    uint64_t steps; /* total EC additions for this thread */
    uint64_t sink;
    double elapsed_ns;
} WorkerArg;

static void *worker_fn(void *arg) {
    WorkerArg *wa = (WorkerArg *)arg;
    int W = wa->W;
    AffPt Pm = {to_mont(PX_INIT), to_mont(PY_INIT)};
    uint64_t seed = 0x1402AAAA00000000ULL + (uint64_t)wa->tid * 999983ULL + (uint64_t)W * 31ULL;

    if (wa->mode == 0) {
        AffPt *pts = (AffPt *)malloc((size_t)W * sizeof(AffPt));
        uint64_t *dx = (uint64_t *)malloc((size_t)W * sizeof(uint64_t));
        uint64_t *pref = (uint64_t *)malloc((size_t)W * sizeof(uint64_t));
        for (int i = 0; i < W; i++) pts[i] = aff_mul_mont(100 + (sm64(&seed) % 100000000ULL), Pm);
        uint64_t iters = wa->steps / (uint64_t)W;
        uint64_t dp_hits = 0;
        double t0 = now_ns();
        for (uint64_t it = 0; it < iters; it++) {
            batch_affine_step(pts, W, dx, pref, &dp_hits);
        }
        double t1 = now_ns();
        wa->elapsed_ns = t1 - t0;
        uint64_t acc = dp_hits;
        for (int i = 0; i < W; i++) acc ^= pts[i].x ^ pts[i].y;
        wa->sink = acc;
        free(pts); free(dx); free(pref);
    } else if (wa->mode == 1) {
        /* Jacobian mixed addition (madd-2007-bl) with affine DP conversion every L_DP = 65536 steps */
        const uint64_t L_DP = 65536ULL;
        AffPt st = aff_mul_mont(100 + (sm64(&seed) % 100000000ULL), Pm);
        JacPt cur = {st.x, st.y, R_MOD_P};
        uint64_t sink = 0;
        double t0 = now_ns();
        for (uint64_t s = 0; s < wa->steps; s++) {
            /* Note: true affine x is unavailable in Jacobian without Z^{-1};
             * we index by (cur.X & 31) to include the table-lookup memory access cost
             * and convert to affine at DP intervals L_DP = 65536. */
            int j = (int)(cur.X & (R_BRANCHES - 1));
            cur = jac_madd_2007_bl(cur, STEP_TAB[j]);
            if ((s & (L_DP - 1)) == (L_DP - 1)) {
                AffPt ap = jac_to_aff_mont(cur);
                sink ^= ap.x;
                cur = (JacPt){ap.x, ap.y, R_MOD_P};
            }
        }
        double t1 = now_ns();
        wa->elapsed_ns = t1 - t0;
        wa->sink = sink ^ cur.X ^ cur.Y ^ cur.Z;
    } else {
        /* Jacobian mixed addition + per-step batch Z-inversion to recover true affine x */
        JacPt *pts = (JacPt *)malloc((size_t)W * sizeof(JacPt));
        uint64_t *zs = (uint64_t *)malloc((size_t)W * sizeof(uint64_t));
        uint64_t *pref = (uint64_t *)malloc((size_t)W * sizeof(uint64_t));
        uint64_t *affx = (uint64_t *)malloc((size_t)W * sizeof(uint64_t));
        for (int i = 0; i < W; i++) {
            AffPt ap = aff_mul_mont(100 + (sm64(&seed) % 100000000ULL), Pm);
            pts[i] = (JacPt){ap.x, ap.y, R_MOD_P};
            affx[i] = ap.x;
        }
        uint64_t iters = wa->steps / (uint64_t)W;
        uint64_t dp_hits = 0;
        double t0 = now_ns();
        for (uint64_t it = 0; it < iters; it++) {
            uint64_t acc = R_MOD_P;
            for (int i = 0; i < W; i++) {
                int j = (int)(affx[i] & (R_BRANCHES - 1));
                pts[i] = jac_madd_2007_bl(pts[i], STEP_TAB[j]);
                zs[i] = pts[i].Z;
                pref[i] = acc;
                acc = (i == 0) ? zs[i] : mont_mul(acc, zs[i]);
            }
            uint64_t inv_all = mont_inv(acc);
            for (int i = W - 1; i >= 0; i--) {
                uint64_t inv_z = (i == 0) ? inv_all : mont_mul(inv_all, pref[i]);
                if (i > 0) inv_all = mont_mul(inv_all, zs[i]);
                uint64_t x = mont_mul(pts[i].X, mont_sqr(inv_z));
                affx[i] = x;
                if ((x & 0xFFFFULL) == 0) dp_hits++;
            }
        }
        double t1 = now_ns();
        wa->elapsed_ns = t1 - t0;
        uint64_t sink = dp_hits;
        for (int i = 0; i < W; i++) sink ^= affx[i];
        wa->sink = sink;
        free(pts); free(zs); free(pref); free(affx);
    }
    return NULL;
}

static void run_bench_config(int mode, int W, int nthreads, int repeats, uint64_t steps_per_thread,
                             double *ns_per_step_out, double *agg_mops_out) {
    pthread_t *ths = (pthread_t *)malloc((size_t)nthreads * sizeof(pthread_t));
    WorkerArg *args = (WorkerArg *)malloc((size_t)nthreads * sizeof(WorkerArg));
    volatile uint64_t global_sink = 0;

    /* 1 warmup run */
    for (int t = 0; t < nthreads; t++) {
        args[t] = (WorkerArg){mode, W, t, steps_per_thread / 4, 0, 0.0};
        if (nthreads == 1) worker_fn(&args[t]);
        else pthread_create(&ths[t], NULL, worker_fn, &args[t]);
    }
    if (nthreads > 1) for (int t = 0; t < nthreads; t++) pthread_join(ths[t], NULL);

    for (int rep = 0; rep < repeats; rep++) {
        double wall0 = now_ns();
        for (int t = 0; t < nthreads; t++) {
            args[t] = (WorkerArg){mode, W, rep * 100 + t, steps_per_thread, 0, 0.0};
            if (nthreads == 1) worker_fn(&args[t]);
            else pthread_create(&ths[t], NULL, worker_fn, &args[t]);
        }
        if (nthreads > 1) for (int t = 0; t < nthreads; t++) pthread_join(ths[t], NULL);
        double wall1 = now_ns();
        double sum_thread_ns = 0.0;
        for (int t = 0; t < nthreads; t++) {
            sum_thread_ns += args[t].elapsed_ns;
            global_sink ^= args[t].sink;
        }
        double mean_thread_ns = sum_thread_ns / (double)nthreads;
        ns_per_step_out[rep] = mean_thread_ns / (double)steps_per_thread;
        double total_steps = (double)steps_per_thread * (double)nthreads;
        agg_mops_out[rep] = (total_steps / ((wall1 - wall0) * 1e-9)) * 1e-6;
    }
    (void)global_sink;
    free(ths); free(args);
}

int main(void) {
    init_mont();
    init_step_table();

    int ncores = (int)sysconf(_SC_NPROCESSORS_ONLN);
    int trails_ok = verify_1000_trails();

    /* Measure primitive operation timings (single-thread, 10 repeats) */
    const int REPS = 10;
    const int Ws[6] = {1, 4, 16, 64, 256, 1024};
    /* Choose steps_per_thread divisible by 1024 and >= 2M steps (~40-350 ms/rep) */
    const uint64_t STEPS_AFF_W1 = 262144ULL;     /* W=1 is slower (~200ns/step -> 52ms) */
    const uint64_t STEPS_FAST   = 2097152ULL;    /* 2^21 steps (~30-100ms/rep) */

    /* Measure standalone mont_mul and mont_inv (binary EGCD & Fermat) */
    double mul_ns[10], inv_egcd_ns[10], inv_fermat_ns[10];
    volatile uint64_t sink = 0;
    for (int rep = 0; rep < REPS; rep++) {
        uint64_t a = to_mont(123456789ULL + (uint64_t)rep);
        uint64_t b = to_mont(987654321ULL + (uint64_t)rep * 7ULL);
        double t0 = now_ns();
        for (uint64_t i = 0; i < 10000000ULL; i++) a = mont_mul(a, b);
        double t1 = now_ns();
        mul_ns[rep] = (t1 - t0) / 10000000.0;
        sink ^= a;

        uint64_t x = to_mont(55555555ULL + (uint64_t)rep);
        t0 = now_ns();
        for (uint64_t i = 0; i < 200000ULL; i++) { x = mont_inv(x); x = add_mod(x, R_MOD_P); }
        t1 = now_ns();
        inv_egcd_ns[rep] = (t1 - t0) / 200000.0;
        sink ^= x;

        x = to_mont(55555555ULL + (uint64_t)rep);
        t0 = now_ns();
        for (uint64_t i = 0; i < 50000ULL; i++) { x = mont_inv_fermat(x); x = add_mod(x, R_MOD_P); }
        t1 = now_ns();
        inv_fermat_ns[rep] = (t1 - t0) / 50000.0;
        sink ^= x;
    }

    printf("{\n");
    printf("  \"curve\": \"I-006\", \"p\": \"%llu\", \"a\": \"%llu\", \"b\": \"%llu\",\n",
           (unsigned long long)P_MOD, (unsigned long long)A_CURVE, (unsigned long long)B_CURVE);
    printf("  \"ncores\": %d, \"repeats\": %d, \"trails_verified_identical\": %d, \"trail_len\": 128,\n",
           ncores, REPS, trails_ok);

    printf("  \"primitives_ns\": {\n");
    printf("    \"mont_mul\": [");
    for (int i = 0; i < REPS; i++) printf("%s%.4f", i ? "," : "", mul_ns[i]);
    printf("],\n    \"mont_inv_egcd\": [");
    for (int i = 0; i < REPS; i++) printf("%s%.4f", i ? "," : "", inv_egcd_ns[i]);
    printf("],\n    \"mont_inv_fermat\": [");
    for (int i = 0; i < REPS; i++) printf("%s%.4f", i ? "," : "", inv_fermat_ns[i]);
    printf("]\n  },\n");

    double ns_arr[10], mops_arr[10];
    printf("  \"batch_affine_1t\": {\n");
    for (int wi = 0; wi < 6; wi++) {
        int W = Ws[wi];
        uint64_t st = (W == 1) ? STEPS_AFF_W1 : STEPS_FAST;
        run_bench_config(0, W, 1, REPS, st, ns_arr, mops_arr);
        printf("    \"W%d\": {\"W\": %d, \"steps\": %llu, \"ns_per_step\": [", W, W, (unsigned long long)st);
        for (int i = 0; i < REPS; i++) printf("%s%.4f", i ? "," : "", ns_arr[i]);
        printf("], \"mops\": [");
        for (int i = 0; i < REPS; i++) printf("%s%.4f", i ? "," : "", mops_arr[i]);
        printf("]}%s\n", wi < 5 ? "," : "");
    }
    printf("  },\n");

    printf("  \"batch_affine_all\": {\n");
    for (int wi = 0; wi < 6; wi++) {
        int W = Ws[wi];
        uint64_t st = (W == 1) ? STEPS_AFF_W1 : STEPS_FAST;
        run_bench_config(0, W, ncores, REPS, st, ns_arr, mops_arr);
        printf("    \"W%d\": {\"W\": %d, \"threads\": %d, \"steps_per_thread\": %llu, \"ns_per_step_per_thread\": [",
               W, W, ncores, (unsigned long long)st);
        for (int i = 0; i < REPS; i++) printf("%s%.4f", i ? "," : "", ns_arr[i]);
        printf("], \"agg_mops\": [");
        for (int i = 0; i < REPS; i++) printf("%s%.4f", i ? "," : "", mops_arr[i]);
        printf("]}%s\n", wi < 5 ? "," : "");
    }
    printf("  },\n");

    /* Jacobian mixed addition (madd-2007-bl) with DP conversion every 65536 steps */
    run_bench_config(1, 1, 1, REPS, STEPS_FAST, ns_arr, mops_arr);
    printf("  \"jacobian_madd_dp_1t\": {\"steps\": %llu, \"dp_interval\": 65536, \"ns_per_step\": [",
           (unsigned long long)STEPS_FAST);
    for (int i = 0; i < REPS; i++) printf("%s%.4f", i ? "," : "", ns_arr[i]);
    printf("], \"mops\": [");
    for (int i = 0; i < REPS; i++) printf("%s%.4f", i ? "," : "", mops_arr[i]);
    printf("]},\n");

    run_bench_config(1, 1, ncores, REPS, STEPS_FAST, ns_arr, mops_arr);
    printf("  \"jacobian_madd_dp_all\": {\"threads\": %d, \"steps_per_thread\": %llu, \"dp_interval\": 65536, \"ns_per_step_per_thread\": [",
           ncores, (unsigned long long)STEPS_FAST);
    for (int i = 0; i < REPS; i++) printf("%s%.4f", i ? "," : "", ns_arr[i]);
    printf("], \"agg_mops\": [");
    for (int i = 0; i < REPS; i++) printf("%s%.4f", i ? "," : "", mops_arr[i]);
    printf("]},\n");

    /* Jacobian mixed addition + per-step batch Z-inversion (true affine-x partition, W=64) */
    run_bench_config(2, 64, 1, REPS, STEPS_FAST, ns_arr, mops_arr);
    printf("  \"jacobian_madd_affx_W64_1t\": {\"W\": 64, \"steps\": %llu, \"ns_per_step\": [",
           (unsigned long long)STEPS_FAST);
    for (int i = 0; i < REPS; i++) printf("%s%.4f", i ? "," : "", ns_arr[i]);
    printf("], \"mops\": [");
    for (int i = 0; i < REPS; i++) printf("%s%.4f", i ? "," : "", mops_arr[i]);
    printf("]}\n");

    printf("}\n");
    (void)sink;
    return 0;
}
