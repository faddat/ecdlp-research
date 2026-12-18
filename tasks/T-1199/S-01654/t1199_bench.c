/*
 * T-1199: measured hardware cost of one r-adding step on I-006's 64-bit field.
 *
 * Engines:
 *   affine   - W walkers advanced in one Montgomery batch-inversion round;
 *   jacobian - one standard Jacobian mixed addition with an affine jump.
 *
 * A jump index is hash(ca,cb) mod 32, where ca*P+cb*Q is the walk point.
 * This common schedule makes the two coordinate engines perform exactly the
 * same group additions; it is an arithmetic microbenchmark, not a claim that
 * hash(ca,cb) gives a coalescing rho walk.  See report_T1199.md.
 */
#define _POSIX_C_SOURCE 200809L
#include <inttypes.h>
#include <pthread.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef uint64_t u64;
typedef unsigned __int128 u128;

static const u64 SITE_P = UINT64_C(12620201406972129989);
static const u64 CURVE_A = UINT64_C(12219958521592574080);
static const u64 CURVE_B = UINT64_C(1278488562713691084);
static const u64 ORDER_R = UINT64_C(3155050351689503713);
static const u64 SECRET_N = UINT64_C(2573776841459847497);
static const u64 PX = UINT64_C(6671379121773678327);
static const u64 PY = UINT64_C(5722309271444333696);
static const u64 QX = UINT64_C(11179451187766664815);
static const u64 QY = UINT64_C(1355459523490938014);
static const u64 HASH_MUL = UINT64_C(0x9e3779b97f4a7c15);

#define NJ 32
#define NW_VALUES 6
#define NREPS 10
#define STEP_SINGLE (UINT64_C(1) << 22)   /* 4,194,304 steps, divisible by 1024 */
#define STEP_ALL    (UINT64_C(1) << 20)   /* per thread, divisible by 1024 */
#define THREADS_ALL 10

static u64 MODP, A_M, R2, ONE, NINV;
static u64 P_X_M, P_Y_M, Q_X_M, Q_Y_M;
static u64 JX[NJ], JY[NJ], JA[NJ], JB[NJ];
static int W_VALUES[NW_VALUES] = {1, 4, 16, 64, 256, 1024};

#ifdef COUNT_OPS
static unsigned long long g_mul, g_sqr, g_inv;
#define FMUL(a,b) (g_mul++, mont_mul((a),(b)))
#define FSQR(a)   (g_sqr++, mont_mul((a),(a)))
#define FINV(a)   (g_inv++, fpow((a), MODP - 2))
#else
#define FMUL(a,b) mont_mul((a),(b))
#define FSQR(a)   mont_mul((a),(a))
#define FINV(a)   fpow((a), MODP - 2)
#endif

static inline u64 mix64(u64 z) {
    z += UINT64_C(0x9e3779b97f4a7c15);
    z = (z ^ (z >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94d049bb133111eb);
    return z ^ (z >> 31);
}

static inline u64 rng_next(u64 *state) {
    u64 z = (*state += UINT64_C(0x9e3779b97f4a7c15));
    z = (z ^ (z >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94d049bb133111eb);
    return z ^ (z >> 31);
}

/* Montgomery arithmetic for odd p, R=2^64, including the carry case p>2^63. */
static inline u64 mont_mul(u64 a, u64 b) {
    u128 t = (u128)a * b;
    u64 m = (u64)t * NINV;
    u128 s = t + (u128)m * MODP;
    u64 hi = (u64)(s >> 64);
    if (s < t) return UINT64_C(0) - MODP + hi;
    if (hi >= MODP) hi -= MODP;
    return hi;
}

static inline u64 to_mont(u64 x) { return mont_mul(x, R2); }

static u64 fpow(u64 base, u64 exp) {
    u64 res = ONE;
    while (exp) {
        if (exp & 1) res = mont_mul(res, base);
        exp >>= 1;
        if (exp) base = mont_mul(base, base);
    }
    return res;
}

static inline u64 fadd(u64 a, u64 b) {
    u64 s = a + b;
    if (s < a || s >= MODP) s -= MODP;
    return s;
}
static inline u64 fsub(u64 a, u64 b) {
    return (a >= b) ? (a - b) : (a + (MODP - b));
}
static inline u64 radd(u64 a, u64 b) {
    u64 s = a + b;
    if (s >= ORDER_R) s -= ORDER_R;
    return s;
}
static inline u64 rsub(u64 a, u64 b) {
    return (a >= b) ? (a - b) : (a + ORDER_R - b);
}
static inline u64 rmul(u64 a, u64 b) {
    return (u64)(((u128)a * b) % ORDER_R);
}

static void field_init(void) {
    MODP = SITE_P;
    u64 inv = 1;
    for (int i = 0; i < 6; i++) inv *= (UINT64_C(2) - MODP * inv);
    NINV = UINT64_C(0) - inv;
    u64 radix = (u64)((((u128)1) << 64) % MODP);
    R2 = (u64)(((u128)radix * radix) % MODP);
    ONE = radix;
    A_M = to_mont(CURVE_A);
    P_X_M = to_mont(PX); P_Y_M = to_mont(PY);
    Q_X_M = to_mont(QX); Q_Y_M = to_mont(QY);
}

typedef struct { u64 x, y; int inf; } Point;

static Point point_double(Point a) {
    Point out = {0, 0, 1};
    if (a.inf || a.y == 0) return out;
    u64 xx = mont_mul(a.x, a.x);
    u64 three_xx = fadd(fadd(xx, xx), xx);
    u64 num = fadd(three_xx, A_M);
    u64 den = fadd(a.y, a.y);
    u64 lam = mont_mul(num, fpow(den, MODP - 2));
    u64 x3 = fsub(fsub(mont_mul(lam, lam), a.x), a.x);
    u64 y3 = fsub(mont_mul(lam, fsub(a.x, x3)), a.y);
    out.x = x3; out.y = y3; out.inf = 0;
    return out;
}

static Point point_add(Point a, Point b) {
    if (a.inf) return b;
    if (b.inf) return a;
    if (a.x == b.x) {
        if (a.y == b.y) return point_double(a);
        Point out = {0, 0, 1};
        return out;
    }
    u64 lam = mont_mul(fsub(b.y, a.y), fpow(fsub(b.x, a.x), MODP - 2));
    u64 x3 = fsub(fsub(mont_mul(lam, lam), a.x), b.x);
    u64 y3 = fsub(mont_mul(lam, fsub(a.x, x3)), a.y);
    Point out = {x3, y3, 0};
    return out;
}

static Point scalar_mul(u64 k, Point p) {
    Point acc = {0, 0, 1};
    Point cur = p;
    while (k) {
        if (k & 1) acc = point_add(acc, cur);
        k >>= 1;
        if (k) cur = point_double(cur);
    }
    return acc;
}

static int on_curve(u64 x, u64 y) {
    u64 lhs = mont_mul(y, y);
    u64 x2 = mont_mul(x, x);
    u64 x3 = mont_mul(x2, x);
    u64 rhs = fadd(fadd(x3, mont_mul(A_M, x)), to_mont(CURVE_B));
    return lhs == rhs;
}

static Point base_P(void) { Point p = {P_X_M, P_Y_M, 0}; return p; }
static Point base_Q(void) { Point p = {Q_X_M, Q_Y_M, 0}; return p; }

static int point_equal(Point a, Point b) {
    if (a.inf || b.inf) return a.inf && b.inf;
    return a.x == b.x && a.y == b.y;
}

static inline int jump_index(u64 ca, u64 cb) {
    return (int)(mix64(ca ^ (cb * HASH_MUL)) & (NJ - 1));
}

/* Generate 32 jump points S_i=JA_i P+JB_i Q. */
static void init_jumps(void) {
    u64 state = UINT64_C(0x6a09e667f3bcc909);
    for (int i = 0; i < NJ; i++) {
        for (;;) {
            u64 a = rng_next(&state) % ORDER_R;
            u64 b = rng_next(&state) % ORDER_R;
            Point T = point_add(scalar_mul(a, base_P()), scalar_mul(b, base_Q()));
            if (!T.inf) {
                JA[i] = a; JB[i] = b; JX[i] = T.x; JY[i] = T.y;
                break;
            }
        }
    }
}

/* Make a random start R=sP, represented as ca P+cb Q, using Q=[n]P. */
static void random_start(u64 seed, u64 *ca, u64 *cb, u64 *x, u64 *y) {
    u64 state = seed;
    for (;;) {
        u64 s = rng_next(&state) % ORDER_R;
        if (s == 0) continue;
        u64 b = rng_next(&state) % ORDER_R;
        u64 a = rsub(s, rmul(b, SECRET_N));
        Point R = scalar_mul(s, base_P());
        if (!R.inf) {
            *ca = a; *cb = b; *x = R.x; *y = R.y;
            return;
        }
    }
}

static int verify_coeff_point(u64 ca, u64 cb, u64 x, u64 y) {
    Point T = point_add(scalar_mul(ca, base_P()), scalar_mul(cb, base_Q()));
    return !T.inf && T.x == x && T.y == y && on_curve(x, y);
}

/* -------------------- affine batch step -------------------- */
static void affine_batch_step(u64 *x, u64 *y, u64 *ca, u64 *cb, int W,
                              u64 *den, u64 *pref) {
    int jidx[1024];
    for (int i = 0; i < W; i++) {
        int j = jump_index(ca[i], cb[i]);
        jidx[i] = j;
        den[i] = fsub(x[i], JX[j]);
    }
    u64 acc = den[0];
    for (int i = 1; i < W; i++) {
        pref[i] = acc;
        acc = FMUL(acc, den[i]);
    }
    u64 iv = FINV(acc);
    for (int i = W - 1; i >= 0; i--) {
        u64 invden;
        if (i == 0) invden = iv;
        else {
            invden = FMUL(iv, pref[i]);
            iv = FMUL(iv, den[i]);
        }
        int j = jidx[i];
        u64 lam = FMUL(fsub(y[i], JY[j]), invden);
        u64 x3 = fsub(fsub(FSQR(lam), x[i]), JX[j]);
        u64 y3 = fsub(FMUL(lam, fsub(x[i], x3)), y[i]);
        x[i] = x3; y[i] = y3;
        ca[i] = radd(ca[i], JA[j]);
        cb[i] = radd(cb[i], JB[j]);
    }
}

/* -------------------- Jacobian mixed addition -------------------- */
/* madd-2007-bl: 7M + 4S, zero inversions. Returns 0 on H=0 (negligible). */
static int jac_madd(u64 *X1, u64 *Y1, u64 *Z1, u64 x2, u64 y2) {
    u64 Z1Z1 = FSQR(*Z1);
    u64 U2 = FMUL(x2, Z1Z1);
    u64 S2 = FMUL(FMUL(y2, *Z1), Z1Z1);
    u64 H = fsub(U2, *X1);
    if (H == 0) return 0;
    u64 HH = FSQR(H);
    u64 I = fadd(fadd(HH, HH), fadd(HH, HH));       /* 4*HH */
    u64 J = FMUL(H, I);
    u64 r = fadd(fsub(S2, *Y1), fsub(S2, *Y1));     /* 2*(S2-Y1) */
    u64 V = FMUL(*X1, I);
    u64 X3 = fsub(fsub(FSQR(r), J), fadd(V, V));
    u64 yterm = FMUL(r, fsub(V, X3));
    u64 ytwo = FMUL(fadd(*Y1, *Y1), J);
    u64 Y3 = fsub(yterm, ytwo);
    u64 Z3 = fsub(fsub(FSQR(fadd(*Z1, H)), Z1Z1), HH);
    *X1 = X3; *Y1 = Y3; *Z1 = Z3;
    return 1;
}

static int jac_step(u64 *X, u64 *Y, u64 *Z, u64 *ca, u64 *cb) {
    int j = jump_index(*ca, *cb);
    if (!jac_madd(X, Y, Z, JX[j], JY[j])) return 0;
    *ca = radd(*ca, JA[j]);
    *cb = radd(*cb, JB[j]);
    return 1;
}

static int jac_to_affine(u64 X, u64 Y, u64 Z, u64 *x, u64 *y) {
    if (Z == 0) return 0;
    u64 zinv = FINV(Z);
    u64 z2 = FSQR(zinv);
    u64 z3 = FMUL(z2, zinv);
    *x = FMUL(X, z2);
    *y = FMUL(Y, z3);
    return 1;
}

/* -------------------- verification of identical walks -------------------- */
static int do_verify(void) {
    field_init();
    init_jumps();
    if (fpow(to_mont(2), MODP - 1) != ONE) { fprintf(stderr, "field Euler check failed\n"); return 1; }
    for (int i = 0; i < NJ; i++) if (!on_curve(JX[i], JY[i])) { fprintf(stderr, "jump off curve\n"); return 1; }
    printf("field_euler_ok=1 jump_table_on_curve=%d\n", NJ);
    if (!point_equal(scalar_mul(SECRET_N, base_P()), base_Q())) {
        fprintf(stderr, "SECRET_N does not match I-006\n");
        return 1;
    }
    int grand = 0;
    for (int wi = 0; wi < NW_VALUES; wi++) {
        int W = W_VALUES[wi];
        int batches = (1000 + W - 1) / W;
        int ok = 0, total = 0;
        u64 *x = calloc((size_t)W, sizeof(u64));
        u64 *y = calloc((size_t)W, sizeof(u64));
        u64 *ca = calloc((size_t)W, sizeof(u64));
        u64 *cb = calloc((size_t)W, sizeof(u64));
        u64 *cx = calloc((size_t)W, sizeof(u64));
        u64 *cy = calloc((size_t)W, sizeof(u64));
        u64 *jca = calloc((size_t)W, sizeof(u64));
        u64 *jcb = calloc((size_t)W, sizeof(u64));
        u64 *jX = calloc((size_t)W, sizeof(u64));
        u64 *jY = calloc((size_t)W, sizeof(u64));
        u64 *jZ = calloc((size_t)W, sizeof(u64));
        u64 *den = calloc((size_t)W, sizeof(u64));
        u64 *pref = calloc((size_t)W, sizeof(u64));
        if (!x || !y || !ca || !cb || !cx || !cy || !jca || !jcb || !jX || !jY || !jZ || !den || !pref) {
            fprintf(stderr, "allocation failed\n"); return 1;
        }
        u64 state = UINT64_C(0x123456789abcdef0) ^ (u64)(W * 1009);
        for (int batch = 0; batch < batches; batch++) {
            int L = 4 + (int)(rng_next(&state) % 17);
            for (int i = 0; i < W; i++) {
                u64 ca0, cb0, x0, y0;
                random_start(rng_next(&state), &ca0, &cb0, &x0, &y0);
                if (!on_curve(x0, y0) || !verify_coeff_point(ca0, cb0, x0, y0)) {
                    fprintf(stderr, "start off curve or wrong coefficient relation\n"); return 1;
                }
                ca[i] = jca[i] = ca0;
                cb[i] = jcb[i] = cb0;
                x[i] = jX[i] = x0;
                y[i] = jY[i] = y0;
                jZ[i] = ONE;
            }
            for (int step = 0; step < L; step++) {
                affine_batch_step(x, y, ca, cb, W, den, pref);
                for (int i = 0; i < W; i++) {
                    if (!jac_step(&jX[i], &jY[i], &jZ[i], &jca[i], &jcb[i])) {
                        fprintf(stderr, "jac H=0 in verify\n"); return 1;
                    }
                }
            }
            for (int i = 0; i < W; i++) {
                u64 jx, jy;
                if (!jac_to_affine(jX[i], jY[i], jZ[i], &jx, &jy)) return 1;
                if (jx != x[i] || jy != y[i] || ca[i] != jca[i] || cb[i] != jcb[i]) {
                    fprintf(stderr, "walk mismatch W=%d batch=%d i=%d\n", W, batch, i); return 1;
                }
                if (!on_curve(x[i], y[i])) return 1;
                if (!verify_coeff_point(ca[i], cb[i], x[i], y[i])) return 1;
                ok++; total++;
            }
        }
        printf("verify W=%d trails=%d identical=%d\n", W, total, ok);
        grand += ok;
        free(x); free(y); free(ca); free(cb); free(cx); free(cy); free(jca); free(jcb);
        free(jX); free(jY); free(jZ); free(den); free(pref);
    }
    printf("verify_identical_walks=%d\n", grand);
    return grand >= 6000 ? 0 : 1;
}

/* -------------------- operation counting build -------------------- */
static void print_counts(void) {
    field_init(); init_jumps();
    u64 x[1024], y[1024], ca[1024], cb[1024], den[1024], pref[1024];
    u64 state = UINT64_C(0x99a55a55c33cc33c);
    for (int i = 0; i < 1024; i++) random_start(rng_next(&state), &ca[i], &cb[i], &x[i], &y[i]);
    for (int wi = 0; wi < NW_VALUES; wi++) {
        int W = W_VALUES[wi];
#ifdef COUNT_OPS
        g_mul = g_sqr = g_inv = 0;
#endif
        affine_batch_step(x, y, ca, cb, W, den, pref);
#ifdef COUNT_OPS
        printf("count affine W=%d total_mul=%llu total_sqr=%llu total_inv=%llu\n",
               W, g_mul, g_sqr, g_inv);
#endif
    }
#ifdef COUNT_OPS
    g_mul = g_sqr = g_inv = 0;
#endif
    u64 X=x[0],Y=y[0],Z=ONE,jca=ca[0],jcb=cb[0];
    jac_step(&X,&Y,&Z,&jca,&jcb);
#ifdef COUNT_OPS
    printf("count jacobian total_mul=%llu total_sqr=%llu total_inv=%llu\n", g_mul,g_sqr,g_inv);
#endif
#ifdef COUNT_OPS
    g_mul = g_sqr = g_inv = 0;
    u64 ax,ay;
    jac_to_affine(X,Y,Z,&ax,&ay);
    printf("count jac_to_affine total_mul=%llu total_sqr=%llu total_inv=%llu\n",g_mul,g_sqr,g_inv);
#endif
}

/* -------------------- timing -------------------- */
typedef struct {
    int threads;
    int W;
    u64 steps_per_thread;
    int use_jac;
    u64 seed;
    atomic_int ready;
    atomic_int go;
    int64_t wall_ns;
    atomic_uint_fast64_t checksum;
} BenchJob;

typedef struct {
    BenchJob *job;
    int tid;
} ThreadArg;

static inline double now_secs(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static void *bench_worker(void *vp) {
    ThreadArg *ta = (ThreadArg *)vp;
    BenchJob *job = ta->job;
    int W = job->W;
    int tid = ta->tid;
    size_t n = (size_t)job->threads * (size_t)W;
    u64 *x = calloc(n, sizeof(u64)), *y = calloc(n, sizeof(u64));
    u64 *ca = calloc(n, sizeof(u64)), *cb = calloc(n, sizeof(u64));
    u64 *den = calloc((size_t)(W ? W : 1), sizeof(u64));
    u64 *pref = calloc((size_t)(W ? W : 1), sizeof(u64));
    u64 *jX = calloc((size_t)(job->threads ? job->threads : 1), sizeof(u64));
    u64 *jY = calloc((size_t)(job->threads ? job->threads : 1), sizeof(u64));
    u64 *jZ = calloc((size_t)(job->threads ? job->threads : 1), sizeof(u64));
    if (!x || !y || !ca || !cb || !den || !pref || !jX || !jY || !jZ) {
        fprintf(stderr,"alloc failure\n"); exit(1);
    }
    if (job->use_jac) {
        u64 sx, sy;
        random_start(job->seed + (u64)tid * 7919, &ca[tid], &cb[tid], &sx, &sy);
        jX[tid]=sx; jY[tid]=sy; jZ[tid]=ONE;
    } else {
        u64 st = job->seed ^ (u64)(tid + 1) * UINT64_C(0x9e3779b97f4a7c15);
        for (int i = 0; i < W; i++) {
            random_start(rng_next(&st), &ca[tid*W+i], &cb[tid*W+i], &x[tid*W+i], &y[tid*W+i]);
        }
    }
    atomic_fetch_add_explicit(&job->ready, 1, memory_order_release);
    while (!atomic_load_explicit(&job->go, memory_order_acquire)) { }
    if (job->use_jac) {
        u64 X=jX[tid],Y=jY[tid],Z=jZ[tid], a=ca[tid],b=cb[tid];
        for (u64 it=0; it<job->steps_per_thread; it++) {
            if (!jac_step(&X,&Y,&Z,&a,&b)) { fprintf(stderr,"H=0 timing\n"); exit(1); }
        }
        jX[tid]=X;jY[tid]=Y;jZ[tid]=Z;ca[tid]=a;cb[tid]=b;
        atomic_fetch_xor_explicit(&job->checksum, mix64(X ^ mix64(Y) ^ mix64(Z)), memory_order_relaxed);
    } else {
        u64 batches = job->steps_per_thread / (u64)W;
        /* steps_per_thread must be divisible by W; chosen powers of two ensure it. */
        for (u64 it=0; it<batches; it++) {
            affine_batch_step(x + (size_t)tid*W, y + (size_t)tid*W,
                              ca + (size_t)tid*W, cb + (size_t)tid*W, W, den, pref);
        }
        for (int i=0;i<W;i++) {
            atomic_fetch_xor_explicit(&job->checksum, mix64(x[tid*W+i] ^ mix64(y[tid*W+i])), memory_order_relaxed);
        }
    }
    free(x);free(y);free(ca);free(cb);free(den);free(pref);free(jX);free(jY);free(jZ);
    return NULL;
}

static int run_bench(void) {
    field_init(); init_jumps();
    if (!point_equal(scalar_mul(SECRET_N, base_P()), base_Q())) {
        fprintf(stderr,"SECRET_N mismatch\n"); return 1;
    }
    const char *cfgnames[7] = {"affine_1","affine_4","affine_16","affine_64","affine_256","affine_1024","jacobian"};
    printf("mode,config,W,repeat,threads,steps_per_thread,total_steps,wall_sec,ns_per_step_per_thread,total_Msteps_per_s,checksum\n");
    fflush(stdout);
    for (int rep=0; rep<NREPS; rep++) {
        int order[7] = {0,1,2,3,4,5,6};
        u64 shseed = UINT64_C(0xdeadbeef1234) + (u64)rep*1009;
        for (int i=6;i>0;i--) { int j=(int)(rng_next(&shseed)%(u64)(i+1)); int t=order[i];order[i]=order[j];order[j]=t; }
        for (int oi=0; oi<7; oi++) {
            int cfg=order[oi];
            for (int mode=0; mode<2; mode++) { /* 0 single, 1 all-core */
                int threads = mode ? THREADS_ALL : 1;
                int use_jac = cfg==6;
                int W = use_jac ? 1 : W_VALUES[cfg];
                u64 steps = mode ? STEP_ALL : STEP_SINGLE;
                BenchJob job;
                memset(&job,0,sizeof(job));
                job.threads=threads; job.W=W; job.steps_per_thread=steps; job.use_jac=use_jac;
                job.seed=UINT64_C(0x13579bdf2468ace0) ^ ((u64)rep<<32) ^ (u64)cfg*977;
                atomic_init(&job.ready,0); atomic_init(&job.go,0); atomic_init(&job.checksum,0);
                pthread_t th[16]; ThreadArg args[16];
                for(int i=0;i<threads;i++){args[i].job=&job;args[i].tid=i; if(pthread_create(&th[i],NULL,bench_worker,&args[i])!=0){fprintf(stderr,"pthread_create failed\n");return 1;}}
                while(atomic_load_explicit(&job.ready,memory_order_acquire)<threads) { }
                double t0=now_secs();
                atomic_store_explicit(&job.go,1,memory_order_release);
                for(int i=0;i<threads;i++) pthread_join(th[i],NULL);
                double t1=now_secs();
                double wall=t1-t0;
                u64 totalsteps=steps*(u64)threads;
                double ns=wall*1e9/(double)steps;
                double rate=(double)totalsteps/wall/1e6;
                printf("%s,%s,%d,%d,%d,%" PRIu64 ",%" PRIu64 ",%.9f,%.6f,%.6f,%016" PRIx64 "\n",
                       mode?"all":"single",cfgnames[cfg],W,rep,threads,steps,totalsteps,wall,ns,rate,(u64)atomic_load(&job.checksum));
                fflush(stdout);
            }
        }
    }
    return 0;
}

static void measure_invcost(void) {
    field_init();
    u64 state = UINT64_C(0x0123456789abcdef);
    for (int rep=0; rep<NREPS; rep++) {
        u64 acc = 0;
        u64 x = state ^ (u64)rep;
        double t0 = now_secs();
        for (int i=0; i<100000; i++) {
            x = mix64(x);
            u64 inv = fpow(to_mont(x | 1), MODP - 2);
            acc ^= inv;
        }
        double t1 = now_secs();
        printf("inversion rep=%d n=100000 ns_per_inv=%.3f checksum=%016" PRIx64 "\n", rep, (t1-t0)*1e9/100000.0, acc);
        state ^= acc;
    }
}

int main(int argc, char **argv) {
    if (argc > 1 && !strcmp(argv[1], "verify")) return do_verify();
    if (argc > 1 && !strcmp(argv[1], "counts")) { print_counts(); return 0; }
    if (argc > 1 && !strcmp(argv[1], "bench")) return run_bench();
    if (argc > 1 && !strcmp(argv[1], "invcost")) { measure_invcost(); return 0; }
    fprintf(stderr, "usage: %s verify|counts|bench\n", argv[0]);
    return 64;
}
