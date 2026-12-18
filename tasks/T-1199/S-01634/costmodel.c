/*
 * T-1199: hardware cost model for one r-adding walk step on the 64-bit
 * prime field of I-006.  Field arithmetic uses Montgomery multiplication
 * with unsigned __int128.  Two coordinate systems are implemented:
 *   (a) affine, with Montgomery batch inversion over W walkers per batch;
 *   (b) Jacobian mixed addition with a fixed affine jump table.
 *
 * Walk definition (same for both engines): state (R,ca,cb) with
 * R = ca*P + cb*Q.  The jump index is a hash of the coefficient pair:
 * j = high 5 bits of (ca xor cb) * 0x9E3779B97F4A7C15, then
 * R <- R + S_j, ca <- ca + A_j (mod r), cb <- cb + B_j (mod r).
 * Using (ca,cb) makes the two coordinate engines follow exactly the same
 * walk without needing to normalize the Jacobian point at every step.
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <pthread.h>
#include <time.h>

typedef uint64_t u64;
typedef unsigned __int128 u128;

static const u64 P = 12620201406972129989ULL;
static const u64 CURVE_A = 12219958521592574080ULL;
static const u64 ORDER_R = 3155050351689503713ULL;
static const u64 PINV = 8885316666695140339ULL;   /* -P^{-1} mod 2^64 */
static const u64 R2 = 1832480336410216768ULL;     /* 2^128 mod P */
static const u64 PX = 6671379121773678327ULL, PY = 5722309271444333696ULL;
static const u64 QX = 11179451187766664815ULL, QY = 1355459523490938014ULL;
static const u64 HASH_MUL = 0x9E3779B97F4A7C15ULL;

#include "jump_table.h"

#ifdef COUNT_OPS
static u64 g_mul = 0, g_sqr = 0, g_inv = 0;
#define MM(a,b) (g_mul++, mont_mul((a),(b)))
#define SS(a)   (g_sqr++, mont_mul((a),(a)))
#define II(a)   (g_inv++, finv((a)))
#else
#define MM(a,b) mont_mul((a),(b))
#define SS(a)   mont_mul((a),(a))
#define II(a)   finv((a))
#endif

static inline u64 mont_mul(u64 a, u64 b) {
    u128 t = (u128)a * b;
    u64 m = (u64)t * PINV;
    u128 prod = (u128)m * P;
    u128 s = t + prod;
    int carry = (s < t);
    u128 hi = s >> 64;
    if (carry) hi += 5826542666737421627ULL; /* 2^64 mod P, compensates 128-bit overflow */
    while (hi >= P) hi -= P;
    return (u64)hi;
}

static inline u64 fadd(u64 a, u64 b) {
    u64 c = a + b;
    if (c < a || c >= P) c -= P;
    return c;
}
static inline u64 fsub(u64 a, u64 b) {
    return a >= b ? a - b : a + (P - b);
}
static inline u64 fmul(u64 a, u64 b) { return MM(a, b); }
static inline u64 fsqr(u64 a) { return SS(a); }
static inline u64 to_mont(u64 a) { return mont_mul(a, R2); }

static u64 finv(u64 a) {
    /* Fermat: a^(P-2), in Montgomery domain, raw (uncounted) field mults. */
    u64 res = to_mont(1), base = a, e = P - 2;
    while (e) {
        if (e & 1) res = mont_mul(res, base);
        base = mont_mul(base, base);
        e >>= 1;
    }
    return res;
}
static inline u64 fdiv(u64 a, u64 b) { return MM(a, finv(b)); }

/* ---------- simple affine EC arithmetic (setup and verification only) ---------- */
static int ec_add_affine(u64 x1, u64 y1, u64 x2, u64 y2, u64 *x3, u64 *y3) {
    /* inputs/outputs in Montgomery form; returns 0 if the result is infinity */
    u64 lam, n, d;
    if (x1 == x2) {
        if (fadd(y1, y2) == 0) return 0;
        n = fadd(MM(3, MM(x1, x1)), to_mont(CURVE_A));
        d = fadd(y1, y1);
    } else {
        n = fsub(y2, y1);
        d = fsub(x2, x1);
    }
    lam = MM(n, finv(d));
    u64 xx = fsub(fsub(fsqr(lam), x1), x2);
    u64 yy = fsub(MM(lam, fsub(x1, xx)), y1);
    *x3 = xx; *y3 = yy;
    return 1;
}

static int ec_mul_affine(u64 k, u64 x0, u64 y0, u64 *rx, u64 *ry) {
    u64 x = x0, y = y0, rx0 = 0, ry0 = 0; int have = 0;
    while (k) {
        if (k & 1) {
            if (!have) { rx0 = x; ry0 = y; have = 1; }
            else { u64 tx, ty; if (!ec_add_affine(rx0, ry0, x, y, &tx, &ty)) return 0; rx0 = tx; ry0 = ty; }
        }
        k >>= 1;
        if (!k) break;
        { u64 tx, ty; if (!ec_add_affine(x, y, x, y, &tx, &ty)) break; x = tx; y = ty; }
    }
    if (!have) return 0;
    *rx = rx0; *ry = ry0; return 1;
}

static u64 jx[32], jy[32];    /* jump points, Montgomery form */
static u64 jta[32], jtb[32]; /* coefficients mod r */
static u64 MONT_ONE;

static void init_tables(void) {
    MONT_ONE = to_mont(1);
    for (int i = 0; i < 32; i++) {
        jx[i] = to_mont(JT_X[i]);
        jy[i] = to_mont(JT_Y[i]);
        jta[i] = JT_A[i];
        jtb[i] = JT_B[i];
    }
}

static inline int jump_idx(u64 ca, u64 cb) {
    return (int)(((ca ^ cb) * HASH_MUL) >> 59);
}
static inline u64 radd(u64 a, u64 b) { /* add mod r, a,b < r */
    u64 c = a + b;
    if (c >= ORDER_R) c -= ORDER_R;
    return c;
}

/* ---------- (a) affine batch step for W walkers ---------- */
static void affine_batch_step(u64 *x, u64 *y, u64 *ca, u64 *cb, int W,
                              u64 *den, u64 *pref) {
    u64 acc = 0;
    for (int i = 0; i < W; i++) {
        int j = jump_idx(ca[i], cb[i]);
        u64 d = fsub(x[i], jx[j]);
        den[i] = d;
        if (i == 0) { pref[0] = MONT_ONE; acc = d; }
        else { pref[i] = acc; acc = fmul(acc, d); }
    }
    u64 iv = II(acc);
    for (int i = W - 1; i >= 0; i--) {
        u64 invi;
        if (i == 0) invi = iv;
        else { invi = fmul(iv, pref[i]); iv = fmul(iv, den[i]); }
        int j = jump_idx(ca[i], cb[i]);
        u64 lam = fmul(fsub(y[i], jy[j]), invi);
        u64 xx = fsub(fsub(fsqr(lam), x[i]), jx[j]);
        u64 yy = fsub(fmul(lam, fsub(x[i], xx)), y[i]);
        x[i] = xx; y[i] = yy;
        ca[i] = radd(ca[i], jta[j]);
        cb[i] = radd(cb[i], jtb[j]);
    }
}

/* ---------- (b) Jacobian mixed addition with affine step point ---------- */
static int jac_madd(u64 *X1, u64 *Y1, u64 *Z1, u64 x2, u64 y2) {
    u64 Z1Z1 = fsqr(*Z1);
    u64 U2 = fmul(x2, Z1Z1);
    u64 S2 = fmul(fmul(y2, *Z1), Z1Z1);
    u64 H = fsub(U2, *X1);
    if (H == 0) return 0;               /* doubling/infinity: caller handles */
    u64 HH = fsqr(H);
    u64 I = fadd(fadd(HH, HH), fadd(HH, HH));
    u64 J = fmul(H, I);
    u64 rr = fadd(fsub(S2, *Y1), fsub(S2, *Y1));
    u64 V = fmul(*X1, I);
    u64 X3 = fsub(fsub(fsqr(rr), J), fadd(V, V));
    u64 Y3 = fsub(fmul(rr, fsub(V, X3)), fmul(fadd(*Y1, *Y1), J));
    u64 Z3 = fsub(fsub(fsqr(fadd(*Z1, H)), Z1Z1), HH);
    *X1 = X3; *Y1 = Y3; *Z1 = Z3;
    return 1;
}

static int jac_step(u64 *X, u64 *Y, u64 *Z, u64 *ca, u64 *cb) {
    int j = jump_idx(*ca, *cb);
    if (!jac_madd(X, Y, Z, jx[j], jy[j])) return 0;
    *ca = radd(*ca, jta[j]);
    *cb = radd(*cb, jtb[j]);
    return 1;
}

static u64 to_affine_x(u64 X, u64 Z) { /* Montgomery x from Jacobian */
    return fmul(X, finv(fsqr(Z)));
}
static u64 to_affine_y(u64 Y, u64 Z) {
    return fmul(Y, finv(fmul(fsqr(Z), Z)));
}

/* ---------- deterministic RNG for starts and verification ---------- */
static u64 sm64(u64 z) {
    z += 0x9E3779B97F4A7C15ULL;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static int random_point(u64 seed, u64 *x, u64 *y, u64 *ca, u64 *cb) {
    u64 a = sm64(seed) % ORDER_R;
    u64 b = sm64(seed ^ 0xABCDEF0123456789ULL) % ORDER_R;
    u64 ax, ay, bx, by;
    if (!ec_mul_affine(a, to_mont(PX), to_mont(PY), &ax, &ay)) return 0;
    if (!ec_mul_affine(b, to_mont(QX), to_mont(QY), &bx, &by)) return 0;
    u64 rx, ry;
    if (!ec_add_affine(ax, ay, bx, by, &rx, &ry)) return 0;
    *x = rx; *y = ry; *ca = a; *cb = b;
    return 1;
}

/* ---------- verification: 1000 random trails, same endpoint ---------- */
static int verify_walks(int ntrials) {
    int ok = 0;
    for (int t = 0; t < ntrials; t++) {
        u64 x, y, ca, cb;
        if (!random_point(1234567 + 1000003ULL * (u64)t, &x, &y, &ca, &cb)) continue;
        u64 ax = x, ay = y, aca = ca, acb = cb;
        u64 JX = x, JY = y, JZ = MONT_ONE, jca = ca, jcb = cb;
        int L = 4 + (int)(sm64(9000001 + t) % 17);   /* 4..20 steps */
        int good = 1;
        for (int s = 0; s < L; s++) {
            u64 den[1], pref[1];
            affine_batch_step(&ax, &ay, &aca, &acb, 1, den, pref);
            if (!jac_step(&JX, &JY, &JZ, &jca, &jcb)) { good = 0; break; }
        }
        if (!good) continue;
        u64 jax = to_affine_x(JX, JZ), jay = to_affine_y(JY, JZ);
        if (ax == jax && ay == jay && aca == jca && acb == jcb) ok++;
    }
    printf("verify_identical_walks: %d / %d\n", ok, ntrials);
    return ok == ntrials;
}

/* ---------- counted operation totals ---------- */
static void counts(void) {
#ifdef COUNT_OPS
    /* affine counts for each W */
    for (int wi = 0; wi < 6; wi++) {
        static const int Ws[6] = {1,4,16,64,256,1024};
        int W = Ws[wi];
        u64 *x = malloc(W*sizeof(u64)), *y = malloc(W*sizeof(u64));
        u64 *ca = malloc(W*sizeof(u64)), *cb = malloc(W*sizeof(u64));
        u64 *den = malloc(W*sizeof(u64)), *pref = malloc(W*sizeof(u64));
        for (int i = 0; i < W; i++) {
            u64 X,Y,A,B; random_point(700000 + 9973ULL*(u64)wi + i, &X,&Y,&A,&B);
            x[i]=X; y[i]=Y; ca[i]=A; cb[i]=B;
        }
        g_mul = g_sqr = g_inv = 0;
        affine_batch_step(x,y,ca,cb,W,den,pref);
        printf("count_affine W=%d mul=%llu sqr=%llu inv=%llu steps=%d\n", W,
               (unsigned long long)g_mul,(unsigned long long)g_sqr,
               (unsigned long long)g_inv, W);
        free(x);free(y);free(ca);free(cb);free(den);free(pref);
    }
    /* Jacobian one step per walker, sum over e.g. 16 walkers */
    {
        int W = 16;
        u64 X[16],Y[16],Z[16],ca[16],cb[16];
        for (int i=0;i<W;i++){u64 a,b,c,d; random_point(800000+i,&a,&b,&c,&d); X[i]=a;Y[i]=b;Z[i]=MONT_ONE;ca[i]=c;cb[i]=d;}
        g_mul=g_sqr=g_inv=0;
        for (int i=0;i<W;i++) jac_step(&X[i],&Y[i],&Z[i],&ca[i],&cb[i]);
        printf("count_jacobian W=%d mul=%llu sqr=%llu inv=%llu steps=%d\n", W,
               (unsigned long long)g_mul,(unsigned long long)g_sqr,
               (unsigned long long)g_inv, W);
    }
#else
    printf("counts require -DCOUNT_OPS build\n");
#endif
}

/* ---------- timing ---------- */
static double now_sec(void) {
    struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9*(double)ts.tv_nsec;
}

typedef struct {
    int W, tid, nthreads, repeat;
    u64 target_steps;
    double elapsed;
    double cpu;
    u64 steps;
} targ2;

static void init_starts(u64 *x, u64 *y, u64 *ca, u64 *cb, int W) {
    /* deterministic start pool for timing: [i+1]P via repeated addition */
    u64 cx = to_mont(PX), cy = to_mont(PY);
    for (int i = 0; i < W; i++) {
        x[i] = cx; y[i] = cy; ca[i] = (u64)(i+1) % ORDER_R; cb[i] = 0;
        if (i + 1 < W) {
            u64 nx, ny;
            if (!ec_add_affine(cx, cy, to_mont(PX), to_mont(PY), &nx, &ny)) {
                /* practically never; skip by repeating */
                nx = cx; ny = cy;
            }
            cx = nx; cy = ny;
        }
    }
}

static void *affine_worker(void *arg) {
    targ2 *a = (targ2 *)arg;
    int W = a->W;
    u64 *x = malloc(W*sizeof(u64)), *y = malloc(W*sizeof(u64));
    u64 *ca = malloc(W*sizeof(u64)), *cb = malloc(W*sizeof(u64));
    u64 *den = malloc(W*sizeof(u64)), *pref = malloc(W*sizeof(u64));
    init_starts(x,y,ca,cb,W);
    u64 batches = a->target_steps / (u64)W;
    if (batches < 1) batches = 1;
    struct timespec c0, c1; clock_gettime(CLOCK_THREAD_CPUTIME_ID, &c0);
    double t0 = now_sec();
    for (u64 b = 0; b < batches; b++) affine_batch_step(x,y,ca,cb,W,den,pref);
    double t1 = now_sec();
    clock_gettime(CLOCK_THREAD_CPUTIME_ID, &c1);
    a->elapsed = t1 - t0;
    a->cpu = (double)(c1.tv_sec - c0.tv_sec) + 1e-9*(double)(c1.tv_nsec - c0.tv_nsec);
    a->steps = batches * (u64)W;
    free(x);free(y);free(ca);free(cb);free(den);free(pref);
    return NULL;
}

static void *jac_worker(void *arg) {
    targ2 *a = (targ2 *)arg;
    int W = a->W;
    u64 *X = malloc(W*sizeof(u64)), *Y = malloc(W*sizeof(u64)), *Z = malloc(W*sizeof(u64));
    u64 *ca = malloc(W*sizeof(u64)), *cb = malloc(W*sizeof(u64));
    u64 *sx = malloc(W*sizeof(u64)), *sy = malloc(W*sizeof(u64));
    init_starts(sx,sy,ca,cb,W);
    for (int i=0;i<W;i++){X[i]=sx[i];Y[i]=sy[i];Z[i]=MONT_ONE;}
    free(sx);free(sy);
    u64 batches = a->target_steps / (u64)W;
    if (batches < 1) batches = 1;
    struct timespec c0, c1; clock_gettime(CLOCK_THREAD_CPUTIME_ID, &c0);
    double t0 = now_sec();
    for (u64 b = 0; b < batches; b++) {
        for (int i = 0; i < W; i++) {
            if (!jac_step(&X[i], &Y[i], &Z[i], &ca[i], &cb[i])) {
                /* extremely rare doubling case: reset point to a fixed start */
                X[i]=to_mont(PX); Y[i]=to_mont(PY); Z[i]=MONT_ONE; ca[i]=1; cb[i]=0;
            }
        }
    }
    double t1 = now_sec();
    clock_gettime(CLOCK_THREAD_CPUTIME_ID, &c1);
    a->elapsed = t1 - t0;
    a->cpu = (double)(c1.tv_sec - c0.tv_sec) + 1e-9*(double)(c1.tv_nsec - c0.tv_nsec);
    a->steps = batches * (u64)W;
    free(X);free(Y);free(Z);free(ca);free(cb);
    return NULL;
}

/* run: mode = "affine" or "jac"; nthreads = 1 or 10; W; target_steps; repeat -> CSV line */
static void run_one(const char *mode, int nthreads, int W, u64 target_steps, int repeat) {
    pthread_t th[64]; targ2 args[64];
    double t0 = now_sec();
    for (int t = 0; t < nthreads; t++) {
        args[t] = (targ2){W, t, nthreads, repeat, target_steps, 0.0, 0.0, 0};
        int r = pthread_create(&th[t], NULL, strcmp(mode,"affine")==0 ? affine_worker : jac_worker, &args[t]);
        if (r) { fprintf(stderr,"pthread_create failed\n"); exit(1); }
    }
    for (int t = 0; t < nthreads; t++) pthread_join(th[t], NULL);
    double t1 = now_sec();
    u64 total = 0; double wall = t1 - t0; double cpu = 0;
    for (int t = 0; t < nthreads; t++) { total += args[t].steps; cpu += args[t].cpu; }
    printf("%s,%d,%d,%d,%llu,%.6f,%.3f,%.3f\n", mode, nthreads, W, repeat,
           (unsigned long long)total, wall, (double)wall*1e9*(double)nthreads/(double)total,
           cpu*1e9/(double)total);
    fflush(stdout);
}

int main(int argc, char **argv) {
    init_tables();
    if (argc >= 2 && strcmp(argv[1], "verify") == 0) {
        int n = argc >= 3 ? atoi(argv[2]) : 1000;
        return verify_walks(n) ? 0 : 1;
    }
    if (argc >= 2 && strcmp(argv[1], "counts") == 0) { counts(); return 0; }
    if (argc >= 2 && strcmp(argv[1], "bench") == 0) {
        /* bench MODE THREADS W REPEATS TARGET_STEPS */
        const char *mode = argv[2];
        int threads = atoi(argv[3]);
        int W = atoi(argv[4]);
        int reps = atoi(argv[5]);
        u64 target = argc >= 7 ? strtoull(argv[6], 0, 10) : 5000000ULL;
        for (int r = 0; r < reps; r++) run_one(mode, threads, W, target, r);
        return 0;
    }
    if (argc >= 2 && strcmp(argv[1], "invcost") == 0) {
        /* average ns of one finv on a deterministic value (not counted) */
        int reps = argc >= 3 ? atoi(argv[2]) : 10;
        u64 a = to_mont(1234567); double tot = 0;
        for (int r = 0; r < reps; r++) {
            double t0 = now_sec(); u64 v = a;
            for (int i = 0; i < 2000; i++) v = finv(v);
            double t1 = now_sec(); tot += t1 - t0;
            if (v == 0) printf("x");
        }
        printf("invcost reps=%d ns_per_inv=%.2f\n", reps, tot*1e9/(2000.0*reps));
        return 0;
    }
    fprintf(stderr, "usage: %s verify [n] | counts | bench affine|jac THREADS W REPS [STEPS] | invcost [reps]\n", argv[0]);
    return 1;
}
