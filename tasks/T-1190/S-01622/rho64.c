// Parallel distinguished-point r-adding Pollard rho for the public synthetic 64-bit instance I-006.
// Build: cc -O3 -pthread -o rho64 rho64.c      Run: ./rho64 [threads] [dp_bits] [seed]
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <pthread.h>
#include <time.h>

typedef uint64_t u64;
typedef unsigned __int128 u128;

static const u64 PP = 12620201406972129989ULL;
static const u64 CA = 12219958521592574080ULL;
static const u64 CB = 1278488562713691084ULL;
static const u64 RR = 3155050351689503713ULL;
static const u64 PX = 6671379121773678327ULL, PY = 5722309271444333696ULL;
static const u64 QX = 11179451187766664815ULL, QY = 1355459523490938014ULL;

#define NSTEP 32
#define WALK 256

static inline u64 mm(u64 a, u64 b) { return (u64)((u128)a * b % PP); }
static inline u64 ad(u64 a, u64 b) { u64 c = a + b; if (c < a || c >= PP) c -= PP; return c; }
static inline u64 sb(u64 a, u64 b) { return a >= b ? a - b : a + (PP - b); }
static u64 pw(u64 a, u64 e) { u64 r = 1; while (e) { if (e & 1) r = mm(r, a); a = mm(a, a); e >>= 1; } return r; }
static inline u64 inv(u64 a) { return pw(a, PP - 2); }
static inline u64 mr(u64 a, u64 b) { return (u64)((u128)a * b % RR); }
static inline u64 ar(u64 a, u64 b) { u64 c = a + b; if (c >= RR) c -= RR; return c; }  // a,b < RR < 2^62
static u64 pwr(u64 a, u64 e) { u64 r = 1; while (e) { if (e & 1) r = mr(r, a); a = mr(a, a); e >>= 1; } return r; }

typedef struct { u64 x, y; int inf; } pt;

static pt padd(pt A, pt B) {
    if (A.inf) return B;
    if (B.inf) return A;
    u64 l;
    if (A.x == B.x) {
        if (ad(A.y, B.y) == 0) { pt o = {0, 0, 1}; return o; }
        u64 num = ad(mm(3, mm(A.x, A.x)), CA);
        l = mm(num, inv(ad(A.y, A.y)));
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

static pt P0, Q0;
static u64 sa[NSTEP], sbb[NSTEP];
static pt S[NSTEP];

// distinguished point table
#define TBITS 22
typedef struct { u64 x, y, a, b; int used; } ent;
static ent *tab;
static pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;
static volatile int found = 0;
static u64 answer = 0;
static u64 ndp = 0, ntrails = 0, nfail = 0;
static int DPB = 20;
static u64 total_steps = 0;

static u64 rng_next(u64 *s) { u64 x = *s; x ^= x << 13; x ^= x >> 7; x ^= x << 17; *s = x; return x; }

static u64 invr(u64 a) { return pwr(a % RR, RR - 2); }

static int try_k(u64 k) {
    pt R = pmul(k, P0);
    return !R.inf && R.x == Q0.x && R.y == Q0.y;
}

static void collide(u64 a1, u64 b1, u64 a2, u64 b2) {
    u64 db = (b1 + RR - b2) % RR;
    if (db) {
        u64 k = mr((a2 + RR - a1) % RR, invr(db));
        if (try_k(k)) { answer = k; found = 1; return; }
    }
    u64 sbv = (b1 + b2) % RR;
    if (sbv) {
        u64 k = mr((RR - (a1 + a2) % RR) % RR, invr(sbv));
        if (try_k(k)) { answer = k; found = 1; return; }
    }
    nfail++;
}

static void submit_dp(u64 x, u64 y, u64 a, u64 b) {
    pthread_mutex_lock(&mu);
    ndp++;
    u64 h = (x * 0x9E3779B97F4A7C15ULL) >> (64 - TBITS);
    for (;;) {
        ent *e = &tab[h];
        if (!e->used) { e->used = 1; e->x = x; e->y = y; e->a = a; e->b = b; break; }
        if (e->x == x) {
            if (!(e->a == a && e->b == b)) collide(e->a, e->b, a, b);
            break;
        }
        h = (h + 1) & ((1ULL << TBITS) - 1);
    }
    pthread_mutex_unlock(&mu);
}

typedef struct { int id; u64 seed; u64 steps; u64 trails; } targ;

static void start_walker(u64 *rs, u64 *x, u64 *y, u64 *a, u64 *b) {
    for (;;) {
        u64 a0 = rng_next(rs) % RR, b0 = rng_next(rs) % RR;
        pt R = padd(pmul(a0, P0), pmul(b0, Q0));
        if (R.inf) continue;
        *x = R.x; *y = R.y; *a = a0; *b = b0;
        return;
    }
}

static void *worker(void *arg) {
    targ *t = (targ *)arg;
    u64 rs = t->seed * 0x2545F4914F6CDD1DULL + 12345;
    for (int i = 0; i < 10; i++) rng_next(&rs);
    static __thread u64 X[WALK], Y[WALK], A[WALK], B[WALK], L[WALK], D[WALK], PR[WALK];
    static __thread int J[WALK], Z[WALK];
    u64 mask = (1ULL << DPB) - 1, maxlen = 20ULL << DPB;
    for (int i = 0; i < WALK; i++) { start_walker(&rs, &X[i], &Y[i], &A[i], &B[i]); L[i] = 0; t->trails++; }
    u64 local = 0;
    while (!found) {
        // one step for all walkers with batch inversion
        u64 acc = 1;
        for (int i = 0; i < WALK; i++) {
            u64 h = X[i] * 0x9E3779B97F4A7C15ULL;
            J[i] = (int)(h >> 59);
            u64 dx = sb(S[J[i]].x, X[i]);
            Z[i] = (dx == 0);
            if (Z[i]) dx = 1;
            D[i] = dx;
            PR[i] = acc;
            acc = mm(acc, dx);
        }
        u64 iv = inv(acc);
        for (int i = WALK - 1; i >= 0; i--) {
            u64 inv_i = mm(iv, PR[i]);
            iv = mm(iv, D[i]);
            if (Z[i]) { start_walker(&rs, &X[i], &Y[i], &A[i], &B[i]); L[i] = 0; t->trails++; continue; }
            int j = J[i];
            u64 l = mm(sb(S[j].y, Y[i]), inv_i);
            u64 x3 = sb(sb(mm(l, l), X[i]), S[j].x);
            u64 y3 = sb(mm(l, sb(X[i], x3)), Y[i]);
            X[i] = x3; Y[i] = y3;
            A[i] = ar(A[i], sa[j]); B[i] = ar(B[i], sbb[j]);
            L[i]++;
            if ((((X[i] * 0xD6E8FEB86659FD93ULL) >> 20) & mask) == 0) {
                submit_dp(X[i], Y[i], A[i], B[i]);
                start_walker(&rs, &X[i], &Y[i], &A[i], &B[i]); L[i] = 0; t->trails++;
                continue;
            }
            if (L[i] > maxlen) { start_walker(&rs, &X[i], &Y[i], &A[i], &B[i]); L[i] = 0; t->trails++; }
        }
        local += WALK;
        t->steps = local;
    }
    return NULL;
}

int main(int argc, char **argv) {
    int nth = argc > 1 ? atoi(argv[1]) : 8;
    DPB = argc > 2 ? atoi(argv[2]) : 20;
    u64 seed = argc > 3 ? strtoull(argv[3], 0, 10) : 1;
    P0.x = PX; P0.y = PY; P0.inf = 0; Q0.x = QX; Q0.y = QY; Q0.inf = 0;
    // sanity: points on curve and order r
    if (sb(mm(PY, PY), ad(mm(mm(PX, PX), PX), ad(mm(CA, PX), CB))) != 0) { puts("P not on curve"); return 2; }
    if (sb(mm(QY, QY), ad(mm(mm(QX, QX), QX), ad(mm(CA, QX), CB))) != 0) { puts("Q not on curve"); return 2; }
    if (!pmul(RR, P0).inf || !pmul(RR, Q0).inf) { puts("P or Q does not have order dividing r"); return 2; }
    u64 rs = seed * 7919 + 17;
    for (int i = 0; i < NSTEP; i++) {
        sa[i] = rng_next(&rs) % RR; sbb[i] = rng_next(&rs) % RR;
        S[i] = padd(pmul(sa[i], P0), pmul(sbb[i], Q0));
    }
    tab = calloc(1ULL << TBITS, sizeof(ent));
    pthread_t th[64]; targ ta[64];
    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);
    for (int i = 0; i < nth; i++) { ta[i].id = i; ta[i].seed = seed * 1000 + i + 1; ta[i].steps = 0; ta[i].trails = 0; pthread_create(&th[i], 0, worker, &ta[i]); }
    // progress
    while (!found) {
        struct timespec ts = {5, 0}; nanosleep(&ts, 0);
        u64 s = 0; for (int i = 0; i < nth; i++) s += ta[i].steps;
        clock_gettime(CLOCK_MONOTONIC, &t1);
        double el = (t1.tv_sec - t0.tv_sec) + (t1.tv_nsec - t0.tv_nsec) / 1e9;
        fprintf(stderr, "t=%.0fs steps=%llu (%.3g/s) dps=%llu failed_collisions=%llu T/sqrt(r)=%.3f\n", el, (unsigned long long)s, s / el, (unsigned long long)ndp, (unsigned long long)nfail, s / 1.7761e9);
    }
    for (int i = 0; i < nth; i++) pthread_join(th[i], 0);
    clock_gettime(CLOCK_MONOTONIC, &t1);
    double el = (t1.tv_sec - t0.tv_sec) + (t1.tv_nsec - t0.tv_nsec) / 1e9;
    u64 s = 0, tr = 0; for (int i = 0; i < nth; i++) { s += ta[i].steps; tr += ta[i].trails; }
    printf("{\"k\":\"%llu\",\"verified\":%d,\"steps\":%llu,\"wall_s\":%.1f,\"throughput\":%.4g,\"dp_bits\":%d,\"trails\":%llu,\"dps\":%llu,\"threads\":%d,\"T_over_sqrt_r\":%.4f}\n",
           (unsigned long long)answer, try_k(answer), (unsigned long long)s, el, s / el, DPB, (unsigned long long)tr, (unsigned long long)ndp, nth, s / 1.776113e9);
    return 0;
}
