/* bench1617.c — G6 class walk trail-cap x J factorial experiment (T-1617).
 * Fresh engine. Curve parameters are public data from the certified T-1566
 * curve set (44/48-bit j=0 curves y^2 = x^3+b, prime order r, cofactor 1).
 *
 * Protocol (matching the prior G6 class-walk tasks):
 *  - canonical class rep: x_can = min(x, beta*x, beta^2*x) as integers,
 *    y_can = min(y, p-y); unit s*lam^i folded into coefficients mod r.
 *  - jump index: top log2(J) bits of mulhi64(x_can, GOLDEN) (hash rule).
 *  - DP-continuing walk: if low DB bits of x_can are 0, store (x_can -> a,b)
 *    in an open-addressing table, then continue from that point.
 *  - DP class collision -> k = (a1-a2)/(b2-b1) mod r; accept only if [k]P=Q.
 *  - cycle escape lags 2..4: if x_can repeats at lag l in {2,3,4}, count a
 *    lag-l event and force next index = splitmix(x_can, esc count) % J.
 *  - trail cap C*2^DB steps per walker, then restart with fresh start
 *    (DP table persists; restart Shamir setups NOT counted as additions).
 *  - instance censored at 16*sqrt(r) additions.
 *
 * Usage: bench1617 <bits> <capmult> <J> <first> <count> [threads]
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <pthread.h>
static FILE *dbgfp=NULL;
#include "curves.h"
#include "instances.h"

typedef unsigned __int128 u128;
typedef uint64_t u64;
#define GOLDEN 0x9E3779B97F4A7C15ULL
#define WALKERS 16
#define GLOBAL_CAP 16.0
#define TBITS 19
#define TSIZE ((size_t)1 << TBITS)
#define SENT (~0ULL)

static inline u64 mulmod64(u64 a, u64 b, u64 m) { return (u64)(((u128)a * b) % m); }
static inline u64 mulhi64(u64 a, u64 b) { return (u64)(((u128)a * b) >> 64); }
static u64 powmod(u64 a, u64 e, u64 m) {
    u64 r = 1; a %= m;
    while (e) { if (e & 1) r = mulmod64(r, a, m); a = mulmod64(a, a, m); e >>= 1; }
    return r;
}
static u64 isqrt64(u64 n) {
    if (!n) return 0;
    u64 x = n, y = (x + 1) / 2;
    while (y < x) { x = y; y = (x + n / x) / 2; }
    return x;
}
static inline u64 splitmix(u64 s) {
    s += GOLDEN;
    s = (s ^ (s >> 30)) * 0xBF58476D1CE4E5B9ULL;
    s = (s ^ (s >> 27)) * 0x94D049BB133111EBULL;
    return s ^ (s >> 31);
}
static inline u64 rng_next(u64 *st) { *st = splitmix(*st); return *st; }

typedef struct { u64 x, y; } Pt;
static int g_mode = 1;

/* affine add on y^2 = x^3 + b, p prime; ok=0 on infinity */
static inline Pt ec_add1(u64 p, Pt A, Pt B, int *ok) {
    Pt R; *ok = 1;
    u64 dx = (B.x + p - A.x) % p;
    u64 dy = (B.y + p - A.y) % p;
    u64 m;
    if (dx == 0) {
        if ((A.y + p - B.y) % p != 0) { *ok = 0; return R; } /* A = -B or A==B? */
        if (A.y == 0) { *ok = 0; return R; }
        u64 inv = powmod((2 * A.y) % p, p - 2, p);
        m = mulmod64((mulmod64(A.x, A.x, p) * 3) % p, inv, p);
    } else {
        m = mulmod64(dy, powmod(dx, p - 2, p), p);
    }
    u64 x3 = (mulmod64(m, m, p) + 2 * p - A.x - B.x) % p;
    R.x = x3;
    R.y = (mulmod64(m, (A.x + p - x3) % p, p) + p - A.y) % p;
    return R;
}
/* caller guarantees distinct points with dx != 0 (batch path) */
static inline Pt ec_add_distinct(u64 p, Pt A, Pt B, u64 inv, Pt *out) {
    u64 dx = (B.x + p - A.x) % p;
    u64 dy = (B.y + p - A.y) % p;
    u64 m = mulmod64(dy, inv, p);
    u64 x3 = (mulmod64(m, m, p) + 2 * p - A.x - B.x) % p;
    out->x = x3;
    out->y = (mulmod64(m, (A.x + p - x3) % p, p) + p - A.y) % p;
    (void)dx;
}
static Pt ec_mul_pt(u64 p, u64 k, Pt T) {
    Pt R = T; int inf = 1;
    while (k) {
        if (k & 1) {
            if (inf) { R = T; inf = 0; }
            else { int ok; R = ec_add1(p, R, T, &ok); if (!ok) inf = 1; }
        }
        k >>= 1;
        if (k) { int ok; T = ec_add1(p, T, T, &ok); if (!ok) { R.x = SENT; R.y = 0; inf = 1; break; } }
    }
    return R;
}
/* a*Pp + b*Qp by simultaneous double-and-add (binary method) */
static Pt ec_shamir(u64 p, u64 a, u64 b, Pt Pp, Pt Qp) {
    Pt S = {0, 0};
    int f = 1;
    u64 ka = a, kb = b;
    Pt Ta = Pp, Tb = Qp;
    while (ka || kb) {
        if (ka & 1) { if (f) { S = Ta; f = 0; } else { int ok; S = ec_add1(p, S, Ta, &ok); if (!ok) f = 1; } }
        if (kb & 1) { if (f) { S = Tb; f = 0; } else { int ok; S = ec_add1(p, S, Tb, &ok); if (!ok) f = 1; } }
        ka >>= 1; kb >>= 1;
        if (ka || kb) {
            int ok1 = 1, ok2 = 1;
            Ta = ec_add1(p, Ta, Ta, &ok1); Tb = ec_add1(p, Tb, Tb, &ok2);
            if (!ok1 || !ok2) break;
        }
    }
    return S;
}

typedef struct {
    u64 p, b, r, beta, beta2, lam, lam2;
    Pt P, Q;
    u64 sqrtr;
    int DB;
    u64 *tk, *ta, *tb;
    Pt *S; u64 *Sa, *Sb;
} Env;

typedef struct {
    Pt w;        /* current canonical point */
    u64 a, b;    /* canonical member coefficients mod r */
    u64 hist[4]; /* hist[3] most recent x_can */
    u64 esc, trail, rng;
} Walker;

typedef struct {
    Env env;
    int mode; /* 0 = rand (random-position restart), 1 = contin (position-preserving) */
    int capmult, Jbits;
    u64 J;
    u64 adds, cyc2, cyc3, cyc4, capped, restarts, dphits, escapes, colls, pairhits, lag1;
    int solved, censored, invok, ringpos;
    u64 k, gesc, ring[8][6];
} Run;

/* soft epoch reset: position and coefficients preserved (contin mode) */
static void walker_soft(Run *R, Walker *wk) {
    wk->hist[0] = wk->hist[1] = wk->hist[2] = wk->hist[3] = SENT;
    wk->esc = 0; wk->trail = 0;
    R->capped++;
}
/* hard restart: fresh random start (rand mode) */
static void walker_restart(Run *R, Walker *wk, Env *E) {
    u64 r = E->r;
    u64 a = rng_next(&wk->rng) % r, b = rng_next(&wk->rng) % r;
    Pt w = ec_mul_pt(E->p, a, E->P);
    w = ec_add1(E->p, w, ec_mul_pt(E->p, b, E->Q), &(int){1});
    wk->a = a; wk->b = b; wk->w = w;
    wk->hist[0] = wk->hist[1] = wk->hist[2] = wk->hist[3] = SENT;
    wk->esc = 0; wk->trail = 0;
    R->restarts++;
}

static inline void canonicalize(Walker *w, Env *E) {
    u64 p = E->p;
    u64 xi = w->w.x;
    u64 x2 = mulmod64(xi, E->beta, p);
    u64 x3 = mulmod64(xi, E->beta2, p);
    int bi = 0; u64 xc = xi;
    if (x2 < xc) { xc = x2; bi = 1; }
    if (x3 < xc) { xc = x3; bi = 2; }
    u64 y = w->w.y;
    u64 ny = (p - y) % p;
    int s = ny < y ? -1 : 1;
    u64 lp = bi == 0 ? 1 : (bi == 1 ? E->lam : E->lam2);
    if (s < 0) lp = (E->r - lp) % E->r;
    w->a = mulmod64(lp, w->a, E->r);
    w->b = mulmod64(lp, w->b, E->r);
    w->w.x = xc;
    w->w.y = s < 0 ? ny : y;
}

static void batch_step(Run *R, Walker *wk, Env *E) {
    u64 p = E->p, r = E->r;
    u64 dbmask = ((u64)1 << E->DB) - 1;
    u64 d[WALKERS], inv[WALKERS], pref[WALKERS + 1];
    int idxs[WALKERS];
    Pt Sj[WALKERS];

    for (int i = 0; i < WALKERS; i++) {
        Walker *w = &wk[i];
        if (dbgfp && !R->invok && ((R->adds + i) & 0xFFFF) == 0) {
            Pt chk = ec_shamir(p, w->a, w->b, E->P, E->Q);
            if (chk.x != w->w.x || chk.y != w->w.y) {
                R->invok = 2;
                fprintf(dbgfp, "PRECANONFAIL adds=%llu a=%llu b=%llu px=%llu py=%llu chkx=%llu chky=%llu\n",
                    (unsigned long long)R->adds,(unsigned long long)w->a,(unsigned long long)w->b,
                    (unsigned long long)w->w.x,(unsigned long long)w->w.y,(unsigned long long)chk.x,(unsigned long long)chk.y);
                for (int k = 0; k < 8; k++) {
                    int s = (R->ringpos + k) & 7;
                    fprintf(dbgfp, "HIST[%d] adds=%llu idx=%d x=%llu y=%llu a=%llu b=%llu\n", s,
                        (unsigned long long)R->ring[s][0], (int)R->ring[s][1],
                        (unsigned long long)R->ring[s][2], (unsigned long long)R->ring[s][3],
                        (unsigned long long)R->ring[s][4], (unsigned long long)R->ring[s][5]);
                }
            }
        }
        canonicalize(w, E);
        u64 xc = w->w.x;
        int lag = 0;
        for (int l = 1; l <= 3; l++) {
            if (w->hist[4 - l] == xc) { lag = l; break; }
        }
        if (lag == 1) R->lag1++;
        else if (lag == 2) R->cyc2++;
        else if (lag == 3) R->cyc3++;
        else if (lag == 4) R->cyc4++;
        int idx0 = (int)(((u64)((u128)xc * GOLDEN)) >> (64 - R->Jbits)); /* low64 product, top Jbits (T-1566 hash rule) */
        int fi = -1;
        if (lag) {
            /* escape: idx+1 (walker-independent, T-1566 rule) */
            fi = (idx0 + 1) & ((int)R->J - 1);
            w->esc++;
            R->gesc++;
            R->escapes++;
            if (dbgfp) fprintf(dbgfp, "TR x=%llu lag=%d fi=%d escw=%d wn=%d\n", (unsigned long long)xc, lag, fi, (int)((w->esc - 1) >> 3), i);
        }
        if ((xc & dbmask) == 0) {
            R->dphits++;
            if (dbgfp) fprintf(dbgfp, "DP x=%llu wn=%d a=%llu b=%llu adds=%llu\n", (unsigned long long)xc, i, (unsigned long long)w->a, (unsigned long long)w->b, (unsigned long long)R->adds);
            size_t hpos = (size_t)(splitmix(xc) & (TSIZE - 1));
            int found = 0;
            while (E->tk[hpos]) {
                if (E->tk[hpos] - 1 == xc) {
                    found = 1;
                    u64 a1 = E->ta[hpos], b1 = E->tb[hpos];
                    if (!(a1 == w->a && b1 == w->b)) { R->colls++; }
                    if (!(a1 == w->a && b1 == w->b) && !R->solved) {
                        u64 num = (a1 + r - w->a) % r;
                        u64 den = (w->b + r - b1) % r;
                        if (den) {
                            u64 kc = mulmod64(num, powmod(den, r - 2, r), r);
                            Pt chk = ec_mul_pt(p, kc, E->P);
                            if (chk.x == E->Q.x && chk.y == E->Q.y) {
                                R->solved = 1; R->k = kc;
                            }
                        }
                    }
                    break;
                }
                hpos = (hpos + 1) & (TSIZE - 1);
            }
            if (!found && !R->solved) {
                while (E->tk[hpos]) hpos = (hpos + 1) & (TSIZE - 1);
                E->tk[hpos] = xc + 1;
                E->ta[hpos] = w->a;
                E->tb[hpos] = w->b;
            }
        }
        w->hist[0] = w->hist[1]; w->hist[1] = w->hist[2]; w->hist[2] = w->hist[3];
        w->hist[3] = xc;
        idxs[i] = fi >= 0 ? fi : idx0;
        Sj[i] = E->S[idxs[i]];
    }
    { int eqc=0; for(int i=0;i<WALKERS;i++) for(int j=i+1;j<WALKERS;j++) if (wk[i].w.x==wk[j].w.x && wk[i].a!=wk[j].a) eqc++;
      if (eqc) R->pairhits += eqc; }
    /* batch inversion of denominators */
    pref[0] = 1;
    int bad[WALKERS] = {0};
    for (int i = 0; i < WALKERS; i++) {
        u64 dx = (Sj[i].x + p - wk[i].w.x) % p;
        if (dx == 0) { dx = 1; bad[i] = 1; }
        d[i] = dx;
        pref[i + 1] = mulmod64(pref[i], dx, p);
    }
    /* Montgomery batch inversion: suf = (d0..di)^-1 walking down */
    u64 suf = powmod(pref[WALKERS], p - 2, p);
    for (int i = WALKERS - 1; i >= 0; i--) {
        inv[i] = mulmod64(suf, pref[i], p); /* (d0..di)^-1 * (d0..d_{i-1}) = 1/di */
        suf = mulmod64(suf, d[i], p);
    }
    for (int i = 0; i < WALKERS; i++) {
        Walker *w = &wk[i];
        if (bad[i]) {
            /* W + S_j = O (same x): class stays; move to the negative member */
            w->a = (r - w->a) % r;
            w->b = (r - w->b) % r;
            w->w.y = (p - w->w.y) % p;
            R->adds++;
            w->trail++;
        } else {
            Pt nw;
            if (dbgfp && i == 0) {
                int s = R->ringpos & 7;
                R->ring[s][0] = R->adds; R->ring[s][1] = idxs[i];
                R->ring[s][2] = w->w.x; R->ring[s][3] = w->w.y;
                R->ring[s][4] = w->a; R->ring[s][5] = w->b;
                R->ringpos++;
                if (((R->adds + 1) & 0x3FF) == 0 && !R->invok) {
                    Pt chk = ec_shamir(p, w->a, w->b, E->P, E->Q);
                    if (chk.x != w->w.x || chk.y != w->w.y) {
                        R->invok = 1;
                        fprintf(dbgfp, "INVFAIL adds=%llu a=%llu b=%llu px=%llu py=%llu chkx=%llu chky=%llu\n",
                            (unsigned long long)R->adds,(unsigned long long)w->a,(unsigned long long)w->b,
                            (unsigned long long)w->w.x,(unsigned long long)w->w.y,(unsigned long long)chk.x,(unsigned long long)chk.y);
                        for (int q = 0; q < 8; q++) {
                            int s2 = (R->ringpos + q) & 7;
                            fprintf(dbgfp, "HIST[%d] adds=%llu idx=%d x=%llu y=%llu a=%llu b=%llu\n", s2,
                                (unsigned long long)R->ring[s2][0], (int)R->ring[s2][1],
                                (unsigned long long)R->ring[s2][2], (unsigned long long)R->ring[s2][3],
                                (unsigned long long)R->ring[s2][4], (unsigned long long)R->ring[s2][5]);
                        }
                    }
                }
            }
            ec_add_distinct(p, w->w, Sj[i], inv[i], &nw);
            w->w = nw;
            w->a = (w->a + E->Sa[idxs[i]]) % r;
            w->b = (w->b + E->Sb[idxs[i]]) % r;
            if (dbgfp && i == 0 && R->adds < 40)
                fprintf(dbgfp, "STEP adds=%llu idx=%d inv=%llu x3=%llu y3=%llu a=%llu b=%llu\n",
                    (unsigned long long)R->adds, idxs[i], (unsigned long long)inv[i],
                    (unsigned long long)nw.x, (unsigned long long)nw.y,
                    (unsigned long long)w->a, (unsigned long long)w->b);
            R->adds++;
            w->trail++;
        }
        if (w->trail >= (u64)R->capmult << E->DB) {
            if (R->mode) walker_soft(R, w);
            else { R->capped--; R->restarts++; walker_restart(R, w, E); R->capped++; }
        }
    }
}

static void run_instance(const Inst *inst, const Curve *cv, int capmult, int J, Run *R) {
    Env *E = &R->env;
    memset(R, 0, sizeof(*R));
    R->mode = g_mode;
    R->capmult = capmult;
    R->J = (u64)J;
    R->Jbits = 0; while ((1 << R->Jbits) < J) R->Jbits++;
    E->p = cv->p; E->b = cv->b; E->r = cv->r;
    E->beta = cv->beta; E->beta2 = mulmod64(cv->beta, cv->beta, cv->p);
    E->lam = cv->lam; E->lam2 = mulmod64(cv->lam, cv->lam, cv->r);
    E->P.x = cv->P[0]; E->P.y = cv->P[1];
    E->Q.x = inst->Q[0]; E->Q.y = inst->Q[1];
    E->sqrtr = isqrt64(cv->r);
    E->DB = inst->bits == 44 ? 10 : (inst->bits == 48 ? 12 : 6);
    E->tk = calloc(TSIZE, sizeof(u64));
    E->ta = calloc(TSIZE, sizeof(u64));
    E->tb = calloc(TSIZE, sizeof(u64));
    E->S = malloc(sizeof(Pt) * (size_t)J);
    E->Sa = malloc(sizeof(u64) * (size_t)J);
    E->Sb = malloc(sizeof(u64) * (size_t)J);
    u64 st = splitmix(inst->seed ^ 0xA5A5A5A5A5A5A5A5ULL);
    for (int j = 0; j < J; j++) {
        u64 a = rng_next(&st) % E->r, b = rng_next(&st) % E->r;
        E->Sa[j] = a; E->Sb[j] = b;
        E->S[j] = ec_shamir(E->p, a, b, E->P, E->Q);
        if (E->S[j].x == SENT) { E->S[j] = E->S[j ? j - 1 : 0]; }
    }
    Walker wk[WALKERS];
    u64 global_cap = (u64)(GLOBAL_CAP * (double)E->sqrtr);
    for (int i = 0; i < WALKERS; i++) {
        memset(&wk[i], 0, sizeof(Walker));
        wk[i].rng = splitmix(inst->seed * 31 + i + 1);
        walker_restart(R, &wk[i], E);
    }
    if (getenv("DBG")) dbgfp = stderr;
    while (!R->solved && !R->censored) {
        batch_step(R, wk, E);
        if (R->adds > global_cap) R->censored = 1;
    }
    free(E->tk); free(E->ta); free(E->tb);
    free(E->S); free(E->Sa); free(E->Sb);
}

static pthread_mutex_t outmtx = PTHREAD_MUTEX_INITIALIZER;
typedef struct { int first, count, capmult, J, bits; } Job;

static void *worker(void *argp) {
    Job *job = argp;
    for (int i = job->first; i < job->first + job->count; i++) {
        const Inst *inst = &INSTS[i];
        if (inst->bits != job->bits) continue;
        const Curve *cv = &CURVES[inst->bits == 44 ? inst->ci : (inst->bits == 48 ? 10 + inst->ci : 20)];
        Run R;
        struct timespec t0, t1;
        clock_gettime(CLOCK_MONOTONIC, &t0);
        run_instance(inst, cv, job->capmult, job->J, &R);
        clock_gettime(CLOCK_MONOTONIC, &t1);
        double sec = (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);
        u64 sqrtr = isqrt64(cv->r);
        pthread_mutex_lock(&outmtx);
        printf("{\"bits\":%d,\"ci\":%d,\"ti\":%d,\"cap\":%d,\"J\":%d,"
               "\"adds\":%llu,\"sqrtr\":%llu,\"addsr\":%.6f,\"solved\":%d,"
               "\"k\":%llu,\"censored\":%d,\"cyc2\":%llu,\"cyc3\":%llu,"
               "\"cyc4\":%llu,\"colls\":%llu,\"capped\":%llu,\"restarts\":%llu,\"dphits\":%llu,"
               "\"esc\":%llu,\"pairhits\":%llu,\"mode\":%d,\"Q\":[%llu,%llu],\"sec\":%.2f}\n",
               inst->bits, inst->ci, inst->ti, job->capmult, job->J,
               (unsigned long long)R.adds, (unsigned long long)sqrtr,
               (double)R.adds / (double)sqrtr, R.solved,
               (unsigned long long)R.k, R.censored,
               (unsigned long long)R.cyc2, (unsigned long long)R.cyc3,
               (unsigned long long)R.cyc4, (unsigned long long)R.colls, (unsigned long long)R.capped,
               (unsigned long long)R.restarts, (unsigned long long)R.dphits,
               (unsigned long long)R.escapes, (unsigned long long)R.pairhits, g_mode, (unsigned long long)inst->Q[0], (unsigned long long)inst->Q[1], sec);
        fflush(stdout);
        pthread_mutex_unlock(&outmtx);
    }
    return NULL;
}

int main(int argc, char **argv) {
    if (argc < 6) { fprintf(stderr, "args: bits capmult J first count [threads]\n"); return 1; }
    int bits = atoi(argv[1]), capmult = atoi(argv[2]), J = atoi(argv[3]);
    int first = atoi(argv[4]), count = atoi(argv[5]);
    int nthreads = argc > 6 ? atoi(argv[6]) : 8;
    g_mode = argc > 7 ? atoi(argv[7]) : 1;
    pthread_t th[64];
    static Job jobs[64];
    int nt = nthreads < count ? nthreads : count;
    if (nt > 64) nt = 64;
    int per = (count + nt - 1) / nt;
    for (int t = 0; t < nt; t++) {
        jobs[t].first = first + t * per;
        int rem = first + count - jobs[t].first;
        jobs[t].count = per < rem ? per : rem;
        jobs[t].capmult = capmult; jobs[t].J = J; jobs[t].bits = bits;
        pthread_create(&th[t], NULL, worker, &jobs[t]);
    }
    for (int t = 0; t < nt; t++) pthread_join(th[t], NULL);
    return 0;
}
