/*
 * parallel_g6_opt.c -- Blind real-EC G_6-class parallel DP Pollard rho:
 *   1. "sim" mode: Exact causal discrete-event parallel simulator driving genuine
 *      blind j=0 G_6 elliptic-curve walks (deterministic, bit-for-bit reproducible).
 *   2. "pthread" mode: Real OS multithreaded pthreads runner (single mutex,
 *      striped mutexes, and independent per-worker tables) measuring actual
 *      wall-clock elapsed time and lock contention.
 *
 * Strictly blind: receives ONLY public (p, b, r, Px, Py, Qx, Qy, beta, lam, ...).
 * Secret scalar is never passed; every returned k is checked against [k]P == Q.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <pthread.h>

typedef uint64_t u64;
typedef unsigned __int128 u128;

static u64 PP, CB, RR, BETA, BETA2, LAM, LAM2;

static inline u64 mm(u64 a, u64 b) { return (u64)((u128)a * b % PP); }
static inline u64 ad(u64 a, u64 b) { u64 c = a + b; return c >= PP ? c - PP : c; }
static inline u64 sb(u64 a, u64 b) { return a >= b ? a - b : a + (PP - b); }
static u64 pw(u64 a, u64 e) {
    u64 r = 1;
    while (e) { if (e & 1) r = mm(r, a); a = mm(a, a); e >>= 1; }
    return r;
}
static inline u64 invp(u64 a) {
    /* Fast iterative extended Euclidean modular inverse mod PP */
    int64_t t = 0, newt = 1;
    int64_t r = (int64_t)PP, newr = (int64_t)a;
    while (newr != 0) {
        int64_t q = r / newr;
        int64_t tmp = t - q * newt; t = newt; newt = tmp;
        tmp = r - q * newr; r = newr; newr = tmp;
    }
    if (t < 0) t += (int64_t)PP;
    return (u64)t;
}
static inline u64 mr(u64 a, u64 b) { return (u64)((u128)a * b % RR); }
static u64 pwr(u64 a, u64 e) {
    u64 r = 1;
    while (e) { if (e & 1) r = mr(r, a); a = mr(a, a); e >>= 1; }
    return r;
}

typedef struct { u64 x, y, inf; } pt;

static pt padd(pt A, pt B) {
    if (A.inf) return B;
    if (B.inf) return A;
    u64 l;
    if (A.x == B.x) {
        if (ad(A.y, B.y) == 0) { pt o = {0, 0, 1}; return o; }
        l = mm(mm(3, mm(A.x, A.x)), invp(ad(A.y, A.y)));
    } else {
        l = mm(sb(B.y, A.y), invp(sb(B.x, A.x)));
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

static inline u64 mix64(u64 z) {
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static inline u64 next_rng(u64 *state) {
    *state += 0x9E3779B97F4A7C15ULL;
    return mix64(*state);
}

static pt P0, Q0;
#define NJUMPS 256
static u64 sa[NJUMPS], sbb[NJUMPS];
static pt S[NJUMPS];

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

static void init_jumps(u64 seed) {
    u64 st = seed * 0xD1B54A32D192ED03ULL + 17;
    for (int i = 0; i < NJUMPS; i++) {
        sa[i] = next_rng(&st) % RR;
        sbb[i] = next_rng(&st) % RR;
        S[i] = padd(pmul(sa[i], P0), pmul(sbb[i], Q0));
    }
}

static void start_walker(u64 *rng, u64 *x, u64 *y, u64 *a, u64 *b) {
    for (;;) {
        u64 a0 = next_rng(rng) % RR;
        u64 b0 = next_rng(rng) % RR;
        pt R = padd(pmul(a0, P0), pmul(b0, Q0));
        if (R.inf) continue;
        *x = R.x; *y = R.y; *a = a0; *b = b0;
        canon(x, y, a, b);
        return;
    }
}

/* Open-addressing DP hash table */
typedef struct {
    u64 x, y, a, b;
    uint8_t used;
} dp_ent;

typedef struct {
    dp_ent *slots;
    u64 cap;      /* power of two */
    u64 mask;
    u64 count;
    u64 evictions;
} dp_table;

static void tab_init(dp_table *t, u64 cap) {
    u64 c = 64;
    while (c < cap) c <<= 1;
    t->cap = c;
    t->mask = c - 1;
    t->count = 0;
    t->evictions = 0;
    t->slots = (dp_ent *)calloc(c, sizeof(dp_ent));
}

static void tab_free(dp_table *t) {
    free(t->slots);
    t->slots = NULL;
}

/* Returns: 1 if solved (writes *k_out), 0 otherwise; writes probe count to *probes_out */
static int tab_insert_or_collide(dp_table *t, u64 x, u64 y, u64 a, u64 b,
                                 u64 *k_out, u64 *probes_out) {
    u64 h = mix64(x ^ (y * 0x9E3779B97F4A7C15ULL));
    u64 idx = h & t->mask;
    u64 max_probe = (t->cap < 64) ? t->cap : 64;
    u64 probes = 0;
    for (u64 p = 0; p < max_probe; p++) {
        probes = p + 1;
        dp_ent *e = &t->slots[(idx + p) & t->mask];
        if (!e->used) {
            e->x = x; e->y = y; e->a = a; e->b = b; e->used = 1;
            t->count++;
            *probes_out = probes;
            return 0;
        }
        if (e->x == x && e->y == y) {
            u64 db = (b >= e->b) ? (b - e->b) : (RR - (e->b - b));
            u64 da = (e->a >= a) ? (e->a - a) : (RR - (a - e->a));
            if (db != 0) {
                u64 k = mr(da, pwr(db, RR - 2));
                if (try_k(k)) {
                    *k_out = k;
                    *probes_out = probes;
                    return 1;
                }
            }
            /* Trivial same-walk/same-scalar hit (e.g. fruitless G_6 2-cycle): signal restart */
            *probes_out = probes;
            return -1;
        }
    }
    /* Table overloaded / probe limit reached: evict home slot */
    t->evictions++;
    dp_ent *e = &t->slots[idx];
    e->x = x; e->y = y; e->a = a; e->b = b; e->used = 1;
    *probes_out = probes;
    return 0;
}

/* ===================== MODE 1: EXACT CAUSAL DISCRETE-EVENT SIM ===================== */
typedef struct {
    u64 x, y, a, b;
    u64 prev1_x, prev2_x, prev3_x;
    u64 rng;
    u64 steps;
    u64 since_dp;
    double time_ns;
    dp_table local_tab;
} sim_worker;

static int run_sim(int argc, char **argv) {
    /* argv: sim p b r Px Py Qx Qy beta lam mode m dpb stripes t_step t_cs0 t_miss m_l2 cap seed */
    if (argc < 21) {
        fprintf(stderr, "sim args: p b r Px Py Qx Qy beta lam mode m dpb stripes t_step t_cs0 t_miss m_l2 cap seed\n");
        return 2;
    }
    PP = strtoull(argv[2], 0, 10);
    CB = strtoull(argv[3], 0, 10);
    RR = strtoull(argv[4], 0, 10);
    P0.x = strtoull(argv[5], 0, 10); P0.y = strtoull(argv[6], 0, 10); P0.inf = 0;
    Q0.x = strtoull(argv[7], 0, 10); Q0.y = strtoull(argv[8], 0, 10); Q0.inf = 0;
    BETA = strtoull(argv[9], 0, 10); BETA2 = mm(BETA, BETA);
    LAM = strtoull(argv[10], 0, 10); LAM2 = mr(LAM, LAM);
    int mode = atoi(argv[11]);        /* 0=shared, 1=independent */
    int m = atoi(argv[12]);
    int dpb = atoi(argv[13]);
    int stripes = atoi(argv[14]);
    if (stripes < 1) stripes = 1;
    double t_step = atof(argv[15]);
    double t_cs0 = atof(argv[16]);
    double t_miss = atof(argv[17]);
    double m_l2 = atof(argv[18]);
    u64 cap = strtoull(argv[19], 0, 10);
    u64 seed = strtoull(argv[20], 0, 10);

    init_jumps(seed);

    sim_worker *W = (sim_worker *)calloc((size_t)m, sizeof(sim_worker));
    dp_table shared_tab;
    memset(&shared_tab, 0, sizeof(shared_tab));
    if (mode == 0) {
        tab_init(&shared_tab, cap);
    }
    double *stripe_free = (double *)calloc((size_t)stripes, sizeof(double));

    for (int i = 0; i < m; i++) {
        W[i].rng = mix64(seed * 0x9E3779B97F4A7C15ULL + (u64)(i + 1) * 0xBF58476D1CE4E5B9ULL);
        start_walker(&W[i].rng, &W[i].x, &W[i].y, &W[i].a, &W[i].b);
        W[i].prev1_x = W[i].prev2_x = W[i].prev3_x = ~0ULL;
        W[i].steps = 0;
        W[i].since_dp = 0;
        W[i].time_ns = 0.0;
        if (mode == 1) {
            tab_init(&W[i].local_tab, cap);
        }
    }

    u64 dp_mask = (dpb == 0) ? 0ULL : ((1ULL << dpb) - 1ULL);
    u64 max_since_dp = (dpb <= 20) ? (20ULL << dpb) : (1ULL << 24);
    if (max_since_dp < 256) max_since_dp = 256;
    u64 max_total_steps = (u64)(100.0 * sqrt((double)RR)) + (u64)m * 20000ULL;

    u64 total_steps = 0, total_dps = 0, total_probes = 0, restarts = 0;
    double total_wait_ns = 0.0, total_svc_ns = 0.0;
    u64 found_k = 0;
    int solved = 0;
    double elapsed_ns = 0.0;

    while (total_steps < max_total_steps) {
        /* Pick worker with earliest causal timestamp (ties broken by index) */
        int best = 0;
        double best_t = W[0].time_ns;
        for (int i = 1; i < m; i++) {
            if (W[i].time_ns < best_t) {
                best_t = W[i].time_ns;
                best = i;
            }
        }
        sim_worker *w = &W[best];

        /* Advance one genuine blind G_6 EC class step */
        u64 h = mix64(w->x);
        int j = (int)(h & (NJUMPS - 1));
        pt cur = {w->x, w->y, 0};
        pt nxt = padd(cur, S[j]);
        w->steps++;
        w->since_dp++;
        total_steps++;
        w->time_ns += t_step;

        if (nxt.inf) {
            start_walker(&w->rng, &w->x, &w->y, &w->a, &w->b);
            w->prev1_x = w->prev2_x = w->prev3_x = ~0ULL;
            w->since_dp = 0;
            restarts++;
            continue;
        }
        u64 old_x = w->x;
        w->a = (w->a + sa[j]) % RR;
        w->b = (w->b + sbb[j]) % RR;
        w->x = nxt.x;
        w->y = nxt.y;
        canon(&w->x, &w->y, &w->a, &w->b);

        /* Instant fruitless 1/2/3-cycle detection (does not alter transition F) */
        if (w->x == old_x || w->x == w->prev1_x || w->x == w->prev2_x || w->x == w->prev3_x) {
            start_walker(&w->rng, &w->x, &w->y, &w->a, &w->b);
            w->prev1_x = w->prev2_x = w->prev3_x = ~0ULL;
            w->since_dp = 0;
            restarts++;
            continue;
        }
        w->prev3_x = w->prev2_x;
        w->prev2_x = w->prev1_x;
        w->prev1_x = old_x;

        /* Check distinguished point condition on canonical x */
        u64 dh = mix64(w->x ^ 0x517CC1B727220A95ULL);
        if ((dh & dp_mask) == 0) {
            total_dps++;
            w->since_dp = 0;
            dp_table *tab = (mode == 0) ? &shared_tab : &w->local_tab;
            u64 probes = 1;
            int hit = tab_insert_or_collide(tab, w->x, w->y, w->a, w->b, &found_k, &probes);
            total_probes += probes;

            double T_cur = (double)tab->count;
            double miss_frac = (T_cur > m_l2 && T_cur > 0.0) ? (1.0 - m_l2 / T_cur) : 0.0;
            double svc = t_cs0 + t_miss * miss_frac + 12.0 * (double)(probes > 0 ? probes - 1 : 0);
            total_svc_ns += svc;

            if (mode == 0) {
                int st = (int)((dh >> 32) % (u64)stripes);
                double start_t = (w->time_ns > stripe_free[st]) ? w->time_ns : stripe_free[st];
                double wait_t = start_t - w->time_ns;
                total_wait_ns += wait_t;
                stripe_free[st] = start_t + svc;
                w->time_ns = start_t + svc;
            } else {
                w->time_ns += svc;
            }

            if (hit == 1) {
                solved = 1;
                elapsed_ns = w->time_ns;
                break;
            } else if (hit == -1) {
                /* Escaped fruitless G_6 cycle passing through a DP */
                start_walker(&w->rng, &w->x, &w->y, &w->a, &w->b);
                w->prev1_x = w->prev2_x = w->prev3_x = ~0ULL;
                w->since_dp = 0;
                restarts++;
            }
        } else if (w->since_dp > max_since_dp) {
            /* Fruitless cycle escape */
            start_walker(&w->rng, &w->x, &w->y, &w->a, &w->b);
            w->prev1_x = w->prev2_x = w->prev3_x = ~0ULL;
            w->since_dp = 0;
            restarts++;
        }
    }

    u64 max_w_steps = 0, table_entries = 0, evictions = 0;
    for (int i = 0; i < m; i++) {
        if (W[i].steps > max_w_steps) max_w_steps = W[i].steps;
        if (mode == 1) {
            table_entries += W[i].local_tab.count;
            evictions += W[i].local_tab.evictions;
            tab_free(&W[i].local_tab);
        }
    }
    if (mode == 0) {
        table_entries = shared_tab.count;
        evictions = shared_tab.evictions;
        tab_free(&shared_tab);
    }
    free(stripe_free);
    free(W);

    printf("{\"ok\":%d,\"k\":%llu,\"elapsed_ns\":%.2f,\"total_steps\":%llu,"
           "\"max_worker_steps\":%llu,\"dp_count\":%llu,\"table_entries\":%llu,"
           "\"total_wait_ns\":%.2f,\"total_svc_ns\":%.2f,\"total_probes\":%llu,"
           "\"evictions\":%llu,\"restarts\":%llu}\n",
           solved, (unsigned long long)found_k, elapsed_ns,
           (unsigned long long)total_steps, (unsigned long long)max_w_steps,
           (unsigned long long)total_dps, (unsigned long long)table_entries,
           total_wait_ns, total_svc_ns, (unsigned long long)total_probes,
           (unsigned long long)evictions, (unsigned long long)restarts);
    return solved ? 0 : 1;
}

/* ===================== MODE 2: REAL OS PTHREAD BENCHMARK ===================== */
static double now_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1e9 + (double)ts.tv_nsec;
}

#define MAX_STRIPES 64
typedef struct {
    int mode;       /* 0=shared_mutex, 1=shared_striped, 2=independent */
    int dpb;
    u64 cap;
    u64 seed;
    volatile int stop;
    u64 found_k;
    pthread_mutex_t global_mtx;
    pthread_mutex_t stripe_mtx[MAX_STRIPES];
    dp_table shared_tab;
    dp_table stripe_tabs[MAX_STRIPES];
} pt_shared;

typedef struct {
    int id;
    pt_shared *sh;
    u64 steps;
    u64 dps;
    u64 restarts;
    double wait_ns;
} pt_worker_arg;

static void *pt_worker_fn(void *arg) {
    pt_worker_arg *wa = (pt_worker_arg *)arg;
    pt_shared *sh = wa->sh;
    u64 rng = mix64(sh->seed * 0x9E3779B97F4A7C15ULL + (u64)(wa->id + 1) * 0xBF58476D1CE4E5B9ULL);
    u64 x, y, a, b;
    u64 prev1_x = ~0ULL, prev2_x = ~0ULL, prev3_x = ~0ULL;
    start_walker(&rng, &x, &y, &a, &b);

    dp_table local_tab;
    memset(&local_tab, 0, sizeof(local_tab));
    if (sh->mode == 2) {
        tab_init(&local_tab, sh->cap);
    }

    u64 dp_mask = (sh->dpb == 0) ? 0ULL : ((1ULL << sh->dpb) - 1ULL);
    u64 max_since = (sh->dpb <= 20) ? (20ULL << sh->dpb) : (1ULL << 24);
    if (max_since < 256) max_since = 256;
    u64 since_dp = 0, steps = 0, dps = 0, restarts = 0;
    double wait_ns = 0.0;

    while (!__atomic_load_n(&sh->stop, __ATOMIC_RELAXED)) {
        u64 h = mix64(x);
        int j = (int)(h & (NJUMPS - 1));
        pt cur = {x, y, 0};
        pt nxt = padd(cur, S[j]);
        steps++;
        since_dp++;
        if (nxt.inf) {
            start_walker(&rng, &x, &y, &a, &b);
            prev1_x = prev2_x = prev3_x = ~0ULL;
            since_dp = 0;
            restarts++;
            continue;
        }
        u64 old_x = x;
        a = (a + sa[j]) % RR;
        b = (b + sbb[j]) % RR;
        x = nxt.x; y = nxt.y;
        canon(&x, &y, &a, &b);
        if (x == old_x || x == prev1_x || x == prev2_x || x == prev3_x) {
            start_walker(&rng, &x, &y, &a, &b);
            prev1_x = prev2_x = prev3_x = ~0ULL;
            since_dp = 0;
            restarts++;
            continue;
        }
        prev3_x = prev2_x;
        prev2_x = prev1_x;
        prev1_x = old_x;

        u64 dh = mix64(x ^ 0x517CC1B727220A95ULL);
        if ((dh & dp_mask) == 0) {
            dps++;
            since_dp = 0;
            u64 k_hit = 0, probes = 0;
            int hit = 0;
            if (sh->mode == 0) {
                double t0 = now_ns();
                pthread_mutex_lock(&sh->global_mtx);
                double t1 = now_ns();
                wait_ns += (t1 - t0);
                if (!sh->stop) {
                    hit = tab_insert_or_collide(&sh->shared_tab, x, y, a, b, &k_hit, &probes);
                    if (hit == 1) {
                        sh->found_k = k_hit;
                        __atomic_store_n(&sh->stop, 1, __ATOMIC_RELAXED);
                    }
                }
                pthread_mutex_unlock(&sh->global_mtx);
            } else if (sh->mode == 1) {
                int st = (int)((dh >> 32) & (MAX_STRIPES - 1));
                double t0 = now_ns();
                pthread_mutex_lock(&sh->stripe_mtx[st]);
                double t1 = now_ns();
                wait_ns += (t1 - t0);
                if (!__atomic_load_n(&sh->stop, __ATOMIC_RELAXED)) {
                    hit = tab_insert_or_collide(&sh->stripe_tabs[st], x, y, a, b, &k_hit, &probes);
                    if (hit == 1) {
                        pthread_mutex_lock(&sh->global_mtx);
                        if (!sh->stop) {
                            sh->found_k = k_hit;
                            __atomic_store_n(&sh->stop, 1, __ATOMIC_RELAXED);
                        }
                        pthread_mutex_unlock(&sh->global_mtx);
                    }
                }
                pthread_mutex_unlock(&sh->stripe_mtx[st]);
            } else {
                hit = tab_insert_or_collide(&local_tab, x, y, a, b, &k_hit, &probes);
                if (hit == 1) {
                    pthread_mutex_lock(&sh->global_mtx);
                    if (!sh->stop) {
                        sh->found_k = k_hit;
                        __atomic_store_n(&sh->stop, 1, __ATOMIC_RELAXED);
                    }
                    pthread_mutex_unlock(&sh->global_mtx);
                }
            }
            if (hit == 1) break;
            if (hit == -1) {
                start_walker(&rng, &x, &y, &a, &b);
                prev1_x = prev2_x = prev3_x = ~0ULL;
                since_dp = 0;
                restarts++;
            }
        } else if (since_dp > max_since) {
            start_walker(&rng, &x, &y, &a, &b);
            prev1_x = prev2_x = prev3_x = ~0ULL;
            since_dp = 0;
            restarts++;
        }
    }

    if (sh->mode == 2) tab_free(&local_tab);
    wa->steps = steps;
    wa->dps = dps;
    wa->restarts = restarts;
    wa->wait_ns = wait_ns;
    return NULL;
}

static int run_pthread(int argc, char **argv) {
    /* argv: pthread p b r Px Py Qx Qy beta lam mode m dpb cap seed */
    if (argc < 16) {
        fprintf(stderr, "pthread args: p b r Px Py Qx Qy beta lam mode m dpb cap seed\n");
        return 2;
    }
    PP = strtoull(argv[2], 0, 10);
    CB = strtoull(argv[3], 0, 10);
    RR = strtoull(argv[4], 0, 10);
    P0.x = strtoull(argv[5], 0, 10); P0.y = strtoull(argv[6], 0, 10); P0.inf = 0;
    Q0.x = strtoull(argv[7], 0, 10); Q0.y = strtoull(argv[8], 0, 10); Q0.inf = 0;
    BETA = strtoull(argv[9], 0, 10); BETA2 = mm(BETA, BETA);
    LAM = strtoull(argv[10], 0, 10); LAM2 = mr(LAM, LAM);
    int mode = atoi(argv[11]);
    int m = atoi(argv[12]);
    int dpb = atoi(argv[13]);
    u64 cap = strtoull(argv[14], 0, 10);
    u64 seed = strtoull(argv[15], 0, 10);

    init_jumps(seed);

    pt_shared sh;
    memset(&sh, 0, sizeof(sh));
    sh.mode = mode;
    sh.dpb = dpb;
    sh.cap = cap;
    sh.seed = seed;
    sh.stop = 0;
    pthread_mutex_init(&sh.global_mtx, NULL);
    if (mode == 0) {
        tab_init(&sh.shared_tab, cap);
    } else if (mode == 1) {
        u64 per_stripe = cap / MAX_STRIPES;
        if (per_stripe < 64) per_stripe = 64;
        for (int s = 0; s < MAX_STRIPES; s++) {
            pthread_mutex_init(&sh.stripe_mtx[s], NULL);
            tab_init(&sh.stripe_tabs[s], per_stripe);
        }
    }

    pthread_t *th = (pthread_t *)calloc((size_t)m, sizeof(pthread_t));
    pt_worker_arg *wa = (pt_worker_arg *)calloc((size_t)m, sizeof(pt_worker_arg));

    double t0 = now_ns();
    for (int i = 0; i < m; i++) {
        wa[i].id = i;
        wa[i].sh = &sh;
        pthread_create(&th[i], NULL, pt_worker_fn, &wa[i]);
    }
    for (int i = 0; i < m; i++) {
        pthread_join(th[i], NULL);
    }
    double t1 = now_ns();

    u64 total_steps = 0, total_dps = 0, restarts = 0, max_w_steps = 0;
    double total_wait_ns = 0.0;
    for (int i = 0; i < m; i++) {
        total_steps += wa[i].steps;
        total_dps += wa[i].dps;
        restarts += wa[i].restarts;
        total_wait_ns += wa[i].wait_ns;
        if (wa[i].steps > max_w_steps) max_w_steps = wa[i].steps;
    }

    if (mode == 0) {
        tab_free(&sh.shared_tab);
    } else if (mode == 1) {
        for (int s = 0; s < MAX_STRIPES; s++) {
            pthread_mutex_destroy(&sh.stripe_mtx[s]);
            tab_free(&sh.stripe_tabs[s]);
        }
    }
    pthread_mutex_destroy(&sh.global_mtx);
    free(th);
    free(wa);

    int ok = sh.stop && try_k(sh.found_k);
    printf("{\"ok\":%d,\"k\":%llu,\"elapsed_ns\":%.2f,\"total_steps\":%llu,"
           "\"max_worker_steps\":%llu,\"dp_count\":%llu,\"total_wait_ns\":%.2f,"
           "\"restarts\":%llu}\n",
           ok, (unsigned long long)sh.found_k, t1 - t0,
           (unsigned long long)total_steps, (unsigned long long)max_w_steps,
           (unsigned long long)total_dps, total_wait_ns,
           (unsigned long long)restarts);
    return ok ? 0 : 1;
}

int main(int argc, char **argv) {
    if (argc < 2) {
        fprintf(stderr, "usage: %s sim|pthread|batch ...\n", argv[0]);
        return 2;
    }
    if (strcmp(argv[1], "sim") == 0) return run_sim(argc, argv);
    if (strcmp(argv[1], "pthread") == 0) return run_pthread(argc, argv);
    if (strcmp(argv[1], "batch") == 0) {
        char line[1024];
        while (fgets(line, sizeof(line), stdin)) {
            char *toks[32];
            int nt = 1;
            toks[0] = argv[0];
            char *p = strtok(line, " \t\r\n");
            while (p && nt < 32) {
                toks[nt++] = p;
                p = strtok(NULL, " \t\r\n");
            }
            if (nt < 2) continue;
            if (strcmp(toks[1], "sim") == 0) run_sim(nt, toks);
            else if (strcmp(toks[1], "pthread") == 0) run_pthread(nt, toks);
            fflush(stdout);
        }
        return 0;
    }
    fprintf(stderr, "unknown mode: %s\n", argv[1]);
    return 2;
}
