#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <pthread.h>

typedef unsigned __int128 u128;

typedef struct {
    int bits;
    int is_cm;
    uint64_t p, a, b, r, beta, lam, Px, Py;
    int dp_bits;
} Curve;

typedef struct { uint64_t x, y; int inf; } Point;
typedef struct { Point pt; uint64_t a, b; } State;

static inline uint64_t mod_add(uint64_t a, uint64_t b, uint64_t m) {
    uint64_t s = a + b; return (s >= m) ? (s - m) : s;
}
static inline uint64_t mod_sub(uint64_t a, uint64_t b, uint64_t m) {
    return (a >= b) ? (a - b) : (a + m - b);
}
static inline uint64_t mod_mul(uint64_t a, uint64_t b, uint64_t m) {
    return (uint64_t)(((u128)a * (u128)b) % m);
}
static uint64_t mod_inv(uint64_t a, uint64_t m) {
    int64_t t = 0, newt = 1, r = (int64_t)m, newr = (int64_t)(a % m);
    while (newr != 0) {
        int64_t q = r / newr;
        int64_t tmp = t - q * newt; t = newt; newt = tmp;
        tmp = r - q * newr; r = newr; newr = tmp;
    }
    if (t < 0) t += (int64_t)m;
    return (uint64_t)t;
}
static inline Point ec_add(Point P, Point Q, uint64_t a, uint64_t p) {
    if (P.inf) return Q;
    if (Q.inf) return P;
    uint64_t lam;
    if (P.x == Q.x) {
        if (mod_add(P.y, Q.y, p) == 0) { Point O = {0, 0, 1}; return O; }
        uint64_t num = mod_add(mod_mul(3, mod_mul(P.x, P.x, p), p), a, p);
        uint64_t den = mod_add(P.y, P.y, p);
        lam = mod_mul(num, mod_inv(den, p), p);
    } else {
        uint64_t num = mod_sub(Q.y, P.y, p);
        uint64_t den = mod_sub(Q.x, P.x, p);
        lam = mod_mul(num, mod_inv(den, p), p);
    }
    uint64_t x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), P.x, p), Q.x, p);
    uint64_t y3 = mod_sub(mod_mul(lam, mod_sub(P.x, x3, p), p), P.y, p);
    Point R = {x3, y3, 0}; return R;
}
static Point ec_mul(uint64_t k, Point P, uint64_t a, uint64_t p) {
    Point R = {0, 0, 1}, A = P;
    while (k) {
        if (k & 1) R = ec_add(R, A, a, p);
        A = ec_add(A, A, a, p);
        k >>= 1;
    }
    return R;
}
static inline uint64_t splitmix64(uint64_t *state) {
    uint64_t z = (*state += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}
static inline uint64_t hash_x(uint64_t x, uint64_t salt) {
    uint64_t z = x ^ salt;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

enum { F_GEN_G2 = 0, F_CM_G2 = 1, F_CM_G6 = 2, NUM_FAMS = 3 };
static const char *FAM_NAMES[NUM_FAMS] = {"gen_g2", "cm_g2", "cm_g6"};

#define RING_W 8

typedef struct { uint64_t x, y, a, b; uint8_t used; } DPEntry;

typedef struct {
    uint64_t ops, waste_ops, trails, dp_stored, escaped_events, trapped_aborts;
    uint64_t secret_n, found_n;
    int verified;
} SolveResult;

static inline void canon_g2(State *S, const Curve *cv) {
    if (S->pt.inf) return;
    uint64_t ny = cv->p - S->pt.y;
    if (ny < S->pt.y) {
        S->pt.y = ny;
        S->a = (S->a == 0) ? 0 : (cv->r - S->a);
        S->b = (S->b == 0) ? 0 : (cv->r - S->b);
    }
}

static inline void canon_g6(State *S, const Curve *cv, uint64_t beta2, uint64_t lam2) {
    if (S->pt.inf) return;
    uint64_t x0 = S->pt.x;
    uint64_t x1 = mod_mul(x0, cv->beta, cv->p);
    uint64_t x2 = mod_mul(x0, beta2, cv->p);
    if (x1 < x0 && x1 <= x2) {
        S->pt.x = x1;
        S->a = mod_mul(S->a, cv->lam, cv->r);
        S->b = mod_mul(S->b, cv->lam, cv->r);
    } else if (x2 < x0 && x2 < x1) {
        S->pt.x = x2;
        S->a = mod_mul(S->a, lam2, cv->r);
        S->b = mod_mul(S->b, lam2, cv->r);
    }
    uint64_t ny = cv->p - S->pt.y;
    if (ny < S->pt.y) {
        S->pt.y = ny;
        S->a = (S->a == 0) ? 0 : (cv->r - S->a);
        S->b = (S->b == 0) ? 0 : (cv->r - S->b);
    }
}

static inline void step_raw(State *S, int fam, const Curve *cv,
                            const State *tab, uint64_t s_mask,
                            uint64_t beta2, uint64_t lam2,
                            uint64_t salt, int idx_override) {
    uint64_t j = (idx_override >= 0) ? (uint64_t)idx_override : (hash_x(S->pt.x, salt) & s_mask);
    S->pt = ec_add(S->pt, tab[j].pt, cv->a, cv->p);
    S->a = mod_add(S->a, tab[j].a, cv->r);
    S->b = mod_add(S->b, tab[j].b, cv->r);
    if (fam == F_CM_G6) canon_g6(S, cv, beta2, lam2);
    else canon_g2(S, cv);
}

static SolveResult solve_one(const Curve *cv, int fam, int table_s, uint64_t seed) {
    SolveResult res;
    memset(&res, 0, sizeof(res));

    uint64_t rng = seed;
    Point P = {cv->Px, cv->Py, 0};
    uint64_t n = 1 + (splitmix64(&rng) % (cv->r - 2));
    Point Q = ec_mul(n, P, cv->a, cv->p);
    res.secret_n = n;

    uint64_t beta2 = cv->is_cm ? mod_mul(cv->beta, cv->beta, cv->p) : 0;
    uint64_t lam2 = cv->is_cm ? mod_mul(cv->lam, cv->lam, cv->r) : 0;
    uint64_t salt = splitmix64(&rng);
    uint64_t s_mask = (uint64_t)(table_s - 1);

    State tab[256];
    for (int i = 0; i < table_s; i++) {
        tab[i].a = 1 + (splitmix64(&rng) % (cv->r - 1));
        tab[i].b = 1 + (splitmix64(&rng) % (cv->r - 1));
        Point p1 = ec_mul(tab[i].a, P, cv->a, cv->p);
        Point p2 = ec_mul(tab[i].b, Q, cv->a, cv->p);
        tab[i].pt = ec_add(p1, p2, cv->a, cv->p);
    }

    uint64_t dp_mask = (1ULL << cv->dp_bits) - 1;
    uint64_t max_trail = 20ULL * (1ULL << cv->dp_bits);
    uint64_t max_ops = (uint64_t)(30.0 * sqrt((double)cv->r));

    size_t ht_cap = (cv->bits >= 36) ? 65536 : 16384;
    DPEntry *ht = (DPEntry *)calloc(ht_cap, sizeof(DPEntry));
    size_t ht_mask = ht_cap - 1;

    uint64_t mults[6] = {1, cv->r - 1, cv->lam, cv->r - cv->lam, lam2, cv->r - lam2};
    int n_mults = (fam == F_CM_G6) ? 6 : 2;

    State ring[RING_W];
    int solved = 0;

    while (!solved && res.ops < max_ops) {
        State cur;
        cur.a = 1 + (splitmix64(&rng) % (cv->r - 1));
        cur.b = 1 + (splitmix64(&rng) % (cv->r - 1));
        cur.pt = ec_add(ec_mul(cur.a, P, cv->a, cv->p), ec_mul(cur.b, Q, cv->a, cv->p), cv->a, cv->p);
        if (fam == F_CM_G6) canon_g6(&cur, cv, beta2, lam2);
        else canon_g2(&cur, cv);

        res.trails++;
        int ring_len = 0, ring_pos = 0;
        uint64_t trail_steps = 0;

        while (trail_steps < max_trail && res.ops < max_ops) {
            ring[ring_pos] = cur;
            ring_pos = (ring_pos + 1) % RING_W;
            if (ring_len < RING_W) ring_len++;

            step_raw(&cur, fam, cv, tab, s_mask, beta2, lam2, salt, -1);
            res.ops++;
            trail_steps++;

            if (cur.pt.inf) { res.waste_ops += trail_steps; break; }

            /* esc_full: detect any cycle of length <= 8 */
            int hit_idx = -1, clen = 0;
            for (int k = 1; k <= ring_len; k++) {
                int idx = (ring_pos - k + RING_W) % RING_W;
                if (!ring[idx].pt.inf && ring[idx].pt.x == cur.pt.x && ring[idx].pt.y == cur.pt.y) {
                    hit_idx = idx; clen = k; break;
                }
            }
            if (hit_idx >= 0) {
                res.escaped_events++;
                State cmin = ring[hit_idx];
                for (int k = 1; k <= clen; k++) {
                    int idx = (ring_pos - k + RING_W) % RING_W;
                    if (ring[idx].pt.x < cmin.pt.x) cmin = ring[idx];
                }
                uint64_t base_j = hash_x(cmin.pt.x, salt) & s_mask;
                State esc = cmin;
                for (int off = 1; off <= 4; off++) {
                    esc = cmin;
                    step_raw(&esc, fam, cv, tab, s_mask, beta2, lam2, salt, (int)((base_j + off) & s_mask));
                    res.ops++;
                    res.waste_ops++;
                    int in_cyc = 0;
                    for (int k = 1; k <= clen; k++) {
                        int idx = (ring_pos - k + RING_W) % RING_W;
                        if (ring[idx].pt.x == esc.pt.x && ring[idx].pt.y == esc.pt.y) { in_cyc = 1; break; }
                    }
                    if (!in_cyc && !esc.pt.inf) break;
                }
                cur = esc;
                ring_len = 0; ring_pos = 0;
            }

            if ((cur.pt.x & dp_mask) == 0) {
                size_t slot = (size_t)(hash_x(cur.pt.x, 0x123456789abcdef0ULL) & ht_mask);
                while (ht[slot].used) {
                    if (ht[slot].x == cur.pt.x && ht[slot].y == cur.pt.y) {
                        for (int mi = 0; mi < n_mults; mi++) {
                            uint64_t u = mults[mi];
                            uint64_t db = mod_sub(mod_mul(u, ht[slot].b, cv->r), cur.b, cv->r);
                            if (db == 0) continue;
                            uint64_t da = mod_sub(cur.a, mod_mul(u, ht[slot].a, cv->r), cv->r);
                            uint64_t cand = mod_mul(da, mod_inv(db, cv->r), cv->r);
                            Point chk = ec_mul(cand, P, cv->a, cv->p);
                            if (!chk.inf && chk.x == Q.x && chk.y == Q.y) {
                                res.found_n = cand;
                                res.verified = 1;
                                solved = 1;
                                break;
                            }
                        }
                        break;
                    }
                    slot = (slot + 1) & ht_mask;
                }
                if (!solved && !ht[slot].used) {
                    ht[slot].used = 1; ht[slot].x = cur.pt.x; ht[slot].y = cur.pt.y;
                    ht[slot].a = cur.a; ht[slot].b = cur.b;
                    res.dp_stored++;
                }
                break;
            }
        }
        if (!solved && trail_steps >= max_trail) {
            res.trapped_aborts++;
            res.waste_ops += trail_steps;
        }
    }

    free(ht);
    return res;
}

typedef struct {
    const Curve *cv;
    int fam;
    int table_s;
    int start_idx, end_idx;
    uint64_t base_seed;
    SolveResult *out;
} WorkerArgs;

static void *worker_fn(void *arg) {
    WorkerArgs *wa = (WorkerArgs *)arg;
    for (int i = wa->start_idx; i < wa->end_idx; i++) {
        uint64_t seed = wa->base_seed + (uint64_t)i * 1000003ULL;
        wa->out[i] = solve_one(wa->cv, wa->fam, wa->table_s, seed);
    }
    return NULL;
}

static int cmp_double(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

int main(void) {
    int n_solves = 50;
    int n_threads = 8;
    int s_vals[4] = {32, 64, 128, 256};

    Curve cm_curves[4] = {
        {24, 1, 16777213ULL,    0, 7,  16770451ULL,    4527456ULL,     14401602ULL,   0, 0, 4},
        {28, 1, 268435147ULL,   0, 3,  268402669ULL,   0,              263691965ULL,  0, 0, 5},
        {32, 1, 4294966981ULL,  0, 13, 4294939651ULL,  0,              2626719654ULL, 0, 0, 6},
        {36, 1, 68719476247ULL, 0, 3,  68719300873ULL, 0,              8931357878ULL, 0, 0, 7}
    };
    Curve gen_curves[4] = {
        {24, 0, 16777213ULL,    1, 94,  16776623ULL,    0, 0, 2, 15147000ULL,    4},
        {28, 0, 268435147ULL,   1, 61,  268426159ULL,   0, 0, 2, 104283015ULL,   5},
        {32, 0, 4294966981ULL,  1, 21,  4294924759ULL,  0, 0, 3, 537018556ULL,   6},
        {36, 0, 68719476247ULL, 1, 205, 68719449479ULL, 0, 0, 2, 54494055802ULL, 7}
    };

    /* Load exact CM curves from ../T-0950/curves.txt */
    FILE *cf = fopen("../T-0950/curves.txt", "r");
    if (!cf) { fprintf(stderr, "Cannot open ../T-0950/curves.txt\n"); return 1; }
    for (int i = 0; i < 4; i++) {
        uint64_t dummy_c;
        if (fscanf(cf, "%d %llu %llu %llu %llu %llu %llu %llu %llu %d",
                   &cm_curves[i].bits, &cm_curves[i].p, &dummy_c, &cm_curves[i].b,
                   &cm_curves[i].r, &cm_curves[i].beta, &cm_curves[i].lam,
                   &cm_curves[i].Px, &cm_curves[i].Py, &cm_curves[i].dp_bits) != 10) {
            fprintf(stderr, "Failed reading curves.txt\n"); return 1;
        }
        cm_curves[i].a = 0;
        cm_curves[i].is_cm = 1;
    }
    fclose(cf);

    FILE *outf = fopen("sweep_raw.csv", "w");
    fprintf(outf, "bits,family,s,trial,found_n,verified,ops,waste_ops,trails,dp_stored,escaped_events,trapped_aborts\n");

    SolveResult *buf = (SolveResult *)malloc((size_t)n_solves * sizeof(SolveResult));
    double *c_arr = (double *)malloc((size_t)n_solves * sizeof(double));

    for (int ci = 0; ci < 4; ci++) {
        for (int si = 0; si < 4; si++) {
            int s = s_vals[si];
            for (int fi = 0; fi < NUM_FAMS; fi++) {
                const Curve *cv = (fi == F_GEN_G2) ? &gen_curves[ci] : &cm_curves[ci];
                pthread_t th[8];
                WorkerArgs wa[8];
                int chunk = (n_solves + n_threads - 1) / n_threads;
                uint64_t base_seed = 9520001ULL + (uint64_t)ci * 1000000ULL + (uint64_t)si * 100000ULL + (uint64_t)fi * 10000ULL;
                int active = 0;
                for (int t = 0; t < n_threads; t++) {
                    int st = t * chunk, en = st + chunk;
                    if (en > n_solves) en = n_solves;
                    if (st >= en) break;
                    wa[t].cv = cv; wa[t].fam = fi; wa[t].table_s = s;
                    wa[t].start_idx = st; wa[t].end_idx = en;
                    wa[t].base_seed = base_seed; wa[t].out = buf;
                    pthread_create(&th[t], NULL, worker_fn, &wa[t]);
                    active++;
                }
                for (int t = 0; t < active; t++) pthread_join(th[t], NULL);

                int ver = 0;
                double sr = sqrt((double)cv->r);
                double sum_ops = 0, sum_waste = 0;
                for (int i = 0; i < n_solves; i++) {
                    SolveResult *r = &buf[i];
                    ver += r->verified;
                    c_arr[i] = (double)r->ops / sr;
                    sum_ops += (double)r->ops;
                    sum_waste += (double)r->waste_ops;
                    fprintf(outf, "%d,%s,%d,%d,%llu,%d,%llu,%llu,%llu,%llu,%llu,%llu\n",
                            cv->bits, FAM_NAMES[fi], s, i,
                            r->found_n, r->verified, r->ops, r->waste_ops,
                            r->trails, r->dp_stored, r->escaped_events, r->trapped_aborts);
                }
                qsort(c_arr, (size_t)n_solves, sizeof(double), cmp_double);
                double med_c = 0.5 * (c_arr[n_solves / 2 - 1] + c_arr[n_solves / 2]);
                printf("k=%2d s=%3d %-6s | ver=%2d/%d | med_c=%.4f | waste=%.4f\n",
                       cv->bits, s, FAM_NAMES[fi], ver, n_solves, med_c, sum_waste / sum_ops);
                fflush(stdout);
            }
        }
    }

    free(c_arr);
    free(buf);
    fclose(outf);
    return 0;
}
