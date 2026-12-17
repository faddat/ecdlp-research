#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <pthread.h>
#include <time.h>

typedef unsigned __int128 u128;

typedef struct {
    int bits;
    uint64_t p, c, b, r, beta, lam, Px, Py;
    int dp_bits;
} Curve;

typedef struct {
    uint64_t x, y;
    int inf;
} Point;

typedef struct {
    Point pt;
    uint64_t a, b; /* pt = a*P + b*Q */
} State;

static inline uint64_t mod_add(uint64_t a, uint64_t b, uint64_t m) {
    uint64_t s = a + b;
    return (s >= m) ? (s - m) : s;
}

static inline uint64_t mod_sub(uint64_t a, uint64_t b, uint64_t m) {
    return (a >= b) ? (a - b) : (a + m - b);
}

static inline uint64_t mod_mul(uint64_t a, uint64_t b, uint64_t m) {
    return (uint64_t)(((u128)a * (u128)b) % m);
}

static uint64_t mod_inv(uint64_t a, uint64_t m) {
    int64_t t = 0, newt = 1;
    int64_t r = (int64_t)m, newr = (int64_t)(a % m);
    while (newr != 0) {
        int64_t q = r / newr;
        int64_t tmp = t - q * newt; t = newt; newt = tmp;
        tmp = r - q * newr; r = newr; newr = tmp;
    }
    if (t < 0) t += (int64_t)m;
    return (uint64_t)t;
}

static inline Point ec_add(Point P, Point Q, uint64_t p) {
    if (P.inf) return Q;
    if (Q.inf) return P;
    uint64_t lam;
    if (P.x == Q.x) {
        if (mod_add(P.y, Q.y, p) == 0) {
            Point O = {0, 0, 1};
            return O;
        }
        uint64_t num = mod_mul(3, mod_mul(P.x, P.x, p), p);
        uint64_t den = mod_add(P.y, P.y, p);
        lam = mod_mul(num, mod_inv(den, p), p);
    } else {
        uint64_t num = mod_sub(Q.y, P.y, p);
        uint64_t den = mod_sub(Q.x, P.x, p);
        lam = mod_mul(num, mod_inv(den, p), p);
    }
    uint64_t x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), P.x, p), Q.x, p);
    uint64_t y3 = mod_sub(mod_mul(lam, mod_sub(P.x, x3, p), p), P.y, p);
    Point R = {x3, y3, 0};
    return R;
}

static Point ec_mul(uint64_t k, Point P, uint64_t p) {
    Point R = {0, 0, 1};
    Point A = P;
    while (k > 0) {
        if (k & 1) R = ec_add(R, A, p);
        A = ec_add(A, A, p);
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

enum {
    V_PLAIN = 0,
    V_G2_ESC = 1,
    V_G6_RAW = 2,
    V_G6_ESC = 3,
    V_G6_PHI_ADD = 4,
    V_G6_PSI_MIX = 5,
    NUM_VARIANTS = 6
};

static const char *VARIANT_NAMES[NUM_VARIANTS] = {
    "plain", "g2_esc", "g6_raw", "g6_esc", "g6_phi_add", "g6_psi_mix"
};

#define TABLE_L 64
#define RING_W 8

typedef struct {
    uint64_t x;
    uint64_t y;
    uint64_t a;
    uint64_t b;
    uint8_t used;
} DPEntry;

typedef struct {
    uint64_t ops;
    uint64_t waste_ops;
    uint64_t trails;
    uint64_t dp_stored;
    uint64_t total_dp_len;
    uint64_t cyc1, cyc2, cyc3, cyc4, cyc6, cyc_other;
    uint64_t escaped_events;
    uint64_t trapped_aborts;
    uint64_t cyc2_clean;
    uint64_t cyc2_aborted;
    uint64_t clean_ops;
    uint64_t aborted_ops;
    uint64_t secret_n;
    uint64_t found_n;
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

static inline void step_raw(State *S, int variant, const Curve *cv,
                            const State *tab, uint64_t beta2, uint64_t lam2,
                            uint64_t mu, uint64_t salt, int idx_override) {
    uint64_t j = (idx_override >= 0) ? (uint64_t)idx_override : (hash_x(S->pt.x, salt) & (TABLE_L - 1));
    if (variant == V_PLAIN) {
        S->pt = ec_add(S->pt, tab[j].pt, cv->p);
        S->a = mod_add(S->a, tab[j].a, cv->r);
        S->b = mod_add(S->b, tab[j].b, cv->r);
    } else if (variant == V_G2_ESC) {
        S->pt = ec_add(S->pt, tab[j].pt, cv->p);
        S->a = mod_add(S->a, tab[j].a, cv->r);
        S->b = mod_add(S->b, tab[j].b, cv->r);
        canon_g2(S, cv);
    } else if (variant == V_G6_RAW || variant == V_G6_ESC) {
        S->pt = ec_add(S->pt, tab[j].pt, cv->p);
        S->a = mod_add(S->a, tab[j].a, cv->r);
        S->b = mod_add(S->b, tab[j].b, cv->r);
        canon_g6(S, cv, beta2, lam2);
    } else if (variant == V_G6_PHI_ADD) {
        int e = (int)(j % 3);
        if (e == 1) {
            S->pt.x = mod_mul(S->pt.x, cv->beta, cv->p);
            S->a = mod_mul(S->a, cv->lam, cv->r);
            S->b = mod_mul(S->b, cv->lam, cv->r);
        } else if (e == 2) {
            S->pt.x = mod_mul(S->pt.x, beta2, cv->p);
            S->a = mod_mul(S->a, lam2, cv->r);
            S->b = mod_mul(S->b, lam2, cv->r);
        }
        S->pt = ec_add(S->pt, tab[j].pt, cv->p);
        S->a = mod_add(S->a, tab[j].a, cv->r);
        S->b = mod_add(S->b, tab[j].b, cv->r);
        canon_g6(S, cv, beta2, lam2);
    } else if (variant == V_G6_PSI_MIX) {
        if (j < 48 || idx_override >= 0) {
            uint64_t jj = j & (TABLE_L - 1);
            int e = (int)(jj % 3);
            if (e == 1) {
                S->pt.x = mod_mul(S->pt.x, cv->beta, cv->p);
                S->a = mod_mul(S->a, cv->lam, cv->r);
                S->b = mod_mul(S->b, cv->lam, cv->r);
            } else if (e == 2) {
                S->pt.x = mod_mul(S->pt.x, beta2, cv->p);
                S->a = mod_mul(S->a, lam2, cv->r);
                S->b = mod_mul(S->b, lam2, cv->r);
            }
            S->pt = ec_add(S->pt, tab[jj].pt, cv->p);
            S->a = mod_add(S->a, tab[jj].a, cv->r);
            S->b = mod_add(S->b, tab[jj].b, cv->r);
            canon_g6(S, cv, beta2, lam2);
        } else if (j < 56) {
            /* Doubling: 2R */
            S->pt = ec_add(S->pt, S->pt, cv->p);
            S->a = mod_add(S->a, S->a, cv->r);
            S->b = mod_add(S->b, S->b, cv->r);
            canon_g6(S, cv, beta2, lam2);
        } else {
            /* Degree-3 CM endomorphism psi(R) = phi(R) - phi^2(R) = [mu]R */
            Point p1 = { mod_mul(S->pt.x, cv->beta, cv->p), S->pt.y, S->pt.inf };
            Point p2 = { mod_mul(S->pt.x, beta2, cv->p), S->pt.inf ? 0 : (cv->p - S->pt.y), S->pt.inf };
            S->pt = ec_add(p1, p2, cv->p);
            S->a = mod_mul(S->a, mu, cv->r);
            S->b = mod_mul(S->b, mu, cv->r);
            canon_g6(S, cv, beta2, lam2);
        }
    }
}

static inline void record_cycle(SolveResult *res, int clen) {
    if (clen == 1) res->cyc1++;
    else if (clen == 2) res->cyc2++;
    else if (clen == 3) res->cyc3++;
    else if (clen == 4) res->cyc4++;
    else if (clen == 6) res->cyc6++;
    else res->cyc_other++;
}

static SolveResult solve_one(const Curve *cv, int variant, uint64_t seed) {
    SolveResult res;
    memset(&res, 0, sizeof(res));

    uint64_t rng = seed;
    Point P = {cv->Px, cv->Py, 0};
    uint64_t n = 1 + (splitmix64(&rng) % (cv->r - 2));
    Point Q = ec_mul(n, P, cv->p);
    res.secret_n = n;

    uint64_t beta2 = mod_mul(cv->beta, cv->beta, cv->p);
    uint64_t lam2 = mod_mul(cv->lam, cv->lam, cv->r);
    uint64_t mu = mod_add(1, mod_add(cv->lam, cv->lam, cv->r), cv->r);
    uint64_t salt = splitmix64(&rng);

    State tab[TABLE_L];
    for (int i = 0; i < TABLE_L; i++) {
        tab[i].a = 1 + (splitmix64(&rng) % (cv->r - 1));
        tab[i].b = 1 + (splitmix64(&rng) % (cv->r - 1));
        Point p1 = ec_mul(tab[i].a, P, cv->p);
        Point p2 = ec_mul(tab[i].b, Q, cv->p);
        tab[i].pt = ec_add(p1, p2, cv->p);
    }

    uint64_t dp_mask = (1ULL << cv->dp_bits) - 1;
    uint64_t max_trail = 20ULL * (1ULL << cv->dp_bits);
    int use_escape = (variant == V_G2_ESC || variant == V_G6_ESC ||
                      variant == V_G6_PHI_ADD || variant == V_G6_PSI_MIX);

    /* Hash table for DPs: size power of 2 */
    size_t ht_cap = 16384;
    if (cv->bits >= 36) ht_cap = 65536;
    DPEntry *ht = (DPEntry *)calloc(ht_cap, sizeof(DPEntry));
    size_t ht_mask = ht_cap - 1;

    uint64_t mults[6] = {1, cv->r - 1, cv->lam, cv->r - cv->lam, lam2, cv->r - lam2};
    int n_mults = (variant == V_PLAIN) ? 1 : (variant == V_G2_ESC ? 2 : 6);

    State ring[RING_W];

    int solved = 0;
    while (!solved) {
        State cur;
        cur.a = 1 + (splitmix64(&rng) % (cv->r - 1));
        cur.b = 1 + (splitmix64(&rng) % (cv->r - 1));
        cur.pt = ec_add(ec_mul(cur.a, P, cv->p), ec_mul(cur.b, Q, cv->p), cv->p);
        if (variant == V_G2_ESC) canon_g2(&cur, cv);
        else if (variant >= V_G6_RAW) canon_g6(&cur, cv, beta2, lam2);

        res.trails++;
        int ring_len = 0;
        int ring_pos = 0;
        uint64_t trail_steps = 0;
        uint64_t trail_cyc2 = 0;
        uint64_t trail_esc_ops = 0;
        int hit_dp_flag = 0;

        while (trail_steps < max_trail) {
            if (use_escape) {
                ring[ring_pos] = cur;
                ring_pos = (ring_pos + 1) % RING_W;
                if (ring_len < RING_W) ring_len++;
            }

            step_raw(&cur, variant, cv, tab, beta2, lam2, mu, salt, -1);
            res.ops++;
            trail_steps++;

            if (cur.pt.inf) {
                res.waste_ops += trail_steps;
                break;
            }

            if (use_escape) {
                /* Check if cur.pt.x matches any of the last ring_len states */
                int hit_idx = -1;
                int clen = 0;
                for (int k = 1; k <= ring_len; k++) {
                    int idx = (ring_pos - k + RING_W) % RING_W;
                    if (!ring[idx].pt.inf && ring[idx].pt.x == cur.pt.x && ring[idx].pt.y == cur.pt.y) {
                        hit_idx = idx;
                        clen = k;
                        break;
                    }
                }
                if (hit_idx >= 0) {
                    record_cycle(&res, clen);
                    if (clen == 2) trail_cyc2++;
                    res.escaped_events++;
                    /* Confluent escape: find canonical minimum x among the clen cycle states */
                    State cmin = ring[hit_idx];
                    for (int k = 1; k <= clen; k++) {
                        int idx = (ring_pos - k + RING_W) % RING_W;
                        if (ring[idx].pt.x < cmin.pt.x) {
                            cmin = ring[idx];
                        }
                    }
                    uint64_t base_j = hash_x(cmin.pt.x, salt) & (TABLE_L - 1);
                    State esc = cmin;
                    for (int off = 1; off <= 4; off++) {
                        esc = cmin;
                        step_raw(&esc, variant, cv, tab, beta2, lam2, mu, salt, (int)((base_j + off) & (TABLE_L - 1)));
                        res.ops++;
                        res.waste_ops++;
                        trail_esc_ops++;
                        int in_cyc = 0;
                        for (int k = 1; k <= clen; k++) {
                            int idx = (ring_pos - k + RING_W) % RING_W;
                            if (ring[idx].pt.x == esc.pt.x && ring[idx].pt.y == esc.pt.y) {
                                in_cyc = 1;
                                break;
                            }
                        }
                        if (!in_cyc && !esc.pt.inf) break;
                    }
                    cur = esc;
                    ring_len = 0;
                    ring_pos = 0;
                }
            }

            /* Check DP condition */
            if ((cur.pt.x & dp_mask) == 0) {
                res.total_dp_len += trail_steps;
                size_t slot = (size_t)(hash_x(cur.pt.x, 0x123456789abcdef0ULL) & ht_mask);
                while (ht[slot].used) {
                    if (ht[slot].x == cur.pt.x && ht[slot].y == cur.pt.y) {
                        /* Collision! Try recovering n */
                        for (int mi = 0; mi < n_mults; mi++) {
                            uint64_t u = mults[mi];
                            uint64_t db = mod_sub(mod_mul(u, ht[slot].b, cv->r), cur.b, cv->r);
                            if (db == 0) continue;
                            uint64_t da = mod_sub(cur.a, mod_mul(u, ht[slot].a, cv->r), cv->r);
                            uint64_t cand = mod_mul(da, mod_inv(db, cv->r), cv->r);
                            Point chk = ec_mul(cand, P, cv->p);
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
                    ht[slot].used = 1;
                    ht[slot].x = cur.pt.x;
                    ht[slot].y = cur.pt.y;
                    ht[slot].a = cur.a;
                    ht[slot].b = cur.b;
                    res.dp_stored++;
                }
                hit_dp_flag = 1;
                res.cyc2_clean += trail_cyc2;
                res.clean_ops += trail_steps + trail_esc_ops;
                break; /* Trail finished at DP */
            }
        }

        if (!hit_dp_flag && trail_steps >= max_trail) {
            res.cyc2_aborted += trail_cyc2;
            res.aborted_ops += trail_steps + trail_esc_ops;
            res.trapped_aborts++;
            res.waste_ops += trail_steps;
            /* Classify exact cycle length from current state */
            State anchor = cur;
            State probe = cur;
            int found_cyc = 0;
            for (int step = 1; step <= 64; step++) {
                step_raw(&probe, variant, cv, tab, beta2, lam2, mu, salt, -1);
                if (!probe.pt.inf && probe.pt.x == anchor.pt.x && probe.pt.y == anchor.pt.y) {
                    record_cycle(&res, step);
                    found_cyc = 1;
                    break;
                }
            }
            if (!found_cyc) res.cyc_other++;
        }
    }

    free(ht);
    return res;
}

typedef struct {
    const Curve *cv;
    int variant;
    int start_idx;
    int end_idx;
    uint64_t base_seed;
    SolveResult *out;
} WorkerArgs;

static void *worker_fn(void *arg) {
    WorkerArgs *wa = (WorkerArgs *)arg;
    for (int i = wa->start_idx; i < wa->end_idx; i++) {
        uint64_t seed = wa->base_seed + (uint64_t)i * 1000003ULL;
        wa->out[i] = solve_one(wa->cv, wa->variant, seed);
    }
    return NULL;
}

int main(int argc, char **argv) {
    int n_solves = 100;
    int n_threads = 8;
    if (argc >= 2) n_solves = atoi(argv[1]);

    Curve curves[4] = {
        {24, 16777213ULL,    3,   7,  16770451ULL,    4527456ULL,     14401602ULL,   1, 0, 4},
        {28, 268435147ULL,   309, 3,  268402669ULL,   0,              263691965ULL,  0, 0, 5},
        {32, 4294966981ULL,  315, 13, 4294939651ULL,  0,              2626719654ULL, 0, 0, 6},
        {36, 68719476247ULL, 489, 3,  68719300873ULL, 0,              8931357878ULL, 0, 0, 7}
    };

    /* Read exact curves from curves.txt (bits p c b r beta lam Px Py dp_bits) */
    FILE *cf = fopen("curves.txt", "r");
    if (!cf) { fprintf(stderr, "Cannot open curves.txt\n"); return 1; }
    for (int i = 0; i < 4; i++) {
        if (fscanf(cf, "%d %llu %llu %llu %llu %llu %llu %llu %llu %d",
                   &curves[i].bits, &curves[i].p, &curves[i].c, &curves[i].b,
                   &curves[i].r, &curves[i].beta, &curves[i].lam,
                   &curves[i].Px, &curves[i].Py, &curves[i].dp_bits) != 10) {
            fprintf(stderr, "Failed reading curves.txt line %d\n", i);
            return 1;
        }
    }
    fclose(cf);

    FILE *outf = fopen("raw_results.csv", "w");
    fprintf(outf, "bits,variant,trial,secret_n,found_n,verified,ops,waste_ops,trails,dp_stored,total_dp_len,cyc1,cyc2,cyc3,cyc4,cyc6,cyc_other,escaped_events,trapped_aborts,cyc2_clean,cyc2_aborted,clean_ops,aborted_ops\n");

    SolveResult *buf = (SolveResult *)malloc((size_t)n_solves * sizeof(SolveResult));

    for (int ci = 0; ci < 4; ci++) {
        for (int vi = 0; vi < NUM_VARIANTS; vi++) {
            pthread_t th[8];
            WorkerArgs wa[8];
            int chunk = (n_solves + n_threads - 1) / n_threads;
            uint64_t base_seed = 9500001ULL + (uint64_t)ci * 100000ULL + (uint64_t)vi * 10000ULL;
            int active = 0;
            for (int t = 0; t < n_threads; t++) {
                int s = t * chunk;
                int e = s + chunk;
                if (e > n_solves) e = n_solves;
                if (s >= e) break;
                wa[t].cv = &curves[ci];
                wa[t].variant = vi;
                wa[t].start_idx = s;
                wa[t].end_idx = e;
                wa[t].base_seed = base_seed;
                wa[t].out = buf;
                pthread_create(&th[t], NULL, worker_fn, &wa[t]);
                active++;
            }
            for (int t = 0; t < active; t++) pthread_join(th[t], NULL);

            double sum_ops = 0, sum_waste = 0;
            uint64_t tot_c2 = 0, tot_c3 = 0, tot_c4 = 0, tot_c6 = 0, tot_ver = 0;
            for (int i = 0; i < n_solves; i++) {
                SolveResult *r = &buf[i];
                sum_ops += (double)r->ops;
                sum_waste += (double)r->waste_ops;
                tot_c2 += r->cyc2;
                tot_c3 += r->cyc3;
                tot_c4 += r->cyc4;
                tot_c6 += r->cyc6;
                tot_ver += r->verified;
                fprintf(outf, "%d,%s,%d,%llu,%llu,%d,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu\n",
                        curves[ci].bits, VARIANT_NAMES[vi], i,
                        r->secret_n, r->found_n, r->verified,
                        r->ops, r->waste_ops, r->trails, r->dp_stored, r->total_dp_len,
                        r->cyc1, r->cyc2, r->cyc3, r->cyc4, r->cyc6, r->cyc_other,
                        r->escaped_events, r->trapped_aborts, r->cyc2_clean, r->cyc2_aborted, r->clean_ops, r->aborted_ops);
            }
            double mean_ops = sum_ops / n_solves;
            double c_r = mean_ops / sqrt((double)curves[ci].r);
            double wfrac = sum_waste / sum_ops;
            printf("k=%2d %-10s | ver=%llu/%d | mean_ops/sqrt(r)=%.4f | waste=%.4f | cyc(2,3,4,6)=(%llu,%llu,%llu,%llu)\n",
                   curves[ci].bits, VARIANT_NAMES[vi], tot_ver, n_solves, c_r, wfrac,
                   tot_c2, tot_c3, tot_c4, tot_c6);
            fflush(stdout);
        }
    }

    free(buf);
    fclose(outf);
    return 0;
}
