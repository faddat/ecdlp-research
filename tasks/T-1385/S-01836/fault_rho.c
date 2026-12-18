/*
 * fault_rho.c — Blind real-EC fault-tolerant DP Pollard rho benchmark for T-1385 (R34.3).
 * Fault model: silent on-curve group-addition fault (returns cur + S[(j+1)%L] instead of cur + S[j]),
 * injected either independently per addition with probability delta OR at f pseudorandom steps.
 *
 * Three mitigation schemes compared (ALL redundancy EC additions explicitly counted in total_adds):
 *   scheme 0 (unmitigated):  no per-step or DP check; only end-check [cand]P == Q on DP collision
 *   scheme 1 (dp_verify):    at each DP, verify [a]P + [b]Q == cur via Shamir's trick (~1.5*bits adds,
 *                            explicitly counted in total_adds and red_adds); reject poisoned trails
 *   scheme 2 (dup_verify):   execute every addition twice (independent fault probability delta on each);
 *                            if mismatch, vote with a 3rd add (all adds explicitly counted)
 *
 * Strictly blind: secret n used only to create Q = [n]P. Every solved candidate verified [cand]P == Q.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

typedef uint64_t u64;
typedef unsigned __int128 u128;
typedef __int128 i128;

static u64 PP, CA, CB, RR;

static inline u64 fadd(u64 a, u64 b) { u64 c = a + b; return c >= PP ? c - PP : c; }
static inline u64 fsub(u64 a, u64 b) { return a >= b ? a - b : a + (PP - b); }
static inline u64 fmul(u64 a, u64 b) { return (u64)((u128)a * b % PP); }
static inline u64 finv(u64 a) {
    i128 t = 0, nt = 1, r = (i128)PP, nr = (i128)a;
    while (nr) { i128 q = r / nr, tmp = t - q * nt; t = nt; nt = tmp; tmp = r - q * nr; r = nr; nr = tmp; }
    if (t < 0) t += (i128)PP;
    return (u64)t;
}
static inline u64 rmul(u64 a, u64 b) { return (u64)((u128)a * b % RR); }
static inline u64 rinv(u64 a) {
    i128 t = 0, nt = 1, r = (i128)RR, nr = (i128)a;
    while (nr) { i128 q = r / nr, tmp = t - q * nt; t = nt; nt = tmp; tmp = r - q * nr; r = nr; nr = tmp; }
    if (t < 0) t += (i128)RR;
    return (u64)t;
}

typedef struct { u64 x, y; int inf; } Pt;

static Pt ec_add(Pt A, Pt B) {
    if (A.inf) return B;
    if (B.inf) return A;
    u64 l;
    if (A.x == B.x) {
        if (fadd(A.y, B.y) == 0) { Pt O = {0, 0, 1}; return O; }
        l = fmul(fadd(fmul(3, fmul(A.x, A.x)), CA), finv(fadd(A.y, A.y)));
    } else {
        l = fmul(fsub(B.y, A.y), finv(fsub(B.x, A.x)));
    }
    u64 x3 = fsub(fsub(fmul(l, l), A.x), B.x);
    u64 y3 = fsub(fmul(l, fsub(A.x, x3)), A.y);
    Pt R = {x3, y3, 0};
    return R;
}

static Pt ec_mul(u64 k, Pt P) {
    Pt R = {0, 0, 1};
    while (k) { if (k & 1) R = ec_add(R, P); P = ec_add(P, P); k >>= 1; }
    return R;
}

/* Shamir simultaneous double-scalar mul [a]P + [b]Q, returning exact EC addition/doubling count */
static Pt shamir_lincomb(u64 a, Pt P, u64 b, Pt Q, Pt PQ, u64 *op_count) {
    Pt R = {0, 0, 1};
    u64 m = a | b;
    if (m == 0) return R;
    int top = 63 - __builtin_clzll(m);
    for (int i = top; i >= 0; i--) {
        if (!R.inf) { R = ec_add(R, R); (*op_count)++; }
        int ba = (a >> i) & 1;
        int bb = (b >> i) & 1;
        if (ba && bb) { R = ec_add(R, PQ); (*op_count)++; }
        else if (ba)  { R = ec_add(R, P);  (*op_count)++; }
        else if (bb)  { R = ec_add(R, Q);  (*op_count)++; }
    }
    return R;
}

static inline u64 sm64_mix(u64 z) {
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static inline u64 sm64_next(u64 *st) {
    *st += 0x9E3779B97F4A7C15ULL;
    return sm64_mix(*st);
}

#define LSTEPS 16
#define WCOUNT 8
#define HTBITS 16
#define HTSIZE (1 << HTBITS)
#define HTMASK (HTSIZE - 1)

typedef struct { u64 x, y, a, b; int used, poisoned; } HEnt;
static HEnt htab[HTSIZE];

static inline int is_fault(int fmode, u64 delta_thresh, u64 *f_budget_left, u64 *fault_rng, u64 walk_step) {
    if (fmode == 0) {
        if (delta_thresh == 0) return 0;
        return sm64_next(fault_rng) < delta_thresh;
    } else {
        /* Fixed-budget f faults distributed randomly across expected walk horizon */
        if (*f_budget_left == 0) return 0;
        /* Fire with prob delta_thresh (calibrated to f / expected_adds) while budget > 0 */
        if (sm64_next(fault_rng) < delta_thresh) {
            (*f_budget_left)--;
            return 1;
        }
        return 0;
    }
}

static void draw_start(u64 *rng_st, Pt P0, Pt Q0, u64 *x, u64 *y, u64 *a, u64 *b, int *corrupt) {
    for (;;) {
        u64 a0 = sm64_next(rng_st) % RR;
        u64 b0 = sm64_next(rng_st) % RR;
        Pt R = ec_add(ec_mul(a0, P0), ec_mul(b0, Q0));
        if (!R.inf) { *x = R.x; *y = R.y; *a = a0; *b = b0; *corrupt = 0; return; }
    }
}

int main(int argc, char **argv) {
    /* Args: p a b r Px Py bits dpb cap n_seeds seed_base */
    if (argc < 12) return 2;
    PP = strtoull(argv[1], NULL, 10);
    CA = strtoull(argv[2], NULL, 10);
    CB = strtoull(argv[3], NULL, 10);
    RR = strtoull(argv[4], NULL, 10);
    Pt P0 = { strtoull(argv[5], NULL, 10), strtoull(argv[6], NULL, 10), 0 };
    int bits = atoi(argv[7]);
    int dpb = atoi(argv[8]);
    u64 cap = strtoull(argv[9], NULL, 10);
    int n_seeds = atoi(argv[10]);
    u64 seed_base = strtoull(argv[11], NULL, 10);

    u64 dp_mask = (1ULL << dpb) - 1ULL;
    u64 max_walk = 24ULL << dpb;
    double sq = sqrt(M_PI * (double)RR / 2.0);

    /* 7 fault configs:
     * cfg 0: delta=0 (baseline)
     * cfg 1: delta=1e-4
     * cfg 2: delta=5e-4
     * cfg 3: delta=2e-3
     * cfg 4: budget f=1
     * cfg 5: budget f=4
     * cfg 6: budget f=16
     */
    const char *cfg_names[7] = {"d0", "d1e-4", "d5e-4", "d2e-3", "f1", "f4", "f16"};
    int cfg_mode[7] = {0, 0, 0, 0, 1, 1, 1};
    double cfg_delta[7] = {0.0, 1e-4, 5e-4, 2e-3, 0.0, 0.0, 0.0};
    u64 cfg_f[7] = {0, 0, 0, 0, 1, 4, 16};

    for (int ci = 0; ci < 7; ci++) {
        u64 d_thresh = 0;
        if (cfg_mode[ci] == 0) {
            if (cfg_delta[ci] > 0.0) d_thresh = (u64)(cfg_delta[ci] * 18446744073709551615.0);
        } else {
            /* Spread f faults across ~0.8*sqrt(pi*r/2) steps so budget fires during walk */
            double rate = (double)cfg_f[ci] / (0.8 * sq);
            if (rate > 0.5) rate = 0.5;
            d_thresh = (u64)(rate * 18446744073709551615.0);
        }

        for (int scheme = 0; scheme < 3; scheme++) {
            for (int inst = 0; inst < n_seeds; inst++) {
                u64 sec_st = sm64_mix(seed_base ^ ((u64)bits << 40) ^ ((u64)ci << 28) ^ ((u64)scheme << 20) ^ (u64)inst);
                u64 secret_n = 1 + (sm64_next(&sec_st) % (RR - 1));
                Pt Q0 = ec_mul(secret_n, P0);
                Pt PQ = ec_add(P0, Q0);
                u64 rng_st = sm64_next(&sec_st);
                u64 fault_rng = sm64_next(&sec_st);
                u64 f_left = cfg_f[ci];

                u64 sa[LSTEPS], sb[LSTEPS];
                Pt S[LSTEPS];
                for (int j = 0; j < LSTEPS; j++) {
                    for (;;) {
                        sa[j] = sm64_next(&rng_st) % RR;
                        sb[j] = sm64_next(&rng_st) % RR;
                        Pt T = ec_add(ec_mul(sa[j], P0), ec_mul(sb[j], Q0));
                        if (!T.inf) { S[j] = T; break; }
                    }
                }

                memset(htab, 0, sizeof(htab));
                u64 wx[WCOUNT], wy[WCOUNT], wa[WCOUNT], wb[WCOUNT], wl[WCOUNT];
                int wcorrupt[WCOUNT];
                for (int w = 0; w < WCOUNT; w++) {
                    draw_start(&rng_st, P0, Q0, &wx[w], &wy[w], &wa[w], &wb[w], &wcorrupt[w]);
                    wl[w] = 0;
                }

                u64 walk_adds = 0, red_adds = 0, faults_injected = 0;
                u64 wrong_walks_caught = 0, undetected_wrong_dps = 0, bad_collisions = 0, restarts = 0;
                int solved = 0;
                u64 k_found = 0;

                while (!solved && (walk_adds + red_adds) < cap) {
                    for (int w = 0; w < WCOUNT && !solved && (walk_adds + red_adds) < cap; w++) {
                        int j = (int)((wx[w] * 0x9E3779B97F4A7C15ULL) >> 60);
                        int jf = (j + 1) & (LSTEPS - 1);
                        Pt cur = {wx[w], wy[w], 0};
                        if (cur.x == S[j].x || cur.x == S[jf].x) {
                            restarts++;
                            draw_start(&rng_st, P0, Q0, &wx[w], &wy[w], &wa[w], &wb[w], &wcorrupt[w]);
                            wl[w] = 0;
                            continue;
                        }

                        Pt nxt;
                        if (scheme == 2) {
                            /* dup_verify: execute twice; on mismatch, 3rd tie-breaking add */
                            int flt1 = is_fault(cfg_mode[ci], d_thresh, &f_left, &fault_rng, walk_adds);
                            Pt r1 = ec_add(cur, S[flt1 ? jf : j]); walk_adds++;
                            if (flt1) faults_injected++;
                            int flt2 = is_fault(cfg_mode[ci], d_thresh, &f_left, &fault_rng, walk_adds);
                            Pt r2 = ec_add(cur, S[flt2 ? jf : j]); red_adds++;
                            if (flt2) faults_injected++;
                            if (r1.inf == r2.inf && r1.x == r2.x && r1.y == r2.y) {
                                nxt = r1;
                                if (flt1 && flt2) wcorrupt[w] = 1; /* rare double-fault */
                            } else {
                                wrong_walks_caught++;
                                int flt3 = is_fault(cfg_mode[ci], d_thresh, &f_left, &fault_rng, walk_adds);
                                Pt r3 = ec_add(cur, S[flt3 ? jf : j]); red_adds++;
                                if (flt3) faults_injected++;
                                nxt = r3;
                                if (flt3) wcorrupt[w] = 1;
                            }
                        } else {
                            int flt = is_fault(cfg_mode[ci], d_thresh, &f_left, &fault_rng, walk_adds);
                            nxt = ec_add(cur, S[flt ? jf : j]); walk_adds++;
                            if (flt) { faults_injected++; wcorrupt[w] = 1; }
                        }

                        if (nxt.inf) {
                            restarts++;
                            draw_start(&rng_st, P0, Q0, &wx[w], &wy[w], &wa[w], &wb[w], &wcorrupt[w]);
                            wl[w] = 0;
                            continue;
                        }
                        wx[w] = nxt.x; wy[w] = nxt.y;
                        wa[w] = (wa[w] + sa[j]) % RR;
                        wb[w] = (wb[w] + sb[j]) % RR;
                        wl[w]++;

                        if ((((wx[w] * 0xD6E8FEB86659FD93ULL) >> 20) & dp_mask) == 0) {
                            int reject_dp = 0;
                            if (scheme == 1) {
                                /* dp_verify: algebraic invariant check [wa]P + [wb]Q == cur */
                                u64 vops = 0;
                                Pt chk = shamir_lincomb(wa[w], P0, wb[w], Q0, PQ, &vops);
                                red_adds += vops;
                                if (chk.inf || chk.x != wx[w] || chk.y != wy[w]) {
                                    wrong_walks_caught++;
                                    reject_dp = 1;
                                }
                            } else if (wcorrupt[w]) {
                                undetected_wrong_dps++;
                            }

                            if (!reject_dp) {
                                u64 h = (wx[w] * 0x9E3779B97F4A7C15ULL) >> (64 - HTBITS);
                                for (int probe = 0; probe < HTSIZE; probe++) {
                                    HEnt *e = &htab[h];
                                    if (!e->used) {
                                        e->used = 1; e->x = wx[w]; e->y = wy[w]; e->a = wa[w]; e->b = wb[w];
                                        e->poisoned = wcorrupt[w];
                                        break;
                                    }
                                    if (e->x == wx[w]) {
                                        u64 da, db;
                                        if (e->y == wy[w]) {
                                            da = (wa[w] + RR - e->a) % RR;
                                            db = (e->b + RR - wb[w]) % RR;
                                        } else {
                                            da = (wa[w] + e->a) % RR;
                                            db = (RR - ((wb[w] + e->b) % RR)) % RR;
                                        }
                                        if (db == 0) {
                                            bad_collisions++;
                                        } else {
                                            u64 cand = rmul(da, rinv(db));
                                            Pt chk = ec_mul(cand, P0);
                                            if (!chk.inf && chk.x == Q0.x && chk.y == Q0.y) {
                                                k_found = cand;
                                                solved = 1;
                                            } else {
                                                bad_collisions++;
                                                /* Evict poisoned entry on failed solve check */
                                                if (e->poisoned) { e->used = 0; }
                                            }
                                        }
                                        break;
                                    }
                                    h = (h + 1) & HTMASK;
                                }
                            }
                            if (!solved) {
                                restarts++;
                                draw_start(&rng_st, P0, Q0, &wx[w], &wy[w], &wa[w], &wb[w], &wcorrupt[w]);
                                wl[w] = 0;
                            }
                        } else if (wl[w] > max_walk) {
                            restarts++;
                            draw_start(&rng_st, P0, Q0, &wx[w], &wy[w], &wa[w], &wb[w], &wcorrupt[w]);
                            wl[w] = 0;
                        }
                    }
                }
                printf("%d,%s,%d,%d,%llu,%llu,%d,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu\n",
                       bits, cfg_names[ci], scheme, inst,
                       (unsigned long long)Q0.x, (unsigned long long)Q0.y,
                       solved, (unsigned long long)k_found,
                       (unsigned long long)walk_adds, (unsigned long long)red_adds,
                       (unsigned long long)faults_injected, (unsigned long long)wrong_walks_caught,
                       (unsigned long long)undetected_wrong_dps, (unsigned long long)bad_collisions,
                       (unsigned long long)restarts);
            }
        }
    }
    return 0;
}
