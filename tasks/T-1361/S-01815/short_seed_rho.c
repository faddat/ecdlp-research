/*
 * short_seed_rho.c — Blind real-EC distinguished-point Pollard rho benchmark for T-1361 (R32.3).
 * Compares two explicit short-seed models across s in {8, 12, 16, 20, 24, 32, 64} bits:
 *   arm 0 (master_seed_s):   one s-bit master seed expanded by 64-bit SplitMix64 for table + starts
 *   arm 1 (walker_entropy_s): each walker start / restart drawn from an s-bit seed space [0, 2^s)
 *                             expanded by SplitMix64 (tests exact 2^{s/2} birthday start-collision degeneracy)
 *
 * Strictly blind: secret n is used ONLY to generate public target Q = [n]P before the walk begins,
 * and NEVER read inside the rho walk. Every recovered candidate k is checked via [k]P == Q.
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
    while (nr) {
        i128 q = r / nr;
        i128 tmp = t - q * nt; t = nt; nt = tmp;
        tmp = r - q * nr; r = nr; nr = tmp;
    }
    if (t < 0) t += (i128)PP;
    return (u64)t;
}
static inline u64 rmul(u64 a, u64 b) { return (u64)((u128)a * b % RR); }
static inline u64 rinv(u64 a) {
    i128 t = 0, nt = 1, r = (i128)RR, nr = (i128)a;
    while (nr) {
        i128 q = r / nr;
        i128 tmp = t - q * nt; t = nt; nt = tmp;
        tmp = r - q * nr; r = nr; nr = tmp;
    }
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
    while (k) {
        if (k & 1) R = ec_add(R, P);
        P = ec_add(P, P);
        k >>= 1;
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

typedef struct { u64 x, y, a, b; int used; } HEnt;
static HEnt htab[HTSIZE];

static void draw_start(int arm, int sbits, u64 *rng_st, u64 inst_salt, Pt P0, Pt Q0,
                       u64 *x, u64 *y, u64 *a, u64 *b) {
    for (;;) {
        u64 a0, b0;
        if (arm == 0 || sbits >= 64) {
            a0 = sm64_next(rng_st) % RR;
            b0 = sm64_next(rng_st) % RR;
        } else {
            /* Draw an s-bit start seed from [0, 2^s), expand deterministically via SplitMix64 */
            u64 mask = (sbits == 64) ? ~0ULL : ((1ULL << sbits) - 1ULL);
            u64 short_seed = sm64_next(rng_st) & mask;
            u64 st = sm64_mix(short_seed ^ inst_salt);
            a0 = sm64_next(&st) % RR;
            b0 = sm64_next(&st) % RR;
        }
        Pt R = ec_add(ec_mul(a0, P0), ec_mul(b0, Q0));
        if (!R.inf) {
            *x = R.x; *y = R.y; *a = a0; *b = b0;
            return;
        }
    }
}

int main(int argc, char **argv) {
    /* Args: p a b r Px Py bits dpb cap n_inst seed_base */
    if (argc < 12) { fprintf(stderr, "bad args\n"); return 2; }
    PP = strtoull(argv[1], NULL, 10);
    CA = strtoull(argv[2], NULL, 10);
    CB = strtoull(argv[3], NULL, 10);
    RR = strtoull(argv[4], NULL, 10);
    Pt P0 = { strtoull(argv[5], NULL, 10), strtoull(argv[6], NULL, 10), 0 };
    int bits = atoi(argv[7]);
    int dpb = atoi(argv[8]);
    u64 cap = strtoull(argv[9], NULL, 10);
    int n_inst = atoi(argv[10]);
    u64 seed_base = strtoull(argv[11], NULL, 10);

    int s_list[7] = {8, 12, 16, 20, 24, 32, 64};
    u64 dp_mask = (1ULL << dpb) - 1ULL;
    u64 max_walk = 24ULL << dpb;

    for (int arm = 0; arm < 2; arm++) {
        for (int si = 0; si < 7; si++) {
            int sbits = s_list[si];
            u64 s_mask = (sbits == 64) ? ~0ULL : ((1ULL << sbits) - 1ULL);
            for (int inst = 0; inst < n_inst; inst++) {
                /* Generate blind random secret n in [1, r-1] independent of solver seed */
                u64 sec_st = sm64_mix(seed_base ^ ((u64)bits << 40) ^ ((u64)arm << 32) ^ ((u64)sbits << 20) ^ (u64)inst);
                u64 secret_n = 1 + (sm64_next(&sec_st) % (RR - 1));
                Pt Q0 = ec_mul(secret_n, P0);

                /* Initialize solver PRG from s-bit seed (arm 0) or full seed with s-bit walker draws (arm 1) */
                u64 raw_seed = sm64_next(&sec_st);
                u64 rng_st = (arm == 0 && sbits < 64) ? (raw_seed & s_mask) : raw_seed;
                u64 inst_salt = sm64_mix(0x517CC1B727220A95ULL ^ ((u64)bits << 16) ^ (u64)inst);

                /* Build LSTEPS r-adding step table */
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
                for (int w = 0; w < WCOUNT; w++) {
                    draw_start(arm, sbits, &rng_st, inst_salt, P0, Q0, &wx[w], &wy[w], &wa[w], &wb[w]);
                    wl[w] = 0;
                }

                u64 adds = 0, fruitless_merges = 0, cycle_resets = 0, dp_inserts = 0;
                int solved = 0;
                u64 k_found = 0;

                while (!solved && adds < cap) {
                    for (int w = 0; w < WCOUNT && !solved && adds < cap; w++) {
                        int j = (int)((wx[w] * 0x9E3779B97F4A7C15ULL) >> 60); /* 4 bits -> 0..15 */
                        Pt cur = {wx[w], wy[w], 0};
                        if (cur.x == S[j].x) {
                            cycle_resets++;
                            draw_start(arm, sbits, &rng_st, inst_salt, P0, Q0, &wx[w], &wy[w], &wa[w], &wb[w]);
                            wl[w] = 0;
                            continue;
                        }
                        Pt nxt = ec_add(cur, S[j]);
                        adds++;
                        if (nxt.inf) {
                            cycle_resets++;
                            draw_start(arm, sbits, &rng_st, inst_salt, P0, Q0, &wx[w], &wy[w], &wa[w], &wb[w]);
                            wl[w] = 0;
                            continue;
                        }
                        wx[w] = nxt.x; wy[w] = nxt.y;
                        wa[w] = (wa[w] + sa[j]) % RR;
                        wb[w] = (wb[w] + sb[j]) % RR;
                        wl[w]++;

                        if ((((wx[w] * 0xD6E8FEB86659FD93ULL) >> 20) & dp_mask) == 0) {
                            u64 h = (wx[w] * 0x9E3779B97F4A7C15ULL) >> (64 - HTBITS);
                            for (int probe = 0; probe < HTSIZE; probe++) {
                                HEnt *e = &htab[h];
                                if (!e->used) {
                                    e->used = 1; e->x = wx[w]; e->y = wy[w]; e->a = wa[w]; e->b = wb[w];
                                    dp_inserts++;
                                    break;
                                }
                                if (e->x == wx[w]) {
                                    /* Match on x: either same y (P1 == P2) or negated y (P1 == -P2) */
                                    u64 da, db;
                                    if (e->y == wy[w]) {
                                        da = (wa[w] + RR - e->a) % RR;
                                        db = (e->b + RR - wb[w]) % RR;
                                    } else {
                                        da = (wa[w] + e->a) % RR;
                                        db = (RR - ((wb[w] + e->b) % RR)) % RR;
                                    }
                                    if (db == 0) {
                                        fruitless_merges++;
                                    } else {
                                        u64 cand = rmul(da, rinv(db));
                                        Pt chk = ec_mul(cand, P0);
                                        if (!chk.inf && chk.x == Q0.x && chk.y == Q0.y) {
                                            k_found = cand;
                                            solved = 1;
                                        } else {
                                            fruitless_merges++;
                                        }
                                    }
                                    break;
                                }
                                h = (h + 1) & HTMASK;
                            }
                            if (!solved) {
                                draw_start(arm, sbits, &rng_st, inst_salt, P0, Q0, &wx[w], &wy[w], &wa[w], &wb[w]);
                                wl[w] = 0;
                            }
                        } else if (wl[w] > max_walk) {
                            cycle_resets++;
                            draw_start(arm, sbits, &rng_st, inst_salt, P0, Q0, &wx[w], &wy[w], &wa[w], &wb[w]);
                            wl[w] = 0;
                        }
                    }
                }
                /* Compact CSV line: bits,arm,sbits,inst,Qx,Qy,solved,k_found,adds,fruitless_merges,cycle_resets,dp_inserts */
                printf("%d,%d,%d,%d,%llu,%llu,%d,%llu,%llu,%llu,%llu,%llu\n",
                       bits, arm, sbits, inst,
                       (unsigned long long)Q0.x, (unsigned long long)Q0.y,
                       solved, (unsigned long long)k_found,
                       (unsigned long long)adds, (unsigned long long)fruitless_merges,
                       (unsigned long long)cycle_resets, (unsigned long long)dp_inserts);
            }
        }
    }
    return 0;
}
