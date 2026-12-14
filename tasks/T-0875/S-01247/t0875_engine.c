#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

typedef uint64_t u64;
typedef unsigned __int128 u128;

static inline u64 modadd(u64 a, u64 b, u64 m) {
    u64 s = a + b;
    return (s >= m || s < a) ? s - m : s;
}
static inline u64 modsub(u64 a, u64 b, u64 m) {
    return (a >= b) ? (a - b) : (a + m - b);
}
static inline u64 modmul(u64 a, u64 b, u64 m) {
    return (u64)(((u128)a * (u128)b) % m);
}
static u64 modinv(u64 a, u64 m) {
    int64_t t = 0, nt = 1;
    int64_t r = (int64_t)m, nr = (int64_t)(a % m);
    while (nr != 0) {
        int64_t q = r / nr;
        int64_t tmp = t - q * nt; t = nt; nt = tmp;
        tmp = r - q * nr; r = nr; nr = tmp;
    }
    if (t < 0) t += (int64_t)m;
    return (u64)t;
}

typedef struct { u64 x, y; int inf; } Pt;

static inline Pt ec_add(Pt P, Pt Q, u64 p) {
    if (P.inf) return Q;
    if (Q.inf) return P;
    u64 lam;
    if (P.x == Q.x) {
        if (modadd(P.y, Q.y, p) == 0) return (Pt){0, 0, 1};
        u64 num = modmul(3, modmul(P.x, P.x, p), p);
        u64 den = modadd(P.y, P.y, p);
        lam = modmul(num, modinv(den, p), p);
    } else {
        lam = modmul(modsub(Q.y, P.y, p), modinv(modsub(Q.x, P.x, p), p), p);
    }
    u64 x3 = modsub(modsub(modmul(lam, lam, p), P.x, p), Q.x, p);
    u64 y3 = modsub(modmul(lam, modsub(P.x, x3, p), p), P.y, p);
    return (Pt){x3, y3, 0};
}

static Pt ec_mul(u64 k, Pt P, u64 p) {
    Pt R = {0, 0, 1}, A = P;
    while (k > 0) {
        if (k & 1) R = ec_add(R, A, p);
        A = ec_add(A, A, p);
        k >>= 1;
    }
    return R;
}

static inline u64 splitmix64(u64 *s) {
    u64 z = (*s += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

#define L_TAB 64
#define L_MASK 63

static inline int h_idx(u64 x) {
    return (int)(((x * 0x9E3779B97F4A7C15ULL) >> 32) & L_MASK);
}

typedef struct {
    int bits;
    u64 p, b, r, N;
    u64 Px, Py;
    u64 beta, beta2, lam, lam2;
} Curve;

typedef struct {
    u64 a[L_TAB];
    Pt pts[L_TAB];
} StepTable;

static inline void canon_g6(const Curve *C, Pt R, u64 a, u64 b, Pt *oP, u64 *oA, u64 *oB) {
    u64 cx = R.x, cy = R.y;
    u64 m = 1;
    u64 x1 = modmul(C->beta, R.x, C->p);
    u64 x2 = modmul(C->beta2, R.x, C->p);
    if (x1 < cx && x1 <= x2) { cx = x1; m = C->lam; }
    else if (x2 < cx && x2 < x1) { cx = x2; m = C->lam2; }
    if (cy > (C->p - 1) / 2) {
        cy = C->p - cy;
        m = (m == 0) ? 0 : (C->r - m);
    }
    *oP = (Pt){cx, cy, 0};
    *oA = modmul(a, m, C->r);
    *oB = modmul(b, m, C->r);
}

static inline void raw_step_idx(const Curve *C, const StepTable *T, Pt R, u64 a, u64 b, int idx, Pt *oR, u64 *oA, u64 *oB) {
    Pt R1 = ec_add(R, T->pts[idx], C->p);
    if (R1.inf) {
        idx = (idx + 1) & L_MASK;
        R1 = ec_add(R, T->pts[idx], C->p);
    }
    canon_g6(C, R1, modadd(a, T->a[idx], C->r), b, oR, oA, oB);
}

/* Strictly memoryless, confluent G_6-class step with optional canonical-max 2-cycle & phi-3-cycle escape */
static inline void step_g6(const Curve *C, const StepTable *T, int use_escape, Pt *R, u64 *a, u64 *b, u64 *op_cnt) {
    int idx = h_idx(R->x);
    Pt R1; u64 a1, b1;
    raw_step_idx(C, T, *R, *a, *b, idx, &R1, &a1, &b1);
    (*op_cnt)++;
    if (use_escape && h_idx(R1.x) == idx) {
        /* Check memoryless 2-cycle or same-branch phi-3-cycle */
        Pt R2; u64 a2, b2;
        raw_step_idx(C, T, R1, a1, b1, idx, &R2, &a2, &b2);
        (*op_cnt)++;
        int need_esc = 0;
        if (R2.x == R->x && R->x > R1.x) {
            need_esc = 1;
        } else if (h_idx(R2.x) == idx) {
            Pt R3; u64 a3, b3;
            raw_step_idx(C, T, R2, a2, b2, idx, &R3, &a3, &b3);
            (*op_cnt)++;
            if (R3.x == R->x && R->x > R1.x && R->x > R2.x) {
                need_esc = 1;
            }
        }
        if (need_esc) {
            int alt = (idx + 1) & L_MASK;
            raw_step_idx(C, T, *R, *a, *b, alt, &R1, &a1, &b1);
            (*op_cnt)++;
        }
    }
    *R = R1; *a = a1; *b = b1;
}

typedef struct { u64 key, a, b; } DPEntry;
typedef struct { DPEntry *tab; size_t cap, mask, size; } DPMap;

static void dpmap_init(DPMap *H, size_t min_cap) {
    size_t cap = 1024;
    while (cap < min_cap * 2) cap <<= 1;
    H->tab = (DPEntry *)calloc(cap, sizeof(DPEntry));
    H->cap = cap; H->mask = cap - 1; H->size = 0;
}
static void dpmap_clear(DPMap *H) { memset(H->tab, 0, H->cap * sizeof(DPEntry)); H->size = 0; }
static void dpmap_free(DPMap *H) { free(H->tab); }

static inline size_t hslot(u64 k, size_t mask) {
    u64 h = (k ^ (k >> 30)) * 0xbf58476d1ce4e5b9ULL;
    h ^= h >> 27;
    return (size_t)h & mask;
}
static inline int dpmap_get_or_put(DPMap *H, u64 k, u64 a, u64 b, u64 *oa, u64 *ob) {
    size_t i = hslot(k, H->mask);
    while (1) {
        if (H->tab[i].key == 0) {
            H->tab[i].key = k; H->tab[i].a = a; H->tab[i].b = b;
            H->size++;
            return 0; /* inserted new */
        }
        if (H->tab[i].key == k) {
            *oa = H->tab[i].a; *ob = H->tab[i].b;
            return 1; /* collision */
        }
        i = (i + 1) & H->mask;
    }
}

static void run_curve(const Curve *C, int use_escape, u64 seed, FILE *out, int is_last) {
    u64 rng = seed;
    Pt P = {C->Px, C->Py, 0};
    StepTable T;
    for (int i = 0; i < L_TAB; i++) {
        T.a[i] = (splitmix64(&rng) % (C->r - 2)) + 1;
        T.pts[i] = ec_mul(T.a[i], P, C->p);
    }

    const int N_SOLVES = 40;
    const int d_bits_list[7] = {3, 4, 5, 6, 7, 8, 9};

    /* Max stored DPs for theta = 2^-3 at 32b: ~0.125 * 40000 * 6 ~ 30000 -> cap 131072 */
    size_t max_dp_cap = (size_t)(0.5 * sqrt((double)C->N)) + 4096;
    DPMap dp;
    dpmap_init(&dp, max_dp_cap);

    fprintf(out, "  {\n");
    fprintf(out, "    \"bits\":%d,\"escape\":%d,\"p\":%llu,\"b\":%llu,\"r\":%llu,\"N\":%llu,\"P\":[%llu,%llu],\"beta\":%llu,\"lam\":%llu,\n",
            C->bits, use_escape, C->p, C->b, C->r, C->N, C->Px, C->Py, C->beta, C->lam);
    fprintf(out, "    \"cells\":[\n");

    for (int di = 0; di < 7; di++) {
        int db = d_bits_list[di];
        u64 dp_mask = (1ULL << db) - 1ULL;
        u64 max_trail = (20ULL << db); /* standard van Oorschot-Wiener 20/theta cap */

        u64 total_ops_arr[40];
        u64 waste_ops_arr[40];
        u64 stored_dps_arr[40];
        u64 cycle_aborts_arr[40];
        u64 trails_arr[40];
        u64 cert_n[40], cert_qx[40], cert_qy[40];
        int n_certs = 0;
        int verified = 0;

        for (int si = 0; si < N_SOLVES; si++) {
            u64 n_sec = (splitmix64(&rng) % (C->r - 3)) + 2;
            Pt Q = ec_mul(n_sec, P, C->p);
            dpmap_clear(&dp);

            u64 tot_ops = 0;
            u64 wasted_ops = 0;
            u64 cyc_aborts = 0;
            u64 n_trails = 0;
            int solved = 0;

            while (!solved) {
                n_trails++;
                u64 a0 = (splitmix64(&rng) % (C->r - 2)) + 1;
                u64 b0 = (splitmix64(&rng) % (C->r - 2)) + 1;
                Pt R0 = ec_add(ec_mul(a0, P, C->p), ec_mul(b0, Q, C->p), C->p);
                if (R0.inf) { R0 = Q; a0 = 0; b0 = 1; }
                Pt R; u64 a, b;
                canon_g6(C, R0, a0, b0, &R, &a, &b);
                u64 trail_ops = 1;
                tot_ops++;

                u64 steps = 0;
                int hit_dp = 0;
                while (steps < max_trail) {
                    if ((R.x & dp_mask) == 0) {
                        hit_dp = 1;
                        u64 oa, ob;
                        if (dpmap_get_or_put(&dp, R.x, a, b, &oa, &ob)) {
                            if (b != ob) {
                                u64 n_rec = modmul(modsub(oa, a, C->r), modinv(modsub(b, ob, C->r), C->r), C->r);
                                Pt chk = ec_mul(n_rec, P, C->p);
                                if (!chk.inf && chk.x == Q.x && chk.y == Q.y) {
                                    solved = 1;
                                    verified++;
                                    if (n_certs < 40) {
                                        cert_n[n_certs] = n_rec;
                                        cert_qx[n_certs] = Q.x;
                                        cert_qy[n_certs] = Q.y;
                                        n_certs++;
                                    }
                                }
                            } else {
                                /* Same-trail / fruitless DP collision */
                                wasted_ops += trail_ops;
                                cyc_aborts++;
                            }
                        }
                        break;
                    }
                    u64 step_cost = 0;
                    step_g6(C, &T, use_escape, &R, &a, &b, &step_cost);
                    tot_ops += step_cost;
                    trail_ops += step_cost;
                    steps++;
                }
                if (!hit_dp) {
                    /* Trail trapped in a short cycle or timed out before hitting any DP */
                    wasted_ops += trail_ops;
                    cyc_aborts++;
                }
            }

            total_ops_arr[si] = tot_ops;
            waste_ops_arr[si] = wasted_ops;
            stored_dps_arr[si] = (u64)dp.size;
            cycle_aborts_arr[si] = cyc_aborts;
            trails_arr[si] = n_trails;
        }

        fprintf(out, "      {\"d_bits\":%d,\"verified\":%d,\"total_ops\":[", db, verified);
        for (int i = 0; i < N_SOLVES; i++) fprintf(out, "%llu%s", total_ops_arr[i], i + 1 < N_SOLVES ? "," : "");
        fprintf(out, "],\"waste_ops\":[");
        for (int i = 0; i < N_SOLVES; i++) fprintf(out, "%llu%s", waste_ops_arr[i], i + 1 < N_SOLVES ? "," : "");
        fprintf(out, "],\"stored_dps\":[");
        for (int i = 0; i < N_SOLVES; i++) fprintf(out, "%llu%s", stored_dps_arr[i], i + 1 < N_SOLVES ? "," : "");
        fprintf(out, "],\"cycle_aborts\":[");
        for (int i = 0; i < N_SOLVES; i++) fprintf(out, "%llu%s", cycle_aborts_arr[i], i + 1 < N_SOLVES ? "," : "");
        fprintf(out, "],\"trails\":[");
        for (int i = 0; i < N_SOLVES; i++) fprintf(out, "%llu%s", trails_arr[i], i + 1 < N_SOLVES ? "," : "");
        fprintf(out, "],\"certs\":[");
        for (int i = 0; i < n_certs; i++) fprintf(out, "[%llu,%llu,%llu]%s", cert_n[i], cert_qx[i], cert_qy[i], i + 1 < n_certs ? "," : "");
        fprintf(out, "]}%s\n", (di + 1 < 7) ? "," : "");
    }

    fprintf(out, "    ]\n  }%s\n", is_last ? "" : ",");
    dpmap_free(&dp);
}

int main(void) {
    /* 4 prime-order j=0 CM curves over pseudo-Mersenne primes p = 2^k - c = 1 (mod 3) */
    /* Wait: let's include a 20-bit verified curve alongside our exact 24, 28, 32-bit curves! */
    /* 20-bit: p = 1048573 = 2^20 - 3 = 1 mod 3. Let's find prime-order b at runtime or hardcode verified! */
    Curve curves[4] = {
        {20, 1048573ULL, 7ULL, 1046701ULL, 174451ULL, 0ULL, 0ULL, 0ULL, 0ULL, 0ULL, 0ULL}, /* will verify & populate in main */
        {24, 16777213ULL, 7ULL, 16770451ULL, 2795076ULL, 6ULL, 8949508ULL, 5097910ULL, 11679302ULL, 14401602ULL, 2368848ULL},
        {28, 268435147ULL, 3ULL, 268402669ULL, 44733779ULL, 1ULL, 268435145ULL, 206117926ULL, 62317220ULL, 263691965ULL, 4710703ULL},
        {32, 4294966981ULL, 13ULL, 4294939651ULL, 715823276ULL, 2ULL, 213086585ULL, 3097197480ULL, 1197769500ULL, 2626719654ULL, 1668219996ULL}
    };
    /* Replace 20-bit with our already-verified 26-bit curve? Even better: 20, 24, 28, 32 bits! Let's compute 20-bit exact params in Python first, or use 24, 26, 28, 32 bits! */
    curves[0] = (Curve){26, 67108837ULL, 15ULL, 67096069ULL, 11182679ULL, 1ULL, 67108833ULL, 57280852ULL, 9827984ULL, 58130305ULL, 8965763ULL};
    /* Sort by bits: 24, 26, 28, 32 */
    Curve tmp = curves[0]; curves[0] = curves[1]; curves[1] = tmp;

    FILE *out = fopen("t0875_data.json", "w");
    fprintf(out, "{\n  \"L\": %d,\n  \"N_solves\": 40,\n  \"runs\": [\n", L_TAB);
    clock_t t0 = clock();
    int total_runs = 8;
    int idx = 0;
    for (int esc = 0; esc <= 1; esc++) {
        for (int ci = 0; ci < 4; ci++) {
            idx++;
            fprintf(stderr, "[%d/%d] Running esc=%d k=%d...\n", idx, total_runs, esc, curves[ci].bits);
            u64 seed = 0x20260875ULL + (u64)(esc * 100 + ci) * 0x9E3779B97F4A7C15ULL;
            run_curve(&curves[ci], esc, seed, out, idx == total_runs);
        }
    }
    fprintf(out, "  ]\n}\n");
    fclose(out);
    fprintf(stderr, "Done in %.2fs\n", (double)(clock() - t0) / CLOCKS_PER_SEC);
    return 0;
}
