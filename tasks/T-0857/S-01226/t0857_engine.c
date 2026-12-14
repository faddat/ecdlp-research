#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

typedef unsigned __int128 u128;
typedef uint64_t u64;

typedef struct {
    const char *family;
    int is_cm;
    int bits;
    u64 p, a, b, r, N;
    u64 Px, Py;
    u64 beta, beta2, lam, lam2;
    u64 half_p;
} Curve;

typedef struct { u64 x, y; int inf; } Pt;

static inline u64 modadd(u64 a, u64 b, u64 m) { u64 s = a + b; return s >= m ? s - m : s; }
static inline u64 modsub(u64 a, u64 b, u64 m) { return a >= b ? a - b : a + m - b; }
static inline u64 modmul(u64 a, u64 b, u64 m) { return (u64)(((u128)a * (u128)b) % m); }

static u64 modinv(u64 a, u64 m) {
    int64_t t = 0, newt = 1, r = (int64_t)m, newr = (int64_t)(a % m);
    while (newr != 0) {
        int64_t q = r / newr;
        int64_t tmp = t - q * newt; t = newt; newt = tmp;
        tmp = r - q * newr; r = newr; newr = tmp;
    }
    if (t < 0) t += (int64_t)m;
    return (u64)t;
}

static Pt ec_add(Pt P, Pt Q, u64 a_c, u64 p) {
    if (P.inf) return Q;
    if (Q.inf) return P;
    u64 lam;
    if (P.x == Q.x) {
        if (modadd(P.y, Q.y, p) == 0) return (Pt){0, 0, 1};
        u64 num = modadd(modmul(3, modmul(P.x, P.x, p), p), a_c, p);
        u64 den = modadd(P.y, P.y, p);
        lam = modmul(num, modinv(den, p), p);
    } else {
        lam = modmul(modsub(Q.y, P.y, p), modinv(modsub(Q.x, P.x, p), p), p);
    }
    u64 x3 = modsub(modsub(modmul(lam, lam, p), P.x, p), Q.x, p);
    u64 y3 = modsub(modmul(lam, modsub(P.x, x3, p), p), P.y, p);
    return (Pt){x3, y3, 0};
}

static Pt ec_mul(u64 k, Pt P, u64 a_c, u64 p) {
    Pt R = {0, 0, 1}, A = P;
    while (k) {
        if (k & 1) R = ec_add(R, A, a_c, p);
        A = ec_add(A, A, a_c, p);
        k >>= 1;
    }
    return R;
}

static inline u64 splitmix64(u64 *s) {
    u64 z = (*s += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

#define L_TAB 64
#define L_MASK (L_TAB - 1)
#define HASH_MUL 0x9e3779b97f4a7c15ULL

typedef struct { Pt pts[L_TAB]; u64 a[L_TAB]; } StepTable;

static inline int h_idx(u64 x) { return (int)(((x * HASH_MUL) >> 32) & L_MASK); }

static inline void canon_pt(const Curve *C, Pt P, u64 a, u64 b, Pt *oP, u64 *oA, u64 *oB) {
    u64 cx = P.x, m = 1;
    if (C->is_cm) {
        u64 x1 = modmul(P.x, C->beta, C->p);
        u64 x2 = modmul(P.x, C->beta2, C->p);
        if (x1 < cx && x1 <= x2) { cx = x1; m = C->lam; }
        else if (x2 < cx && x2 < x1) { cx = x2; m = C->lam2; }
    }
    u64 cy = P.y;
    if (cy > C->half_p) {
        cy = C->p - cy;
        m = (m == 0) ? 0 : (C->r - m);
    }
    *oP = (Pt){cx, cy, 0};
    *oA = modmul(a, m, C->r);
    *oB = modmul(b, m, C->r);
}

typedef struct { u64 *keys; u64 *vals; size_t cap, mask, size; } HMap;

static void hmap_init(HMap *H, size_t min_cap) {
    size_t cap = 1024;
    while (cap < min_cap * 2) cap <<= 1;
    H->keys = (u64 *)calloc(cap, sizeof(u64));
    H->vals = (u64 *)malloc(cap * sizeof(u64));
    H->cap = cap; H->mask = cap - 1; H->size = 0;
}
static void hmap_clear(HMap *H) { memset(H->keys, 0, H->cap * sizeof(u64)); H->size = 0; }
static void hmap_free(HMap *H) { free(H->keys); free(H->vals); }

static inline size_t hslot(u64 k, size_t mask) {
    u64 h = (k ^ (k >> 30)) * 0xbf58476d1ce4e5b9ULL;
    h ^= h >> 27;
    return (size_t)h & mask;
}
static inline int hmap_get(const HMap *H, u64 k, u64 *v) {
    size_t i = hslot(k, H->mask);
    while (1) {
        u64 cur = H->keys[i];
        if (cur == 0) return 0;
        if (cur == k) { if (v) *v = H->vals[i]; return 1; }
        i = (i + 1) & H->mask;
    }
}
static inline int hmap_put(HMap *H, u64 k, u64 v) {
    size_t i = hslot(k, H->mask);
    while (1) {
        u64 cur = H->keys[i];
        if (cur == 0) { H->keys[i] = k; H->vals[i] = v; H->size++; return 1; }
        if (cur == k) return 0;
        i = (i + 1) & H->mask;
    }
}

static inline void step_class(const Curve *C, const StepTable *T, Pt *R, u64 *a, u64 *b) {
    int idx = h_idx(R->x);
    Pt R1 = ec_add(*R, T->pts[idx], C->a, C->p);
    if (R1.inf) { idx = (idx + 1) & L_MASK; R1 = ec_add(*R, T->pts[idx], C->a, C->p); }
    canon_pt(C, R1, modadd(*a, T->a[idx], C->r), *b, R, a, b);
}

static void run_curve_sweep(const Curve *C, int escape_cycles, u64 seed, FILE *out, int is_last) {
    u64 rng = seed;
    Pt P = {C->Px, C->Py, 0};
    StepTable T;
    for (int i = 0; i < L_TAB; i++) {
        T.a[i] = (splitmix64(&rng) % (C->r - 2)) + 1;
        T.pts[i] = ec_mul(T.a[i], P, C->a, C->p);
    }

    const int Ms[3] = {1, 4, 16};
    const double rhos[6] = {0.25, 0.5, 1.0, 2.0, 4.0, 8.0};
    const int N_TRIALS = 10;
    double sqrtN = sqrt((double)C->N);

    size_t max_D = (size_t)llround(8.0 * sqrt(16.0 * (double)C->N)) + 64;
    HMap tbl;
    hmap_init(&tbl, max_D);

    fprintf(out, "  {\n");
    fprintf(out, "    \"family\":\"%s\",\"bits\":%d,\"escape\":%d,\"p\":%llu,\"a\":%llu,\"b\":%llu,\"r\":%llu,\"N\":%llu,\"P\":[%llu,%llu],\"beta\":%llu,\"lam\":%llu,\n",
            C->family, C->bits, escape_cycles, C->p, C->a, C->b, C->r, C->N, C->Px, C->Py, C->beta, C->lam);
    fprintf(out, "    \"cells\":[\n");

    int cell_idx = 0;
    for (int mi = 0; mi < 3; mi++) {
        int M = Ms[mi];
        for (int ri = 0; ri < 6; ri++) {
            double rho = rhos[ri];
            size_t D = (size_t)llround(rho * sqrt((double)M * (double)C->N));
            if (D < 16) D = 16;

            u64 totals[10];
            int first_hits = 0, first_trials = 0;
            int verified_solves = 0;
            u64 cert_n[10], cert_qx[10], cert_qy[10];
            int n_certs = 0;

            /* Build ONE fresh shared table per trial for small D (<= 100k), or reuse 1 table across 10 trials for huge D (> 100k) to stay < 15s */
            int rebuild_each = (D <= 120000);
            u64 cached_build_ops = 0;

            for (int ti = 0; ti < N_TRIALS; ti++) {
                u64 build_ops = 0;
                if (rebuild_each || ti == 0) {
                    hmap_clear(&tbl);
                    while (tbl.size < D) {
                        u64 a0 = (splitmix64(&rng) % (C->r - 2)) + 1;
                        Pt R0 = ec_mul(a0, P, C->a, C->p);
                        Pt R; u64 a, b;
                        canon_pt(C, R0, a0, 0, &R, &a, &b);
                        build_ops++;
                        u64 ring[8] = {0}; int rpos = 0;
                        while (tbl.size < D && hmap_put(&tbl, R.x, a)) {
                            ring[rpos & 7] = R.x; rpos++;
                            step_class(C, &T, &R, &a, &b);
                            build_ops++;
                            if (escape_cycles) {
                                int hit_c = 0;
                                int lim = rpos < 8 ? rpos : 8;
                                for (int q = 0; q < lim; q++) if (ring[q] == R.x) { hit_c = 1; break; }
                                if (hit_c) {
                                    Pt R2 = ec_add(R, R, C->a, C->p);
                                    build_ops++;
                                    if (R2.inf) break;
                                    canon_pt(C, R2, modadd(a, a, C->r), 0, &R, &a, &b);
                                    rpos = 0;
                                }
                            }
                        }
                    }
                    cached_build_ops = build_ops;
                } else {
                    build_ops = cached_build_ops;
                }

                u64 target_ops = 0;
                for (int q = 0; q < M; q++) {
                    u64 n_sec = (splitmix64(&rng) % (C->r - 3)) + 2;
                    Pt Q = ec_mul(n_sec, P, C->a, C->p);
                    int solved = 0;
                    int attempt = 0;
                    while (!solved) {
                        attempt++;
                        u64 a0 = (splitmix64(&rng) % (C->r - 2)) + 1;
                        u64 b0 = (splitmix64(&rng) % (C->r - 2)) + 1;
                        Pt R0 = ec_add(ec_mul(a0, P, C->a, C->p), ec_mul(b0, Q, C->a, C->p), C->a, C->p);
                        if (R0.inf) { R0 = Q; a0 = 0; b0 = 1; }
                        Pt R; u64 a, b;
                        canon_pt(C, R0, a0, b0, &R, &a, &b);
                        target_ops++;
                        u64 ring[8] = {0}; int rpos = 0;
                        u64 steps = 0;
                        u64 max_steps = (u64)(6.0 * sqrtN) + 64;
                        while (steps < max_steps) {
                            u64 a_tbl;
                            if (hmap_get(&tbl, R.x, &a_tbl) && b != 0) {
                                u64 n_rec = modmul(modsub(a_tbl, a, C->r), modinv(b, C->r), C->r);
                                Pt chk = ec_mul(n_rec, P, C->a, C->p);
                                if (!chk.inf && chk.x == Q.x && chk.y == Q.y) {
                                    solved = 1;
                                    verified_solves++;
                                    if (attempt == 1) first_hits++;
                                    if (n_certs < 4) {
                                        cert_n[n_certs] = n_rec;
                                        cert_qx[n_certs] = Q.x;
                                        cert_qy[n_certs] = Q.y;
                                        n_certs++;
                                    }
                                    break;
                                }
                            }
                            ring[rpos & 7] = R.x; rpos++;
                            step_class(C, &T, &R, &a, &b);
                            target_ops++;
                            steps++;
                            /* Check short cycle (len <= 8) */
                            int hit_c = 0;
                            int lim = rpos < 8 ? rpos : 8;
                            for (int z = 0; z < lim; z++) if (ring[z] == R.x) { hit_c = 1; break; }
                            if (hit_c) {
                                if (escape_cycles) {
                                    Pt R2 = ec_add(R, R, C->a, C->p);
                                    target_ops++;
                                    if (R2.inf) break;
                                    canon_pt(C, R2, modadd(a, a, C->r), modadd(b, b, C->r), &R, &a, &b);
                                    rpos = 0;
                                } else {
                                    break; /* trapped in fruitless cycle -> restart */
                                }
                            }
                        }
                    }
                    first_trials++;
                }
                totals[ti] = build_ops + target_ops;
            }
            fprintf(out, "      {\"M\":%d,\"rho\":%.2f,\"D\":%zu,\"verified\":%d,\"first_hits\":%d,\"first_trials\":%d,\"totals\":[",
                    M, rho, D, verified_solves, first_hits, first_trials);
            for (int ti = 0; ti < N_TRIALS; ti++) fprintf(out, "%llu%s", totals[ti], ti + 1 < N_TRIALS ? "," : "");
            fprintf(out, "],\"certs\":[");
            for (int z = 0; z < n_certs; z++) fprintf(out, "[%llu,%llu,%llu]%s", cert_n[z], cert_qx[z], cert_qy[z], z + 1 < n_certs ? "," : "");
            fprintf(out, "]}%s\n", cell_idx < 17 ? "," : "");
            cell_idx++;
        }
    }
    fprintf(out, "    ]\n  }%s\n", is_last ? "" : ",");
    fprintf(stderr, "[%s k=%d esc=%d] 18 cells done\n", C->family, C->bits, escape_cycles);
    hmap_free(&tbl);
}

int main(void) {
    Curve curves[8] = {
        {"general", 0, 24, 16777213ULL, 3926857ULL, 15222626ULL, 16777571ULL, 8388786ULL, 1ULL, 4371923ULL, 1ULL, 1ULL, 1ULL, 1ULL, (16777213ULL-1)/2},
        {"cm_j0",   1, 24, 16777213ULL, 0ULL, 7ULL, 16770451ULL, 2795076ULL, 6ULL, 8949508ULL, 5097910ULL, 11679302ULL, 14401602ULL, 2368848ULL, (16777213ULL-1)/2},
        {"general", 0, 26, 67108859ULL, 15905846ULL, 18960677ULL, 67098851ULL, 33549426ULL, 4ULL, 44649207ULL, 1ULL, 1ULL, 1ULL, 1ULL, (67108859ULL-1)/2},
        {"cm_j0",   1, 26, 67108837ULL, 0ULL, 15ULL, 67096069ULL, 11182679ULL, 1ULL, 67108833ULL, 57280852ULL, 9827984ULL, 58130305ULL, 8965763ULL, (67108837ULL-1)/2},
        {"general", 0, 28, 268435399ULL, 64516665ULL, 35650437ULL, 268421369ULL, 134210685ULL, 1ULL, 206351279ULL, 1ULL, 1ULL, 1ULL, 1ULL, (268435399ULL-1)/2},
        {"cm_j0",   1, 28, 268435147ULL, 0ULL, 3ULL, 268402669ULL, 44733779ULL, 1ULL, 268435145ULL, 206117926ULL, 62317220ULL, 263691965ULL, 4710703ULL, (268435147ULL-1)/2},
        {"general", 0, 32, 4294967291ULL, 4041900550ULL, 1089857415ULL, 4295093441ULL, 2147546721ULL, 2ULL, 2434584676ULL, 1ULL, 1ULL, 1ULL, 1ULL, (4294967291ULL-1)/2},
        {"cm_j0",   1, 32, 4294966981ULL, 0ULL, 13ULL, 4294939651ULL, 715823276ULL, 2ULL, 213086585ULL, 3097197480ULL, 1197769500ULL, 2626719654ULL, 1668219996ULL, (4294966981ULL-1)/2},
    };
    FILE *out = fopen("t0857_data.json", "w");
    fprintf(out, "{\n  \"L\": %d,\n  \"runs\": [\n", L_TAB);
    for (int i = 0; i < 8; i++) {
        run_curve_sweep(&curves[i], 0, 0x85700000ULL + (u64)i * 1000, out, 0);
    }
    /* Causal control at 24 bits with cycle escape enabled on both families */
    run_curve_sweep(&curves[0], 1, 0x85790000ULL, out, 0);
    run_curve_sweep(&curves[1], 1, 0x85791000ULL, out, 1);
    fprintf(out, "  ]\n}\n");
    fclose(out);
    return 0;
}
