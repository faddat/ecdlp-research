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
static u64 modpow(u64 a, u64 e, u64 m) {
    u64 r = 1; a %= m;
    while (e) {
        if (e & 1) r = modmul(r, a, m);
        a = modmul(a, a, m);
        e >>= 1;
    }
    return r;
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
static inline int is_qr(u64 val, u64 p) {
    if (val == 0) return 1;
    return modpow(val, (p - 1) >> 1, p) == 1;
}

typedef struct { u64 x, y; int inf; } Pt;

static inline Pt ec_add(Pt P, Pt Q, u64 a, u64 p) {
    if (P.inf) return Q;
    if (Q.inf) return P;
    u64 lam;
    if (P.x == Q.x) {
        if (modadd(P.y, Q.y, p) == 0) return (Pt){0, 0, 1};
        u64 num = modadd(modmul(3, modmul(P.x, P.x, p), p), a, p);
        u64 den = modadd(P.y, P.y, p);
        lam = modmul(num, modinv(den, p), p);
    } else {
        lam = modmul(modsub(Q.y, P.y, p), modinv(modsub(Q.x, P.x, p), p), p);
    }
    u64 x3 = modsub(modsub(modmul(lam, lam, p), P.x, p), Q.x, p);
    u64 y3 = modsub(modmul(lam, modsub(P.x, x3, p), p), P.y, p);
    return (Pt){x3, y3, 0};
}

static Pt ec_mul(u64 k, Pt P, u64 a, u64 p) {
    Pt R = {0, 0, 1}, A = P;
    while (k > 0) {
        if (k & 1) R = ec_add(R, A, a, p);
        A = ec_add(A, A, a, p);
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
    int d_bits;
    u64 p, a, b, r;
    u64 Px, Py;
} Curve;

typedef struct {
    u64 a[L_TAB];
    Pt pts[L_TAB];
} StepTable;

static inline void canon_neg(const Curve *C, Pt R, u64 a, u64 b, Pt *oR, u64 *oA, u64 *oB) {
    if (R.y > (C->p - 1) / 2) {
        *oR = (Pt){R.x, C->p - R.y, 0};
        *oA = (a == 0) ? 0 : (C->r - a);
        *oB = (b == 0) ? 0 : (C->r - b);
    } else {
        *oR = R; *oA = a; *oB = b;
    }
}

static inline void raw_step_neg(const Curve *C, const StepTable *T, Pt R, u64 a, u64 b, int idx, Pt *oR, u64 *oA, u64 *oB) {
    Pt R1 = ec_add(R, T->pts[idx], C->a, C->p);
    if (R1.inf) {
        idx = (idx + 1) & L_MASK;
        R1 = ec_add(R, T->pts[idx], C->a, C->p);
    }
    canon_neg(C, R1, modadd(a, T->a[idx], C->r), b, oR, oA, oB);
}

/*
 * mode:
 *   0 = plain (full group E(F_p), no negation quotient)
 *   1 = neg_esc2 (E/{+-1} with memoryless confluent canonical-max 2-cycle escape)
 *   2 = xonly_raw (x-only S_3/Vieta walk without 2-cycle escape; verifies E-closure / 0 twist steps)
 *   3 = xonly_esc2 (x-only S_3/Vieta walk WITH memoryless confluent 2-cycle escape)
 */
static inline void step_variant(const Curve *C, const StepTable *T, int mode,
                                Pt *R, u64 *a, u64 *b, u64 *op_cnt, u64 *twist_steps) {
    int idx = h_idx(R->x);
    if (mode == 0) {
        Pt R1 = ec_add(*R, T->pts[idx], C->a, C->p);
        if (R1.inf) {
            idx = (idx + 1) & L_MASK;
            R1 = ec_add(*R, T->pts[idx], C->a, C->p);
        }
        *R = R1;
        *a = modadd(*a, T->a[idx], C->r);
        (*op_cnt)++;
        return;
    }

    Pt R1; u64 a1, b1;
    raw_step_neg(C, T, *R, *a, *b, idx, &R1, &a1, &b1);
    (*op_cnt)++;

    if (mode == 1 || mode == 3) {
        /* Memoryless confluent canonical-max 2-cycle escape */
        if (h_idx(R1.x) == idx) {
            Pt R2; u64 a2, b2;
            raw_step_neg(C, T, R1, a1, b1, idx, &R2, &a2, &b2);
            (*op_cnt)++;
            if (R2.x == R->x && R->x > R1.x) {
                int alt = (idx + 1) & L_MASK;
                raw_step_neg(C, T, *R, *a, *b, alt, &R1, &a1, &b1);
                (*op_cnt)++;
            }
        }
    }

    /* For x-only modes, verify that x(R1) satisfies f(x) = y^2 on E (never enters twist E^d) */
    if (mode == 2 || mode == 3) {
        u64 rhs = (modmul(modmul(R1.x, R1.x, C->p), R1.x, C->p) + modmul(C->a, R1.x, C->p) + C->b) % C->p;
        u64 lhs = modmul(R1.y, R1.y, C->p);
        if (lhs != rhs) (*twist_steps)++;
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
            return 0;
        }
        if (H->tab[i].key == k) {
            *oa = H->tab[i].a; *ob = H->tab[i].b;
            return 1;
        }
        i = (i + 1) & H->mask;
    }
}

static void run_curve(const Curve *C, u64 seed, FILE *out, int is_last) {
    u64 rng = seed;
    Pt P = {C->Px, C->Py, 0};
    StepTable T;
    for (int i = 0; i < L_TAB; i++) {
        T.a[i] = (splitmix64(&rng) % (C->r - 2)) + 1;
        T.pts[i] = ec_mul(T.a[i], P, C->a, C->p);
    }

    /* Exact x-line twist-side census over 20,000 random x in F_p */
    int n_census = 20000;
    int twist_hits = 0;
    for (int i = 0; i < n_census; i++) {
        u64 x = splitmix64(&rng) % C->p;
        u64 fx = (modmul(modmul(x, x, C->p), x, C->p) + modmul(C->a, x, C->p) + C->b) % C->p;
        if (!is_qr(fx, C->p)) twist_hits++;
    }

    const int N_SOLVES = 36;
    const char *vnames[4] = {"plain", "neg_esc2", "xonly_raw", "xonly_esc2"};
    u64 dp_mask = (1ULL << C->d_bits) - 1ULL;
    u64 max_trail = (20ULL << C->d_bits);

    size_t max_dp_cap = (size_t)(2.0 * sqrt((double)C->r) / (double)(1ULL << C->d_bits)) + 4096;
    DPMap dp;
    dpmap_init(&dp, max_dp_cap);

    fprintf(out, "  {\n");
    fprintf(out, "    \"bits\":%d,\"d_bits\":%d,\"p\":%llu,\"a\":%llu,\"b\":%llu,\"r\":%llu,\"P\":[%llu,%llu],\"census_n\":%d,\"census_twist_hits\":%d,\n",
            C->bits, C->d_bits, C->p, C->a, C->b, C->r, C->Px, C->Py, n_census, twist_hits);
    fprintf(out, "    \"variants\":[\n");

    for (int mode = 0; mode < 4; mode++) {
        fprintf(stderr, "  k=%d %s...\n", C->bits, vnames[mode]);
        u64 ops_arr[36];
        u64 waste_arr[36];
        u64 twist_arr[36];
        u64 cert_n[36], cert_qx[36], cert_qy[36];
        int verified = 0;

        for (int si = 0; si < N_SOLVES; si++) {
            u64 n_sec = (splitmix64(&rng) % (C->r - 3)) + 2;
            Pt Q = ec_mul(n_sec, P, C->a, C->p);
            dpmap_clear(&dp);

            u64 tot_ops = 0, wasted_ops = 0, twist_steps = 0;
            int solved = 0;

            while (!solved) {
                u64 a0 = (splitmix64(&rng) % (C->r - 2)) + 1;
                u64 b0 = (splitmix64(&rng) % (C->r - 2)) + 1;
                Pt R0 = ec_add(ec_mul(a0, P, C->a, C->p), ec_mul(b0, Q, C->a, C->p), C->a, C->p);
                if (R0.inf) { R0 = Q; a0 = 0; b0 = 1; }
                Pt R; u64 a, b;
                if (mode == 0) { R = R0; a = a0; b = b0; }
                else canon_neg(C, R0, a0, b0, &R, &a, &b);
                u64 trail_ops = 1;
                tot_ops++;

                u64 steps = 0;
                int hit_dp = 0;
                while (steps < max_trail) {
                    if ((R.x & dp_mask) == 0) {
                        hit_dp = 1;
                        u64 oa, ob;
                        u64 dp_key = (mode == 0) ? ((R.x << 1) | (R.y & 1ULL)) : R.x;
                        if (dpmap_get_or_put(&dp, dp_key, a, b, &oa, &ob)) {
                            if (b != ob) {
                                u64 n_rec = modmul(modsub(oa, a, C->r), modinv(modsub(b, ob, C->r), C->r), C->r);
                                Pt chk = ec_mul(n_rec, P, C->a, C->p);
                                if (!chk.inf && chk.x == Q.x && chk.y == Q.y) {
                                    solved = 1;
                                    cert_n[si] = n_rec;
                                    cert_qx[si] = Q.x;
                                    cert_qy[si] = Q.y;
                                    verified++;
                                }
                            } else {
                                wasted_ops += trail_ops;
                            }
                        }
                        break;
                    }
                    u64 step_cost = 0;
                    step_variant(C, &T, mode, &R, &a, &b, &step_cost, &twist_steps);
                    tot_ops += step_cost;
                    trail_ops += step_cost;
                    steps++;
                }
                if (!hit_dp) wasted_ops += trail_ops;
            }
            ops_arr[si] = tot_ops;
            waste_arr[si] = wasted_ops;
            twist_arr[si] = twist_steps;
        }

        fprintf(out, "      {\"name\":\"%s\",\"verified\":%d,\"ops\":[", vnames[mode], verified);
        for (int i = 0; i < N_SOLVES; i++) fprintf(out, "%llu%s", ops_arr[i], i + 1 < N_SOLVES ? "," : "");
        fprintf(out, "],\"waste_ops\":[");
        for (int i = 0; i < N_SOLVES; i++) fprintf(out, "%llu%s", waste_arr[i], i + 1 < N_SOLVES ? "," : "");
        fprintf(out, "],\"twist_steps\":[");
        for (int i = 0; i < N_SOLVES; i++) fprintf(out, "%llu%s", twist_arr[i], i + 1 < N_SOLVES ? "," : "");
        fprintf(out, "],\"certs\":[");
        for (int i = 0; i < N_SOLVES; i++) fprintf(out, "[%llu,%llu,%llu]%s", cert_n[i], cert_qx[i], cert_qy[i], i + 1 < N_SOLVES ? "," : "");
        fprintf(out, "]}%s\n", (mode + 1 < 4) ? "," : "");
    }

    fprintf(out, "    ]\n  }%s\n", is_last ? "" : ",");
    dpmap_free(&dp);
}

int main(void) {
    /* 4 random prime-order general curves across 24, 28, 32, 36 bits */
    Curve curves[4] = {
        {24, 4, 16777213ULL,    3926857ULL,    15222626ULL,   16777571ULL,    1ULL, 4371923ULL},
        {28, 5, 268435399ULL,   64516665ULL,   35650437ULL,   268421369ULL,   1ULL, 206351279ULL},
        {32, 6, 4294967291ULL,  4041900550ULL, 1089857415ULL, 4295093441ULL,  2ULL, 2434584676ULL},
        {36, 7, 68719476731ULL, 147752979ULL,  246ULL,        68719681747ULL, 2ULL, 55852267289ULL}
    };

    FILE *out = fopen("t0878_data.json", "w");
    fprintf(out, "{\n  \"L\": %d,\n  \"N_solves\": 36,\n  \"curves\": [\n", L_TAB);
    clock_t t0 = clock();
    for (int ci = 0; ci < 4; ci++) {
        fprintf(stderr, "[%d/4] Running k=%d...\n", ci + 1, curves[ci].bits);
        u64 seed = 0x20260878ULL + (u64)ci * 0x9E3779B97F4A7C15ULL;
        run_curve(&curves[ci], seed, out, ci == 3);
    }
    fprintf(out, "  ]\n}\n");
    fclose(out);
    fprintf(stderr, "Done in %.2fs\n", (double)(clock() - t0) / CLOCKS_PER_SEC);
    return 0;
}
