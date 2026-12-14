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

#define J_TAB 32
#define J_MASK 31

static inline int j_idx(u64 x, u64 salt) {
    return (int)((((x ^ salt) * 0x9E3779B97F4A7C15ULL) >> 32) & J_MASK);
}

typedef struct {
    int bits;
    u64 p, b, r;
    u64 Px, Py;
} Curve;

typedef struct { u64 key; u64 y; u64 dist; int herd; } DPEnt;
typedef struct { DPEnt *tab; size_t cap, mask; } DPMap;

static void dpmap_init(DPMap *H, size_t min_cap) {
    size_t cap = 512;
    while (cap < min_cap * 4) cap <<= 1;
    H->tab = (DPEnt *)calloc(cap, sizeof(DPEnt));
    H->cap = cap; H->mask = cap - 1;
}
static void dpmap_clear(DPMap *H) { memset(H->tab, 0, H->cap * sizeof(DPEnt)); }
static void dpmap_free(DPMap *H) { free(H->tab); }

static inline size_t hslot(u64 k, u64 y, size_t mask) {
    u64 h = (k ^ (y * 0x9E3779B97F4A7C15ULL)) * 0xbf58476d1ce4e5b9ULL;
    h ^= h >> 27;
    return (size_t)h & mask;
}
/* Returns 1 if opposite-herd collision found (setting *odist), 0 otherwise */
static inline int dpmap_insert(DPMap *H, Pt P, u64 dist, int herd, u64 *odist) {
    u64 k = P.inf ? 1ULL : (P.x + 2ULL);
    size_t i = hslot(k, P.y, H->mask);
    while (1) {
        if (H->tab[i].key == 0) {
            H->tab[i].key = k; H->tab[i].y = P.y; H->tab[i].dist = dist; H->tab[i].herd = herd;
            return 0;
        }
        if (H->tab[i].key == k && H->tab[i].y == P.y) {
            if (H->tab[i].herd != herd) {
                *odist = H->tab[i].dist;
                return 1;
            }
            return 0;
        }
        i = (i + 1) & H->mask;
    }
}

static void run_cell(const Curve *C, int w_bits, int d_bits, int n_solves, u64 *rng, FILE *out, int is_last_cell) {
    u64 W = 1ULL << w_bits;
    u64 sqrtW = 1ULL << (w_bits / 2);
    u64 dp_mask = (1ULL << d_bits) - 1ULL;
    Pt P = {C->Px, C->Py, 0};

    /* Build J=32 positive jump sizes with gcd=1 and exact mean ~ sqrtW/2 */
    u64 steps[J_TAB];
    Pt step_pts[J_TAB];
    u64 sum_s = 0;
    for (int i = 0; i < J_TAB; i++) {
        u64 s = (u64)llround(((double)(i + 0.5) / (double)J_TAB) * (double)sqrtW);
        /* Add small deterministic parity-breaking offset (-1, 0, +1) so gcd(steps)=1 */
        if (i % 3 == 1 && s > 1) s -= 1;
        else if (i % 3 == 2) s += 1;
        if (i == 0) s = 1;
        if (s < 1) s = 1;
        steps[i] = s;
        step_pts[i] = ec_mul(s, P, C->p);
        sum_s += s;
    }
    double mean_step = (double)sum_s / (double)J_TAB;

    DPMap dp;
    dpmap_init(&dp, 16384);

    Pt T_start = ec_mul(W / 2, P, C->p);

    u64 ops_arr[120];
    u64 cert_n[120], cert_qx[120], cert_qy[120];
    int verified = 0;

    for (int si = 0; si < n_solves; si++) {
        u64 n_sec = splitmix64(rng) % W;
        if (n_sec == 0) n_sec = 1;
        u64 salt = splitmix64(rng);
        Pt Q = ec_mul(n_sec, P, C->p);
        dpmap_clear(&dp);

        Pt T = T_start;
        u64 dT = W / 2;
        Pt Wp = Q;
        u64 dW = 0;
        u64 ops = 0, run_ops = 0;
        int solved = 0;

        /* Check initial points for DP */
        u64 od = 0;
        if ((T.x & dp_mask) == 0) dpmap_insert(&dp, T, dT, 1, &od);
        if ((Wp.x & dp_mask) == 0) {
            if (dpmap_insert(&dp, Wp, dW, 2, &od)) {
                u64 n_rec = modsub(od, dW, C->r);
                Pt chk = ec_mul(n_rec, P, C->p);
                if (!chk.inf && chk.x == Q.x && chk.y == Q.y) {
                    solved = 1; verified++;
                    cert_n[si] = n_rec; cert_qx[si] = Q.x; cert_qy[si] = Q.y;
                }
            }
        }

        while (!solved) {
            if (run_ops > 40 * sqrtW) {
                /* Rare non-collision restart with fresh tame offset */
                u64 off = (splitmix64(rng) % sqrtW) + 1;
                T = ec_mul(W / 2 + off, P, C->p);
                dT = W / 2 + off;
                Wp = Q;
                dW = 0;
                run_ops = 0;
                dpmap_clear(&dp);
            }
            /* Step Tame */
            int it = j_idx(T.x, salt);
            T = ec_add(T, step_pts[it], C->p);
            dT += steps[it];
            ops++; run_ops++;
            if (!T.inf && (T.x & dp_mask) == 0) {
                if (dpmap_insert(&dp, T, dT, 1, &od)) {
                    u64 n_rec = modsub(dT, od, C->r);
                    Pt chk = ec_mul(n_rec, P, C->p);
                    if (!chk.inf && chk.x == Q.x && chk.y == Q.y) {
                        solved = 1; verified++;
                        cert_n[si] = n_rec; cert_qx[si] = Q.x; cert_qy[si] = Q.y;
                        break;
                    }
                }
            }

            /* Step Wild */
            int iw = j_idx(Wp.x, salt);
            Wp = ec_add(Wp, step_pts[iw], C->p);
            dW += steps[iw];
            ops++;
            if (!Wp.inf && (Wp.x & dp_mask) == 0) {
                if (dpmap_insert(&dp, Wp, dW, 2, &od)) {
                    u64 n_rec = modsub(od, dW, C->r);
                    Pt chk = ec_mul(n_rec, P, C->p);
                    if (!chk.inf && chk.x == Q.x && chk.y == Q.y) {
                        solved = 1; verified++;
                        cert_n[si] = n_rec; cert_qx[si] = Q.x; cert_qy[si] = Q.y;
                        break;
                    }
                }
            }
        }
        ops_arr[si] = ops;
    }

    fprintf(out, "      {\"w_bits\":%d,\"W\":%llu,\"d_bits\":%d,\"mean_jump\":%.3f,\"verified\":%d,\"ops\":[",
            w_bits, W, d_bits, mean_step, verified);
    for (int i = 0; i < n_solves; i++) fprintf(out, "%llu%s", ops_arr[i], i + 1 < n_solves ? "," : "");
    fprintf(out, "],\"certs\":[");
    for (int i = 0; i < n_solves; i++) fprintf(out, "[%llu,%llu,%llu]%s", cert_n[i], cert_qx[i], cert_qy[i], i + 1 < n_solves ? "," : "");
    fprintf(out, "]}%s\n", is_last_cell ? "" : ",");

    dpmap_free(&dp);
}

int main(void) {
    Curve curves[3] = {
        {24, 16777213ULL,   7ULL,  16770451ULL,   6ULL, 8949508ULL},
        {28, 268435147ULL,  3ULL,  268402669ULL,  1ULL, 268435145ULL},
        {32, 4294966981ULL, 13ULL, 4294939651ULL, 2ULL, 213086585ULL}
    };
    const int w_bits_list[3] = {12, 16, 20};
    const int d_bits_list[3] = {2, 4, 6}; /* 1/theta = sqrt(W)/16 -> DP overshoot = 2/(theta*sqrt(W)) = 0.125*sqrt(W) */
    const int N_SOLVES = 120;

    u64 rng = 0x20260905ULL;
    FILE *out = fopen("t0905_data.json", "w");
    fprintf(out, "{\n  \"J\": %d,\n  \"N_solves\": %d,\n  \"curves\": [\n", J_TAB, N_SOLVES);
    clock_t t0 = clock();

    for (int ci = 0; ci < 3; ci++) {
        fprintf(out, "  {\n    \"bits\":%d,\"p\":%llu,\"b\":%llu,\"r\":%llu,\"P\":[%llu,%llu],\n    \"cells\":[\n",
                curves[ci].bits, curves[ci].p, curves[ci].b, curves[ci].r, curves[ci].Px, curves[ci].Py);
        for (int wi = 0; wi < 3; wi++) {
            run_cell(&curves[ci], w_bits_list[wi], d_bits_list[wi], N_SOLVES, &rng, out, wi == 2);
        }
        fprintf(out, "    ]\n  }%s\n", ci == 2 ? "" : ",");
    }
    fprintf(out, "  ]\n}\n");
    fclose(out);
    fprintf(stderr, "Done in %.3fs\n", (double)(clock() - t0) / CLOCKS_PER_SEC);
    return 0;
}
