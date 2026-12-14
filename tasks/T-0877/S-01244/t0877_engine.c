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
static int is_prime(u64 n) {
    if (n < 2) return 0;
    static const u64 small[12] = {2,3,5,7,11,13,17,19,23,29,31,37};
    for (int i = 0; i < 12; i++) {
        if (n == small[i]) return 1;
        if (n % small[i] == 0) return 0;
    }
    u64 d = n - 1; int s = 0;
    while (!(d & 1)) { d >>= 1; s++; }
    static const u64 bases[7] = {2, 325, 9375, 28178, 450775, 9780504, 1795265022};
    for (int i = 0; i < 7; i++) {
        if (bases[i] % n == 0) continue;
        u64 x = modpow(bases[i], d, n);
        if (x == 1 || x == n - 1) continue;
        int ok = 0;
        for (int j = 1; j < s; j++) {
            x = modmul(x, x, n);
            if (x == n - 1) { ok = 1; break; }
        }
        if (!ok) return 0;
    }
    return 1;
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
static inline u64 splitmix64(u64 *s) {
    u64 z = (*s += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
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

/* Exact multiplicative order ord_r(p) via full factorization of r - 1 (r <= 2^37, sqrt(r) <= 370k -> trial division <= 0.1ms) */
static u64 mult_order(u64 base, u64 r) {
    u64 b = base % r;
    if (b == 0) return 0; /* anomalous r == p */
    u64 ord = r - 1;
    u64 n = ord;
    if ((n & 1) == 0) {
        while ((n & 1) == 0) n >>= 1;
        while ((ord & 1) == 0 && modpow(b, ord >> 1, r) == 1) ord >>= 1;
    }
    for (u64 d = 3; d * d <= n; d += 2) {
        if (n % d == 0) {
            while (n % d == 0) n /= d;
            while (ord % d == 0 && modpow(b, ord / d, r) == 1) ord /= d;
        }
    }
    if (n > 1) {
        if (ord % n == 0 && modpow(b, ord / n, r) == 1) ord /= n;
    }
    return ord;
}

/* Reusable BSGS table for Shanks-Mestre point counting */
typedef struct { u64 key, y, j; } BEnt;
typedef struct { BEnt *tab; size_t cap, mask; } BMap;

static void bmap_init(BMap *H, size_t min_cap) {
    size_t cap = 512;
    while (cap < min_cap * 4) cap <<= 1;
    H->tab = (BEnt *)calloc(cap, sizeof(BEnt));
    H->cap = cap; H->mask = cap - 1;
}
static void bmap_clear(BMap *H) { memset(H->tab, 0, H->cap * sizeof(BEnt)); }
static void bmap_free(BMap *H) { free(H->tab); }

static inline size_t bslot(u64 k, u64 y, size_t mask) {
    u64 h = (k ^ (y * 0x9E3779B97F4A7C15ULL)) * 0xbf58476d1ce4e5b9ULL;
    h ^= h >> 27;
    return (size_t)h & mask;
}
static inline void bmap_put(BMap *H, Pt P, u64 j) {
    u64 k = P.inf ? 1ULL : (P.x + 2ULL);
    size_t i = bslot(k, P.y, H->mask);
    while (H->tab[i].key != 0) {
        if (H->tab[i].key == k && H->tab[i].y == P.y) return;
        i = (i + 1) & H->mask;
    }
    H->tab[i].key = k; H->tab[i].y = P.y; H->tab[i].j = j;
}
static inline int bmap_get(const BMap *H, Pt P, u64 *j) {
    u64 k = P.inf ? 1ULL : (P.x + 2ULL);
    size_t i = bslot(k, P.y, H->mask);
    while (H->tab[i].key != 0) {
        if (H->tab[i].key == k && H->tab[i].y == P.y) { *j = H->tab[i].j; return 1; }
        i = (i + 1) & H->mask;
    }
    return 0;
}

/* Shanks-Mestre BSGS: returns prime #E(F_p) if prime, else 0 */
static u64 prime_order_bsgs(u64 p, u64 a, Pt P, BMap *H) {
    u64 bound = (u64)(2.0 * sqrt((double)p)) + 2;
    u64 m = (u64)ceil(sqrt((double)(2 * bound))) + 1;
    bmap_clear(H);
    Pt cur = {0, 0, 1};
    for (u64 j = 0; j < m; j++) {
        bmap_put(H, cur, j);
        cur = ec_add(cur, P, a, p);
    }
    Pt mP = cur;
    u64 start = p + 1 - bound;
    Pt G = ec_mul(start, P, a, p);
    u64 steps = (2 * bound) / m + 2;
    for (u64 i = 0; i <= steps; i++) {
        Pt negG = G.inf ? G : (Pt){G.x, p - G.y, 0};
        u64 j = 0;
        if (bmap_get(H, negG, &j)) {
            u64 cand = start + i * m + j;
            if (cand >= p + 1 - bound && cand <= p + 1 + bound && is_prime(cand)) {
                if (ec_mul(cand, P, a, p).inf) return cand;
            }
        }
        G = ec_add(G, mP, a, p);
    }
    return 0;
}

static int cmp_double(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x < y) ? -1 : (x > y) ? 1 : 0;
}

int main(void) {
    int bits_list[5] = {20, 24, 28, 32, 36};
    const int TARGET = 2500;
    u64 rng = 0x20260877ULL;

    FILE *out = fopen("t0877_data.json", "w");
    fprintf(out, "{\n  \"target_per_size\": %d,\n  \"sizes\": [\n", TARGET);
    clock_t t0 = clock();

    for (int bi = 0; bi < 5; bi++) {
        int bits = bits_list[bi];
        u64 lo_p = (1ULL << (bits - 1)) + 1;
        u64 mask_p = (1ULL << (bits - 1)) - 1;
        /* Prepare BSGS table big enough for this bit size */
        u64 max_m = (u64)ceil(sqrt(4.0 * sqrt((double)(1ULL << bits)))) + 16;
        BMap H;
        bmap_init(&H, max_m);

        double *kr_ratios = (double *)malloc(TARGET * sizeof(double));
        int count = 0;
        int trials = 0;
        int anomalous = 0;
        int k_lt_sqrtr = 0;
        int k_lt_log2r_sq = 0;
        int k_le_12 = 0;
        int k_eq_r_minus_1 = 0;
        int k_eq_half_r_minus_1 = 0;
        u64 min_k = UINT64_MAX;
        u64 min_k_p = 0, min_k_a = 0, min_k_b = 0, min_k_r = 0;

        /* Store 40 audit curves per size (200 total) for independent pure-Python verification */
        u64 aud_p[40], aud_a[40], aud_b[40], aud_r[40], aud_px[40], aud_py[40], aud_k[40];
        int n_aud = 0;

        while (count < TARGET) {
            /* Pick a fresh random prime p = 3 (mod 4) of exact bit-length `bits` (for fast sqrt) */
            u64 p = (lo_p | (splitmix64(&rng) & mask_p)) | 3ULL;
            if (!is_prime(p)) continue;

            /* Sample a few random curves over this prime p */
            for (int c_try = 0; c_try < 16 && count < TARGET; c_try++) {
                trials++;
                u64 a = splitmix64(&rng) % p;
                u64 b = splitmix64(&rng) % p;
                u64 disc = modadd(modmul(4, modmul(modmul(a, a, p), a, p), p), modmul(27, modmul(b, b, p), p), p);
                if (disc == 0) continue;

                /* Find a point P on E */
                Pt P = {0, 0, 1};
                for (u64 x = 1; x <= 32; x++) {
                    u64 rhs = (modmul(modmul(x, x, p), x, p) + modmul(a, x, p) + b) % p;
                    if (rhs != 0 && modpow(rhs, (p - 1) >> 1, p) == 1) {
                        u64 y = modpow(rhs, (p + 1) >> 2, p);
                        P = (Pt){x, y, 0};
                        break;
                    }
                }
                if (P.inf) continue;

                u64 r = prime_order_bsgs(p, a, P, &H);
                if (r == 0) continue;

                u64 k = mult_order(p, r);
                if (k == 0) {
                    anomalous++;
                    continue; /* count non-anomalous prime-order curves for k = ord_r(p) */
                }
                double kr = (double)k / (double)r;
                kr_ratios[count] = kr;
                if ((double)k < sqrt((double)r)) k_lt_sqrtr++;
                double l2r = log2((double)r);
                if ((double)k < l2r * l2r) k_lt_log2r_sq++;
                if (k <= 12) k_le_12++;
                if (k == r - 1) k_eq_r_minus_1++;
                if (k == (r - 1) / 2) k_eq_half_r_minus_1++;
                if (k < min_k) {
                    min_k = k; min_k_p = p; min_k_a = a; min_k_b = b; min_k_r = r;
                }
                if (n_aud < 40) {
                    aud_p[n_aud] = p; aud_a[n_aud] = a; aud_b[n_aud] = b;
                    aud_r[n_aud] = r; aud_px[n_aud] = P.x; aud_py[n_aud] = P.y; aud_k[n_aud] = k;
                    n_aud++;
                }
                count++;
            }
        }

        qsort(kr_ratios, TARGET, sizeof(double), cmp_double);
        double q01 = kr_ratios[(int)(0.01 * TARGET)];
        double q05 = kr_ratios[(int)(0.05 * TARGET)];
        double q10 = kr_ratios[(int)(0.10 * TARGET)];
        double q25 = kr_ratios[(int)(0.25 * TARGET)];
        double q50 = kr_ratios[(int)(0.50 * TARGET)];
        double q75 = kr_ratios[(int)(0.75 * TARGET)];
        double q90 = kr_ratios[(int)(0.90 * TARGET)];
        double mean_kr = 0.0;
        for (int i = 0; i < TARGET; i++) mean_kr += kr_ratios[i];
        mean_kr /= TARGET;

        fprintf(stderr, "k=%db: %d prime-order curves (%d trials, %d anom) | k<sqrt(r): %d (%.4f) | k<log2(r)^2: %d | k<=12: %d | min_k=%llu | med(k/r)=%.4f\n",
                bits, count, trials, anomalous, k_lt_sqrtr, (double)k_lt_sqrtr / TARGET, k_lt_log2r_sq, k_le_12, min_k, q50);

        fprintf(out, "    {\n");
        fprintf(out, "      \"bits\":%d,\"n_curves\":%d,\"trials\":%d,\"anomalous\":%d,\"k_lt_sqrtr\":%d,\"k_lt_log2r_sq\":%d,\"k_le_12\":%d,\"k_eq_rm1\":%d,\"k_eq_half_rm1\":%d,\n",
                bits, count, trials, anomalous, k_lt_sqrtr, k_lt_log2r_sq, k_le_12, k_eq_r_minus_1, k_eq_half_r_minus_1);
        fprintf(out, "      \"min_k\":%llu,\"min_k_curve\":[%llu,%llu,%llu,%llu],\n", min_k, min_k_p, min_k_a, min_k_b, min_k_r);
        fprintf(out, "      \"kr_quantiles\":{\"p01\":%.6f,\"p05\":%.6f,\"p10\":%.6f,\"p25\":%.6f,\"p50\":%.6f,\"p75\":%.6f,\"p90\":%.6f,\"mean\":%.6f},\n",
                q01, q05, q10, q25, q50, q75, q90, mean_kr);
        fprintf(out, "      \"audit_curves\":[");
        for (int i = 0; i < n_aud; i++) {
            fprintf(out, "[%llu,%llu,%llu,%llu,%llu,%llu,%llu]%s",
                    aud_p[i], aud_a[i], aud_b[i], aud_r[i], aud_px[i], aud_py[i], aud_k[i], i + 1 < n_aud ? "," : "");
        }
        fprintf(out, "]\n    }%s\n", (bi + 1 < 5) ? "," : "");

        free(kr_ratios);
        bmap_free(&H);
    }

    fprintf(out, "  ]\n}\n");
    fclose(out);
    fprintf(stderr, "Done in %.2fs\n", (double)(clock() - t0) / CLOCKS_PER_SEC);
    return 0;
}
