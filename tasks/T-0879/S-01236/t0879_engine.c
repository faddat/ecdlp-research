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

typedef struct { u64 x, y; int inf; } Pt;

static inline Pt ec_add(Pt P, Pt Q, u64 a, u64 p, u64 *ec_ops) {
    if (P.inf) return Q;
    if (Q.inf) return P;
    if (ec_ops) (*ec_ops)++;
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

static Pt ec_mul(u64 k, Pt P, u64 a, u64 p, u64 *ec_ops) {
    Pt R = {0, 0, 1}, A = P;
    while (k > 0) {
        if (k & 1) R = ec_add(R, A, a, p, ec_ops);
        A = ec_add(A, A, a, p, ec_ops);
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

typedef struct { u64 key; u64 y; u64 val; } HEnt;
typedef struct { HEnt *tab; size_t cap, mask; } HMap;

static void hmap_init(HMap *H, size_t min_cap) {
    size_t cap = 1024;
    while (cap < min_cap * 2) cap <<= 1;
    H->tab = (HEnt *)calloc(cap, sizeof(HEnt));
    H->cap = cap; H->mask = cap - 1;
}
static void hmap_clear(HMap *H) { memset(H->tab, 0, H->cap * sizeof(HEnt)); }
static void hmap_free(HMap *H) { free(H->tab); }

static inline size_t hslot(u64 x, u64 y, size_t mask) {
    u64 h = (x ^ (y * 0x9E3779B97F4A7C15ULL));
    h = (h ^ (h >> 30)) * 0xbf58476d1ce4e5b9ULL;
    h ^= h >> 27;
    return (size_t)h & mask;
}
static inline void hmap_put(HMap *H, Pt P, u64 val) {
    u64 k = P.inf ? 1ULL : (P.x + 2ULL);
    size_t i = hslot(k, P.y, H->mask);
    while (1) {
        if (H->tab[i].key == 0) {
            H->tab[i].key = k; H->tab[i].y = P.y; H->tab[i].val = val;
            return;
        }
        if (H->tab[i].key == k && H->tab[i].y == P.y) return;
        i = (i + 1) & H->mask;
    }
}
static inline int hmap_get(const HMap *H, Pt P, u64 *val) {
    u64 k = P.inf ? 1ULL : (P.x + 2ULL);
    size_t i = hslot(k, P.y, H->mask);
    while (1) {
        if (H->tab[i].key == 0) return 0;
        if (H->tab[i].key == k && H->tab[i].y == P.y) { *val = H->tab[i].val; return 1; }
        i = (i + 1) & H->mask;
    }
}

typedef struct {
    int bits;
    u64 p, a, b, r;
    u64 Px, Py;
    u64 zeta;
} Curve;

/*
 * Multiplicative BSGS in <g> <= F_r^* of order M:
 * Given base point Base and target Tgt = [g^x] Base (0 <= x < M),
 * finds x in B + giant_steps scalar multiplications (B = ceil(sqrt(M))).
 */
static u64 mult_bsgs(const Curve *C, Pt Base, Pt Tgt, u64 g, u64 M, HMap *H, u64 *exp_ops, u64 *ec_ops) {
    u64 B = (u64)ceil(sqrt((double)M));
    hmap_clear(H);
    Pt cur = Base;
    for (u64 j = 0; j < B; j++) {
        hmap_put(H, cur, j);
        if (j + 1 < B) {
            cur = ec_mul(g, cur, C->a, C->p, ec_ops);
            (*exp_ops)++;
        }
    }
    u64 g_inv_B = modinv(modpow(g, B, C->r), C->r);
    Pt G = Tgt;
    for (u64 i = 0; i <= B; i++) {
        u64 j = 0;
        if (hmap_get(H, G, &j)) {
            return i * B + j;
        }
        G = ec_mul(g_inv_B, G, C->a, C->p, ec_ops);
        (*exp_ops)++;
    }
    return UINT64_MAX;
}

/* Standard additive BSGS on E(F_p) given only P and Q = [a]P */
static u64 plain_bsgs(const Curve *C, Pt P, Pt Q, HMap *H, u64 *grp_ops) {
    u64 B = (u64)ceil(sqrt((double)C->r));
    hmap_clear(H);
    Pt cur = {0, 0, 1};
    for (u64 j = 0; j < B; j++) {
        hmap_put(H, cur, j);
        cur = ec_add(cur, P, C->a, C->p, grp_ops);
    }
    Pt neg_BP = {cur.x, C->p - cur.y, cur.inf};
    Pt G = Q;
    for (u64 i = 0; i <= B; i++) {
        u64 j = 0;
        if (hmap_get(H, G, &j)) {
            return i * B + j;
        }
        G = ec_add(G, neg_BP, C->a, C->p, grp_ops);
    }
    return UINT64_MAX;
}

static void run_curve(const Curve *C, u64 seed, FILE *out, int is_last) {
    u64 rng = seed;
    Pt P = {C->Px, C->Py, 0};
    const int N_SOLVES = 24;
    const u64 ds[3] = {256ULL, 1024ULL, 4096ULL};

    u64 max_B = (u64)ceil(sqrt((double)C->r)) + 16;
    HMap H;
    hmap_init(&H, max_B);

    fprintf(out, "  {\n");
    fprintf(out, "    \"bits\":%d,\"p\":%llu,\"a\":%llu,\"b\":%llu,\"r\":%llu,\"P\":[%llu,%llu],\"zeta\":%llu,\n",
            C->bits, C->p, C->a, C->b, C->r, C->Px, C->Py, C->zeta);

    /* 1. Cheon algorithm for d in {256, 1024, 4096} */
    fprintf(out, "    \"cheon\":[\n");
    for (int di = 0; di < 3; di++) {
        u64 d = ds[di];
        u64 m1 = (C->r - 1) / d;
        u64 z1 = modpow(C->zeta, d, C->r);
        u64 omega = modpow(C->zeta, m1, C->r);
        fprintf(stderr, "  k=%d cheon d=%llu...\n", C->bits, d);

        u64 exp_arr[24], ec_arr[24], cert_a[24], cert_qx[24], cert_qy[24];
        int verified = 0;
        for (int si = 0; si < N_SOLVES; si++) {
            u64 a_sec = (splitmix64(&rng) % (C->r - 3)) + 2;
            Pt Q = ec_mul(a_sec, P, C->a, C->p, NULL);
            u64 ad = modpow(a_sec, d, C->r);
            Pt Qd = ec_mul(ad, P, C->a, C->p, NULL);

            u64 exp_ops = 0, ec_ops = 0;
            u64 k1 = mult_bsgs(C, P, Qd, z1, m1, &H, &exp_ops, &ec_ops);
            u64 a0 = modpow(C->zeta, k1, C->r);
            Pt Base2 = ec_mul(a0, P, C->a, C->p, &ec_ops);
            exp_ops++;
            u64 k2 = mult_bsgs(C, Base2, Q, omega, d, &H, &exp_ops, &ec_ops);
            u64 a_rec = modmul(a0, modpow(omega, k2, C->r), C->r);
            Pt chk = ec_mul(a_rec, P, C->a, C->p, NULL);
            if (!chk.inf && chk.x == Q.x && chk.y == Q.y) {
                verified++;
                cert_a[si] = a_rec; cert_qx[si] = Q.x; cert_qy[si] = Q.y;
            } else {
                fprintf(stderr, "ERROR: Cheon failed on k=%d d=%llu!\n", C->bits, d);
                exit(1);
            }
            exp_arr[si] = exp_ops;
            ec_arr[si] = ec_ops;
        }
        fprintf(out, "      {\"d\":%llu,\"verified\":%d,\"exp_ops\":[", d, verified);
        for (int i = 0; i < N_SOLVES; i++) fprintf(out, "%llu%s", exp_arr[i], i + 1 < N_SOLVES ? "," : "");
        fprintf(out, "],\"ec_ops\":[");
        for (int i = 0; i < N_SOLVES; i++) fprintf(out, "%llu%s", ec_arr[i], i + 1 < N_SOLVES ? "," : "");
        fprintf(out, "],\"certs\":[");
        for (int i = 0; i < N_SOLVES; i++) fprintf(out, "[%llu,%llu,%llu]%s", cert_a[i], cert_qx[i], cert_qy[i], i + 1 < N_SOLVES ? "," : "");
        fprintf(out, "]}%s\n", (di + 1 < 3) ? "," : "");
    }
    fprintf(out, "    ],\n");

    /* 2. Plain additive BSGS baseline (P, Q only) */
    fprintf(stderr, "  k=%d plain_bsgs...\n", C->bits);
    u64 pbsgs_ops[24], p_a[24], p_qx[24], p_qy[24];
    int p_ver = 0;
    for (int si = 0; si < N_SOLVES; si++) {
        u64 a_sec = (splitmix64(&rng) % (C->r - 3)) + 2;
        Pt Q = ec_mul(a_sec, P, C->a, C->p, NULL);
        u64 gops = 0;
        u64 a_rec = plain_bsgs(C, P, Q, &H, &gops);
        Pt chk = ec_mul(a_rec, P, C->a, C->p, NULL);
        if (!chk.inf && chk.x == Q.x && chk.y == Q.y) {
            p_ver++; p_a[si] = a_rec; p_qx[si] = Q.x; p_qy[si] = Q.y;
        } else { fprintf(stderr, "ERROR: plain BSGS failed!\n"); exit(1); }
        pbsgs_ops[si] = gops;
    }
    fprintf(out, "    \"plain_bsgs\":{\"verified\":%d,\"grp_ops\":[", p_ver);
    for (int i = 0; i < N_SOLVES; i++) fprintf(out, "%llu%s", pbsgs_ops[i], i + 1 < N_SOLVES ? "," : "");
    fprintf(out, "],\"certs\":[");
    for (int i = 0; i < N_SOLVES; i++) fprintf(out, "[%llu,%llu,%llu]%s", p_a[i], p_qx[i], p_qy[i], i + 1 < N_SOLVES ? "," : "");
    fprintf(out, "]},\n");

    /* 3. No-auxiliary-input control: exact same mult_bsgs code with ONLY P, Q (d=1, no [a^d]P!) */
    /* Reuse the baby table across the 24 trials on k=36 only to save wall-clock, while counting exact per-solve B + giant_steps! */
    fprintf(stderr, "  k=%d no_aux_control (d=1)...\n", C->bits);
    u64 ctl_exp[24], ctl_a[24], ctl_qx[24], ctl_qy[24];
    int ctl_ver = 0;
    u64 B_ctl = (u64)ceil(sqrt((double)(C->r - 1)));
    hmap_clear(&H);
    Pt cur = P;
    for (u64 j = 0; j < B_ctl; j++) {
        hmap_put(&H, cur, j);
        if (j + 1 < B_ctl) cur = ec_mul(C->zeta, cur, C->a, C->p, NULL);
    }
    u64 z_inv_B = modinv(modpow(C->zeta, B_ctl, C->r), C->r);
    for (int si = 0; si < N_SOLVES; si++) {
        u64 a_sec = (splitmix64(&rng) % (C->r - 3)) + 2;
        Pt Q = ec_mul(a_sec, P, C->a, C->p, NULL);
        Pt G = Q;
        u64 giant_steps = 0;
        u64 k_rec = UINT64_MAX;
        for (u64 i = 0; i <= B_ctl; i++) {
            u64 j = 0;
            if (hmap_get(&H, G, &j)) { k_rec = i * B_ctl + j; break; }
            G = ec_mul(z_inv_B, G, C->a, C->p, NULL);
            giant_steps++;
        }
        u64 a_rec = modpow(C->zeta, k_rec, C->r);
        Pt chk = ec_mul(a_rec, P, C->a, C->p, NULL);
        if (!chk.inf && chk.x == Q.x && chk.y == Q.y) {
            ctl_ver++; ctl_a[si] = a_rec; ctl_qx[si] = Q.x; ctl_qy[si] = Q.y;
        } else { fprintf(stderr, "ERROR: no-aux control failed!\n"); exit(1); }
        ctl_exp[si] = (B_ctl - 1) + giant_steps;
    }
    fprintf(out, "    \"no_aux_control\":{\"verified\":%d,\"exp_ops\":[", ctl_ver);
    for (int i = 0; i < N_SOLVES; i++) fprintf(out, "%llu%s", ctl_exp[i], i + 1 < N_SOLVES ? "," : "");
    fprintf(out, "],\"certs\":[");
    for (int i = 0; i < N_SOLVES; i++) fprintf(out, "[%llu,%llu,%llu]%s", ctl_a[i], ctl_qx[i], ctl_qy[i], i + 1 < N_SOLVES ? "," : "");
    fprintf(out, "]}\n");

    fprintf(out, "  }%s\n", is_last ? "" : ",");
    hmap_free(&H);
}

int main(void) {
    Curve curves[4] = {
        {24, 16768379ULL,    10102637ULL,    3347ULL,   16760833ULL,    2ULL, 11483060ULL,    7ULL},
        {28, 268435399ULL,   97497027ULL,    149884ULL, 268460033ULL,   2ULL, 108462354ULL,   3ULL},
        {32, 4294967291ULL,  152049132ULL,   98936ULL,  4294991873ULL,  2ULL, 2671424914ULL,  3ULL},
        {36, 68719476731ULL, 16532049613ULL, 16532ULL,  68719661057ULL, 1ULL, 33899819213ULL, 3ULL}
    };

    FILE *out = fopen("t0879_data.json", "w");
    fprintf(out, "{\n  \"N_solves\": 24,\n  \"curves\": [\n");
    clock_t t0 = clock();
    for (int ci = 0; ci < 4; ci++) {
        fprintf(stderr, "[%d/4] Running k=%d...\n", ci + 1, curves[ci].bits);
        u64 seed = 0x20260879ULL + (u64)ci * 0x9E3779B97F4A7C15ULL;
        run_curve(&curves[ci], seed, out, ci == 3);
    }
    fprintf(out, "  ]\n}\n");
    fclose(out);
    fprintf(stderr, "Done in %.2fs\n", (double)(clock() - t0) / CLOCKS_PER_SEC);
    return 0;
}
