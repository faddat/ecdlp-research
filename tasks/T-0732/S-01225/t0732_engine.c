#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

typedef unsigned __int128 u128;
typedef uint64_t u64;
typedef __int128 i128;

typedef struct {
    u64 p, b, r, N;
    u64 Px, Py;
    u64 beta, beta2;
    u64 lam, lam2;
    u64 half_p;
    int bits;
} Curve;

typedef struct {
    u64 x, y;
    int inf;
} Pt;

static inline u64 modadd(u64 a, u64 b, u64 m) {
    u64 s = a + b;
    return s >= m ? s - m : s;
}

static inline u64 modsub(u64 a, u64 b, u64 m) {
    return a >= b ? a - b : a + m - b;
}

static inline u64 modmul(u64 a, u64 b, u64 m) {
    return (u64)(((u128)a * (u128)b) % m);
}

static u64 modinv(u64 a, u64 m) {
    int64_t t = 0, newt = 1;
    int64_t r = (int64_t)m, newr = (int64_t)(a % m);
    while (newr != 0) {
        int64_t q = r / newr;
        int64_t tmp = t - q * newt; t = newt; newt = tmp;
        tmp = r - q * newr; r = newr; newr = tmp;
    }
    if (t < 0) t += (int64_t)m;
    return (u64)t;
}

static Pt ec_add(Pt P, Pt Q, u64 p) {
    if (P.inf) return Q;
    if (Q.inf) return P;
    u64 lam;
    if (P.x == Q.x) {
        if (modadd(P.y, Q.y, p) == 0) return (Pt){0, 0, 1};
        u64 num = modmul(3, modmul(P.x, P.x, p), p);
        u64 den = modadd(P.y, P.y, p);
        lam = modmul(num, modinv(den, p), p);
    } else {
        u64 num = modsub(Q.y, P.y, p);
        u64 den = modsub(Q.x, P.x, p);
        lam = modmul(num, modinv(den, p), p);
    }
    u64 x3 = modsub(modsub(modmul(lam, lam, p), P.x, p), Q.x, p);
    u64 y3 = modsub(modmul(lam, modsub(P.x, x3, p), p), P.y, p);
    return (Pt){x3, y3, 0};
}

static Pt ec_mul(u64 k, Pt P, u64 p) {
    Pt R = {0, 0, 1}, A = P;
    while (k) {
        if (k & 1) R = ec_add(R, A, p);
        A = ec_add(A, A, p);
        k >>= 1;
    }
    return R;
}

static inline u64 splitmix64(u64 *state) {
    u64 z = (*state += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

#define L_TABLE 32
#define L_MASK (L_TABLE - 1)
#define HASH_MUL 0x9e3779b97f4a7c15ULL

typedef struct {
    Pt pts[L_TABLE];
    u64 a[L_TABLE];
} StepTable;

static inline int hash_idx(u64 x) {
    return (int)(((x * HASH_MUL) >> 32) & L_MASK);
}

static inline void canon_g6(const Curve *C, Pt P, u64 a, u64 b,
                            Pt *outP, u64 *outA, u64 *outB,
                            int *out_neg, int *out_j) {
    u64 x0 = P.x;
    u64 x1 = modmul(x0, C->beta, C->p);
    u64 x2 = modmul(x0, C->beta2, C->p);
    u64 cx, m;
    int j;
    if (x1 < x0 && x1 <= x2) { cx = x1; m = C->lam; j = 1; }
    else if (x2 < x0 && x2 < x1) { cx = x2; m = C->lam2; j = 2; }
    else { cx = x0; m = 1; j = 0; }
    u64 cy;
    int neg = 0;
    if (P.y > C->half_p) {
        cy = C->p - P.y;
        m = (m == 0) ? 0 : (C->r - m);
        neg = 1;
    } else {
        cy = P.y;
    }
    *outP = (Pt){cx, cy, 0};
    *outA = modmul(a, m, C->r);
    *outB = modmul(b, m, C->r);
    *out_neg = neg;
    *out_j = j;
}

/* Standard GLV/Teske G_6-class walk with stateless 2-cycle avoidance (L=32) */
static inline void step_g6(const Curve *C, const StepTable *T,
                           Pt *R, u64 *a, u64 *b) {
    int idx = hash_idx(R->x);
    Pt R1 = ec_add(*R, T->pts[idx], C->p);
    if (R1.inf) {
        idx = (idx + 1) & L_MASK;
        R1 = ec_add(*R, T->pts[idx], C->p);
    }
    u64 a1 = modadd(*a, T->a[idx], C->r);
    u64 b1 = *b;
    Pt cR; u64 ca, cb; int neg, j;
    canon_g6(C, R1, a1, b1, &cR, &ca, &cb, &neg, &j);
    if (neg && j == 0 && hash_idx(cR.x) == idx && cR.x > R->x) {
        int alt = (idx + 1) & L_MASK;
        Pt R2 = ec_add(*R, T->pts[alt], C->p);
        u64 a2 = modadd(*a, T->a[alt], C->r);
        canon_g6(C, R2, a2, *b, &cR, &ca, &cb, &neg, &j);
    }
    *R = cR; *a = ca; *b = cb;
}

/* Open-addressed hash table mapping canonical x (nonzero) -> uint64 value */
typedef struct {
    u64 *keys;
    u64 *vals;
    size_t cap;
    size_t mask;
    size_t size;
} HMap;

static void hmap_init(HMap *H, size_t min_cap) {
    size_t cap = 1024;
    while (cap < min_cap * 2) cap <<= 1;
    H->keys = (u64 *)calloc(cap, sizeof(u64));
    H->vals = (u64 *)malloc(cap * sizeof(u64));
    H->cap = cap;
    H->mask = cap - 1;
    H->size = 0;
}

static void hmap_clear(HMap *H) {
    memset(H->keys, 0, H->cap * sizeof(u64));
    H->size = 0;
}

static void hmap_free(HMap *H) {
    free(H->keys);
    free(H->vals);
}

static inline size_t hslot(u64 k, size_t mask) {
    u64 h = (k ^ (k >> 30)) * 0xbf58476d1ce4e5b9ULL;
    h ^= h >> 27;
    return (size_t)h & mask;
}

static inline int hmap_get(const HMap *H, u64 k, u64 *val_out) {
    size_t i = hslot(k, H->mask);
    while (1) {
        u64 cur = H->keys[i];
        if (cur == 0) return 0;
        if (cur == k) { if (val_out) *val_out = H->vals[i]; return 1; }
        i = (i + 1) & H->mask;
    }
}

static inline int hmap_put(HMap *H, u64 k, u64 v, u64 *prev_out) {
    size_t i = hslot(k, H->mask);
    while (1) {
        u64 cur = H->keys[i];
        if (cur == 0) {
            H->keys[i] = k;
            H->vals[i] = v;
            H->size++;
            return 1; /* inserted */
        }
        if (cur == k) {
            if (prev_out) *prev_out = H->vals[i];
            return 0; /* already present */
        }
        i = (i + 1) & H->mask;
    }
}

static void run_curve(const Curve *C, FILE *out, int is_last) {
    u64 rng = 0x2026073200000000ULL + (u64)C->bits;
    StepTable T;
    Pt P = {C->Px, C->Py, 0};
    for (int i = 0; i < L_TABLE; i++) {
        T.a[i] = (splitmix64(&rng) % (C->r - 2)) + 1;
        T.pts[i] = ec_mul(T.a[i], P, C->p);
    }

    const int K_CAP = 250;
    u64 caps[250];
    u64 cyc_lens[250];
    u64 witness_a0[10];
    u64 witness_T[10];
    u64 witness_cyc[10];
    u64 witness_endx[10];

    /* Capacity measurement: exact distinct-class count before first repeat */
    HMap seen;
    hmap_init(&seen, 1500000);
    for (int i = 0; i < K_CAP; i++) {
        hmap_clear(&seen);
        u64 a0 = (splitmix64(&rng) % (C->r - 2)) + 1;
        Pt R0 = ec_mul(a0, P, C->p);
        Pt R; u64 a, b; int neg, j;
        canon_g6(C, R0, a0, 0, &R, &a, &b, &neg, &j);
        u64 step = 0;
        u64 prev_step = 0;
        while (hmap_put(&seen, R.x, step, &prev_step)) {
            step++;
            step_g6(C, &T, &R, &a, &b);
            if (step > 1400000) break;
        }
        caps[i] = step;
        cyc_lens[i] = step - prev_step;
        if (i < 10) {
            witness_a0[i] = a0;
            witness_T[i] = step;
            witness_cyc[i] = step - prev_step;
            witness_endx[i] = R.x;
        }
    }
    fprintf(stderr, "[k=%d] 250 capacity walks done\n", C->bits);

    /* Shared-table hit-rate campaign for c in {0.5, 1.0, 2.0, 4.0, 8.0} */
    const double mults[5] = {0.5, 1.0, 2.0, 4.0, 8.0};
    const int N_TRIALS = 200;
    double sqrtN = sqrt((double)C->N);

    /* Generate 200 independent targets per cell (1000 per curve) */
    fprintf(out, "  {\n");
    fprintf(out, "    \"bits\": %d, \"p\": %llu, \"b\": %llu, \"r\": %llu, \"N\": %llu,\n",
            C->bits, C->p, C->b, C->r, C->N);
    fprintf(out, "    \"P\": [%llu, %llu], \"beta\": %llu, \"lam\": %llu,\n",
            C->Px, C->Py, C->beta, C->lam);
    fprintf(out, "    \"step_a\": [");
    for (int i = 0; i < L_TABLE; i++) fprintf(out, "%llu%s", T.a[i], i + 1 < L_TABLE ? "," : "");
    fprintf(out, "],\n");
    fprintf(out, "    \"capacities\": [");
    for (int i = 0; i < K_CAP; i++) fprintf(out, "%llu%s", caps[i], i + 1 < K_CAP ? "," : "");
    fprintf(out, "],\n");
    fprintf(out, "    \"cycle_lengths\": [");
    for (int i = 0; i < K_CAP; i++) fprintf(out, "%llu%s", cyc_lens[i], i + 1 < K_CAP ? "," : "");
    fprintf(out, "],\n");
    fprintf(out, "    \"witnesses\": [");
    for (int i = 0; i < 10; i++) {
        fprintf(out, "{\"a0\":%llu,\"T\":%llu,\"cyc\":%llu,\"end_x\":%llu}%s",
                witness_a0[i], witness_T[i], witness_cyc[i], witness_endx[i], i < 9 ? "," : "");
    }
    fprintf(out, "],\n");
    fprintf(out, "    \"cells\": [\n");

    size_t max_D = (size_t)llround(8.0 * sqrtN) + 16;
    HMap tbl_walk, tbl_unif;
    hmap_init(&tbl_walk, max_D);
    hmap_init(&tbl_unif, max_D);

    for (int ci = 0; ci < 5; ci++) {
        size_t D = (size_t)llround(mults[ci] * sqrtN);
        /* Build Table A (restarted F-walks) up to exact size D */
        u64 walk_build_steps = 0;
        u64 walk_build_restarts = 0;
        while (tbl_walk.size < D) {
            u64 a0 = (splitmix64(&rng) % (C->r - 2)) + 1;
            Pt R0 = ec_mul(a0, P, C->p);
            Pt R; u64 a, b; int neg, j;
            canon_g6(C, R0, a0, 0, &R, &a, &b, &neg, &j);
            walk_build_restarts++;
            u64 prev;
            while (tbl_walk.size < D && hmap_put(&tbl_walk, R.x, a, &prev)) {
                walk_build_steps++;
                step_g6(C, &T, &R, &a, &b);
            }
        }
        /* Build Table B (uniform random classes) up to exact size D */
        while (tbl_unif.size < D) {
            u64 a0 = (splitmix64(&rng) % (C->r - 2)) + 1;
            Pt R0 = ec_mul(a0, P, C->p);
            Pt R; u64 a, b; int neg, j;
            canon_g6(C, R0, a0, 0, &R, &a, &b, &neg, &j);
            u64 prev;
            hmap_put(&tbl_unif, R.x, a, &prev);
        }

        int hits_walk = 0, verified_walk = 0;
        int hits_unif = 0, verified_unif = 0;
        /* Store sample verified certificates (first 20 hits per cell for walk + unif) */
        u64 cert_n[200], cert_qx[200], cert_qy[200];
        int n_certs = 0;

        for (int ti = 0; ti < N_TRIALS; ti++) {
            u64 n_sec = (splitmix64(&rng) % (C->r - 3)) + 2;
            Pt Q = ec_mul(n_sec, P, C->p);
            u64 a0 = (splitmix64(&rng) % (C->r - 2)) + 1;
            u64 b0 = (splitmix64(&rng) % (C->r - 2)) + 1;
            Pt R0 = ec_add(ec_mul(a0, P, C->p), ec_mul(b0, Q, C->p), C->p);
            if (R0.inf) { R0 = Q; a0 = 0; b0 = 1; }
            Pt R; u64 a, b; int neg, j;
            canon_g6(C, R0, a0, b0, &R, &a, &b, &neg, &j);

            hmap_clear(&seen);
            int got_w = 0, got_u = 0;
            u64 step = 0, prev_step = 0;
            while (hmap_put(&seen, R.x, step, &prev_step)) {
                u64 a_tbl;
                if (!got_w && hmap_get(&tbl_walk, R.x, &a_tbl)) {
                    got_w = 1;
                    hits_walk++;
                    u64 da = modsub(a_tbl, a, C->r);
                    u64 n_rec = modmul(da, modinv(b, C->r), C->r);
                    Pt checkQ = ec_mul(n_rec, P, C->p);
                    if (!checkQ.inf && checkQ.x == Q.x && checkQ.y == Q.y) {
                        verified_walk++;
                        if (n_certs < 40) {
                            cert_n[n_certs] = n_rec;
                            cert_qx[n_certs] = Q.x;
                            cert_qy[n_certs] = Q.y;
                            n_certs++;
                        }
                    }
                }
                if (!got_u && hmap_get(&tbl_unif, R.x, &a_tbl)) {
                    got_u = 1;
                    hits_unif++;
                    u64 da = modsub(a_tbl, a, C->r);
                    u64 n_rec = modmul(da, modinv(b, C->r), C->r);
                    Pt checkQ = ec_mul(n_rec, P, C->p);
                    if (!checkQ.inf && checkQ.x == Q.x && checkQ.y == Q.y) {
                        verified_unif++;
                    }
                }
                if (got_w && got_u) break;
                step++;
                step_g6(C, &T, &R, &a, &b);
                if (step > 1400000) break;
            }
        }
        fprintf(stderr, "[k=%d c=%.1f] D=%zu | walk_hits=%d/%d (ver=%d) | unif_hits=%d/%d (ver=%d)\n",
                C->bits, mults[ci], D, hits_walk, N_TRIALS, verified_walk, hits_unif, N_TRIALS, verified_unif);
        fprintf(out, "      {\"c\":%.1f,\"D\":%zu,\"trials\":%d,\"hits_walk\":%d,\"verified_walk\":%d,\"hits_unif\":%d,\"verified_unif\":%d,\"certs\":[",
                mults[ci], D, N_TRIALS, hits_walk, verified_walk, hits_unif, verified_unif);
        for (int k = 0; k < n_certs; k++) {
            fprintf(out, "[%llu,%llu,%llu]%s", cert_n[k], cert_qx[k], cert_qy[k], k + 1 < n_certs ? "," : "");
        }
        fprintf(out, "]}%s\n", ci < 4 ? "," : "");
    }
    fprintf(out, "    ]\n  }%s\n", is_last ? "" : ",");

    hmap_free(&tbl_walk);
    hmap_free(&tbl_unif);
    hmap_free(&seen);
}

int main(void) {
    Curve c36 = {
        .p = 68719476391ULL, .b = 11ULL, .r = 68719881883ULL, .N = 11453313647ULL,
        .Px = 6ULL, .Py = 2747322667ULL,
        .beta = 43659274282ULL, .beta2 = 25060202108ULL,
        .lam = 55637458062ULL, .lam2 = 13082423820ULL,
        .half_p = (68719476391ULL - 1) / 2, .bits = 36
    };
    Curve c40 = {
        .p = 1099511626987ULL, .b = 11ULL, .r = 1099509643963ULL, .N = 183251607327ULL,
        .Px = 3ULL, .Py = 263841980912ULL,
        .beta = 960335059614ULL, .beta2 = 139176567372ULL,
        .lam = 1028319576708ULL, .lam2 = 71190067254ULL,
        .half_p = (1099511626987ULL - 1) / 2, .bits = 40
    };
    FILE *out = fopen("t0732_data.json", "w");
    fprintf(out, "{\n  \"L\": %d,\n  \"curves\": [\n", L_TABLE);
    run_curve(&c36, out, 0);
    run_curve(&c40, out, 1);
    fprintf(out, "  ]\n}\n");
    fclose(out);
    return 0;
}
