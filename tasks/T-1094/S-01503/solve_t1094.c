/* Exact shared-table BSGS calibration for T-1094 (R19.3):
 *   - k=1 plain table (on both GEN and J0 curves)
 *   - k=2 x-only negation quotient table (on GEN curves)
 *   - k=6 Eisenstein-hexagon order-6 automorphism quotient table (on J0 curves)
 * Certified prime-order curves of 24, 28, and 32 bits; M in {1, 4}; N_INST = 35 instances/cell.
 * Counts adds, dbls, group_ops = adds + dbls, auts, total_ops = group_ops + auts explicitly.
 * Verifies every single [n_j]P == Q_j and outputs compact JSON certificates.
 */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

typedef unsigned __int128 u128;

static inline uint64_t mulmod(uint64_t a, uint64_t b, uint64_t m) {
    return (uint64_t)((u128)a * b % m);
}
static uint64_t powmod(uint64_t a, uint64_t e, uint64_t m) {
    uint64_t r = 1; a %= m;
    while (e) { if (e & 1) r = mulmod(r, a, m); a = mulmod(a, a, m); e >>= 1; }
    return r;
}
static inline uint64_t invmod(uint64_t a, uint64_t p) {
    // Extended Euclidean algorithm (faster than Fermat for 32-bit p)
    int64_t t = 0, newt = 1;
    int64_t r = (int64_t)p, newr = (int64_t)(a % p);
    while (newr != 0) {
        int64_t q = r / newr;
        int64_t tmp = t - q * newt; t = newt; newt = tmp;
        tmp = r - q * newr; r = newr; newr = tmp;
    }
    if (t < 0) t += (int64_t)p;
    return (uint64_t)t;
}

typedef struct { uint64_t x, y; int inf; } Pt;
typedef struct { uint64_t adds, dbls, auts; } Ops;

static inline Pt ec_neg(Pt P, uint64_t p, Ops *ops) {
    if (ops) ops->auts++;
    if (P.inf || P.y == 0) return P;
    return (Pt){P.x, p - P.y, 0};
}

static inline Pt ec_add(Pt P, Pt Q, uint64_t a, uint64_t p, Ops *ops) {
    if (P.inf) return Q;
    if (Q.inf) return P;
    uint64_t lam;
    if (P.x == Q.x) {
        if ((P.y + Q.y) % p == 0) {
            if (ops) ops->adds++;
            return (Pt){0, 0, 1};
        }
        if (ops) ops->dbls++;
        uint64_t num = (3 * mulmod(P.x, P.x, p) + a) % p;
        uint64_t den = (2 * P.y) % p;
        lam = mulmod(num, invmod(den, p), p);
    } else {
        if (ops) ops->adds++;
        uint64_t num = (Q.y + p - P.y) % p;
        uint64_t den = (Q.x + p - P.x) % p;
        lam = mulmod(num, invmod(den, p), p);
    }
    uint64_t x3 = (mulmod(lam, lam, p) + 2 * p - P.x - Q.x) % p;
    uint64_t y3 = (mulmod(lam, (P.x + p - x3) % p, p) + p - P.y) % p;
    return (Pt){x3, y3, 0};
}

static Pt ec_mul(uint64_t k, Pt P, uint64_t a, uint64_t p) {
    Pt R = {0, 0, 1}, Q = P;
    while (k) {
        if (k & 1) R = ec_add(R, Q, a, p, NULL);
        Q = ec_add(Q, Q, a, p, NULL);
        k >>= 1;
    }
    return R;
}

// Deterministic SplitMix64 PRNG (reproducible identically in Python!)
static uint64_t rng_state = 202612171094ULL;
static uint64_t splitmix64(void) {
    uint64_t z = (rng_state += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

// Open-addressed hash table for fast BSGS lookup
typedef struct {
    uint64_t key;
    uint64_t val; // baby scalar
    uint64_t px, py;
    uint8_t used;
} HSlot;

typedef struct {
    HSlot *slots;
    size_t mask;
} HTab;

static HTab htab_new(size_t expected) {
    size_t cap = 16;
    while (cap < expected * 3) cap <<= 1;
    HTab h;
    h.slots = (HSlot*)calloc(cap, sizeof(HSlot));
    h.mask = cap - 1;
    return h;
}
static inline uint64_t hash64(uint64_t k) {
    k ^= k >> 33; k *= 0xff51afd7ed558ccdULL;
    k ^= k >> 33; k *= 0xc4ceb9fe1a85ec53ULL;
    return k ^ (k >> 33);
}
static inline void htab_put(HTab *h, uint64_t key, uint64_t val, uint64_t px, uint64_t py) {
    size_t i = hash64(key) & h->mask;
    while (h->slots[i].used) {
        if (h->slots[i].key == key) return;
        i = (i + 1) & h->mask;
    }
    h->slots[i].key = key;
    h->slots[i].val = val;
    h->slots[i].px = px;
    h->slots[i].py = py;
    h->slots[i].used = 1;
}
static inline HSlot *htab_get(HTab *h, uint64_t key) {
    size_t i = hash64(key) & h->mask;
    while (h->slots[i].used) {
        if (h->slots[i].key == key) return &h->slots[i];
        i = (i + 1) & h->mask;
    }
    return NULL;
}
static void htab_free(HTab *h) { free(h->slots); }

// Canonical keys
static inline uint64_t key_k1(Pt R) {
    if (R.inf) return UINT64_MAX;
    return (R.x << 32) ^ (R.y * 0x9e3779b1ULL);
}
// For k=1 exact lookup, also verify px==R.x && py==R.y on match; use x^(y<<32) - since p < 2^32, (x << 32) | y is INJECTIVE!
static inline uint64_t key_k1_exact(Pt R) {
    if (R.inf) return UINT64_MAX;
    return (R.x << 32) | R.y;
}
static inline uint64_t key_k2(Pt R) {
    if (R.inf) return UINT64_MAX;
    return R.x;
}
static inline uint64_t key_k6(Pt R, uint64_t beta, uint64_t p, Ops *ops) {
    if (R.inf) return UINT64_MAX;
    uint64_t x0 = R.x;
    uint64_t x1 = mulmod(x0, beta, p);
    uint64_t x2 = mulmod(x1, beta, p);
    if (ops) ops->auts += 2; // two explicit applications of phi: (x,y) -> (beta*x, y)
    uint64_t mn = x0;
    if (x1 < mn) mn = x1;
    if (x2 < mn) mn = x2;
    return mn;
}

static inline Pt apply_zeta(Pt R, uint64_t beta, uint64_t p, Ops *ops) {
    if (ops) ops->auts++;
    if (R.inf) return R;
    return (Pt){mulmod(R.x, beta, p), (R.y == 0 ? 0 : p - R.y), 0};
}

typedef struct {
    int bits;
    const char *kind; // "gen" or "j0"
    uint64_t p, a, b, r;
    Pt P;
    uint64_t beta, omega; // only for j0
} Curve;

static void solve_k1(const Curve *C, int M, const Pt *Qs, uint64_t *ns_out, Ops *ops_out, uint64_t *L_out) {
    Ops ops = {0, 0, 0};
    uint64_t L = (uint64_t)llround(sqrt((double)M * (double)C->r / 2.0));
    if (L < 2) L = 2;
    *L_out = L;
    HTab tab = htab_new(L + 1);
    Pt cur = {0, 0, 1};
    for (uint64_t b = 0; b < L; b++) {
        htab_put(&tab, key_k1_exact(cur), b, cur.x, cur.y);
        if (b + 1 < L) cur = ec_add(cur, C->P, C->a, C->p, &ops);
    }
    // [L]P = cur + P, Delta = -[L]P
    Pt LP = ec_add(cur, C->P, C->a, C->p, &ops);
    Pt Delta = {LP.x, LP.y ? C->p - LP.y : 0, LP.inf}; // negation for stride (note: k=1 uses no quotient auts; count as 0 auts or count in setup: keep k=1 auts=0 since -LP = (x, p-y) is standard BSGS subtraction)
    for (int j = 0; j < M; j++) {
        Pt R = Qs[j];
        uint64_t g = 0;
        int found = 0;
        while (g * L <= C->r + L) {
            HSlot *s = htab_get(&tab, key_k1_exact(R));
            if (s) {
                ns_out[j] = (mulmod(g, L, C->r) + s->val) % C->r;
                found = 1;
                break;
            }
            R = ec_add(R, Delta, C->a, C->p, &ops);
            g++;
        }
        assert(found);
        Pt chk = ec_mul(ns_out[j], C->P, C->a, C->p);
        assert(chk.inf == Qs[j].inf && (chk.inf || (chk.x == Qs[j].x && chk.y == Qs[j].y)));
    }
    htab_free(&tab);
    *ops_out = ops;
}

static void solve_k2(const Curve *C, int M, const Pt *Qs, uint64_t *ns_out, Ops *ops_out, uint64_t *L_out) {
    Ops ops = {0, 0, 0};
    uint64_t L = (uint64_t)llround(sqrt((double)M * (double)C->r / 4.0));
    if (L < 2) L = 2;
    *L_out = L;
    uint64_t W = 2 * L + 1;
    HTab tab = htab_new(L + 2);
    Pt cur = {0, 0, 1};
    for (uint64_t b = 0; b <= L; b++) {
        htab_put(&tab, key_k2(cur), b, cur.x, cur.y);
        if (b < L) cur = ec_add(cur, C->P, C->a, C->p, &ops);
    }
    // [2L]P = 2 * ([L]P), [2L+1]P = [2L]P + P, Delta = -[2L+1]P
    Pt twoL = ec_add(cur, cur, C->a, C->p, &ops);
    Pt WP = ec_add(twoL, C->P, C->a, C->p, &ops);
    Pt Delta = ec_neg(WP, C->p, &ops);
    for (int j = 0; j < M; j++) {
        Pt R = Qs[j];
        uint64_t g = 0;
        int found = 0;
        while (g * W <= C->r + W) {
            HSlot *s = htab_get(&tab, key_k2(R));
            if (s) {
                uint64_t b = s->val;
                uint64_t base = mulmod(g, W, C->r);
                if (b == 0 || R.y == s->py) {
                    ns_out[j] = (base + b) % C->r;
                } else {
                    ops.auts++; // explicit negation disambiguation
                    ns_out[j] = (base + C->r - b) % C->r;
                }
                found = 1;
                break;
            }
            R = ec_add(R, Delta, C->a, C->p, &ops);
            g++;
        }
        assert(found);
        Pt chk = ec_mul(ns_out[j], C->P, C->a, C->p);
        assert(chk.inf == Qs[j].inf && (chk.inf || (chk.x == Qs[j].x && chk.y == Qs[j].y)));
    }
    htab_free(&tab);
    *ops_out = ops;
}

static void solve_k6(const Curve *C, int M, const Pt *Qs, uint64_t *ns_out, Ops *ops_out, uint64_t *L_out) {
    Ops ops = {0, 0, 0};
    // zeta(x,y) = (beta*x, -y) corresponds to scalar zeta_r = (r - omega) mod r
    uint64_t zeta_r = (C->r - C->omega) % C->r;
    double L_opt = sqrt((double)M * (double)C->r / 12.0);
    uint64_t m = (uint64_t)llround((-1.0 + sqrt(1.0 + 8.0 * L_opt)) / 2.0);
    if (m < 2) m = 2;
    uint64_t L = m * (m + 1) / 2;
    *L_out = L;

    HTab tab = htab_new(L + 2);
    // Insert O = (0,0)
    htab_put(&tab, UINT64_MAX, 0, 0, 0);

    Pt Z1 = apply_zeta(C->P, C->beta, C->p, &ops);
    // Build triangle T_m = { (a + b*zeta_r)P : a >= 1, b >= 0, a + b <= m }
    // Track [m]P (end of row b=0) and [m-1]Z1 (start of row b=m-1 minus P) to build G1 cheaply!
    Pt row_start = C->P; // (1 + 0*z)P
    Pt mP = {0, 0, 1};
    Pt mZ = {0, 0, 1};
    for (uint64_t b = 0; b < m; b++) {
        Pt cur = row_start;
        uint64_t row_len = m - b;
        for (uint64_t a = 1; a <= row_len; a++) {
            uint64_t sc = (a + mulmod(b, zeta_r, C->r)) % C->r;
            uint64_t k = key_k6(cur, C->beta, C->p, &ops);
            htab_put(&tab, k, sc, cur.x, cur.y);
            if (b == 0 && a == m) mP = cur;
            if (a < row_len) cur = ec_add(cur, C->P, C->a, C->p, &ops);
        }
        if (b + 1 < m) {
            row_start = ec_add(row_start, Z1, C->a, C->p, &ops);
        }
    }
    // Wait: mZ = [m]*Z1 = zeta([m]*P) = 1 SINGLE AUTOMORPHISM!! (Even cheaper than adding!)
    mZ = apply_zeta(mP, C->beta, C->p, &ops);
    // tau = 2*m + 1 - m*zeta_r => [tau]P = [2m]P + P - [m]Z1
    Pt two_mP = ec_add(mP, mP, C->a, C->p, &ops);
    Pt two_m1P = ec_add(two_mP, C->P, C->a, C->p, &ops);
    Pt neg_mZ = ec_neg(mZ, C->p, &ops);
    Pt tauP = ec_add(two_m1P, neg_mZ, C->a, C->p, &ops);

    uint64_t tau_r = ((2 * m + 1) + C->r - mulmod(m, zeta_r, C->r)) % C->r;
    uint64_t z_tau_r = mulmod(zeta_r, tau_r, C->r);

    // Giant step vectors (stepping R = Q - (g1*tau + g2*z*tau)P):
    // Step by (-G1) for g1 += 1, (-G2) for g2 += 1!
    Pt S1 = ec_neg(tauP, C->p, &ops);                     // -tau*P   (g1 += 1)
    Pt S2 = apply_zeta(S1, C->beta, C->p, &ops);          // -z*tau*P (g2 += 1)
    Pt nS1 = tauP;                                        // +tau*P   (g1 -= 1)
    Pt nS2 = ec_neg(S2, C->p, &ops);                      // +z*tau*P (g2 -= 1)
    Pt S_m1_p1 = ec_add(nS1, S2, C->a, C->p, &ops);       // (-1, +1)
    Pt S_p1_m1 = ec_neg(S_m1_p1, C->p, &ops);             // (+1, -1)

    // 6 spiral side directions in (g1, g2) and their corresponding EC delta points
    int d_g1[6] = {-1, -1,  0,  1,  1,  0};
    int d_g2[6] = { 1,  0, -1, -1,  0,  1};
    Pt d_pt[6]  = {S_m1_p1, nS1, nS2, S_p1_m1, S1, S2};

    uint64_t z_pows[6];
    z_pows[0] = 1;
    for (int e = 1; e < 6; e++) z_pows[e] = mulmod(z_pows[e - 1], zeta_r, C->r);

    for (int j = 0; j < M; j++) {
        Pt R = Qs[j];
        int64_t g1 = 0, g2 = 0;
        int found = 0;

        // Check (0, 0)
        {
            uint64_t k = key_k6(R, C->beta, C->p, &ops);
            HSlot *s = htab_get(&tab, k);
            if (s) {
                if (R.inf) { ns_out[j] = 0; found = 1; }
                else {
                    Pt B = {s->px, s->py, 0};
                    for (int e = 0; e < 6; e++) {
                        if (B.x == R.x && B.y == R.y) {
                            ns_out[j] = mulmod(z_pows[e], s->val, C->r);
                            found = 1;
                            break;
                        }
                        B = apply_zeta(B, C->beta, C->p, &ops);
                    }
                }
            }
        }

        // Hexagonal spiral rings k = 1, 2, ...
        // At start of ring k, R is at (k-1, 0), step +S1 -> (k, 0), then walk 6 sides of length k!
        // Notice after walking all 6 sides of ring k, we end back at (k, 0) ready for ring k+1!
        for (int64_t ring = 1; !found && ring < 100000; ring++) {
            R = ec_add(R, S1, C->a, C->p, &ops);
            g1 += 1;
            for (int side = 0; side < 6 && !found; side++) {
                for (int64_t step = 0; step < ring && !found; step++) {
                    // Check current (g1, g2)
                    uint64_t k = key_k6(R, C->beta, C->p, &ops);
                    HSlot *s = htab_get(&tab, k);
                    if (s) {
                        if (R.inf) {
                            int64_t a1 = (g1 % (int64_t)C->r + (int64_t)C->r) % (int64_t)C->r;
                            int64_t a2 = (g2 % (int64_t)C->r + (int64_t)C->r) % (int64_t)C->r;
                            ns_out[j] = (mulmod((uint64_t)a1, tau_r, C->r) + mulmod((uint64_t)a2, z_tau_r, C->r)) % C->r;
                            found = 1;
                            break;
                        } else {
                            Pt B = {s->px, s->py, 0};
                            for (int e = 0; e < 6; e++) {
                                if (B.x == R.x && B.y == R.y) {
                                    int64_t a1 = (g1 % (int64_t)C->r + (int64_t)C->r) % (int64_t)C->r;
                                    int64_t a2 = (g2 % (int64_t)C->r + (int64_t)C->r) % (int64_t)C->r;
                                    uint64_t gpart = (mulmod((uint64_t)a1, tau_r, C->r) + mulmod((uint64_t)a2, z_tau_r, C->r)) % C->r;
                                    ns_out[j] = (gpart + mulmod(z_pows[e], s->val, C->r)) % C->r;
                                    found = 1;
                                    break;
                                }
                                B = apply_zeta(B, C->beta, C->p, &ops);
                            }
                            if (found) break;
                        }
                    }
                    // Advance along side (note: on last step of last side, we still advance to (ring, 0) to close the ring)
                    R = ec_add(R, d_pt[side], C->a, C->p, &ops);
                    g1 += d_g1[side];
                    g2 += d_g2[side];
                }
            }
        }
        assert(found);
        Pt chk = ec_mul(ns_out[j], C->P, C->a, C->p);
        assert(chk.inf == Qs[j].inf && (chk.inf || (chk.x == Qs[j].x && chk.y == Qs[j].y)));
    }
    htab_free(&tab);
    *ops_out = ops;
}

int main(int argc, char **argv) {
    const char *out_path = (argc > 1) ? argv[1] : "t1094_certs.json";
    Curve curves[6] = {
        {24, "gen", 8394613ULL,    1, 3, 8398193ULL,    {5, 1564277ULL, 0},    0, 0},
        {24, "j0",  8389651ULL,    0, 2, 8386129ULL,    {3, 6066123ULL, 0},    8061017ULL, 735958ULL},
        {28, "gen", 134223743ULL,  1, 1, 134218787ULL,  {1, 54639231ULL, 0},   0, 0},
        {28, "j0",  134218957ULL,  0, 2, 134241427ULL,  {1, 134058009ULL, 0},  2013075ULL, 8094750ULL},
        {32, "gen", 2147489651ULL, 5, 5, 2147476897ULL, {1, 1821272414ULL, 0}, 0, 0},
        {32, "j0",  2147484949ULL, 0, 2, 2147566093ULL, {1, 461743554ULL, 0},  80560790ULL, 1497407628ULL},
    };

    int N_INST = 50;
    int Ms[2] = {1, 4};

    FILE *fp = fopen(out_path, "w");
    assert(fp != NULL);
    fprintf(fp, "{\"seed\":202612171094,\"n_inst\":%d,\"curves\":[", N_INST);
    for (int ci = 0; ci < 6; ci++) {
        Curve *C = &curves[ci];
        fprintf(fp, "%s{\"bits\":%d,\"kind\":\"%s\",\"p\":%llu,\"a\":%llu,\"b\":%llu,\"r\":%llu,\"P\":[%llu,%llu],\"beta\":%llu,\"omega\":%llu}",
                ci ? "," : "", C->bits, C->kind,
                (unsigned long long)C->p, (unsigned long long)C->a, (unsigned long long)C->b,
                (unsigned long long)C->r, (unsigned long long)C->P.x, (unsigned long long)C->P.y,
                (unsigned long long)C->beta, (unsigned long long)C->omega);
    }
    fprintf(fp, "],\"cells\":[");

    int first_cell = 1;
    // For each bit size and M, generate N_INST shared target sets on GEN (run k=1 and k=2)
    // and N_INST shared target sets on J0 (run k=1 and k=6) -> 24 cells total!
    for (int b_idx = 0; b_idx < 3; b_idx++) {
        Curve *Cg = &curves[2 * b_idx];
        Curve *Cj = &curves[2 * b_idx + 1];
        for (int mi = 0; mi < 2; mi++) {
            int M = Ms[mi];
            // Generate N_INST secret tuples on GEN and J0
            uint64_t sec_g[60][4], sec_j[60][4];
            Pt Q_g[60][4], Q_j[60][4];
            for (int t = 0; t < N_INST; t++) {
                for (int j = 0; j < M; j++) {
                    sec_g[t][j] = 1 + (splitmix64() % (Cg->r - 1));
                    Q_g[t][j] = ec_mul(sec_g[t][j], Cg->P, Cg->a, Cg->p);
                    sec_j[t][j] = 1 + (splitmix64() % (Cj->r - 1));
                    Q_j[t][j] = ec_mul(sec_j[t][j], Cj->P, Cj->a, Cj->p);
                }
            }

            // 4 runs: (gen, k=1), (gen, k=2), (j0, k=1), (j0, k=6)
            const Curve *run_C[4] = {Cg, Cg, Cj, Cj};
            int run_k[4] = {1, 2, 1, 6};
            int run_is_j0[4] = {0, 0, 1, 1};
            for (int ri = 0; ri < 4; ri++) {
                const Curve *C = run_C[ri];
                int k = run_k[ri];
                double sum_g = 0, sum_t = 0;
                if (!first_cell) fprintf(fp, ",");
                first_cell = 0;
                uint64_t L_val = 0;
                fprintf(fp, "{\"bits\":%d,\"kind\":\"%s\",\"M\":%d,\"k\":%d,\"r\":%llu,\"inst\":[",
                        C->bits, C->kind, M, k, (unsigned long long)C->r);
                for (int t = 0; t < N_INST; t++) {
                    const Pt *Qs = run_is_j0[ri] ? Q_j[t] : Q_g[t];
                    const uint64_t *true_ns = run_is_j0[ri] ? sec_j[t] : sec_g[t];
                    uint64_t solved_ns[4];
                    Ops ops;
                    if (k == 1) solve_k1(C, M, Qs, solved_ns, &ops, &L_val);
                    else if (k == 2) solve_k2(C, M, Qs, solved_ns, &ops, &L_val);
                    else solve_k6(C, M, Qs, solved_ns, &ops, &L_val);
                    for (int j = 0; j < M; j++) assert(solved_ns[j] == true_ns[j]);
                    uint64_t gops = ops.adds + ops.dbls;
                    uint64_t tops = gops + ops.auts;
                    sum_g += (double)gops / sqrt((double)M * (double)C->r);
                    sum_t += (double)tops / sqrt((double)M * (double)C->r);
                    // Compact instance record: [adds, dbls, auts, [n_0,...], [[Qx0,Qy0],...]]
                    fprintf(fp, "%s[%llu,%llu,%llu,[", t ? "," : "",
                            (unsigned long long)ops.adds, (unsigned long long)ops.dbls, (unsigned long long)ops.auts);
                    for (int j = 0; j < M; j++) fprintf(fp, "%s%llu", j ? "," : "", (unsigned long long)solved_ns[j]);
                    fprintf(fp, "],[");
                    for (int j = 0; j < M; j++) fprintf(fp, "%s[%llu,%llu]", j ? "," : "", (unsigned long long)Qs[j].x, (unsigned long long)Qs[j].y);
                    fprintf(fp, "]]");
                }
                fprintf(fp, "],\"L\":%llu}", (unsigned long long)L_val);
                printf("bits=%2d kind=%-3s M=%d k=%d (L=%6llu): mean group_ops/sqrt(Mr)=%.4f, total_ops/sqrt(Mr)=%.4f\n",
                       C->bits, C->kind, M, k, (unsigned long long)L_val, sum_g / N_INST, sum_t / N_INST);
                fflush(stdout);
            }
        }
    }
    fprintf(fp, "]}\n");
    fclose(fp);
    return 0;
}
