/* Fast local data-generation helper for T-1002:
 * Mode 1: "hk <DMAX> <primes_file> <out_json>"
 *   Computes exact 6*H(Delta) for all Delta <= DMAX and exact Hurwitz-Kronecker
 *   weighted smoothness probabilities p_B^{HK}(r) for every prime r in primes_file,
 *   asserting Kronecker's exact identity sum_{|t|<2sqrt(r)} 6*H(4r - t^2) == 12*r.
 * Mode 2: "curves <census_json> <out_json>"
 *   Samples 2000 uniform random elliptic curves E_{A,B}/F_r per bin (16,000 total)
 *   using deterministic SplitMix64 RNG, computes exact #E(F_r) via Legendre sum (r<=100000)
 *   or Mestre/BSGS (r>100000), cross-checking Mestre/BSGS against Legendre on bin 16-19,
 *   and outputs per-prime smoothness counts + 160 explicit (r,A,B,N,Px,Py) witnesses.
 * Mode 3: "hcls <DMAX> <out_txt>"
 *   Computes exact primitive reduced-form class numbers h(D) for all D <= DMAX.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <assert.h>

typedef __uint128_t u128;

static uint64_t rng_state = 0x202612171002ULL;
static inline uint64_t rng_next(void) {
    uint64_t z = (rng_state += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}
static inline uint64_t rng_mod(uint64_t m) {
    return rng_next() % m;
}

static inline uint64_t mulmod(uint64_t a, uint64_t b, uint64_t m) {
    return (uint64_t)(((u128)a * (u128)b) % m);
}
static uint64_t powmod(uint64_t a, uint64_t e, uint64_t m) {
    uint64_t r = 1 % m;
    a %= m;
    while (e) {
        if (e & 1) r = mulmod(r, a, m);
        a = mulmod(a, a, m);
        e >>= 1;
    }
    return r;
}
static uint64_t invmod(uint64_t a, uint64_t p) {
    return powmod(a % p, p - 2, p);
}
static int legendre(uint64_t a, uint64_t p) {
    a %= p;
    if (a == 0) return 0;
    uint64_t v = powmod(a, (p - 1) >> 1, p);
    return (v == 1) ? 1 : -1;
}
static uint64_t sqrtmod(uint64_t a, uint64_t p) {
    a %= p;
    if (a == 0) return 0;
    if ((p & 3) == 3) return powmod(a, (p + 1) >> 2, p);
    uint64_t q = p - 1;
    int s = 0;
    while ((q & 1) == 0) { q >>= 1; s++; }
    uint64_t z = 2;
    while (legendre(z, p) != -1) z++;
    int m = s;
    uint64_t c = powmod(z, q, p);
    uint64_t t = powmod(a, q, p);
    uint64_t R = powmod(a, (q + 1) >> 1, p);
    while (t != 1) {
        int i = 0;
        uint64_t tt = t;
        while (tt != 1) { tt = mulmod(tt, tt, p); i++; }
        uint64_t b = powmod(c, 1ULL << (m - i - 1), p);
        m = i;
        c = mulmod(b, b, p);
        t = mulmod(t, c, p);
        R = mulmod(R, b, p);
    }
    return R;
}

static uint64_t isqrt64(uint64_t n) {
    uint64_t x = (uint64_t)sqrt((double)n);
    while ((x + 1) <= (n / (x + 1))) x++;
    while (x > 0 && x > n / x) x--;
    return x;
}

static int64_t gcd64(int64_t a, int64_t b) {
    if (a < 0) a = -a;
    if (b < 0) b = -b;
    while (b) { int64_t t = a % b; a = b; b = t; }
    return a;
}

/* Affine elliptic curve arithmetic over F_p: y^2 = x^3 + A*x + B */
typedef struct {
    uint64_t x, y;
    int inf;
} Pt;

static inline Pt pt_inf(void) { Pt P = {0, 0, 1}; return P; }

static Pt ec_add(Pt P, Pt Q, uint64_t A, uint64_t p) {
    if (P.inf) return Q;
    if (Q.inf) return P;
    uint64_t lam;
    if (P.x == Q.x) {
        if ((P.y + Q.y) % p == 0) return pt_inf();
        uint64_t num = (3 * mulmod(P.x, P.x, p) + A) % p;
        uint64_t den = (2 * P.y) % p;
        lam = mulmod(num, invmod(den, p), p);
    } else {
        uint64_t num = (Q.y >= P.y) ? (Q.y - P.y) : (p - (P.y - Q.y));
        uint64_t den = (Q.x >= P.x) ? (Q.x - P.x) : (p - (P.x - Q.x));
        lam = mulmod(num, invmod(den, p), p);
    }
    uint64_t x3 = (mulmod(lam, lam, p) + p - P.x) % p;
    x3 = (x3 + p - Q.x) % p;
    uint64_t dx = (P.x >= x3) ? (P.x - x3) : (p - (x3 - P.x));
    uint64_t y3 = (mulmod(lam, dx, p) + p - P.y) % p;
    Pt R = {x3, y3, 0};
    return R;
}

static Pt ec_neg(Pt P, uint64_t p) {
    if (P.inf) return P;
    Pt R = {P.x, (P.y == 0) ? 0 : (p - P.y), 0};
    return R;
}

static Pt ec_mul(uint64_t k, Pt P, uint64_t A, uint64_t p) {
    Pt R = pt_inf();
    Pt Q = P;
    while (k) {
        if (k & 1) R = ec_add(R, Q, A, p);
        Q = ec_add(Q, Q, A, p);
        k >>= 1;
    }
    return R;
}

/* Hash table for BSGS baby steps */
typedef struct {
    uint64_t x;
    uint32_t j;
    uint8_t used;
} HTEntry;

static uint64_t ht_mask;
static HTEntry *ht_tab = NULL;

static void ht_init(uint32_t cap_min) {
    uint32_t cap = 16;
    while (cap < cap_min * 3) cap <<= 1;
    if (ht_tab) free(ht_tab);
    ht_tab = (HTEntry *)calloc(cap, sizeof(HTEntry));
    ht_mask = cap - 1;
}
static inline uint64_t hash64(uint64_t x) {
    x ^= x >> 33; x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL;
    return x ^ (x >> 33);
}
static void ht_insert(uint64_t x, uint32_t j) {
    uint64_t idx = hash64(x) & ht_mask;
    while (ht_tab[idx].used) {
        if (ht_tab[idx].x == x) return; /* keep smallest j */
        idx = (idx + 1) & ht_mask;
    }
    ht_tab[idx].x = x;
    ht_tab[idx].j = j;
    ht_tab[idx].used = 1;
}
static int ht_find(uint64_t x, uint32_t *out_j) {
    uint64_t idx = hash64(x) & ht_mask;
    while (ht_tab[idx].used) {
        if (ht_tab[idx].x == x) { *out_j = ht_tab[idx].j; return 1; }
        idx = (idx + 1) & ht_mask;
    }
    return 0;
}

/* Exact order of P given a multiple M > 0 with [M]P == O */
static uint64_t exact_order(Pt P, uint64_t M, uint64_t A, uint64_t p) {
    uint64_t ord = M;
    uint64_t rem = M;
    /* Factor rem (at most 45 bits, so trial division up to sqrt(rem) <= 6e6 is fast?
     * Even better: trial div to 65536 + Pollard rho!) */
    uint64_t primes[64];
    int np = 0;
    for (uint64_t q = 2; q * q <= rem && q <= 100000; q += (q == 2 ? 1 : 2)) {
        if (rem % q == 0) {
            primes[np++] = q;
            while (rem % q == 0) rem /= q;
        }
    }
    /* Factor remaining rem (at most 45 bits, at most 2 prime factors > 100000) */
    if (rem > 1) {
        /* Deterministic MR */
        uint64_t stack[16]; int sp = 0;
        stack[sp++] = rem;
        while (sp > 0) {
            uint64_t n = stack[--sp];
            if (n == 1) continue;
            /* quick MR */
            uint64_t d = n - 1; int s = 0;
            while ((d & 1) == 0) { d >>= 1; s++; }
            const uint64_t bases[7] = {2, 325, 9375, 28178, 450775, 9780504, 1795265022ULL};
            int is_p = 1;
            for (int bi = 0; bi < 7; bi++) {
                uint64_t a = bases[bi] % n;
                if (!a) continue;
                uint64_t x = powmod(a, d, n);
                if (x == 1 || x == n - 1) continue;
                int ok = 0;
                for (int r = 1; r < s; r++) {
                    x = mulmod(x, x, n);
                    if (x == n - 1) { ok = 1; break; }
                }
                if (!ok) { is_p = 0; break; }
            }
            if (is_p) {
                primes[np++] = n;
            } else {
                uint64_t factor = 1;
                for (uint64_t c = 1; factor == 1 || factor == n; c++) {
                    uint64_t x = 2, y = 2; factor = 1;
                    while (factor == 1) {
                        x = (mulmod(x, x, n) + c) % n;
                        y = (mulmod(y, y, n) + c) % n;
                        y = (mulmod(y, y, n) + c) % n;
                        uint64_t diff = (x > y) ? (x - y) : (y - x);
                        factor = (uint64_t)gcd64((int64_t)diff, (int64_t)n);
                    }
                }
                stack[sp++] = factor;
                stack[sp++] = n / factor;
            }
        }
    }
    for (int i = 0; i < np; i++) {
        uint64_t q = primes[i];
        while (ord % q == 0) {
            if (ec_mul(ord / q, P, A, p).inf) ord /= q;
            else break;
        }
    }
    return ord;
}

/* Find a multiple M in [p+1-T, p+1+T] of ord(P) via BSGS */
static uint64_t bsgs_multiple(Pt P, uint64_t A, uint64_t p, uint64_t T) {
    uint64_t span = 2 * T + 1;
    uint32_t m = (uint32_t)isqrt64(span) + 2;
    ht_init(m);
    Pt cur = pt_inf();
    for (uint32_t j = 0; j < m; j++) {
        if (!cur.inf) ht_insert(cur.x, j);
        cur = ec_add(cur, P, A, p);
    }
    /* Note: baby step table stores x-coords for j=0..m-1 of [j]P.
     * Start at Q = [p + 1 - T]P, step by [m]P!
     * Wait: check j=0 (inf) separately at each giant step. */
    uint64_t lo = p + 1 - T;
    Pt step = cur; /* [m]P */
    Pt G = ec_mul(lo, P, A, p);
    for (uint32_t i = 0; i <= m + 1; i++) {
        uint64_t base = lo + (uint64_t)i * m;
        if (G.inf) {
            if (base >= lo && base <= p + 1 + T) return base;
        } else {
            uint32_t j;
            if (ht_find(G.x, &j)) {
                /* Either G == [j]P (so [base - j]P == O) or G == [-j]P (so [base + j]P == O) */
                if (base >= j && base - j >= lo && base - j <= p + 1 + T) {
                    if (ec_mul(base - j, P, A, p).inf) return base - j;
                }
                if (base + j >= lo && base + j <= p + 1 + T) {
                    if (ec_mul(base + j, P, A, p).inf) return base + j;
                }
            }
        }
        G = ec_add(G, step, A, p);
    }
    return 0; /* should never happen */
}

/* Exact Legendre sum point count for small primes */
static uint64_t count_legendre(uint64_t p, uint64_t A, uint64_t B) {
    int64_t s = 0;
    for (uint64_t x = 0; x < p; x++) {
        uint64_t x2 = (x * x) % p;
        uint64_t rhs = (x2 * x + A * x + B) % p;
        s += legendre(rhs, p);
    }
    return (uint64_t)((int64_t)p + 1 + s);
}

/* Exact Mestre/BSGS point count for any prime p >= 5; also returns a non-identity point P on E */
static uint64_t count_mestre(uint64_t p, uint64_t A, uint64_t B, Pt *out_P) {
    uint64_t T = isqrt64(4 * p);
    /* Find quadratic non-residue d */
    uint64_t d = 2;
    while (legendre(d, p) != -1) d++;
    uint64_t d2 = mulmod(d, d, p), d3 = mulmod(d2, d, p);
    uint64_t At = mulmod(A, d2, p), Bt = mulmod(B, d3, p);

    /* Maintain candidates via CRT-like step or simply (mod, rem) for E (t = p+1 mod m_E) and E_t (-t = p+1 mod m_Et) */
    uint64_t mod_E = 1, mod_Et = 1;
    int got_P = 0;
    int64_t unique_t = 0;
    for (int iter = 0; iter < 60; iter++) {
        uint64_t x = rng_mod(p);
        uint64_t rhs = (mulmod(mulmod(x, x, p), x, p) + mulmod(A, x, p) + B) % p;
        int leg = legendre(rhs, p);
        if (leg == 0) {
            /* 2-torsion point on both E and E_t */
            Pt P = {x, 0, 0};
            if (!got_P) { *out_P = P; got_P = 1; }
            if (mod_E % 2) mod_E *= 2;
            if (mod_Et % 2) mod_Et *= 2;
        } else if (leg == 1) {
            uint64_t y = sqrtmod(rhs, p);
            Pt P = {x, y, 0};
            if (!got_P) { *out_P = P; got_P = 1; }
            uint64_t M = bsgs_multiple(P, A, p, T);
            assert(M > 0);
            uint64_t ord = exact_order(P, M, A, p);
            uint64_t g = (uint64_t)gcd64((int64_t)mod_E, (int64_t)ord);
            mod_E = (mod_E / g) * ord;
        } else {
            uint64_t xt = mulmod(x, d, p);
            uint64_t rhst = mulmod(rhs, d3, p);
            uint64_t yt = sqrtmod(rhst, p);
            Pt Pt_pt = {xt, yt, 0};
            uint64_t M = bsgs_multiple(Pt_pt, At, p, T);
            assert(M > 0);
            uint64_t ord = exact_order(Pt_pt, M, At, p);
            uint64_t g = (uint64_t)gcd64((int64_t)mod_Et, (int64_t)ord);
            mod_Et = (mod_Et / g) * ord;
        }

        /* Check if a unique t in [-T, T] satisfies (p+1-t)%mod_E==0 and (p+1+t)%mod_Et==0 */
        /* Wait: we only need to check once max(mod_E, mod_Et) >= T/4 or every step when large */
        uint64_t bigm = (mod_E >= mod_Et) ? mod_E : mod_Et;
        if (bigm > 0 && (2 * T + 1) / bigm <= 20) {
            int cnt = 0;
            if (mod_E >= mod_Et) {
                /* N = p + 1 - t is a multiple of mod_E in [p+1-T, p+1+T] */
                uint64_t lo = p + 1 - T, hi = p + 1 + T;
                uint64_t first = ((lo + mod_E - 1) / mod_E) * mod_E;
                for (uint64_t N = first; N <= hi; N += mod_E) {
                    int64_t t = (int64_t)(p + 1) - (int64_t)N;
                    uint64_t Nt = (uint64_t)((int64_t)(p + 1) + t);
                    if (Nt % mod_Et == 0) {
                        cnt++;
                        unique_t = t;
                    }
                }
            } else {
                uint64_t lo = p + 1 - T, hi = p + 1 + T;
                uint64_t first = ((lo + mod_Et - 1) / mod_Et) * mod_Et;
                for (uint64_t Nt = first; Nt <= hi; Nt += mod_Et) {
                    int64_t t = (int64_t)Nt - (int64_t)(p + 1);
                    uint64_t N = (uint64_t)((int64_t)(p + 1) - t);
                    if (N % mod_E == 0) {
                        cnt++;
                        unique_t = t;
                    }
                }
            }
            if (cnt == 1 && got_P) {
                return (uint64_t)((int64_t)(p + 1) - unique_t);
            }
            assert(cnt >= 1);
        }
    }
    /* Fallback: should never reach here for p > 229 */
    fprintf(stderr, "Mestre failed to converge for p=%llu A=%llu B=%llu\n",
            (unsigned long long)p, (unsigned long long)A, (unsigned long long)B);
    exit(2);
}

/* Compute exact P+(n) for smoothness binning */
static int small_p[2500];
static int n_small_p = 0;
static void init_small_p(void) {
    static uint8_t s[20001];
    memset(s, 1, sizeof(s));
    s[0] = s[1] = 0;
    for (int i = 2; i * i <= 20000; i++)
        if (s[i]) for (int j = i * i; j <= 20000; j += i) s[j] = 0;
    n_small_p = 0;
    for (int i = 2; i <= 20000; i++) if (s[i]) small_p[n_small_p++] = i;
}
static int is_smooth_upto(uint64_t n, int *out_lpf) {
    int best = 1;
    for (int i = 0; i < n_small_p; i++) {
        uint64_t p = (uint64_t)small_p[i];
        if (p * p > n) break;
        if (n % p == 0) {
            best = (int)p;
            while (n % p == 0) n /= p;
        }
    }
    if (n > 1) {
        if (n > 20000) { *out_lpf = 20001; return 0; }
        if ((int)n > best) best = (int)n;
    }
    *out_lpf = best;
    return 1;
}

static void mode_hcls(long NMAX, const char *out_path) {
    int *h = (int *)calloc((size_t)NMAX + 1, sizeof(int));
    for (long a = 1; 3 * a * a <= NMAX; a++) {
        for (long b = -a + 1; b <= a; b++) {
            for (long c = a; 4 * a * c - b * b <= NMAX; c++) {
                if (c == a && b < 0) continue;
                long n = 4 * a * c - b * b;
                if (n <= 0) continue;
                if (gcd64(gcd64(a, b), c) != 1) continue;
                h[n]++;
            }
        }
    }
    FILE *f = fopen(out_path, "w");
    for (long n = 3; n <= NMAX; n++) if (h[n]) fprintf(f, "%ld %d\n", n, h[n]);
    fclose(f);
    free(h);
}

static void mode_hk(long DMAX, const char *primes_path, const char *out_path) {
    init_small_p();
    int *h6 = (int *)calloc((size_t)DMAX + 1, sizeof(int));
    for (long a = 1; 3 * a * a <= DMAX; a++) {
        for (long b = -a + 1; b <= a; b++) {
            for (long c = a; 4 * a * c - b * b <= DMAX; c++) {
                if (c == a && b < 0) continue;
                long n = 4 * a * c - b * b;
                if (n <= 0) continue;
                /* Weight: 6*H(n). (a,a,a) -> +2, (a,0,a) -> +3, else +6 */
                if (a == c && b == a) h6[n] += 2;
                else if (a == c && b == 0) h6[n] += 3;
                else h6[n] += 6;
            }
        }
    }
    const int GRID[9] = {50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000};
    FILE *fp = fopen(primes_path, "r");
    FILE *fo = fopen(out_path, "w");
    fprintf(fo, "[\n");
    uint64_t r;
    int first = 1;
    while (fscanf(fp, "%llu", (unsigned long long *)&r) == 1) {
        assert((int64_t)(4 * r) <= DMAX);
        uint64_t T = isqrt64(4 * r);
        uint64_t tot6 = 0;
        uint64_t sm6[9] = {0};
        for (int64_t t = -(int64_t)T; t <= (int64_t)T; t++) {
            uint64_t delta = 4 * r - (uint64_t)(t * t);
            if (delta == 0) continue;
            uint64_t w = (uint64_t)h6[delta];
            tot6 += w;
            uint64_t N = (uint64_t)((int64_t)(r + 1) - t);
            int lp = 0;
            if (is_smooth_upto(N, &lp)) {
                for (int gi = 0; gi < 9; gi++) if (lp <= GRID[gi]) sm6[gi] += w;
            }
        }
        /* Exact Kronecker-Hurwitz-Deuring identity: sum_{|t|<2sqrt(r)} 6*H(4r - t^2) == 12*r */
        if (tot6 != 12 * r) {
            fprintf(stderr, "HK identity failed for r=%llu: got %llu expected %llu\n",
                    (unsigned long long)r, (unsigned long long)tot6, (unsigned long long)(12 * r));
            exit(3);
        }
        if (!first) fprintf(fo, ",\n");
        first = 0;
        fprintf(fo, "  {\"r\": %llu, \"hk_sum6\": %llu, \"hk_smooth6\": {",
                (unsigned long long)r, (unsigned long long)tot6);
        for (int gi = 0; gi < 9; gi++) {
            fprintf(fo, "%s\"%d\": %llu", gi ? ", " : "", GRID[gi], (unsigned long long)sm6[gi]);
        }
        fprintf(fo, "}}");
    }
    fprintf(fo, "\n]\n");
    fclose(fp);
    fclose(fo);
    free(h6);
}

static void mode_curves(const char *plan_path, const char *out_path) {
    init_small_p();
    const int GRID[9] = {50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000};
    FILE *fp = fopen(plan_path, "r");
    FILE *fo = fopen(out_path, "w");
    fprintf(fo, "{\n  \"per_prime\": [\n");
    uint64_t r;
    int n_curves, n_wit, check_leg;
    int first_p = 1;
    /* Store witnesses in memory to emit at end */
    typedef struct { uint64_t r, A, B, N, Px, Py; } Wit;
    Wit *wits = (Wit *)malloc(1000 * sizeof(Wit));
    int nw = 0;
    int leg_checked = 0;
    while (fscanf(fp, "%llu %d %d %d", (unsigned long long *)&r, &n_curves, &n_wit, &check_leg) == 4) {
        int sc[9] = {0};
        for (int ci = 0; ci < n_curves; ci++) {
            uint64_t A, B;
            while (1) {
                A = rng_mod(r);
                B = rng_mod(r);
                uint64_t a3 = mulmod(mulmod(A, A, r), A, r);
                uint64_t b2 = mulmod(B, B, r);
                uint64_t disc = (4 * a3 + 27 * b2) % r;
                if (disc != 0) break;
            }
            Pt P = pt_inf();
            uint64_t N = count_mestre(r, A, B, &P);
            if (check_leg) {
                uint64_t N_leg = count_legendre(r, A, B);
                assert(N == N_leg);
                leg_checked++;
            }
            assert(ec_mul(N, P, A, r).inf);
            int lp = 0;
            if (is_smooth_upto(N, &lp)) {
                for (int gi = 0; gi < 9; gi++) if (lp <= GRID[gi]) sc[gi]++;
            }
            if (ci < n_wit) {
                wits[nw].r = r; wits[nw].A = A; wits[nw].B = B;
                wits[nw].N = N; wits[nw].Px = P.x; wits[nw].Py = P.y;
                nw++;
            }
        }
        if (!first_p) fprintf(fo, ",\n");
        first_p = 0;
        fprintf(fo, "    {\"r\": %llu, \"n\": %d, \"rc\": {", (unsigned long long)r, n_curves);
        for (int gi = 0; gi < 9; gi++) {
            fprintf(fo, "%s\"%d\": %d", gi ? ", " : "", GRID[gi], sc[gi]);
        }
        fprintf(fo, "}}");
    }
    fprintf(fo, "\n  ],\n  \"legendre_crosschecked\": %d,\n  \"witnesses\": [\n", leg_checked);
    for (int i = 0; i < nw; i++) {
        fprintf(fo, "    [%llu, %llu, %llu, %llu, %llu, %llu]%s\n",
                (unsigned long long)wits[i].r, (unsigned long long)wits[i].A,
                (unsigned long long)wits[i].B, (unsigned long long)wits[i].N,
                (unsigned long long)wits[i].Px, (unsigned long long)wits[i].Py,
                (i + 1 < nw) ? "," : "");
    }
    fprintf(fo, "  ]\n}\n");
    fclose(fp);
    fclose(fo);
    free(wits);
}

int main(int argc, char **argv) {
    if (argc < 2) return 1;
    if (strcmp(argv[1], "hcls") == 0) {
        mode_hcls(atol(argv[2]), argv[3]);
    } else if (strcmp(argv[1], "hk") == 0) {
        mode_hk(atol(argv[2]), argv[3], argv[4]);
    } else if (strcmp(argv[1], "curves") == 0) {
        mode_curves(argv[2], argv[3]);
    } else {
        fprintf(stderr, "Unknown mode %s\n", argv[1]);
        return 1;
    }
    return 0;
}
