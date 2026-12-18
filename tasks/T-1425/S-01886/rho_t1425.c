/* T-1425 (R36.2): hash-derived jump functions in negation-quotient DP rho.
   Curves p = 2^k - c (fast fold reduction), a=1, prime order r.
   64 lockstep trails, Montgomery batch inversion, DP density 1/256
   (splitmix64(x^const) low byte zero, same for all variants),
   trail cap 40*256 steps. Variants: 0 = x mod s,
   1 = SHA256(canonical x as 8-byte BE) low bits, 2 = per-instance
   seeded splitmix64 partition. s in {16,64,256}, 100 solves/cell. */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

typedef uint64_t u64;
typedef __int128 i128;
typedef unsigned __int128 u128;

static u64 P_, C_; static int K_;
static u64 MASK_;

static inline u64 mulmod(u64 a, u64 b) {
    u128 prod = (u128)a * b;
    u64 hi = (u64)(prod >> K_);
    u64 lo = (u64)prod & MASK_;
    u128 res = (u128)lo + (u128)hi * C_;      /* < 2^k + 2^k*c */
    hi = (u64)(res >> K_);
    lo = (u64)res & MASK_;
    res = (u128)lo + (u128)hi * C_;           /* hi < c+1 */
    u64 r = (u64)res;
    while (r >= P_) r -= P_;
    return r;
}
static inline u64 addmod(u64 a, u64 b) { u64 r = a + b; if (r >= P_) r -= P_; return r; }
static inline u64 submod(u64 a, u64 b) { return a >= b ? a - b : a + P_ - b; }

static u64 invmod(u64 a, u64 mod) { /* extended gcd, a != 0 */
    i128 t = 0, nt = 1; u64 r = mod, nr = a % mod;
    while (nr) {
        u64 q = r / nr;
        i128 tmp = t - (i128)q * nt; t = nt; nt = tmp;
        u64 tr = r - q * nr; r = nr; nr = tr;
    }
    if (t < 0) t += mod;
    return (u64)t;
}

static u64 rng_state;
static inline u64 rng_next(void) { /* splitmix64 */
    u64 z = (rng_state += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}
static inline u64 splitmix64(u64 x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

/* SHA-256 single block, 8-byte message (big-endian x), return first word */
static const uint32_t SHAK[64] = {
 0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,
 0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,
 0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,
 0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,
 0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,
 0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,
 0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,
 0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2};
#define ROR(x,n) (((x)>>(n))|((x)<<(32-(n))))
static uint32_t sha256_first_word(u64 x) {
    uint32_t w[64];
    w[0] = (uint32_t)(x >> 32); w[1] = (uint32_t)x;
    w[2] = 0x80000000u;
    for (int i = 3; i < 15; i++) w[i] = 0;
    w[15] = 64;
    for (int i = 16; i < 64; i++) {
        uint32_t s0 = ROR(w[i-15],7) ^ ROR(w[i-15],18) ^ (w[i-15] >> 3);
        uint32_t s1 = ROR(w[i-2],17) ^ ROR(w[i-2],19) ^ (w[i-2] >> 10);
        w[i] = w[i-16] + s0 + w[i-7] + s1;
    }
    uint32_t h[8] = {0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,
                     0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19};
    uint32_t a=h[0],b=h[1],c=h[2],d=h[3],e=h[4],f=h[5],g=h[6],hh=h[7];
    for (int i = 0; i < 64; i++) {
        uint32_t S1 = ROR(e,6) ^ ROR(e,11) ^ ROR(e,25);
        uint32_t ch = (e & f) ^ (~e & g);
        uint32_t t1 = hh + S1 + ch + SHAK[i] + w[i];
        uint32_t S0 = ROR(a,2) ^ ROR(a,13) ^ ROR(a,22);
        uint32_t mj = (a & b) ^ (a & c) ^ (b & c);
        uint32_t t2 = S0 + mj;
        hh=g; g=f; f=e; e=d+t1; d=c; c=b; b=a; a=t1+t2;
    }
    return h[0] + a;
}

/* Jacobian point, a=1 */
typedef struct { u64 X, Y, Z; } Jac;
static Jac jac_double(Jac p) {
    if (p.Z == 0 || p.Y == 0) { Jac o = {0,1,0}; return o; }
    u64 XX = mulmod(p.X, p.X), YY = mulmod(p.Y, p.Y);
    u64 YYYY = mulmod(YY, YY), ZZ = mulmod(p.Z, p.Z);
    u64 S = mulmod(4, mulmod(p.X, YY));
    u64 M = addmod(mulmod(3, XX), mulmod(ZZ, ZZ)); /* 3X^2 + a Z^4, a=1 */
    u64 T = submod(submod(mulmod(M, M), S), S);
    Jac r;
    r.X = T;
    r.Y = submod(mulmod(M, submod(S, T)), mulmod(8, YYYY));
    r.Z = mulmod(submod(submod(mulmod(addmod(p.Y, p.Z), addmod(p.Y, p.Z)), YY), ZZ), 1);
    return r;
}
static Jac jac_add_affine(Jac p, u64 qx, u64 qy) {
    if (p.Z == 0) { Jac r = {qx, qy, 1}; return r; }
    u64 Z1Z1 = mulmod(p.Z, p.Z);
    u64 U2 = mulmod(qx, Z1Z1);
    u64 S2 = mulmod(qy, mulmod(p.Z, Z1Z1));
    u64 H = submod(U2, p.X);
    u64 HH = mulmod(H, H);
    u64 I = mulmod(4, HH);
    u64 J = mulmod(H, I);
    u64 rr = mulmod(2, submod(S2, p.Y));
    u64 V = mulmod(p.X, I);
    Jac r;
    r.X = submod(submod(mulmod(rr, rr), J), mulmod(2, V));
    r.Y = submod(mulmod(rr, submod(V, r.X)), mulmod(2, mulmod(p.Y, J)));
    r.Z = mulmod(mulmod(2, p.Z), H);
    return r;
}
static void jac_to_affine(Jac p, u64 *x, u64 *y) {
    u64 zi = invmod(p.Z, P_);
    u64 zi2 = mulmod(zi, zi);
    *x = mulmod(p.X, zi2);
    *y = mulmod(p.Y, mulmod(zi2, zi));
}
/* scalar mul of affine point, result affine; n>0 */
static void scalar_mul(u64 n, u64 px, u64 py, u64 *ox, u64 *oy) {
    Jac r = {0, 1, 0};
    int bits = 64 - __builtin_clzll(n);
    for (int i = bits - 1; i >= 0; i--) {
        r = jac_double(r);
        if ((n >> i) & 1) r = jac_add_affine(r, px, py);
    }
    jac_to_affine(r, ox, oy);
}

typedef struct { int k; u64 c, p, b, r, px, py; } Curve;
static Curve CURVES[3] = {
    {28, 57, 268435399ULL, 13, 268427431ULL, 122397248ULL, 267407367ULL},
    {32, 5, 4294967291ULL, 13, 4295040499ULL, 112943346ULL, 3604027830ULL},
    {36, 5, 68719476731ULL, 96, 68719498537ULL, 10827739585ULL, 5697153666ULL},
};

#define NWALK 64
#define DP_MASK 255ULL
#define TRAIL_CAP 10240
#define TSIZE 16384

typedef struct { u64 x, y, u, v, prev_x; int steps; int trail_id; } Walk;
typedef struct { u64 key, u, v; int trail_id; } DPEntry;

int main(void) {
    printf("{\"cells\":[");
    int first_cell = 1;
    for (int ci = 0; ci < 3; ci++) {
        Curve cv = CURVES[ci];
        K_ = cv.k; C_ = cv.c; P_ = cv.p; MASK_ = (K_ == 64) ? ~0ULL : ((1ULL << K_) - 1);
        for (int si = 0; si < 3; si++) {
            int s = 16 << (2 * si); /* 16,64,256 */
            /* jump coefficients, same across variants */
            rng_state = 0xC0FFEEULL + ci * 1000003ULL + s * 9176ULL;
            u64 *ja = malloc(s * sizeof(u64)), *jb = malloc(s * sizeof(u64));
            u64 *jpx = malloc(s * sizeof(u64)), *jpy = malloc(s * sizeof(u64));
            for (int i = 0; i < s; i++) {
                ja[i] = rng_next() % cv.r;
                jb[i] = rng_next() % cv.r;
                scalar_mul(ja[i] ? ja[i] : 1, cv.px, cv.py, &jpx[i], &jpy[i]);
                if (!ja[i]) { /* [0]P = O; mark via jpy=0 handled below by adding Q part only */ }
            }
            for (int variant = 0; variant < 3; variant++) {
                rng_state = 0xBADC0DEULL + ci * 10000019ULL + s * 131ULL + variant * 7919ULL;
                u64 *jump_counts = calloc(s, sizeof(u64));
                if (!first_cell) printf(",");
                first_cell = 0;
                printf("{\"bits\":%d,\"s\":%d,\"variant\":%d,\"solves\":[", cv.k, s, variant);
                for (int solve = 0; solve < 100; solve++) {
                    u64 secret = 1 + rng_next() % (cv.r - 1);
                    u64 qx, qy;
                    scalar_mul(secret, cv.px, cv.py, &qx, &qy);
                    u64 part_seed = rng_next();
                    /* jump points J_i = [ja]P + [jb]Q */
                    u64 *jx = malloc(s * sizeof(u64)), *jy = malloc(s * sizeof(u64));
                    for (int i = 0; i < s; i++) {
                        u64 tx, ty;
                        scalar_mul(jb[i] ? jb[i] : 1, qx, qy, &tx, &ty);
                        Jac acc = {0, 1, 0};
                        if (ja[i]) acc = jac_add_affine(acc, jpx[i], jpy[i]);
                        if (jb[i]) acc = jac_add_affine(acc, tx, ty);
                        if (acc.Z == 0) { /* degenerate jump; replace with P, coeff (1,0) */
                            jx[i] = cv.px; jy[i] = cv.py; ja[i] = 1; jb[i] = 0;
                        } else jac_to_affine(acc, &jx[i], &jy[i]);
                    }
                    DPEntry *table = calloc(TSIZE, sizeof(DPEntry));
                    Walk walks[NWALK];
                    int next_trail = 0;
                    long trails = 0, aborted = 0, escapes = 0;
                    u64 additions = 0;
                    u64 found_n = 0; int solved = 0;
                    for (int w = 0; w < NWALK; w++) {
                        walks[w].trail_id = next_trail++;
                        trails++;
                        u64 u0 = rng_next() % cv.r, v0 = rng_next() % cv.r;
                        u64 ax, ay, bx, by;
                        scalar_mul(u0 ? u0 : 1, cv.px, cv.py, &ax, &ay);
                        scalar_mul(v0 ? v0 : 1, qx, qy, &bx, &by);
                        Jac acc = {0, 1, 0};
                        if (u0) acc = jac_add_affine(acc, ax, ay);
                        if (v0) acc = jac_add_affine(acc, bx, by);
                        if (acc.Z == 0) { acc.X = cv.px; acc.Y = cv.py; acc.Z = 1; u0 = 1; v0 = 0; }
                        jac_to_affine(acc, &walks[w].x, &walks[w].y);
                        walks[w].u = u0; walks[w].v = v0; walks[w].steps = 0; walks[w].prev_x = ~0ULL;
                        if (walks[w].y > P_ / 2) {
                            walks[w].y = P_ - walks[w].y;
                            walks[w].u = (cv.r - walks[w].u) % cv.r;
                            walks[w].v = (cv.r - walks[w].v) % cv.r;
                        }
                    }
                    u64 dxs[NWALK], prefix[NWALK];
                    int idxs[NWALK], flags[NWALK];
                    while (!solved) {
                        for (int w = 0; w < NWALK; w++) {
                            u64 x = walks[w].x;
                            int idx;
                            if (variant == 0) idx = (int)(x & (u64)(s - 1));
                            else if (variant == 1) idx = (int)(sha256_first_word(x) & (uint32_t)(s - 1));
                            else idx = (int)(splitmix64(x ^ part_seed) & (u64)(s - 1));
                            idxs[w] = idx;
                            jump_counts[idx]++;
                            u64 dx = submod(jx[idx], x);
                            flags[w] = (dx == 0);
                            dxs[w] = dx ? dx : 1;
                        }
                        /* batch inversion */
                        prefix[0] = dxs[0];
                        for (int w = 1; w < NWALK; w++) prefix[w] = mulmod(prefix[w-1], dxs[w]);
                        u64 inv = invmod(prefix[NWALK-1], P_);
                        u64 invs[NWALK];
                        for (int w = NWALK - 1; w > 0; w--) {
                            invs[w] = mulmod(inv, prefix[w-1]);
                            inv = mulmod(inv, dxs[w]);
                        }
                        invs[0] = inv;
                        additions += NWALK;
                        for (int w = 0; w < NWALK && !solved; w++) {
                            Walk *wk = &walks[w];
                            u64 cur_x = wk->x;
                            int idx = idxs[w];
                            int restart = 0;
                            if (flags[w]) {
                                if (wk->y == jy[idx]) { /* doubling */
                                    u64 lam = mulmod(addmod(mulmod(3, mulmod(wk->x, wk->x)), 1),
                                                     invmod(mulmod(2, wk->y), P_));
                                    u64 x3 = submod(submod(mulmod(lam, lam), wk->x), wk->x);
                                    wk->y = submod(mulmod(lam, submod(wk->x, x3)), wk->y);
                                    wk->x = x3;
                                    wk->u = (wk->u + ja[idx]) % cv.r;
                                    wk->v = (wk->v + jb[idx]) % cv.r;
                                } else restart = 1; /* R = -J, sum is O */
                            } else {
                                u64 lam = mulmod(submod(jy[idx], wk->y), invs[w]);
                                u64 x3 = submod(submod(mulmod(lam, lam), wk->x), jx[idx]);
                                wk->y = submod(mulmod(lam, submod(wk->x, x3)), wk->y);
                                wk->x = x3;
                                wk->u = (wk->u + ja[idx]) % cv.r;
                                wk->v = (wk->v + jb[idx]) % cv.r;
                            }
                            wk->steps++;
                            if (!restart && wk->y > P_ / 2) {
                                wk->y = P_ - wk->y;
                                wk->u = (cv.r - wk->u) % cv.r;
                                wk->v = (cv.r - wk->v) % cv.r;
                            }
                            if (!restart && wk->x == wk->prev_x) {
                                /* 2-cycle escape: add P once */
                                escapes++; additions++;
                                if (wk->x == cv.px && wk->y != cv.py) restart = 1;
                                else if (wk->x == cv.px && wk->y == cv.py) {
                                    u64 lam = mulmod(addmod(mulmod(3, mulmod(wk->x, wk->x)), 1),
                                                     invmod(mulmod(2, wk->y), P_));
                                    u64 x3 = submod(submod(mulmod(lam, lam), wk->x), wk->x);
                                    wk->y = submod(mulmod(lam, submod(wk->x, x3)), wk->y);
                                    wk->x = x3; wk->u = (wk->u + 1) % cv.r;
                                } else {
                                    u64 lam = mulmod(submod(cv.py, wk->y),
                                                     invmod(submod(cv.px, wk->x), P_));
                                    u64 x3 = submod(submod(mulmod(lam, lam), wk->x), cv.px);
                                    wk->y = submod(mulmod(lam, submod(wk->x, x3)), wk->y);
                                    wk->x = x3; wk->u = (wk->u + 1) % cv.r;
                                }
                                if (!restart && wk->y > P_ / 2) {
                                    wk->y = P_ - wk->y;
                                    wk->u = (cv.r - wk->u) % cv.r;
                                    wk->v = (cv.r - wk->v) % cv.r;
                                }
                                wk->prev_x = ~0ULL;
                            }
                            if (!restart) wk->prev_x = cur_x;
                            if (!restart && (splitmix64(wk->x ^ 0xD15EA5E5ULL) & DP_MASK) == 0) {
                                u64 h = splitmix64(wk->x) & (TSIZE - 1);
                                while (table[h].key && table[h].key != wk->x + 1) h = (h + 1) & (TSIZE - 1);
                                if (!table[h].key) {
                                    table[h].key = wk->x + 1;
                                    table[h].u = wk->u; table[h].v = wk->v;
                                    table[h].trail_id = wk->trail_id;
                                    restart = 1; /* trail ends at DP */
                                } else if (table[h].trail_id == wk->trail_id) {
                                    aborted++; restart = 1; /* cycle within trail */
                                } else {
                                    u64 u1 = table[h].u, v1 = table[h].v;
                                    u64 denom = (v1 + cv.r - wk->v) % cv.r;
                                    if (denom == 0) { aborted++; restart = 1; }
                                    else {
                                        u64 numer = (wk->u + cv.r - u1) % cv.r;
                                        found_n = (u64)((u128)numer * invmod(denom, cv.r) % cv.r);
                                        solved = 1;
                                    }
                                }
                            }
                            if (!solved && (restart || wk->steps >= TRAIL_CAP)) {
                                if (wk->steps >= TRAIL_CAP && !restart) aborted++;
                                wk->trail_id = next_trail++;
                                trails++;
                                u64 u0 = rng_next() % cv.r, v0 = rng_next() % cv.r;
                                u64 ax, ay, bx, by;
                                scalar_mul(u0 ? u0 : 1, cv.px, cv.py, &ax, &ay);
                                scalar_mul(v0 ? v0 : 1, qx, qy, &bx, &by);
                                Jac acc = {0, 1, 0};
                                if (u0) acc = jac_add_affine(acc, ax, ay);
                                if (v0) acc = jac_add_affine(acc, bx, by);
                                if (acc.Z == 0) { acc.X = cv.px; acc.Y = cv.py; acc.Z = 1; u0 = 1; v0 = 0; }
                                jac_to_affine(acc, &wk->x, &wk->y);
                                wk->u = u0; wk->v = v0; wk->steps = 0; wk->prev_x = ~0ULL;
                                if (wk->y > P_ / 2) {
                                    wk->y = P_ - wk->y;
                                    wk->u = (cv.r - wk->u) % cv.r;
                                    wk->v = (cv.r - wk->v) % cv.r;
                                }
                            }
                        }
                    }
                    if (solve) printf(",");
                    printf("[%llu,%llu,%ld,%ld,%llu,%llu,%ld]", (unsigned long long)found_n,
                           (unsigned long long)additions, trails, aborted,
                           (unsigned long long)qx, (unsigned long long)qy, escapes);
                    fflush(stdout);
                    free(table); free(jx); free(jy);
                    (void)secret;
                }
                printf("],\"jump_counts\":[");
                for (int i = 0; i < s; i++) printf("%s%llu", i ? "," : "", (unsigned long long)jump_counts[i]);
                printf("]}");
                fflush(stdout);
                free(jump_counts);
            }
            free(ja); free(jb); free(jpx); free(jpy);
        }
    }
    printf("]}\n");
    return 0;
}
