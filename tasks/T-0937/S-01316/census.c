// R11.1 census: random curves y^2=x^3+ax+b over F_p, 24..36 bits.
// Finds exact group order N via single-point BSGS in the Hasse interval (retry with a
// fresh point up to 8 times if the candidate set is not unique; skip the curve if it still
// fails -- this excludes points lying in a small subgroup, logged separately).
// Factors N by trial division (N < 2^36, trial division to 2^18 is fast and exact: the
// leftover after dividing out all factors <= sqrt(N) is itself prime or 1).
// Output: one line per curve "C bits p a b N qmax isprimeN Px Py", or "U bits" for an
// unresolved curve (skipped, not counted toward the target).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef unsigned long u64; typedef long i64; typedef unsigned __int128 u128;
static inline u64 mulm(u64 x, u64 y, u64 m) { return (u64)((u128)x * y % m); }
static u64 inv(u64 a, u64 m) { i64 t = 0, nt = 1, r = m, nr = a % m; while (nr) { i64 q = r / nr, tmp = t - q * nt; t = nt; nt = tmp; tmp = r - q * nr; r = nr; nr = tmp; } if (t < 0) t += m; return (u64)t; }
static int isprime_u(u64 n) {
  if (n < 2) return 0;
  for (u64 q = 2; q <= 37; q++) if (n % q == 0) return n == q;
  u64 d = n - 1; int s = 0; while (!(d & 1)) { d >>= 1; s++; }
  u64 as[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
  for (int i = 0; i < 12; i++) {
    u64 a = as[i]; if (a % n == 0) continue;
    u64 x = 1, b = a, e = d; while (e) { if (e & 1) x = mulm(x, b, n); b = mulm(b, b, n); e >>= 1; }
    if (x == 1 || x == n - 1) continue;
    int comp = 1; for (int r2 = 1; r2 < s; r2++) { x = mulm(x, x, n); if (x == n - 1) { comp = 0; break; } }
    if (comp) return 0;
  }
  return 1;
}
static u64 rnd64(u64 *s) { u64 x = *s; x ^= x << 13; x ^= x >> 7; x ^= x << 17; *s = x; return x * 0x2545F4914F6CDD1DULL; }
static u64 sqrt_mod(u64 a, u64 p) {
  a %= p; if (a == 0) return 0;
  if ((p & 3) == 3) { u64 r = 1, b = a, e = (p + 1) / 4; while (e) { if (e & 1) r = mulm(r, b, p); b = mulm(b, b, p); e >>= 1; } return r; }
  u64 q = p - 1; int s = 0; while (!(q & 1)) { q >>= 1; s++; }
  u64 z = 2; while (1) { u64 r = 1, b = z, e = (p - 1) / 2; while (e) { if (e & 1) r = mulm(r, b, p); b = mulm(b, b, p); e >>= 1; } if (r == p - 1) break; z++; }
  u64 m = s, c, t, r;
  { u64 rr = 1, b = z, e = q; while (e) { if (e & 1) rr = mulm(rr, b, p); b = mulm(b, b, p); e >>= 1; } c = rr; }
  { u64 rr = 1, b = a, e = q; while (e) { if (e & 1) rr = mulm(rr, b, p); b = mulm(b, b, p); e >>= 1; } t = rr; }
  { u64 rr = 1, b = a, e = (q + 1) / 2; while (e) { if (e & 1) rr = mulm(rr, b, p); b = mulm(b, b, p); e >>= 1; } r = rr; }
  while (t != 1) {
    u64 tt = t; int i = 0; while (tt != 1) { tt = mulm(tt, tt, p); i++; }
    u64 b = 1, base = c; int sh = m - i - 1; for (int k = 0; k < sh; k++) base = mulm(base, base, p); b = base;
    m = i; c = mulm(b, b, p); t = mulm(t, c, p); r = mulm(r, b, p);
  }
  return r;
}
static int qr(u64 a, u64 p) { if (a % p == 0) return 1; u64 r = 1, b = a % p, e = (p - 1) / 2; while (e) { if (e & 1) r = mulm(r, b, p); b = mulm(b, b, p); e >>= 1; } return r == 1; }
typedef struct { u64 x, y; int inf; } Pt;
static Pt padd(u64 p, u64 a, Pt P, Pt Q) {
  if (P.inf) return Q; if (Q.inf) return P; u64 l;
  if (P.x == Q.x) { if ((P.y + Q.y) % p == 0) { Pt O = {0, 0, 1}; return O; } l = mulm((3 * mulm(P.x, P.x, p) + a) % p, inv(2 * P.y % p, p), p); }
  else l = mulm((Q.y + p - P.y) % p, inv((Q.x + p - P.x) % p, p), p);
  u64 x3 = (mulm(l, l, p) + 2 * p - P.x - Q.x) % p, y3 = (mulm(l, (P.x + p - x3) % p, p) + p - P.y) % p; Pt R = {x3, y3, 0}; return R;
}
static Pt pmul(u64 p, u64 a, u64 k, Pt P) { Pt R = {0, 0, 1}; while (k) { if (k & 1) R = padd(p, a, R, P); P = padd(p, a, P, P); k >>= 1; } return R; }
static u64 isqrt_u(u64 n) { u64 r = (u64)sqrtl((long double)n); while (r * r > n) r--; while ((r + 1) * (r + 1) <= n) r++; return r; }

typedef struct { u64 x, y; i64 j; } BEnt;
static int cmpb(const void *a, const void *b) { u64 xa = ((BEnt *)a)->x, xb = ((BEnt *)b)->x; return xa < xb ? -1 : xa > xb; }

// Finds ONE k with [k]P = O and |k-(p+1)| <= B (always exists, since N itself qualifies and N | implies [N]P=O);
// k is then reduced to the EXACT order of P by factor-and-strip. Returns 0 on internal failure (never
// expected: N is always a valid k).
static u64 point_order(u64 p, u64 a, Pt P, u64 B) {
  u64 m = isqrt_u(2 * B) + 1;
  BEnt *baby = malloc((m + 1) * sizeof(BEnt)); int nb = 0;
  Pt cur = {0, 0, 1};
  for (u64 j = 0; j <= m; j++) { baby[nb].x = cur.inf ? 0 : cur.x; baby[nb].y = cur.inf ? 0 : cur.y; baby[nb].j = cur.inf ? -1 : (i64)j; nb++; cur = padd(p, a, cur, P); }
  qsort(baby, nb, sizeof(BEnt), cmpb);
  Pt mP = pmul(p, a, m, P);
  i64 lo = (i64)(p + 1) - (i64)B;
  Pt G; { i64 e = lo % (i64)p; if (e < 0) e += p; G = pmul(p, a, (u64)e, P); }
  u64 k = 0; u64 steps = (2 * B) / m + 3;
  for (u64 i = 0; i <= steps && !k; i++) {
    int isO = G.inf; u64 kx = isO ? 0 : G.x, ky = isO ? 0 : G.y;
    if (isO) { i64 kk = lo + (i64)i * (i64)m; if (llabs(kk - (i64)(p + 1)) <= (i64)B) k = (u64)kk; }
    else {
      int lo_i = 0, hi_i = nb - 1, pos = -1;
      while (lo_i <= hi_i) { int mid = (lo_i + hi_i) / 2; if (baby[mid].x == kx) { pos = mid; break; } else if (baby[mid].x < kx) lo_i = mid + 1; else hi_i = mid - 1; }
      if (pos >= 0) {
        int l2 = pos, r2 = pos; while (l2 > 0 && baby[l2 - 1].x == kx) l2--; while (r2 < nb - 1 && baby[r2 + 1].x == kx) r2++;
        for (int q = l2; q <= r2 && !k; q++) {
          if (baby[q].j < 0) continue; i64 j = baby[q].j;
          if (baby[q].y == ky) { i64 kk = lo + (i64)i * (i64)m - j; if (llabs(kk - (i64)(p + 1)) <= (i64)B && kk > 0) k = (u64)kk; }
          if (!k && (baby[q].y + ky) % p == 0 && ky != 0) { i64 kk = lo + (i64)i * (i64)m + j; if (llabs(kk - (i64)(p + 1)) <= (i64)B && kk > 0) k = (u64)kk; }
        }
      }
    }
    G = padd(p, a, G, mP);
  }
  free(baby);
  if (!k) return 0;
  // reduce k to the exact order of P: factor k, strip each prime while it still kills P
  u64 kk = k, fac[32]; int nf = 0;
  u64 n2 = kk; for (u64 d = 2; d * d <= n2; d += (d == 2 ? 1 : 2)) if (n2 % d == 0) { fac[nf++] = d; while (n2 % d == 0) n2 /= d; }
  if (n2 > 1) fac[nf++] = n2;
  for (int i = 0; i < nf; i++) { u64 q = fac[i]; while (kk % q == 0) { Pt chk = pmul(p, a, kk / q, P); if (chk.inf) kk /= q; else break; } }
  return kk;
}
static u64 gcd_u(u64 a, u64 b) { while (b) { u64 t = a % b; a = b; b = t; } return a; }

int main(int argc, char **argv) {
  int bits = atoi(argv[1]); int target = atoi(argv[2]); u64 seed = strtoull(argv[3], 0, 10);
  u64 s = seed | 1; for (int i = 0; i < 7; i++) rnd64(&s);
  int made = 0, unresolved = 0, tried = 0;
  while (made < target) {
    tried++;
    u64 p = (rnd64(&s) % (1ULL << bits)) | (1ULL << (bits - 1)) | 1;
    if (!isprime_u(p)) continue;
    u64 a, b;
    for (;;) {
      a = rnd64(&s) % p; b = 1 + rnd64(&s) % (p - 1);
      u64 disc = (4 * mulm(mulm(a, a, p), a, p) % p + 27 * mulm(b, b, p) % p) % p;
      if (disc != 0) break;
    }
    u64 B = 2 * isqrt_u(p) + 2;
    u64 L = 1; Pt P = {0, 0, 1}; u64 N = 0; int got = 0;
    for (int ptry = 0; ptry < 10 && !got; ptry++) {
      u64 x, y;
      for (;;) { x = rnd64(&s) % p; u64 rhs = (mulm(mulm(x, x, p), x, p) + mulm(a, x, p) + b) % p; if (rhs != 0 && qr(rhs, p)) { y = sqrt_mod(rhs, p); break; } }
      Pt Pp = {x, y, 0};
      u64 d = point_order(p, a, Pp, B);
      if (!d) continue;
      L = L / gcd_u(L, d) * d;
      if (ptry == 0) P = Pp;
      // unique multiple of L within [p+1-B, p+1+B]?
      i64 lo = (i64)(p + 1) - (i64)B, hi = (i64)(p + 1) + (i64)B;
      i64 mlo = lo / (i64)L; if (mlo * (i64)L < lo) mlo++;
      i64 cnt = 0, hit = 0;
      for (i64 m = mlo; m * (i64)L <= hi; m++) { cnt++; hit = m * (i64)L; if (cnt > 1) break; }
      if (cnt == 1) { N = (u64)hit; got = 1; }
    }
    if (!got) { unresolved++; continue; }
    // r = exact order of the returned generator P (may be < N if the group is not cyclic;
    // Q=[n]P is only defined mod r, so r is the quantity whose factorization governs
    // Pohlig-Hellman cost here, not the raw #E(F_p) = N).
    u64 r = point_order(p, a, P, B);
    if (!r) { unresolved++; continue; }

    // factor r by trial division
    u64 n = r; u64 facs_q[20]; int facs_e[20]; int nf = 0;
    for (u64 d = 2; d * d <= n; d += (d == 2 ? 1 : 2)) { if (n % d == 0) { int e = 0; while (n % d == 0) { n /= d; e++; } facs_q[nf] = d; facs_e[nf] = e; nf++; } }
    if (n > 1) { facs_q[nf] = n; facs_e[nf] = 1; nf++; }
    u64 qmax = 0; for (int i = 0; i < nf; i++) if (facs_q[i] > qmax) qmax = facs_q[i];
    int isp = (nf == 1 && facs_e[0] == 1);
    printf("C %d %lu %lu %lu %lu %lu %lu %d %lu %lu\n", bits, p, a, b, N, r, qmax, isp, P.x, P.y);
    made++;
  }
  fprintf(stderr, "bits=%d made=%d unresolved=%d tried=%d\n", bits, made, unresolved, tried);
  return 0;
}
