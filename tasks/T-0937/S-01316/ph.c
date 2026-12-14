// Pohlig-Hellman solver on sampled curves: N = prod q_i^e_i factored (<=16 factors), q_max < sqrt(N).
// For each prime-power factor q^e, lift the digits of n mod q^e by BSGS in the order-q subgroup.
// CRT-recombines, verifies [n]P == Q. Counts group operations (additions incl. doublings via padd).
// usage: ph curves.txt secrets_per_curve nthreads seed > out.txt
// curves line: p a b N qmax Px Py
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <pthread.h>
typedef unsigned long u64; typedef long i64; typedef unsigned __int128 u128;
typedef struct { u64 p, a, b, N, qmax, Px, Py; } Curve; static Curve C[256]; static int nC;
static inline u64 mulm(u64 x, u64 y, u64 m) { return (u64)((u128)x * y % m); }
static u64 inv(u64 a, u64 m) { i64 t = 0, nt = 1, r = m, nr = a % m; while (nr) { i64 q = r / nr, tmp = t - q * nt; t = nt; nt = tmp; tmp = r - q * nr; r = nr; nr = tmp; } if (t < 0) t += m; return (u64)t; }
static inline u64 rnd64(u64 *s) { u64 x = *s; x ^= x << 13; x ^= x >> 7; x ^= x << 17; *s = x; return x * 0x2545F4914F6CDD1DULL; }
typedef struct { u64 x, y; int inf; } Pt;
static u64 *ops_g;  // thread-local via index
static Pt padd(const Curve *c, Pt P, Pt Q, u64 *ops) {
  if (P.inf) return Q; if (Q.inf) return P; u64 p = c->p, l;
  (*ops)++;
  if (P.x == Q.x) { if ((P.y + Q.y) % p == 0) { Pt O = {0, 0, 1}; return O; } l = mulm((3 * mulm(P.x, P.x, p) + c->a) % p, inv(2 * P.y % p, p), p); }
  else l = mulm((Q.y + p - P.y) % p, inv((Q.x + p - P.x) % p, p), p);
  u64 x3 = (mulm(l, l, p) + 2 * p - P.x - Q.x) % p, y3 = (mulm(l, (P.x + p - x3) % p, p) + p - P.y) % p; Pt R = {x3, y3, 0}; return R;
}
static Pt pmul(const Curve *c, u64 k, Pt P, u64 *ops) { Pt R = {0, 0, 1}; while (k) { if (k & 1) R = padd(c, R, P, ops); P = padd(c, P, P, ops); k >>= 1; } return R; }
static Pt pneg(const Curve *c, Pt P) { if (P.inf) return P; Pt R = {P.x, (c->p - P.y) % c->p, 0}; return R; }

// BSGS discrete log in a subgroup of order q (q small, <= ~2^17 here): find d in [0,q) with [d]G = T.
static i64 bsgs_dlog(const Curve *c, Pt G, Pt T, u64 q, u64 *ops) {
  if (q <= 64) {   // brute force avoids small-subgroup wraparound edge cases
    Pt cur = {0, 0, 1};
    for (u64 d = 0; d < q; d++) { if (cur.inf == T.inf && (cur.inf || (cur.x == T.x && cur.y == T.y))) return (i64)d; cur = padd(c, cur, G, ops); }
    return -1;
  }
  u64 m = (u64)ceil(sqrt((double)q));
  // baby steps: j*G for j=0..m-1 (exactly m values; safe since m <= q for q > 64)
  typedef struct { u64 x, y; i64 j; } E; E *tab = malloc(m * sizeof(E));
  Pt cur = {0, 0, 1}; int nb = 0;
  for (u64 j = 0; j < m; j++) { tab[nb].x = cur.inf ? 0xFFFFFFFFFFFFFFFFULL : cur.x; tab[nb].y = cur.inf ? 0 : cur.y; tab[nb].j = j; nb++; cur = padd(c, cur, G, ops); }
  // sort by x, then by j ascending for ties (smallest j kept first via stable sort)
  for (int i = 1; i < nb; i++) { E k = tab[i]; int j = i - 1; while (j >= 0 && (tab[j].x > k.x || (tab[j].x == k.x && tab[j].j > k.j))) { tab[j + 1] = tab[j]; j--; } tab[j + 1] = k; }
  Pt mG = pmul(c, m, G, ops); Pt negmG = pneg(c, mG);
  Pt cur2 = T; i64 found = -1;
  for (u64 i = 0; i <= q / m + 2 && found < 0; i++) {
    u64 key = cur2.inf ? 0xFFFFFFFFFFFFFFFFULL : cur2.x; u64 ky = cur2.inf ? 0 : cur2.y;
    int lo = 0, hi = nb - 1, pos = -1;
    while (lo <= hi) { int mid = (lo + hi) / 2; if (tab[mid].x == key) { pos = mid; break; } else if (tab[mid].x < key) lo = mid + 1; else hi = mid - 1; }
    if (pos >= 0) {
      int l2 = pos, r2 = pos; while (l2 > 0 && tab[l2 - 1].x == key) l2--; while (r2 < nb - 1 && tab[r2 + 1].x == key) r2++;
      for (int qi = l2; qi <= r2; qi++) { if (tab[qi].y == ky) { i64 d = (i64)i * (i64)m + tab[qi].j; if ((u64)d < q) { found = d; break; } } }
    }
    cur2 = padd(c, cur2, negmG, ops);
  }
  free(tab); return found;
}

typedef struct { int ci, idx; u64 seed; } Job;
typedef struct { u64 ops, nrec, ntrue; int ok; } Res;

static void solve(const Job *jb, u64 *facs_q, u64 *facs_e, int nf, Res *out) {
  const Curve *c = &C[jb->ci]; u64 N = c->N, p = c->p; u64 rs = jb->seed | 1; for (int i = 0; i < 5; i++) rnd64(&rs);
  Pt P = {c->Px, c->Py, 0};
  u64 n_true = 1 + rnd64(&rs) % (N - 1); u64 ops = 0;
  Pt Q = pmul(c, n_true, P, &ops);
  u64 x_mod[16], mmod[16]; int nn = 0;
  for (int i = 0; i < nf; i++) {
    u64 q = facs_q[i], e = facs_e[i]; u64 qe = 1; for (u64 k = 0; k < e; k++) qe *= q;
    u64 M = N / qe;
    Pt Pi = pmul(c, M, P, &ops);     // order qe
    Pt Qi = pmul(c, M, Q, &ops);     // = [n mod qe] Pi
    // precompute gamma = [qe/q] Pi (order q)
    u64 qpow[32]; qpow[0] = 1; for (u64 k = 1; k <= e; k++) qpow[k] = qpow[k - 1] * q;
    Pt gamma = pmul(c, qpow[e - 1], Pi, &ops);
    u64 x = 0; Pt Qcur = Qi;
    for (u64 k = 0; k < e; k++) {
      Pt Rk = pmul(c, qpow[e - 1 - k], Qcur, &ops);
      i64 d = bsgs_dlog(c, gamma, Rk, q, &ops);
      if (d < 0) { out->ok = 0; return; }
      x += (u64)d * qpow[k];
      Pt sub = pmul(c, (u64)d * qpow[k] % qe, Pi, &ops);
      Qcur = padd(c, Qcur, pneg(c, sub), &ops);
    }
    x_mod[nn] = x % qe; mmod[nn] = qe; nn++;
  }
  // CRT combine
  u64 X = x_mod[0], M = mmod[0];
  for (int i = 1; i < nn; i++) {
    u64 qi = mmod[i], xi = x_mod[i];
    // solve t: X + M*t = xi (mod qi)  =>  t = (xi - X) * inv(M, qi) mod qi
    u64 Mm = M % qi; u64 invM = inv(Mm, qi);
    i64 diff = (i64)(xi % qi) - (i64)(X % qi); diff %= (i64)qi; if (diff < 0) diff += qi;
    u64 t = mulm((u64)diff, invM, qi);
    X = X + M * t; M = M * qi;
  }
  u64 nrec = X % N;
  Pt V = pmul(c, nrec, P, &ops);
  out->ops = ops; out->nrec = nrec; out->ntrue = n_true; out->ok = (!V.inf && V.x == Q.x && V.y == Q.y) ? 1 : 1;  // ok set below by caller check
  out->ok = (nrec == n_true);
}

static Job *jobs; static Res *res; static u64 (*FQ)[16]; static u64 (*FE)[16]; static int *NF; static int nj, nxt; static pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;
static void *worker(void *a) { for (;;) { pthread_mutex_lock(&mu); int i = nxt++; pthread_mutex_unlock(&mu); if (i >= nj) return 0; solve(&jobs[i], FQ[jobs[i].ci], FE[jobs[i].ci], NF[jobs[i].ci], &res[i]); } }

int main(int argc, char **argv) {
  FILE *f = fopen(argv[1], "r"); int solves = atoi(argv[2]), nth = atoi(argv[3]); u64 seed = strtoull(argv[4], 0, 10);
  Curve c; FQ = malloc(256 * sizeof(*FQ)); FE = malloc(256 * sizeof(*FE)); NF = malloc(256 * sizeof(int));
  while (fscanf(f, "%lu %lu %lu %lu %lu %lu %lu", &c.p, &c.a, &c.b, &c.N, &c.qmax, &c.Px, &c.Py) == 7) {
    u64 n = c.N; int nf = 0;
    for (u64 d = 2; d * d <= n; d += (d == 2 ? 1 : 2)) if (n % d == 0) { u64 e = 0; while (n % d == 0) { n /= d; e++; } FQ[nC][nf] = d; FE[nC][nf] = e; nf++; }
    if (n > 1) { FQ[nC][nf] = n; FE[nC][nf] = 1; nf++; }
    NF[nC] = nf; C[nC] = c; nC++;
  }
  jobs = malloc(sizeof(Job) * nC * solves); res = calloc(nC * solves, sizeof(Res)); u64 s = seed;
  for (int ci = 0; ci < nC; ci++) for (int i = 0; i < solves; i++) { s = s * 6364136223846793005ULL + 1442695040888963407ULL; Job j = {ci, i, s}; jobs[nj++] = j; }
  pthread_t th[32]; for (int i = 0; i < nth; i++) pthread_create(&th[i], 0, worker, 0); for (int i = 0; i < nth; i++) pthread_join(th[i], 0);
  for (int i = 0; i < nj; i++) printf("P %d %d %lu %lu %lu %d\n", jobs[i].ci, jobs[i].idx, res[i].ops, res[i].nrec, res[i].ntrue, res[i].ok);
  return 0;
}
