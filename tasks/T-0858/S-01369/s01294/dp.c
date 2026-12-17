// Parallel DP r-adding rho, shared s-entry step table, T lockstep trails, DP density 2^-d.
// Two trail-start modes: 0 = arithmetic-progression spawn (1 addition per new trail), 1 = independent random start (charged 1 op).
// usage: dp curves.txt cfg.txt solves nthreads seed > out.txt
// curves line: bits p a b N Px Py ; cfg line: s T d   (per curve; same for every curve of the size via 'bits' column: bits s T d)
// output: R cell solve_index ops n_rec solved   (cell = ((curve*NCFG + cfg)*2 + mode))
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <pthread.h>
typedef unsigned long u64; typedef long i64; typedef unsigned __int128 u128;
typedef struct { int bits; u64 p, a, b, N, Px, Py; } Curve; static Curve C[64]; static int nC;
typedef struct { int bits, s, T, d; } Cfg; static Cfg G[512]; static int nG;
static inline u64 mulm(u64 x, u64 y, u64 m) { return (u64)((u128)x * y % m); }
static u64 inv(u64 a, u64 m) { i64 t = 0, nt = 1, r = m, nr = a % m; while (nr) { i64 q = r / nr, tmp = t - q * nt; t = nt; nt = tmp; tmp = r - q * nr; r = nr; nr = tmp; } if (t < 0) t += m; return (u64)t; }
typedef struct { u64 x, y; int inf; } Pt;
static Pt padd(const Curve *c, Pt P, Pt Q) {
  if (P.inf) return Q; if (Q.inf) return P; u64 p = c->p, l;
  if (P.x == Q.x) { if ((P.y + Q.y) % p == 0) { Pt O = {0, 0, 1}; return O; } l = mulm((3 * mulm(P.x, P.x, p) + c->a) % p, inv(2 * P.y % p, p), p); }
  else l = mulm((Q.y + p - P.y) % p, inv((Q.x + p - P.x) % p, p), p);
  u64 x3 = (mulm(l, l, p) + 2 * p - P.x - Q.x) % p, y3 = (mulm(l, (P.x + p - x3) % p, p) + p - P.y) % p; Pt R = {x3, y3, 0}; return R; }
static Pt pmul(const Curve *c, u64 k, Pt P) { Pt R = {0, 0, 1}; while (k) { if (k & 1) R = padd(c, R, P); P = padd(c, P, P); k >>= 1; } return R; }
static inline u64 rnd(u64 *s) { u64 x = *s; x ^= x << 13; x ^= x >> 7; x ^= x << 17; *s = x; return x * 0x2545F4914F6CDD1DULL; }
static u64 splitmix(u64 x) { x += 0x9E3779B97F4A7C15ULL; x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL; x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL; return x ^ (x >> 31); }
#define MAXT 64
typedef struct { int ci, cfg, mode, idx; u64 seed, tseed; } Job;
typedef struct { u64 ops, n; int solved; } Res;
static void run(const Job *jb, Res *out) {
  const Curve *c = &C[jb->ci]; const Cfg *g = &G[jb->cfg]; u64 N = c->N, p = c->p, rs = jb->seed | 1; for (int i = 0; i < 5; i++) rnd(&rs);
  int s = g->s, T = g->T, d = g->d; Pt P = {c->Px, c->Py, 0};
  Pt Tj[64]; u64 sj[64]; for (int j = 0; j < s; j++) { sj[j] = 1 + rnd(&rs) % (N - 1); Tj[j] = pmul(c, sj[j], P); }
  u64 nsec = 1 + splitmix(jb->tseed) % (N - 1); Pt Q = pmul(c, nsec, P);
  u64 cap = (u64)(80 * sqrt((double)N)), maxlen = 24ULL << d; u64 tsz = 1ULL << 22, tmask = tsz - 1;
  u64 *tx = calloc(tsz, 8), *ty = malloc(tsz * 8), *ta = malloc(tsz * 8), *tb = malloc(tsz * 8);
  // AP spawn state
  u64 a0 = rnd(&rs) % N, b0 = 1 + rnd(&rs) % (N - 1), da = 1 + rnd(&rs) % (N - 1);
  Pt S0 = padd(c, pmul(c, a0, P), pmul(c, b0, Q)); Pt D0 = padd(c, pmul(c, da, P), Q);
  u64 ops = 0; int solved = 0; u64 nrec = 0;
  u64 X[MAXT], Y[MAXT], A[MAXT], B[MAXT], L[MAXT];
  #define SPAWN(k) do { ops++; \
    if (jb->mode == 0) { for (;;) { S0 = padd(c, S0, D0); a0 = (a0 + da) % N; b0 = (b0 + 1) % N; if (!S0.inf) break; } X[k] = S0.x; Y[k] = S0.y; A[k] = a0; B[k] = b0; } \
    else { for (;;) { u64 aa = rnd(&rs) % N, bb = 1 + rnd(&rs) % (N - 1); Pt Sx = padd(c, pmul(c, aa, P), pmul(c, bb, Q)); if (Sx.inf) continue; X[k] = Sx.x; Y[k] = Sx.y; A[k] = aa; B[k] = bb; break; } } \
    L[k] = 0; } while (0)
  for (int k = 0; k < T; k++) SPAWN(k);
  while (ops < cap && !solved) {
    for (int k = 0; k < T && !solved; k++) {
      int j = (int)((X[k] * 0x9E3779B97F4A7C15ULL) >> 58) & (s - 1); Pt R = {X[k], Y[k], 0}; Pt S = padd(c, R, Tj[j]); ops++;
      if (S.inf) { SPAWN(k); continue; }
      X[k] = S.x; Y[k] = S.y; A[k] = (A[k] + sj[j]) % N; L[k]++;
      if (((X[k] * 0xBF58476D1CE4E5B9ULL) >> (64 - d)) == 0) {
        u64 h = (X[k] * 0xD6E8FEB86659FD93ULL >> 20) & tmask;
        while (tx[h] && !(tx[h] == X[k] + 1 && ty[h] == Y[k])) h = (h + 1) & tmask;
        if (!tx[h]) { tx[h] = X[k] + 1; ty[h] = Y[k]; ta[h] = A[k]; tb[h] = B[k]; }
        else { u64 db = (B[k] + N - tb[h]) % N; if (db) { u64 cand = mulm((ta[h] + N - A[k]) % N, inv(db, N), N); Pt V = pmul(c, cand, P); if (!V.inf && V.x == Q.x && V.y == Q.y) { solved = 1; nrec = cand; } } }
        if (!solved) SPAWN(k);
      } else if (L[k] > maxlen) SPAWN(k);
    }
  }
  out->ops = ops; out->n = nrec; out->solved = solved; free(tx); free(ty); free(ta); free(tb);
}
static Job *jobs; static Res *res; static int nj, nxt; static pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;
static void *worker(void *a) { for (;;) { pthread_mutex_lock(&mu); int i = nxt++; pthread_mutex_unlock(&mu); if (i >= nj) return 0; run(&jobs[i], &res[i]); } }
int main(int argc, char **argv) {
  FILE *f = fopen(argv[1], "r"); Curve c; while (fscanf(f, "%d %lu %lu %lu %lu %lu %lu", &c.bits, &c.p, &c.a, &c.b, &c.N, &c.Px, &c.Py) == 7) C[nC++] = c; fclose(f);
  f = fopen(argv[2], "r"); Cfg g; while (fscanf(f, "%d %d %d %d", &g.bits, &g.s, &g.T, &g.d) == 4) G[nG++] = g; fclose(f);
  int solves = atoi(argv[3]), nth = atoi(argv[4]); u64 seed = strtoull(argv[5], 0, 10);
  int ncell = 0; static int cellof[64][16]; static int cfgs_per[64];
  jobs = malloc(sizeof(Job) * 200000); res = calloc(200000, sizeof(Res));
  for (int ci = 0; ci < nC; ci++) { int k = 0; for (int gi = 0; gi < nG; gi++) if (G[gi].bits == C[ci].bits) {
      for (int mode = 0; mode < 2; mode++) { int cell = ncell++; for (int i = 0; i < solves; i++) {
        Job j = {ci, gi, mode, i, splitmix(seed ^ ((u64)cell << 24) ^ i), splitmix(seed ^ 0xABCDEF ^ ((u64)cell << 24) ^ i)}; jobs[nj++] = j; } } k++; } }
  pthread_t th[64]; for (int i = 0; i < nth; i++) pthread_create(&th[i], 0, worker, 0); for (int i = 0; i < nth; i++) pthread_join(th[i], 0);
  // cells in job order: cell id = job_index / solves
  for (int i = 0; i < nj; i++) printf("R %d %d %lu %lu %d %d %d\n", i / solves, i % solves, res[i].ops, res[i].n, res[i].solved, jobs[i].ci, jobs[i].cfg * 2 + jobs[i].mode);
  return 0; }
