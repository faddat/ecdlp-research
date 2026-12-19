/* Batch rho on y^2 = x^3 + a*x + b over F_p, p < 2^32, prime group order r.
   m targets, one tame (b = 0) and one wild (b = e_t) walker per target, a shared
   distinguished-point table and a flat relation store reduced to RREF over F_r.

   variant 0 naive     : jumps are multiples of P, no restart after a merge
   variant 1 disjoint  : jumps are multiples of P, both walkers of a detected merge restart
   variant 2 ks        : Kuhn-Struik jumps c_i*P + sum_j d_ij*Q_j, restart as in variant 1

   CLI: br p a b r Px Py m J DB variant seed maxadds Qx_0 Qy_0 ... Qx_{m-1} Qy_{m-1}
   Out: solved adds relations useless rank dp_entries dp_hits restarts  n_0 ... n_{m-1}   */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

typedef uint64_t u64;
typedef unsigned __int128 u128;

static u64 P_, A_, R_;
#define MAXM 64
#define MAXW (2*MAXM)
#define MAXJ 4096

static u64 mulm(u64 x, u64 y, u64 mod){ return (u64)(((u128)x * y) % mod); }
static u64 addm(u64 x, u64 y, u64 mod){ u64 s = x + y; return s >= mod ? s - mod : s; }
static u64 subm(u64 x, u64 y, u64 mod){ return x >= y ? x - y : x + mod - y; }
static u64 powm(u64 base, u64 e, u64 mod){
    u64 r = 1; base %= mod;
    while(e){ if(e & 1) r = mulm(r, base, mod); base = mulm(base, base, mod); e >>= 1; }
    return r;
}
static u64 invm(u64 x, u64 mod){ return powm(x, mod - 2, mod); }   /* mod is prime */

/* affine points; z = 0 marks the point at infinity */
typedef struct { u64 x, y; int inf; } Pt;

static Pt ec_add(Pt p, Pt q){
    Pt r; r.inf = 1; r.x = r.y = 0;
    if(p.inf) return q;
    if(q.inf) return p;
    u64 lam;
    if(p.x == q.x){
        if(addm(p.y, q.y, P_) == 0) return r;
        u64 num = addm(mulm(3, mulm(p.x, p.x, P_), P_), A_, P_);
        lam = mulm(num, invm(addm(p.y, p.y, P_), P_), P_);
    } else {
        lam = mulm(subm(q.y, p.y, P_), invm(subm(q.x, p.x, P_), P_), P_);
    }
    u64 x3 = subm(subm(mulm(lam, lam, P_), p.x, P_), q.x, P_);
    r.x = x3; r.y = subm(mulm(lam, subm(p.x, x3, P_), P_), p.y, P_); r.inf = 0;
    return r;
}
static Pt ec_mul(u64 k, Pt p){
    Pt r; r.inf = 1; r.x = r.y = 0;
    Pt q = p;
    while(k){ if(k & 1) r = ec_add(r, q); q = ec_add(q, q); k >>= 1; }
    return r;
}

static u64 splitmix(u64 z){
    z += 0x9E3779B97F4A7C15ULL;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
typedef struct { u64 s; } RNG;
static u64 rnd(RNG* g){ g->s = g->s * 6364136223846793005ULL + 1442695040888963407ULL;
                        return splitmix(g->s); }

/* ---- distinguished point table, open addressing on (x, y) ---- */
#define TBITS 21
#define TSIZE (1u << TBITS)
static u64 tx[TSIZE], ty[TSIZE];
static u64 ta[TSIZE];
static u64 *tb;                       /* TSIZE * m */
static int tw[TSIZE];
static unsigned char used[TSIZE];
static u64 entries = 0;

/* ---- relation store in RREF over F_r ---- */
static u64 rowv[MAXM][MAXM + 1];
static int pivot[MAXM];
static int rank_ = 0;

static int add_relation(const u64* v, u64 rhs, int m){
    u64 w[MAXM + 1];
    for(int j = 0; j < m; j++) w[j] = v[j];
    w[m] = rhs;
    for(int i = 0; i < rank_; i++){
        u64 c = w[pivot[i]];
        if(c) for(int j = 0; j <= m; j++) w[j] = subm(w[j], mulm(c, rowv[i][j], R_), R_);
    }
    int lead = -1;
    for(int j = 0; j < m; j++) if(w[j]){ lead = j; break; }
    if(lead < 0) return 0;                       /* dependent or 0 = 0 */
    u64 iv = invm(w[lead], R_);
    for(int j = 0; j <= m; j++) w[j] = mulm(w[j], iv, R_);
    for(int i = 0; i < rank_; i++){
        u64 c = rowv[i][lead];
        if(c) for(int j = 0; j <= m; j++) rowv[i][j] = subm(rowv[i][j], mulm(c, w[j], R_), R_);
    }
    for(int j = 0; j <= m; j++) rowv[rank_][j] = w[j];
    pivot[rank_] = lead; rank_++;
    return 1;
}

int main(int argc, char** argv){
    int ai = 1;
    P_ = strtoull(argv[ai++], 0, 10);
    A_ = strtoull(argv[ai++], 0, 10);
    u64 B_ = strtoull(argv[ai++], 0, 10); (void)B_;
    R_ = strtoull(argv[ai++], 0, 10);
    Pt G; G.x = strtoull(argv[ai++], 0, 10); G.y = strtoull(argv[ai++], 0, 10); G.inf = 0;
    int m = atoi(argv[ai++]);
    int J = atoi(argv[ai++]);
    int DB = atoi(argv[ai++]);
    int variant = atoi(argv[ai++]);
    u64 seed = strtoull(argv[ai++], 0, 10);
    u64 maxadds = strtoull(argv[ai++], 0, 10);
    if(m > MAXM || J > MAXJ){ fprintf(stderr, "m or J too large\n"); return 2; }

    Pt Q[MAXM];
    for(int t = 0; t < m; t++){
        Q[t].x = strtoull(argv[ai++], 0, 10);
        Q[t].y = strtoull(argv[ai++], 0, 10); Q[t].inf = 0;
    }
    tb = (u64*)calloc((size_t)TSIZE * m, sizeof(u64));
    if(!tb){ fprintf(stderr, "alloc\n"); return 2; }

    RNG g; g.s = seed;
    /* jump table: always draw c_i, and for variant 2 also the d_ij, so that the random
       stream does not depend on the variant for the same seed */
    Pt jp[MAXJ]; u64 jc[MAXJ]; static u64 jd[MAXJ][MAXM];
    for(int i = 0; i < J; i++){
        jc[i] = rnd(&g) % R_;
        for(int t = 0; t < m; t++) jd[i][t] = rnd(&g) % R_;
    }
    for(int i = 0; i < J; i++){
        Pt s = ec_mul(jc[i] ? jc[i] : 1, G);
        if(variant == 2) for(int t = 0; t < m; t++)
            if(jd[i][t]) s = ec_add(s, ec_mul(jd[i][t], Q[t]));
        jp[i] = s;
    }

    int n = 2 * m;
    static Pt W[MAXW]; static u64 wa[MAXW]; static u64 wb[MAXW][MAXM];
    static int wt[MAXW], wkind[MAXW];
    for(int t = 0; t < m; t++){
        for(int k = 0; k < 2; k++){
            int w = 2 * t + k;
            wt[w] = t; wkind[w] = k;
            wa[w] = rnd(&g) % R_;
            for(int j = 0; j < m; j++) wb[w][j] = 0;
            Pt s = ec_mul(wa[w] ? wa[w] : 1, G);
            if(wa[w] == 0) wa[w] = 1;
            if(k == 1){ s = ec_add(s, Q[t]); wb[w][t] = 1; }
            W[w] = s;
        }
    }

    u64 mask = (DB >= 64) ? ~0ULL : ((1ULL << DB) - 1);
    u64 adds = 0, rels = 0, useless = 0, hits = 0, restarts = 0;
    int solved = 0;
    u64 den[MAXW], pre[MAXW], inv[MAXW];
    static unsigned char pend[MAXW];

    while(adds < maxadds && rank_ < m){
        /* one round: every walker takes a step, with a batched inversion */
        int idx[MAXW];
        for(int w = 0; w < n; w++){
            u64 h = splitmix(W[w].x ^ (W[w].y << 1));
            idx[w] = (int)(h % (u64)J);
            Pt q = jp[idx[w]];
            if(W[w].inf || q.inf) den[w] = 1;
            else if(W[w].x == q.x) den[w] = addm(W[w].y, q.y, P_) ? addm(W[w].y, W[w].y, P_) : 1;
            else den[w] = subm(q.x, W[w].x, P_);
            if(den[w] == 0) den[w] = 1;
        }
        pre[0] = den[0];
        for(int w = 1; w < n; w++) pre[w] = mulm(pre[w-1], den[w], P_);
        u64 acc = invm(pre[n-1], P_);
        for(int w = n-1; w > 0; w--){ inv[w] = mulm(acc, pre[w-1], P_); acc = mulm(acc, den[w], P_); }
        inv[0] = acc;

        for(int w = 0; w < n; w++){
            Pt q = jp[idx[w]];
            Pt cur = W[w];
            if(cur.inf){ W[w] = q; }
            else if(q.inf){ /* unchanged */ }
            else if(cur.x == q.x && addm(cur.y, q.y, P_) == 0){ W[w].inf = 1; W[w].x = W[w].y = 0; }
            else {
                u64 lam;
                if(cur.x == q.x){
                    u64 num = addm(mulm(3, mulm(cur.x, cur.x, P_), P_), A_, P_);
                    lam = mulm(num, inv[w], P_);
                } else {
                    lam = mulm(subm(q.y, cur.y, P_), inv[w], P_);
                }
                u64 x3 = subm(subm(mulm(lam, lam, P_), cur.x, P_), q.x, P_);
                W[w].y = subm(mulm(lam, subm(cur.x, x3, P_), P_), cur.y, P_);
                W[w].x = x3; W[w].inf = 0;
            }
            wa[w] = addm(wa[w], jc[idx[w]], R_);
            if(variant == 2) for(int t = 0; t < m; t++)
                wb[w][t] = addm(wb[w][t], jd[idx[w]][t], R_);
            adds++;

            if(!W[w].inf && (W[w].x & mask) == 0){
                u64 h = splitmix(W[w].x * 0x100000001B3ULL ^ W[w].y) & (TSIZE - 1);
                int placed = 0;
                for(u64 probe = 0; probe < TSIZE; probe++){
                    u64 s = (h + probe) & (TSIZE - 1);
                    if(!used[s]){
                        used[s] = 1; tx[s] = W[w].x; ty[s] = W[w].y; ta[s] = wa[w]; tw[s] = w;
                        for(int t = 0; t < m; t++) tb[s * m + t] = wb[w][t];
                        entries++; placed = 1; break;
                    }
                    if(tx[s] == W[w].x && ty[s] == W[w].y){
                        hits++;
                        u64 v[MAXM];
                        for(int t = 0; t < m; t++) v[t] = subm(wb[w][t], tb[s * m + t], R_);
                        u64 rhs = subm(ta[s], wa[w], R_);
                        rels++;
                        if(!add_relation(v, rhs, m)) useless++;
                        if(variant != 0){
                            /* deferred to the end of the round: the batched inverse of this
                               round belongs to the pre-restart denominators, so a walker may
                               not move again until the next round */
                            int other = tw[s];
                            pend[w] = 1;
                            if(other >= 0 && other < n) pend[other] = 1;
                        }
                        placed = 1; break;
                    }
                }
                if(!placed){ fprintf(stderr, "table full\n"); return 2; }
            }
            if(rank_ >= m) break;
        }
        for(int u = 0; u < n; u++){
            if(!pend[u]) continue;
            pend[u] = 0;
            wa[u] = rnd(&g) % R_; if(wa[u] == 0) wa[u] = 1;
            for(int t = 0; t < m; t++) wb[u][t] = 0;
            Pt s2 = ec_mul(wa[u], G);
            if(wkind[u] == 1){ s2 = ec_add(s2, Q[wt[u]]); wb[u][wt[u]] = 1; }
            W[u] = s2; restarts++;
        }
    }

    u64 sol[MAXM];
    for(int t = 0; t < m; t++) sol[t] = 0;
    if(rank_ == m){
        solved = 1;
        for(int i = 0; i < m; i++) sol[pivot[i]] = rowv[i][m];
    }
    printf("%d\t%llu\t%llu\t%llu\t%d\t%llu\t%llu\t%llu",
           solved, (unsigned long long)adds, (unsigned long long)rels,
           (unsigned long long)useless, rank_, (unsigned long long)entries,
           (unsigned long long)hits, (unsigned long long)restarts);
    for(int t = 0; t < m; t++) printf("\t%llu", (unsigned long long)sol[t]);
    printf("\n");
    return 0;
}
