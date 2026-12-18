// Exact solver: faulty-addition generic-group ECDLP over Z_r (consistency / zero-error semantics).
// Model: labels P (value 1), Q (value n). T group operations; operation k combines two existing labels j,l:  new = v_j + s*v_l  (s = +1 or -1; -1 only when "signed").
// An operation is faulty (at most f of the T) when the oracle returns the label of an arbitrary element w != true value (adversarial, hidden).
// The algorithm observes after each label creation the equalities of the new label with all older labels (equality oracle, free), picks the next operation adaptively.
// Secret n is solved iff, for EVERY admissible adversary behaviour (fault set of size <= f, arbitrary wrong values), the decoder outputs n.
// K = max |N| such that a strategy exists in which N-secrets never share a leaf. Prints K, #solvable K-sets, first K-set, tree of the first K-set.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef uint32_t u32; typedef uint64_t u64;
static int R, T, F, SIGNED;
#define MAXD 6
#define BUCK 8
#define CAP (1<<19)
static u32 *buf[MAXD][BUCK]; static int bn[MAXD][BUCK];
#define TBITS 25
static u64 *mkey; static unsigned char *mval; static unsigned char *mch;
static u64 mix(u64 z) { z += 0x9E3779B97F4A7C15ULL; z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); }
static u64 nodes = 0;
// code: ((n | vals<<4) << 2) | faults ; vals: 4 bits each, label i at bit offset 4+4i
static inline int cn(u32 c) { return (c >> 2) & 15; }
static inline int cv(u32 c, int i) { return (c >> (6 + 4*i)) & 15; }
static inline int cf(u32 c) { return c & 3; }
static int cmpu(const void *a, const void *b) { u32 x = *(const u32*)a, y = *(const u32*)b; return x < y ? -1 : x > y; }
static int uniq_min(u32 *a, int n) { // sorted by code=(key<<2|fl): keep first of each key
    int m = 0;
    for (int i = 0; i < n; i++) { if (m && (a[m-1] >> 2) == (a[i] >> 2)) continue; a[m++] = a[i]; }
    return m;
}
static int nchoices(int L) { int c = 0; for (int j = 0; j < L; j++) for (int k = 0; k < L; k++) for (int s = 0; s < (SIGNED ? 2 : 1); s++) { if (s == 0 && k < j) continue; if (s == 1 && k == j) continue; c++; } return c; }
static void choice_decode(int L, int idx, int *j, int *k, int *sg) {
    int c = 0; for (int a = 0; a < L; a++) for (int b = 0; b < L; b++) for (int s = 0; s < (SIGNED ? 2 : 1); s++) { if (s == 0 && b < a) continue; if (s == 1 && b == a) continue; if (c == idx) { *j = a; *k = b; *sg = s ? -1 : 1; return; } c++; }
}
// solvable: state codes sorted/unique (n elements), L labels, left ops. depth d = T-left.
static int solvable(const u32 *st, int n, int L, int left, int *chosen) {
    unsigned mask = 0; for (int i = 0; i < n; i++) mask |= 1u << cn(st[i]);
    if ((mask & (mask - 1)) == 0) { if (chosen) *chosen = -1; return 1; }
    if (left == 0) return 0;
    u64 h = mix(((u64)L << 8) ^ left);
    for (int i = 0; i < n; i++) h = mix(h ^ st[i]);
    u64 idx = h & ((1ULL << TBITS) - 1);
    for (;;) {
        if (mkey[idx] == 0) break;
        if (mkey[idx] == (h | 1)) { if (chosen) *chosen = mch[idx]; return mval[idx] == 1; }
        idx = (idx + 1) & ((1ULL << TBITS) - 1);
    }
    nodes++;
    int d = T - left; int res = 0, bestc = 255;
    int nc = nchoices(L);
    for (int ci = 0; ci < nc && !res; ci++) {
        int j, k, sg; choice_decode(L, ci, &j, &k, &sg);
        for (int b = 0; b <= L; b++) bn[d][b] = 0;
        int overflow = 0;
        for (int i = 0; i < n; i++) {
            u32 c = st[i]; int vj = cv(c, j), vk = cv(c, k); int t = ((vj + sg * vk) % R + R) % R; int fl = cf(c);
            for (int w = 0; w < R; w++) {
                int nf;
                if (w == t) nf = fl; else if (fl < F) nf = fl + 1; else continue;
                int sig = L; for (int q = 0; q < L; q++) if (cv(c, q) == w) { sig = q; break; }
                u32 nc2 = (c & ~3u) | ((u32)w << (6 + 4*L)); nc2 |= nf;
                if (bn[d][sig] >= CAP) { overflow = 1; break; }
                buf[d][sig][bn[d][sig]++] = nc2;
            }
            if (overflow) { fprintf(stderr, "overflow\n"); exit(3); }
        }
        // process children: first compute uniq; order by secret count descending
        int cnt[BUCK], ord[BUCK], nb = 0;
        for (int b = 0; b <= L; b++) {
            if (!bn[d][b]) continue;
            qsort(buf[d][b], bn[d][b], 4, cmpu); bn[d][b] = uniq_min(buf[d][b], bn[d][b]);
            unsigned mm = 0; for (int i = 0; i < bn[d][b]; i++) mm |= 1u << cn(buf[d][b][i]);
            cnt[b] = __builtin_popcount(mm); ord[nb++] = b;
        }
        for (int a = 1; a < nb; a++) { int x = ord[a], q = a - 1; while (q >= 0 && cnt[ord[q]] < cnt[x]) { ord[q+1] = ord[q]; q--; } ord[q+1] = x; }
        int ok = 1;
        for (int a = 0; a < nb && ok; a++) { int b = ord[a]; if (cnt[b] > 1) { if (left - 1 == 0) { ok = 0; break; } if (!solvable(buf[d][b], bn[d][b], L + 1, left - 1, NULL)) ok = 0; } }
        if (ok) { res = 1; bestc = ci; }
    }
    idx = h & ((1ULL << TBITS) - 1);
    while (mkey[idx] != 0) idx = (idx + 1) & ((1ULL << TBITS) - 1);
    mkey[idx] = h | 1; mval[idx] = res ? 1 : 2; mch[idx] = (unsigned char)bestc;
    if (chosen) *chosen = bestc;
    return res;
}
static int set_solvable(unsigned N) {
    u32 a[16], b[16]; int na = 0, nb = 0;
    for (int n = 0; n < R; n++) if (N >> n & 1) { u32 c = ((u32)n | (1u << 4) | ((u32)n << 8)) << 2; /* vals: v0=1, v1=n */ if (n == 1 % R) b[nb++] = c; else a[na++] = c; }
    qsort(a, na, 4, cmpu); qsort(b, nb, 4, cmpu);
    return solvable(a, na, 2, T, NULL) && solvable(b, nb, 2, T, NULL);
}
// tree extraction (JSON): node = {"op":[j,k,s],"ch":{"sig":node,...}} ; leaf = n (int) or -1
static void print_tree(const u32 *st, int n, int L, int left) {
    unsigned mask = 0; for (int i = 0; i < n; i++) mask |= 1u << cn(st[i]);
    if ((mask & (mask - 1)) == 0) { printf("%d", mask ? __builtin_ctz(mask) : -1); return; }
    int ch; int ok = solvable(st, n, L, left, &ch); if (!ok) { fprintf(stderr, "tree: unsolvable?\n"); exit(4); }
    int d = T - left; int j, k, sg; choice_decode(L, ch, &j, &k, &sg);
    static u32 *tmp[MAXD][BUCK]; static int tn[MAXD][BUCK];
    for (int b = 0; b <= L; b++) { if (!tmp[d][b]) tmp[d][b] = malloc(4 * CAP); tn[d][b] = 0; }
    for (int i = 0; i < n; i++) {
        u32 c = st[i]; int vj = cv(c, j), vk = cv(c, k); int t = ((vj + sg * vk) % R + R) % R; int fl = cf(c);
        for (int w = 0; w < R; w++) { int nf; if (w == t) nf = fl; else if (fl < F) nf = fl + 1; else continue;
            int sig = L; for (int q = 0; q < L; q++) if (cv(c, q) == w) { sig = q; break; }
            u32 nc2 = ((c & ~3u) | ((u32)w << (6 + 4*L))) | nf; tmp[d][sig][tn[d][sig]++] = nc2; }
    }
    printf("{\"op\":[%d,%d,%d],\"ch\":{", j, k, sg);
    int first = 1;
    // copy children locally because recursion reuses tmp of deeper depth only (different d) -> safe
    for (int b = 0; b <= L; b++) {
        if (!tn[d][b]) continue;
        qsort(tmp[d][b], tn[d][b], 4, cmpu); tn[d][b] = uniq_min(tmp[d][b], tn[d][b]);
        if (!first) printf(","); first = 0;
        printf("\"%d\":", b); print_tree(tmp[d][b], tn[d][b], L + 1, left - 1);
    }
    printf("}}");
}
int main(int argc, char **argv) {
    R = atoi(argv[1]); T = atoi(argv[2]); F = atoi(argv[3]); SIGNED = argc > 4 ? atoi(argv[4]) : 1; int wantTree = argc > 5 ? atoi(argv[5]) : 1;
    for (int d = 0; d < MAXD; d++) for (int b = 0; b < BUCK; b++) buf[d][b] = malloc(4 * CAP);
    mkey = calloc((size_t)1 << TBITS, 8); mval = calloc((size_t)1 << TBITS, 1); mch = calloc((size_t)1 << TBITS, 1);
    int total = 1 << R; unsigned char *solv = calloc(total, 1); int best = 1; unsigned bestmask = 1; long cntbest = 0;
    int popc[1 << 14]; for (int m = 0; m < total; m++) popc[m] = __builtin_popcount(m);
    long cntlevel[16] = {0};
    for (int level = 1; level <= R; level++) {
        long c = 0; unsigned first = 0;
        for (unsigned m = 0; m < (unsigned)total; m++) {
            if (popc[m] != level) continue;
            int ok = 1;
            if (level > 1) for (int b = 0; b < R && ok; b++) if (m >> b & 1) if (!solv[m & ~(1u << b)]) ok = 0;
            if (ok) ok = (level == 1) ? 1 : set_solvable(m);
            if (ok) { solv[m] = 1; if (!c) first = m; c++; }
        }
        cntlevel[level] = c;
        if (!c) break;
        best = level; bestmask = first; cntbest = c;
    }
    printf("{\"r\":%d,\"T\":%d,\"f\":%d,\"signed\":%d,\"K\":%d,\"count_K_sets\":%ld,\"levels\":[", R, T, F, SIGNED, best, cntbest);
    for (int l = 1; l <= best + 1 && l <= R; l++) printf("%s%ld", l > 1 ? "," : "", cntlevel[l]);
    printf("],\"first_set\":[");
    int f1 = 1; for (int n = 0; n < R; n++) if (bestmask >> n & 1) { printf("%s%d", f1 ? "" : ",", n); f1 = 0; }
    printf("],\"nodes\":%llu", (unsigned long long)nodes);
    if (wantTree) {
        printf(",\"tree\":[");
        u32 a[16], b[16]; int na = 0, nb = 0;
        for (int n = 0; n < R; n++) if (bestmask >> n & 1) { u32 c = ((u32)n | (1u << 4) | ((u32)n << 8)) << 2; if (n == 1 % R) b[nb++] = c; else a[na++] = c; }
        qsort(a, na, 4, cmpu); qsort(b, nb, 4, cmpu);
        print_tree(a, na, 2, T); printf(","); print_tree(b, nb, 2, T); printf("]");
    }
    printf("}\n");
    return 0;
}
