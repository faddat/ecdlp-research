#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef unsigned __int128 u128;
static const uint64_t R = 16167500764567ULL;
static inline uint64_t splitmix64(uint64_t x) {
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}
static inline uint64_t hash_h(uint64_t v, uint64_t J) {
    return (uint64_t)(((u128)splitmix64(v) * J) >> 64);
}
int main(int argc, char **argv) {
    uint64_t J = strtoull(argv[1], 0, 10);
    uint64_t N = strtoull(argv[2], 0, 10);
    uint64_t seed = strtoull(argv[3], 0, 10);
    uint64_t m = splitmix64(seed * 31 + 7) | 1;
    uint64_t delta[4096];
    for (uint64_t h = 0; h < J; h++) delta[h] = ((u128)(h + 1) * m) % R;
    unsigned long long hm = 0, hm_neg = 0, neg = 0;
    uint64_t x = splitmix64(seed);
    for (uint64_t i = 0; i < N; i++) {
        x = splitmix64(x) % (R - 2) + 1;              /* fresh random state k_{i-2} */
        uint64_t h1 = hash_h(x, J);
        uint64_t T = (uint64_t)(((u128)x + delta[h1]) % R);
        uint64_t y = (T <= R/2) ? T : R - T;          /* k_{i-1} */
        uint64_t h2 = hash_h(y, J);
        hm += (h2 == h1);
        int sg = (T <= R/2); neg += sg; hm_neg += (h2 == h1) & sg;
    }
    printf("J=%llu N=%llu P(hmatch)=%.6g (1/J=%.6g) P(sigma=+)=%.4f P(hmatch&sigma=-)=%.6g (1/2J=%.6g)\n",
        (unsigned long long)J, (unsigned long long)N, (double)hm/N, 1.0/J,
        (double)neg/N, (double)hm_neg/N, 1.0/(2*J));
    return 0;
}
