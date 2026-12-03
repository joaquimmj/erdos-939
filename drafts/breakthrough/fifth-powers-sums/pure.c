/* Exhaustive: (r=5) x^5+y^5+z^5 = w, x<=y<=z<=N, gcd(x,y,z)=1, w 5-powerful;  (r=4, mode 4) x^4+y^4 = w, x<y<=N, gcd=1, w 4-powerful.
   Test: divide out primes < 1000 (exponent must be >= r); cofactor c < 1000^(2r) can hold at most one prime (> 1000), so
   w passes iff c == 1 or c is a perfect k-th power, k >= r, of an integer (then checked by verify.py).  N^5*3 < 2^127. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
typedef unsigned __int128 u128;
static int P[200], np;
static unsigned long long g(unsigned long long a, unsigned long long b){while(b){unsigned long long t=a%b;a=b;b=t;}return a;}
static int isperfpow(u128 c, int r){ /* c = t^k for some k >= r */
  for (int k = r; (1ULL<<k) <= 0 || k < 128; k++) {
    double t = pow((double)c, 1.0/k); if (t < 1.5) break;
    for (long long s = (long long)t - 1; s <= (long long)t + 1; s++) { if (s < 2) continue;
      u128 v = 1; int ok = 1; for (int i = 0; i < k; i++) { if (v > c / (u128)s) { ok = 0; break; } v *= s; }
      if (ok && v == c) return 1; } }
  return 0; }
static int rfull(u128 w, int r){
  for (int i = 0; i < np; i++) { unsigned p = P[i]; if ((unsigned long long)(w % p)) continue;
    int e = 0; while (w % p == 0) { w /= p; e++; } if (e < r) return 0; if (w == 1) return 1; }
  return w == 1 || isperfpow(w, r); }
static void pr(u128 w){ char b[50]; int i = 49; b[i] = 0; do { b[--i] = '0' + (int)(w % 10); w /= 10; } while (w); printf("%s", b+i); }
int main(int argc, char **argv){
  int r = atoi(argv[1]); long N = atol(argv[2]); long N0 = argc > 3 ? atol(argv[3]) : 1;
  for (int p = 2; p < 1000; p++) { int q = 1; for (int d = 2; d*d <= p; d++) if (p % d == 0) q = 0; if (q) P[np++] = p; }
  long long tested = 0, hits = 0;
  if (r == 0) { /* self-check of rfull */
    u128 k = (u128)2187*62748517; u128 a = 1009ULL*1009*1009*1009*1009; u128 b = 1000003ULL*1000003; b = b*b*1000003ULL;  /* 3^7*13^7 ; 1009^5 ; prime^5 (1e30) */
    int ok = rfull(k,5) && rfull(a*32,5) && rfull(b,5) && rfull(b*32,5) && !rfull(k*1009,5) && !rfull(a*16,5) && !rfull(b*7,5) && !rfull(b/1000003ULL*16,5)
             && rfull((u128)625*1009*1009*1009*1009,4) && !rfull((u128)625*1009*1009*1009,4);
    printf("SELFTEST %s\n", ok ? "OK" : "FAIL"); return !ok; }
  if (r == 5) {
    u128 *f = malloc((N+1)*sizeof(u128)); for (long i = 0; i <= N; i++) { u128 t = i; f[i] = t*t*t*t*t; }
    for (long z = N0; z <= N; z++) for (long y = 1; y <= z; y++) { unsigned long long gyz = g(y, z); u128 s = f[y] + f[z];
      for (long x = 1; x <= y; x++) { if (gyz > 1 && g(gyz, x) > 1) continue; tested++;
        u128 w = s + f[x]; if (rfull(w, 5)) { hits++; printf("HIT %ld %ld %ld ", x, y, z); pr(w); printf("\n"); fflush(stdout); } } }
  } else {
    for (long y = N0; y <= N; y++) { u128 y4 = (u128)y*y*y*y;
      for (long x = 1; x < y; x++) { if (((x ^ y) & 1) == 0) continue;  /* both odd: v2(w)=1 */
        if (g(x, y) > 1) continue; tested++; u128 w = (u128)x*x*x*x + y4;
        if (rfull(w, 4)) { hits++; printf("HIT %ld %ld ", x, y); pr(w); printf("\n"); fflush(stdout); } } }
  }
  printf("DONE r=%d N0=%ld N=%ld tested=%lld hits=%lld\n", r, N0, N, tested, hits); return 0; }
