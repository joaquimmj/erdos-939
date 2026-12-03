/* Family F (r=5), fast exhaustive search, C version of famF.py:
     (Y-X)^5 + (X+Y)^5 + 8 Y^5 = 10 Y (X^2+Y^2)^2,  0 < X < Y, gcd(X,Y)=1, X+Y odd.
   Solution iff n = X^2+Y^2 has every prime exponent >= 3 (5^2 suffices), v2(Y) >= 4,
   v5(Y) in {0} u [4,inf) with [v5(Y) >= 4 or 25 | n], Y/(2^v2 5^v5) 5-powerful.
   Enumeration of cube-full n <= N = 2T^2 (primes 1 mod 4) with all primitive Gaussian reps, split as
     S   : all primes of n <= B  (B^6 >= N, so n has at most one prime > B)
     L   : n = m p^e, p > B prime in [pa,pb), m from primes <= B, (m,e) != (1,3)
     DIV : n = p^3, p > B : Y = |s(s^2-3t^2)|, s | Y, enumerated from the (few) admissible Y.
   usage: famFc T [parts=SLD] [pa pb]     TEST=1 env: admissible := (Y%16==0), prints every such rep "R X Y". */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
typedef __int128 i128; typedef long long ll; typedef unsigned long long u64; typedef unsigned __int128 u128;
typedef struct { ll re, im; } gz;
static u64 T, B; static i128 N; static int TEST = 0;
static u64 cnt_rep = 0, cnt_16 = 0, nsol = 0;
static u64 *P5; static int nP5 = 0, capP5 = 0;

static gz gmul(gz a, gz b) { gz r; r.re = (ll)((i128)a.re*b.re - (i128)a.im*b.im); r.im = (ll)((i128)a.re*b.im + (i128)a.im*b.re); return r; }
static gz gpow(gz a, int e) { gz r = {1, 0}; while (e--) r = gmul(r, a); return r; }
static gz gconj(gz a) { gz r = {a.re, -a.im}; return r; }
static u64 isqrt64(u128 n) { u64 x = (u64)sqrtl((long double)n); while ((u128)x*x > n) x--; while ((u128)(x+1)*(x+1) <= n) x++; return x; }
static u64 iroot(i128 n, int k) { u64 x = (u64)powl((long double)n, 1.0L/k); for (;;) { i128 p = 1; for (int i = 0; i < k; i++) p *= (x+1); if (p <= n) x++; else break; }
  for (;;) { i128 p = 1; for (int i = 0; i < k; i++) p *= x; if (p > n) x--; else break; } return x; }
static u64 mulmod(u64 a, u64 b, u64 m) { return (u64)((u128)a*b % m); }
static u64 powmod(u64 a, u64 e, u64 m) { u64 r = 1; a %= m; while (e) { if (e & 1) r = mulmod(r, a, m); a = mulmod(a, a, m); e >>= 1; } return r; }
static int isprime64(u64 n) { if (n < 2) return 0; static const u64 bs[] = {2,3,5,7,11,13,17,19,23,29,31,37};
  for (int i = 0; i < 12; i++) { if (n % bs[i] == 0) return n == bs[i]; }
  u64 d = n-1; int s = 0; while (!(d & 1)) { d >>= 1; s++; }
  for (int i = 0; i < 12; i++) { u64 x = powmod(bs[i], d, n); if (x == 1 || x == n-1) continue; int ok = 0;
    for (int r = 1; r < s; r++) { x = mulmod(x, x, n); if (x == n-1) { ok = 1; break; } } if (!ok) return 0; } return 1; }
static gz gauss_prime(u64 p) { u64 c = 2; while (powmod(c, (p-1)/2, p) != p-1) c++; u64 x = powmod(c, (p-1)/4, p), a = p, b = x;
  while ((u128)b*b > p) { u64 t = a % b; a = b; b = t; } u64 r = isqrt64(p - (u128)b*b); if ((u128)b*b + (u128)r*r != p) { fprintf(stderr, "gauss fail %llu\n", p); exit(1); }
  gz g = {(ll)b, (ll)r}; return g; }
static u64 *primes_upto(u64 b, int *cnt) { char *s = calloc(b+1, 1); u64 *ps = malloc(sizeof(u64)*(b/2+10)); int k = 0;
  for (u64 i = 2; i <= b; i++) if (!s[i]) { ps[k++] = i; for (u64 j = i*i; j <= b; j += i) s[j] = 1; } free(s); *cnt = k; return ps; }

static int admissible(u64 Y, int has25) {
  if (TEST) return Y % 16 == 0;
  int v2 = __builtin_ctzll(Y); if (v2 < 4) return 0; u64 m = Y >> v2; int v5 = 0; while (m % 5 == 0) { m /= 5; v5++; }
  if (v5 > 0 && v5 < 4) return 0; if (v5 == 0 && !has25) return 0;
  int lo = 0, hi = nP5 - 1; while (lo <= hi) { int mid = (lo+hi)/2; if (P5[mid] == m) return 1; if (P5[mid] < m) lo = mid+1; else hi = mid-1; } return 0; }
static void report(u64 X, u64 Y, const char *src) {
  if (TEST) { printf("R %llu %llu\n", X, Y); return; }
  nsol++; printf("SOLUTION X=%llu Y=%llu (%s)\n", X, Y, src); fflush(stdout); }
static u64 *A4, *A0; static int nA4 = 0, nA0 = 0; static double expd[32];
static int ub(u64 *a, int n, long double v) { int lo = 0, hi = n; while (lo < hi) { int m = (lo+hi)/2; if ((long double)a[m] <= v) lo = m+1; else hi = m; } return lo; }
static double dens(u64 *a, int n, u64 Y) { const long double k = 1.5L; return (ub(a, n, Y*k) - ub(a, n, Y/k)) / ((double)Y * (double)(k - 1/k)); }
static inline void check(gz z, int has25) {
  u64 x = z.re < 0 ? -z.re : z.re, y = z.im < 0 ? -z.im : z.im; u64 X = x < y ? x : y, Y = x < y ? y : x;
  if (Y > T || X == 0) return; cnt_rep++;
  if (!TEST && (cnt_rep & 15) == 0) { double w = dens(A4, nA4, Y) + (has25 ? dens(A0, nA0, Y) : 0); expd[(int)log10((double)Y)] += 16*w; }
  if (Y % 16) return; cnt_16++;
  if (admissible(Y, has25)) report(X, Y, "enum"); }

/* small primes = 1 mod 4 up to B */
static u64 *SP; static gz *SG; static int nSP;
/* M list for L part */
static u64 *Mv; static int *Moff, *Mcnt, *M25; static gz *Mrep; static int nM = 0, capM = 0, nMrep = 0, capMrep = 0; static i128 Mmax;
static int MODE; /* 0 = S enumeration (check), 1 = build M list */
static void rec(int i, i128 n, gz *zs, int k, int has25) {
  if (MODE == 0 && n > 1) for (int a = 0; a < k; a++) check(zs[a], has25);
  if (MODE == 1) { if (nM == capM) { capM = capM ? 2*capM : 1024; Mv = realloc(Mv, 8*capM); Moff = realloc(Moff, 4*capM); Mcnt = realloc(Mcnt, 4*capM); M25 = realloc(M25, 4*capM); }
    while (nMrep + k > capMrep) { capMrep = capMrep ? 2*capMrep : 4096; Mrep = realloc(Mrep, sizeof(gz)*capMrep); }
    Mv[nM] = (u64)n; Moff[nM] = nMrep; Mcnt[nM] = k; M25[nM] = has25; memcpy(Mrep + nMrep, zs, sizeof(gz)*k); nMrep += k; nM++; }
  i128 lim = MODE == 1 ? Mmax : N;
  gz *nz = malloc(sizeof(gz) * 2 * k);
  for (int j = i; j < nSP; j++) { u64 p = SP[j]; int emin = p == 5 ? 2 : 3; i128 pe = 1; for (int t = 0; t < emin; t++) pe *= p;
    if (pe > lim / n) break;
    for (int e = emin; pe <= lim / n; e++, pe *= p) { gz pi = gpow(SG[j], e); int nk;
      if (n == 1) { nz[0] = pi; nk = 1; } else { gz pc = gconj(pi); for (int a = 0; a < k; a++) { nz[a] = gmul(zs[a], pi); nz[k+a] = gmul(zs[a], pc); } nk = 2*k; }
      rec(j+1, n*pe, nz, nk, has25 || p == 5); } }
  free(nz); }

static void P5rec(u64 *ps, int np, int i, u64 m) {
  if (nP5 == capP5) { capP5 = capP5 ? 2*capP5 : 1024; P5 = realloc(P5, 8*capP5); } P5[nP5++] = m;
  for (int j = i; j < np; j++) { u128 q = (u128)m; for (int t = 0; t < 5; t++) q *= ps[j]; if (q > T) break;
    for (; q <= T; q *= ps[j]) P5rec(ps, np, j+1, (u64)q); } }
static int cmpu(const void *a, const void *b) { u64 x = *(u64*)a, y = *(u64*)b; return x < y ? -1 : x > y; }

/* DIV part for one Y */
static u64 cnt_div = 0;
static void divpart(u64 Y) {
  /* factor Y by trial division (Y is 2^a 5^b * 5-powerful, or small in TEST) */
  u64 pf[64]; int ex[64], nf = 0; u64 m = Y;
  for (u64 p = 2; p*p <= m; p++) if (m % p == 0) { pf[nf] = p; ex[nf] = 0; while (m % p == 0) { m /= p; ex[nf]++; } nf++; }
  if (m > 1) { pf[nf] = m; ex[nf++] = 1; }
  int idx[64] = {0}; u64 s = 1;
  for (;;) { /* divisor s */
    for (int sg = -1; sg <= 1; sg += 2) { i128 num = (i128)s*s - (i128)sg*(i128)(Y/s);
      if (num < 0 || num % 3) continue; i128 t2 = num/3; u64 t = isqrt64((u128)t2); if ((i128)t*t != t2 || t == 0) continue;
      i128 Xp = (i128)t * (3*(i128)s*s - (i128)t*t); if (Xp < 0) Xp = -Xp; if (Xp == 0 || Xp >= Y) continue;
      u64 X = (u64)Xp; i128 p = (i128)s*s + (i128)t*t; if (p <= B || p > ((i128)1 << 62)) continue;
      if (!isprime64((u64)p)) continue; cnt_div++;
      if ((i128)X*X + (i128)Y*Y != p*p*p) { fprintf(stderr, "div bug\n"); exit(1); }
      report(X, Y, "div"); }
    int k = 0; while (k < nf) { if (idx[k] < ex[k]) { idx[k]++; s *= pf[k]; break; } for (int t = 0; t < ex[k]; t++) s /= pf[k]; idx[k] = 0; k++; }
    if (k == nf) break; } }

int main(int argc, char **argv) {
  TEST = getenv("TEST") != NULL; T = (u64)strtold(argv[1], NULL); const char *parts = argc > 2 ? argv[2] : "SLD";
  N = 2*(i128)T*T; B = iroot(N, 6); { i128 b6 = 1; for (int t = 0; t < 6; t++) b6 *= B; if (b6 < N) B++; }
  u64 PmaxL = iroot(N/25, 3); { u64 q = iroot(N, 4); if (q > PmaxL) PmaxL = q; }
  if (!strchr(parts, 'D')) PmaxL = iroot(N, 3);   /* without DIV, n = p^3 is enumerated directly */
  u64 pa = argc > 3 ? (u64)strtold(argv[3], NULL) : 0, pb = argc > 4 ? (u64)strtold(argv[4], NULL) : PmaxL + 1;
  time_t t0 = time(NULL);
  int np; u64 *ps = primes_upto(B + 10, &np); SP = malloc(8*np); SG = malloc(sizeof(gz)*np); nSP = 0;
  for (int i = 0; i < np; i++) if (ps[i] <= B && ps[i] % 4 == 1) { SP[nSP] = ps[i]; SG[nSP] = gauss_prime(ps[i]); nSP++; }
  { int n5; u64 *p5 = primes_upto(iroot(T, 5) + 2, &n5); u64 *q = malloc(8*n5); int k = 0; for (int i = 0; i < n5; i++) if (p5[i] != 2 && p5[i] != 5) q[k++] = p5[i];
    P5rec(q, k, 0, 1); qsort(P5, nP5, 8, cmpu); }
  for (int pass = 0; pass < 2; pass++) for (int i = 0; i < nP5; i++) for (u128 y2 = 16; y2 * P5[i] <= T; y2 *= 2) for (u128 y5 = pass ? 625 : 1; y2 * y5 * P5[i] <= T; y5 *= 5) {
    if (!pass && y5 > 1) break; u64 **A = pass ? &A4 : &A0; int *nA = pass ? &nA4 : &nA0; *A = realloc(*A, 8*(*nA+1)); (*A)[(*nA)++] = (u64)(y2*y5*P5[i]); }
  qsort(A4, nA4, 8, cmpu); qsort(A0, nA0, 8, cmpu);
  fprintf(stderr, "T=%.4Lg B=%llu nSP=%d PmaxL=%llu nP5=%d parts=%s range=[%llu,%llu)\n", (long double)T, B, nSP, PmaxL, nP5, parts, pa, pb);
  gz one = {1, 0};
  if (strchr(parts, 'S')) { MODE = 0; rec(0, 1, &one, 1, 0); fprintf(stderr, "S done reps=%llu t=%lds\n", cnt_rep, time(NULL)-t0); }
  if (strchr(parts, 'L')) {
    MODE = 1; Mmax = N / ((i128)(B+1)*(B+1)*(B+1)); rec(0, 1, &one, 1, 0);
    /* sort M by value (index sort) */
    int *ord = malloc(4*nM); for (int i = 0; i < nM; i++) ord[i] = i;
    for (int i = 1; i < nM; i++) { int x = ord[i], j = i-1; while (j >= 0 && Mv[ord[j]] > Mv[x]) { ord[j+1] = ord[j]; j--; } ord[j+1] = x; }
    fprintf(stderr, "M list: %d values, %d reps, Mmax=%llu\n", nM, nMrep, (u64)Mmax);
    u64 lo = pa > B ? pa : B+1, hi = pb < PmaxL+1 ? pb : PmaxL+1; u64 sq = isqrt64(hi) + 1; int nb; u64 *bp = primes_upto(sq, &nb);
    const u64 SEG = 1 << 24; char *sv = malloc(SEG); u64 nlp = 0;
    for (u64 s0 = lo; s0 < hi; s0 += SEG) { u64 s1 = s0 + SEG < hi ? s0 + SEG : hi; memset(sv, 0, s1 - s0);
      for (int i = 0; i < nb; i++) { u64 p = bp[i]; if (p*p >= s1) break; u64 st = (s0 + p - 1)/p*p; if (st < p*p) st = p*p; for (u64 j = st; j < s1; j += p) sv[j - s0] = 1; }
      for (u64 p = s0 | 1; p < s1; p += 2) { if (sv[p - s0] || p % 4 != 1) continue; nlp++;
        gz g = gauss_prime(p); i128 pe = (i128)p*p*p;
        for (int e = 3; ; e++, pe *= p) { gz pi = gpow(g, e), pc = gconj(pi);
          for (int oi = 0; oi < nM; oi++) { int mi = ord[oi]; if ((i128)Mv[mi] > N / pe) break;
            if (Mv[mi] == 1) { if (e != 3 || !strchr(parts, 'D')) check(pi, 0); continue; }
            gz *zs = Mrep + Moff[mi]; for (int a = 0; a < Mcnt[mi]; a++) { check(gmul(zs[a], pi), M25[mi]); check(gmul(zs[a], pc), M25[mi]); } }
          if (pe > N / p) break; } } }
    fprintf(stderr, "L done large primes=%llu reps=%llu t=%lds\n", nlp, cnt_rep, time(NULL)-t0); }
  if (strchr(parts, 'D')) { u64 nY = 0;
    if (TEST) { for (u64 Y = 16; Y <= T; Y += 16) { divpart(Y); nY++; } }
    else for (int i = 0; i < nP5; i++) for (u128 y2 = 16; y2 * P5[i] <= T; y2 *= 2) for (u128 y5 = 625; y2 * y5 * P5[i] <= T; y5 *= 5) { divpart((u64)(y2*y5*P5[i])); nY++; }
    fprintf(stderr, "D done Y tested=%llu hits(p^3 reps)=%llu t=%lds\n", nY, cnt_div, time(NULL)-t0); }
  { double tot = 0; printf("EXPECTED(heuristic, enum parts only) per decade of Y:"); for (int d = 0; d < 32; d++) if (expd[d] > 0) { printf(" %d:%.4f", d, expd[d]); tot += expd[d]; } printf("  total %.4f\n", tot); }
  fprintf(stderr, "T=%.4Lg reps=%llu (Y%%16==0: %llu) solutions=%llu time=%lds\n", (long double)T, cnt_rep, cnt_16, nsol, time(NULL)-t0);
  printf("DONE T=%.6Lg parts=%s range=[%llu,%llu) reps=%llu rep16=%llu divhits=%llu solutions=%llu time=%lds\n", (long double)T, parts, pa, pb, cnt_rep, cnt_16, cnt_div, nsol, time(NULL)-t0);
  return 0; }
