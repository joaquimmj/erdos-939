/* modq: exhaustive F_p search of one four-term configuration in which some root pairs are replaced by monic
   quadratic factors IRREDUCIBLE over F_p (Galois-pair variants, see variants.py). Adapted from
   ../homotopy-k7/modp/modp3.c (same filters and exact rank test).  stdin per variant (one line, from variants.py):
     id d nf  factor*nf  term*4      factor = 'L v' (v != 0 fixed, v = 0 free) | 'Q mode c0'
     term = a k (factor e)*k
   Linear values: nonzero, pairwise distinct. Quadratics: irreducible, pairwise distinct (never share roots with
   linear ones). Quadratic value at T: (T-c0)^2 + s (T-c0) + n; mode 0: all (s,n); 1: s = 1 (n any) or (s,n) = (0,-g);
   2: (0,-g); g = least quadratic non-residue.  argv[1] = p (> d).
   Output: HIT (rank 3, all lambdas nonzero) / DEGEN lines, DONE id tuples hits. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef long long ll;
static int p, g, PW[64][64], PT[8], NR[64];
static struct { int d, nf, id, a[4], k[4], fac[4][8], ex[4][8], typ[8], fix[8], mode[8], c0[8];
                int lv[8], qs[8], qn[8]; ll ntup, nhit; } G;
static int md(ll x){ x %= p; return x < 0 ? x + p : x; }
static int inv(int x){ int r = 1, e = p - 2; ll b = x; while (e){ if (e & 1) r = (ll)r * b % p; b = b * b % p; e >>= 1; } return r; }
static int fval(int f, int T){
  if (G.typ[f] == 0) return md(T - G.lv[f]);
  int u = md(T - G.c0[f]); return md((ll)u*u + (ll)G.qs[f]*u + G.qn[f]);
}
static int det4(int M[4][4]){
  ll s = 0; static const int pr[6][2] = {{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}};
  for (int a = 0; a < 6; a++){ int i = pr[a][0], j = pr[a][1], k = pr[5-a][0], l = pr[5-a][1];
    ll m1 = (ll)M[0][i]*M[1][j] - (ll)M[0][j]*M[1][i], m2 = (ll)M[2][k]*M[3][l] - (ll)M[2][l]*M[3][k];
    s += ((a == 1 || a == 4) ? -1 : 1) * m1 * m2; }
  return md(s);
}
static void full_check(void){
  int d = G.d, R[32][4], piv[4] = {-1,-1,-1,-1}, rank = 0;
  for (int t = 0; t <= d; t++) for (int i = 0; i < 4; i++){
    ll v = PW[t][G.a[i]]; for (int j = 0; j < G.k[i]; j++) v = v * PW[fval(G.fac[i][j], t)][G.ex[i][j]] % p; R[t][i] = (int)v; }
  for (int c = 0; c < 4; c++){
    int r = -1; for (int t = rank; t <= d; t++) if (R[t][c]) { r = t; break; }
    if (r < 0) continue;
    for (int i = 0; i < 4; i++){ int tmp = R[r][i]; R[r][i] = R[rank][i]; R[rank][i] = tmp; }
    int iv = inv(R[rank][c]); for (int i = 0; i < 4; i++) R[rank][i] = (ll)R[rank][i] * iv % p;
    for (int t = 0; t <= d; t++) if (t != rank && R[t][c]){ int f = R[t][c]; for (int i = 0; i < 4; i++) R[t][i] = md(R[t][i] - (ll)f * R[rank][i]); }
    piv[c] = rank; rank++;
  }
  if (rank == 4) return;
  G.nhit++;
  int lam[4] = {0,0,0,0}, fc = -1;
  for (int c = 0; c < 4; c++) if (piv[c] < 0){ fc = c; break; }
  lam[fc] = 1; for (int c = 0; c < 4; c++) if (piv[c] >= 0) lam[c] = md(-(ll)R[piv[c]][fc]);
  int minimal = (rank == 3); for (int c = 0; c < 4; c++) if (!lam[c]) minimal = 0;
  printf("%s %d rank=%d fac", minimal ? "HIT" : "DEGEN", G.id, rank);
  for (int f = 0; f < G.nf; f++) if (G.typ[f] == 0) printf(" L%d", G.lv[f]); else printf(" Q(%d,%d,%d)", G.c0[f], G.qs[f], G.qn[f]);
  printf(" lam"); for (int c = 0; c < 4; c++) printf(" %d", lam[c]); printf("\n");
}
/* canonical t-coefficients of a quadratic, for distinctness */
static void qcoef(int f, int *b, int *c){ int c0 = G.c0[f], s = G.qs[f], n = G.qn[f];
  *b = md(s - 2LL*c0); *c = md((ll)c0*c0 - (ll)s*c0 + n); }
static void rec(int f, int col[8][4]){
  if (f == G.nf){
    G.ntup++;
    int M[4][4];
    for (int r = 0; r < 4; r++) for (int i = 0; i < 4; i++) M[r][i] = col[r][i];
    if (det4(M)) return;
    for (int r = 0; r < 4; r++) for (int i = 0; i < 4; i++) M[r][i] = col[4+r][i];
    if (det4(M)) return;
    full_check(); return;
  }
  int c2[8][4];
  /* candidate list */
  static int cs[8][2*64*64], cn[8][2*64*64]; int nc = 0;
  if (G.typ[f] == 0){
    if (G.fix[f]) { cs[f][nc] = md(G.fix[f]); nc++; }
    else for (int v = 1; v < p; v++) cs[f][nc++] = v;
  } else {
    for (int s = 0; s < p; s++) for (int n = 0; n < p; n++){
      if (!NR[md((ll)s*s - 4LL*n)]) continue;                       /* irreducible iff disc non-residue */
      if (G.mode[f] == 1 && !(s == 1 || (s == 0 && n == md(-g)))) continue;
      if (G.mode[f] == 2 && !(s == 0 && n == md(-g))) continue;
      cs[f][nc] = s; cn[f][nc] = n; nc++; }
  }
  for (int ci = 0; ci < nc; ci++){
    if (G.typ[f] == 0){
      int v = cs[f][ci], ok = 1;
      for (int y = 0; y < f; y++) if (G.typ[y] == 0 && G.lv[y] == v) ok = 0;
      if (!ok) continue; G.lv[f] = v;
    } else {
      G.qs[f] = cs[f][ci]; G.qn[f] = cn[f][ci];
      int b, c, ok = 1; qcoef(f, &b, &c);
      for (int y = 0; y < f; y++) if (G.typ[y] == 1){ int b2, c2_; qcoef(y, &b2, &c2_); if (b == b2 && c == c2_) ok = 0; }
      if (!ok) continue;
    }
    for (int r = 0; r < 8; r++) for (int i = 0; i < 4; i++) c2[r][i] = col[r][i];
    for (int i = 0; i < 4; i++) for (int j = 0; j < G.k[i]; j++) if (G.fac[i][j] == f){
      int e = G.ex[i][j]; for (int r = 0; r < 8; r++) c2[r][i] = (ll)c2[r][i] * PW[fval(f, PT[r])][e] % p; }
    rec(f + 1, c2);
  }
}
int main(int argc, char **argv){
  p = atoi(argv[1]);
  for (int x = 0; x < p; x++){ PW[x][0] = 1; for (int e = 1; e < 64; e++) PW[x][e] = PW[x][e-1] * x % p; }
  for (int x = 0; x < p; x++) NR[x] = 1; NR[0] = 0; for (int x = 1; x < p; x++) NR[(ll)x*x % p] = 0;
  for (g = 2; !NR[g]; g++);
  { int T[8] = {1, 2, 3, 5, 7 % p, 11 % p, 13 % p, p - 1}; for (int r = 0; r < 8; r++) PT[r] = T[r]; }
  char tok[8]; int id;
  while (scanf("%d", &id) == 1){
    if (scanf("%d %d", &G.d, &G.nf) != 2) return 1;
    for (int f = 0; f < G.nf; f++){
      if (scanf("%7s", tok) != 1) return 1;
      if (tok[0] == 'L'){ G.typ[f] = 0; if (scanf("%d", &G.fix[f]) != 1) return 1; }
      else { G.typ[f] = 1; if (scanf("%d %d", &G.mode[f], &G.c0[f]) != 2) return 1; G.c0[f] = md(G.c0[f]); }
    }
    for (int i = 0; i < 4; i++){ if (scanf("%d %d", &G.a[i], &G.k[i]) != 2) return 1;
      for (int j = 0; j < G.k[i]; j++) if (scanf("%d %d", &G.fac[i][j], &G.ex[i][j]) != 2) return 1; }
    G.id = id; G.ntup = G.nhit = 0;
    if (p <= G.d){ printf("SKIP p<=d %d\n", id); continue; }
    int bad = 0; for (int x = 0; x < G.nf; x++) for (int y = 0; y < x; y++)
      if (G.typ[x] == 0 && G.typ[y] == 0 && G.fix[x] && md(G.fix[x]) == md(G.fix[y])) bad = 1;
    int col[8][4];
    for (int r = 0; r < 8; r++) for (int i = 0; i < 4; i++) col[r][i] = PW[PT[r]][G.a[i]];
    if (!bad) rec(0, col);
    printf("DONE %d tuples=%lld hits=%lld\n", id, G.ntup, G.nhit); fflush(stdout);
  }
  return 0;
}
