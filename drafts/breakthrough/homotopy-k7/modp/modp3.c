/* modp3: env COLL=1 lets free labels take any value of F_p (0 and coincidences allowed: a rational identity whose
   roots collide mod p still reduces to an F_p-point), prints only rank-3 relations in that mode.
   Exhaustive F_p search for one four-term configuration sum_i l_i t^a_i prod_x (t - rho_x)^e_ix = 0 (recursive version
   of modp.c, same input/output). stdin per config: id d L nfix fix_0..  then 4 x [a k (label e)*k]; argv[1] = p.
   Free labels nfix..L-1 run over F_p^* minus earlier values (all labels pairwise distinct, nonzero).
   Filter: 4x4 determinants at points {1,2,3,5} and {7,11,13,-1}; survivors: exact rank at points 0..d (needs p > d).
   Output: HIT (rank 3, all lambdas nonzero) / DEGEN (anything else rank < 4), roots, lambdas; DONE id tuples hits. */
#include <stdio.h>
#include <stdlib.h>
typedef long long ll;
static int COLL, p, PW[64][64], PT[8];
static struct { int d, L, nfix, id, a[4], k[4], lab[4][8], ex[4][8], val[16], nt[16], ti[16][4], te[16][4]; ll ntup, nhit; } G;
static int md(ll x){ x %= p; return x < 0 ? x + p : x; }
static int inv(int x){ int r = 1, e = p - 2; ll b = x; while (e){ if (e & 1) r = (ll)r * b % p; b = b * b % p; e >>= 1; } return r; }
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
    ll v = PW[t][G.a[i]]; for (int j = 0; j < G.k[i]; j++) v = v * PW[md(t - G.val[G.lab[i][j]])][G.ex[i][j]] % p; R[t][i] = (int)v; }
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
  if (COLL && rank < 3) return;   /* collision mode: print only rank-3 relations (minimal ones, below) */
  int lam[4] = {0,0,0,0}, fc = -1;
  for (int c = 0; c < 4; c++) if (piv[c] < 0){ fc = c; break; }
  lam[fc] = 1; for (int c = 0; c < 4; c++) if (piv[c] >= 0) lam[c] = md(-(ll)R[piv[c]][fc]);
  int minimal = (rank == 3); for (int c = 0; c < 4; c++) if (!lam[c]) minimal = 0;
  if (COLL && !minimal) return;   /* non-minimal rank-3 collisions flood the output (3.4 GB for K8 ex2) */
  printf("%s %d rank=%d roots", minimal ? "HIT" : "DEGEN", G.id, rank);
  for (int i = 0; i < G.L; i++) printf(" %d", G.val[i]);
  printf(" lam"); for (int c = 0; c < 4; c++) printf(" %d", lam[c]); printf("\n");
}
static void rec(int x, int col[8][4]){
  if (x == G.L){
    G.ntup++;
    int M[4][4];
    for (int r = 0; r < 4; r++) for (int i = 0; i < 4; i++) M[r][i] = col[r][i];
    if (det4(M)) return;
    for (int r = 0; r < 4; r++) for (int i = 0; i < 4; i++) M[r][i] = col[4+r][i];
    if (det4(M)) return;
    full_check(); return;
  }
  int c2[8][4];
  for (int v = COLL ? 0 : 1; v < p; v++){
    int ok = 1; if (!COLL) for (int y = 0; y < x; y++) if (G.val[y] == v){ ok = 0; break; }
    if (!ok) continue;
    G.val[x] = v;
    for (int r = 0; r < 8; r++) for (int i = 0; i < 4; i++) c2[r][i] = col[r][i];
    for (int m = 0; m < G.nt[x]; m++){ int i = G.ti[x][m], e = G.te[x][m];
      for (int r = 0; r < 8; r++) c2[r][i] = (ll)c2[r][i] * PW[md(PT[r] - v)][e] % p; }
    rec(x + 1, c2);
  }
}
int main(int argc, char **argv){
  p = atoi(argv[1]); COLL = getenv("COLL") != NULL;
  for (int x = 0; x < p; x++){ PW[x][0] = 1; for (int e = 1; e < 64; e++) PW[x][e] = PW[x][e-1] * x % p; }
  { int T[8] = {1, 2, 3, 5, 7 % p, 11 % p, 13 % p, p - 1}; for (int r = 0; r < 8; r++) PT[r] = T[r]; }
  int id;
  while (scanf("%d", &id) == 1){
    int d, L, nfix, fix[8];
    if (scanf("%d %d %d", &d, &L, &nfix) != 3) return 1;
    for (int i = 0; i < nfix; i++){ if (scanf("%d", &fix[i]) != 1) return 1; fix[i] = md(fix[i]); }
    for (int i = 0; i < 4; i++){ if (scanf("%d %d", &G.a[i], &G.k[i]) != 2) return 1;
      for (int j = 0; j < G.k[i]; j++) if (scanf("%d %d", &G.lab[i][j], &G.ex[i][j]) != 2) return 1; }
    if (p <= d){ printf("ERR p<=d %d\n", id); continue; }
    G.d = d; G.L = L; G.nfix = nfix; G.id = id; G.ntup = G.nhit = 0;
    for (int x = 0; x < L; x++) G.nt[x] = 0;
    for (int i = 0; i < 4; i++) for (int j = 0; j < G.k[i]; j++){ int x = G.lab[i][j]; G.ti[x][G.nt[x]] = i; G.te[x][G.nt[x]] = G.ex[i][j]; G.nt[x]++; }
    int col[8][4];
    for (int r = 0; r < 8; r++) for (int i = 0; i < 4; i++) col[r][i] = PW[PT[r]][G.a[i]];
    for (int x = 0; x < nfix; x++){ G.val[x] = fix[x];
      for (int m = 0; m < G.nt[x]; m++){ int i = G.ti[x][m]; for (int r = 0; r < 8; r++) col[r][i] = (ll)col[r][i] * PW[md(PT[r] - fix[x])][G.te[x][m]] % p; } }
    int bad = 0; for (int x = 0; x < nfix; x++) for (int y = 0; y < x; y++) if (G.val[x] == G.val[y]) bad = 1;
    if (!bad) rec(nfix, col);
    printf("DONE %d tuples=%lld hits=%lld\n", id, G.ntup, G.nhit); fflush(stdout);
  }
  return 0;
}
