/* Exhaustive F_p search for one four-term configuration (sum_i l_i t^a_i prod (t - rho_x)^e = 0).
   stdin, per config: id d L nfix fix_0..fix_{nfix-1}  then 4 x [a k (label e)*k]   (all integers)
   argv[1] = p.  Free labels (nfix..L-1) run over F_p^* minus fixed values, pairwise distinct.
   Filter: two 4x4 determinants at 4 evaluation points each; survivors checked at d+1 points (needs p > d).
   Output: HIT id rank roots... lambdas...   (rank 3 + all lambdas nonzero = minimal relation; else DEGEN). */
#include <stdio.h>
#include <stdlib.h>
typedef long long ll;
static int p; static int PW[64][64];  /* PW[x][e] = x^e mod p */
static int md(ll x){ x %= p; return x < 0 ? x + p : x; }
static int inv(int x){ int r = 1, e = p - 2; ll b = x; while (e){ if (e & 1) r = (ll)r * b % p; b = b * b % p; e >>= 1; } return r; }
static int det4(int M[4][4]){ /* rows = points, cols = terms */
  ll s = 0; static const int pr[6][2] = {{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}};
  for (int a = 0; a < 6; a++){ int i = pr[a][0], j = pr[a][1], k = pr[5-a][0], l = pr[5-a][1];
    ll m1 = (ll)M[0][i]*M[1][j] - (ll)M[0][j]*M[1][i], m2 = (ll)M[2][k]*M[3][l] - (ll)M[2][l]*M[3][k];
    int sg = (a == 1 || a == 4) ? -1 : 1; s += sg * m1 * m2; }
  return md(s);
}
int main(int argc, char **argv){
  p = atoi(argv[1]);
  for (int x = 0; x < p; x++){ PW[x][0] = 1; for (int e = 1; e < 64; e++) PW[x][e] = PW[x][e-1] * x % p; }
  int id;
  while (scanf("%d", &id) == 1){
    int d, L, nfix, fix[8], a[4], k[4], lab[4][8], ex[4][8], val[16];
    scanf("%d %d %d", &d, &L, &nfix); for (int i = 0; i < nfix; i++){ scanf("%d", &fix[i]); fix[i] = md(fix[i]); }
    for (int i = 0; i < 4; i++){ scanf("%d %d", &a[i], &k[i]); for (int j = 0; j < k[i]; j++) scanf("%d %d", &lab[i][j], &ex[i][j]); }
    if (p <= d){ printf("ERR p<=d %d\n", id); continue; }
    int T1[4] = {1, 2, 3, 5}, T2[4] = {7 % p, 11 % p, 13 % p, (p - 1)};
    for (int i = 0; i < nfix; i++) val[i] = fix[i];
    int nfree = L - nfix; ll ntup = 0, nhit = 0;
    int idx[16]; for (int i = 0; i < nfree; i++) idx[i] = 1;
    /* odometer over free values 1..p-1 */
    for (;;){
      int ok = 1;
      for (int i = 0; i < nfree && ok; i++){ val[nfix+i] = idx[i]; }
      for (int i = 0; i < L && ok; i++) for (int j = 0; j < i; j++) if (val[i] == val[j]) { ok = 0; break; }
      if (ok){
        ntup++;
        int M[4][4], pass = 1;
        for (int rep = 0; rep < 2 && pass; rep++){
          int *T = rep ? T2 : T1;
          for (int r = 0; r < 4; r++){ int t = T[r];
            for (int i = 0; i < 4; i++){ ll v = PW[t][a[i]]; for (int j = 0; j < k[i]; j++) v = v * PW[md(t - val[lab[i][j]])][ex[i][j]] % p; M[r][i] = (int)v; } }
          if (det4(M)) pass = 0;
        }
        if (pass){ /* full check at points 0..d */
          int A[32][4];
          for (int t = 0; t <= d; t++) for (int i = 0; i < 4; i++){ ll v = PW[t][a[i]]; for (int j = 0; j < k[i]; j++) v = v * PW[md(t - val[lab[i][j]])][ex[i][j]] % p; A[t][i] = (int)v; }
          /* row reduce (d+1) x 4 */
          int piv[4] = {-1,-1,-1,-1}, rank = 0, R[32][4];
          for (int t = 0; t <= d; t++) for (int i = 0; i < 4; i++) R[t][i] = A[t][i];
          for (int c = 0; c < 4 && rank <= d; c++){
            int r = -1; for (int t = rank; t <= d; t++) if (R[t][c]) { r = t; break; }
            if (r < 0) continue;
            for (int i = 0; i < 4; i++){ int tmp = R[r][i]; R[r][i] = R[rank][i]; R[rank][i] = tmp; }
            int iv = inv(R[rank][c]); for (int i = 0; i < 4; i++) R[rank][i] = (ll)R[rank][i] * iv % p;
            for (int t = 0; t <= d; t++) if (t != rank && R[t][c]){ int f = R[t][c]; for (int i = 0; i < 4; i++) R[t][i] = md(R[t][i] - (ll)f * R[rank][i]); }
            piv[c] = rank; rank++;
          }
          if (rank < 4){
            nhit++;
            int lam[4] = {0,0,0,0}, freec = -1;
            for (int c = 0; c < 4; c++) if (piv[c] < 0){ freec = c; break; }
            lam[freec] = 1; for (int c = 0; c < 4; c++) if (piv[c] >= 0) lam[c] = md(-(ll)R[piv[c]][freec]);
            int minimal = (rank == 3); for (int c = 0; c < 4; c++) if (!lam[c]) minimal = 0;
            printf("%s %d rank=%d roots", minimal ? "HIT" : "DEGEN", id, rank);
            for (int i = 0; i < L; i++) printf(" %d", val[i]);
            printf(" lam"); for (int c = 0; c < 4; c++) printf(" %d", lam[c]); printf("\n");
          }
        }
      }
      int i = 0; while (i < nfree && ++idx[i] == p){ idx[i] = 1; i++; }
      if (i == nfree) break;
    }
    printf("DONE %d tuples=%lld hits=%lld\n", id, ntup, nhit); fflush(stdout);
  }
  return 0;
}
