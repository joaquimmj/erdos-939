/* Fincke-Pohst enumeration with centre:  all integer y in Z^r with (y-c)^T G (y-c) <= R (+eps),
   output those with a0 + A y >= 0 componentwise (A: m x r integers).
   stdin: r m ; G (r*r doubles) ; c (r doubles) ; R ; A (m*r longs) ; a0 (m longs).
   stdout: one surviving y per line; stderr: number of leaves visited. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define MX 40
int r, m; double G[MX][MX], q[MX][MX], c[MX], R; long A[200][MX], a0[200]; long y[MX]; long long leaves = 0;
long acc[MX+1][200];   /* partial line sums: acc[i] = a0 + sum_{j>=i} A[:,j] y_j */
void rec(int i, double rem) {
    /* x_i + sum_{j>i} q_ij x_j, x = y - c */
    double s = 0; for (int j = i+1; j < r; j++) s += q[i][j]*(y[j]-c[j]);
    double ctr = c[i] - s, w = sqrt(rem/q[i][i] + 1e-9);
    long lo = (long)ceil(ctr - w), hi = (long)floor(ctr + w);
    for (long v = lo; v <= hi; v++) {
        double d = v - ctr, nr = rem - q[i][i]*d*d;
        if (nr < -1e-7) continue;
        y[i] = v;
        for (int k = 0; k < m; k++) acc[i][k] = acc[i+1][k] + A[k][i]*v;
        if (i == 0) {
            leaves++; int ok = 1;
            for (int k = 0; k < m; k++) if (acc[0][k] < 0) { ok = 0; break; }
            if (ok) { for (int j = 0; j < r; j++) printf("%ld ", y[j]); printf("\n"); }
        } else rec(i-1, nr);
    }
}
int main() {
    if (scanf("%d %d", &r, &m) != 2) return 1;
    for (int i = 0; i < r; i++) for (int j = 0; j < r; j++) scanf("%lf", &G[i][j]);
    for (int i = 0; i < r; i++) scanf("%lf", &c[i]);
    scanf("%lf", &R);
    for (int k = 0; k < m; k++) for (int j = 0; j < r; j++) scanf("%ld", &A[k][j]);
    for (int k = 0; k < m; k++) scanf("%ld", &a0[k]);
    /* q: Q(x) = sum_i q_ii (x_i + sum_{j>i} q_ij x_j)^2 */
    for (int i = 0; i < r; i++) for (int j = 0; j < r; j++) q[i][j] = G[i][j];
    for (int i = 0; i < r; i++) {
        for (int j = i+1; j < r; j++) { q[j][i] = q[i][j]; q[i][j] = q[i][j]/q[i][i]; }
        for (int k = i+1; k < r; k++) for (int l = k; l < r; l++) q[k][l] -= q[k][i]*q[i][l];
    }
    for (int k = 0; k < m; k++) acc[r][k] = a0[k];
    rec(r-1, R + 1e-6);
    fprintf(stderr, "leaves %lld\n", leaves);
    return 0;
}
