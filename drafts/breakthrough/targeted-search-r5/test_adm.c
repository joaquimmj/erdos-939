/* unit test of admissible() and of the DIV-part Y list against a python reference (see test_famFc.sh) */
#define main famf_main
#include "famFc.c"
#undef main
int main(int argc, char **argv) { T = (u64)strtold(argv[1], NULL);
  int n5; u64 *p5 = primes_upto(iroot(T, 5) + 2, &n5); u64 *q = malloc(8*n5); int k = 0; for (int i = 0; i < n5; i++) if (p5[i] != 2 && p5[i] != 5) q[k++] = p5[i];
  P5rec(q, k, 0, 1); qsort(P5, nP5, 8, cmpu);
  u64 Y; int h; while (scanf("%llu %d", &Y, &h) == 2) printf("%llu %d %d\n", Y, h, admissible(Y, h));
  return 0; }
