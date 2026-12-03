# Generalised-Fermat shapes: what was computed and what it shows

Angle: an r-powerful number is a "shape" times a power, so r = 4 / r = 5 solutions are primitive solutions of
generalised Fermat equations whose coefficients are bounded shapes. No solution found; no theorem beyond
"complete in the box" statements. Rigor labels are as in the task (proved / exact / heuristic).

## 1. r = 4 as genus-1 quartics  A x^4 + B y^4 = D w^2   (`r4_quartic.py`, `run_quartic.py`)

Every coprime r = 4 solution a + b = c is uniquely a = A x^4, b = B y^4, c = D w^2 with A, B fourth-power-free,
D squarefree, gcd(x, y) = 1, rad(A) | x, rad(B) | y, D | w and w powerful. (x : y : w) maps to
E_k : Y^2 = X^3 + kX, k = D^2 A B, landing in the 2-descent coset delta^{-1}(DA).

Run: A, B <= 40 (fourth-power-free, coprime), D <= 80 squarefree, every point of canonical height <= 300.
File `q_A40_D80_H300.jsonl` (12,974 triples):

| status | count | meaning |
|---|---|---|
| L | 12,246 | local obstruction with the radical constraints at some p dividing 2ABD (exact, mod p / mod 32 + Hensel) |
| empty | 173 | DA not in the 2-descent image: no point at all (proved for 168; 5 with rank not proved: conditional) |
| finite | 24 | rank 0, torsion checked: no solution (proved) |
| search | 531 | rank 1 (275), 2 (213), 3 (43): all points up to height 300 checked |

In the 531 positive-rank classes: 42,087 points of C, 1,423 with the radical/coprimality conditions,
143 with also D | w, **none with w powerful**; one 76-digit w (A = 1, B = 34, D = 1) undecided (not factored).
Mordell-Weil sieve with the local radical conditions (`sieve.py`, 85 of the 531 classes): 1 class fully excluded
(A = 1, B = 36, D = 73, proved given the saturated basis), 75 survive, 9 too large. The sieve is weak by nature:
"w powerful" is not a condition at any fixed prime, so it cannot be sieved.

The genus-3 kernel version A x^4 + B y^4 = C z^4 (`gf_r4.py`, and the read-only post-processing `postproc_f4.py`
of the sibling r4-attack run) is the one that can give per-triple finiteness proofs; its numbers are in
../r4-attack (933 excluded, 636 open for K <= 100, before the radical-local test).

**Why the genus-1 route cannot give infinitely many solutions (heuristic, standard):** on a rank-r curve the number
of points of height <= H is ~ (log H)^{r/2}, and a point gives an r = 4 solution only if w (size ~ H) is powerful,
probability ~ H^{-1/2}. The expected number of solutions per curve is a convergent sum dominated by the smallest
points, which is exactly what the height-300 search examined. So positive rank does not help; an infinite family
needs the powerfulness to hold identically (i.e. a cover of higher genus or a polynomial identity).

## 2. Signature (3, 2) with fixed terms, NO size bound   (`mordell_fixed.py`, test `test_mordell_fixed.py`)

  E z^3 - A x^2 = N,  A squarefree, E cubefree  <=>  integral points on Y^2 = X^3 - A^3 E^2 N  (X = AEz, Y = EA^2 x).

Every positive integer is uniquely A x^2 and uniquely E z^3, so for fixed N the union over (A, E) is every pair with
e - a = N; the run covers the shape box A^3 E^2 N <= 10^8 completely (exact: Sage integral points with a PARI
ellrank basis, rank proved rl = ru, rigorous saturation; otherwise 'undecided').

* r = 5, two terms fixed: N = b0 + c0, b0 < c0 5-powerful <= 10^5 (31 numbers, 465 pairs). Solutions a + b0 + c0 = e.
* r = 4, one term fixed: N = b0 4-powerful <= 10^5 (56 numbers). Solutions a + b0 = e.

**Sanity / end-to-end test (exact):** Kitamura's solution is recovered: with a = 7^11 = 7 (7^5)^2,
e = 3^7 13^7 = 39 (3^2 13^2)^3, N = 2^5 17^6 + 2^5 3^6 7^8, the curve Y^2 = X^3 - 7^3 39^2 N (k ~ -5e16) has rank
proved and exactly one integral point with Y > 0, (415233, 32118177), which is Kitamura's solution. So the method
does see real solutions, and Kitamura's solution is an *isolated* integral point (no family through it in this model).

Results (complete box, files `m5_F1e5_K1e8.jsonl`, `m4_F1e5_K1e8.jsonl`):

| case | curves | decided (all integral points, rank proved) | undecided (rank not proved / 60 s timeout) | integral points | solutions |
|---|---|---|---|---|---|
| r = 5, N = b0 + c0, b0 < c0 <= 10^5, A^3 E^2 N <= 10^8 | 64,537 | 63,922 | 615 | 23,177 | **0** |
| r = 4, N = b0 <= 10^5, A^3 E^2 N <= 10^8 | 24,171 | 24,009 | 162 | 12,718 | **0** |

Statement (exact computation, conditional only on the correctness of Sage/PARI): for every decided (N, A, E) there is no
r-powerful solution of any size with a = A x^2 (A squarefree part), e = E z^3 (E cubefree part). The 777 undecided
curves are listed in the jsonl ('st': 'undecided'); for r = 5 only six of them have A = E = 1
(b0, c0) = (729,1024), (15625,16384), (16807,31104), (46656,65536), (78125,93312), (78125,100000).
This goes beyond the size-bounded searches (e <= 1e22 for r = 5, c <= 9e18 for r = 4) only inside the shape box;
since A^3 E^2 <= 10^8 / N the shapes covered are small, so the new information is the unbounded x, z.

## 3. What would be needed for a genuine family
A one-parameter family would need, inside these models, a curve over Q(t) (elliptic surface) whose section has
coordinates that are r-th powers times bounded shapes identically in t -- i.e. a polynomial identity, the
territory of the identity-search agents. The shape/curve view adds only: each fixed shape triple is a curve of genus
>= 1 in the genus-1 model (finite by Siegel for integral points) and genus 3 in the full diagonal model (Faltings),
so infinitely many solutions must use infinitely many shapes (proved, Faltings/Siegel).
