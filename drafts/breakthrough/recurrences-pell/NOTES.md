# Angle: recurrences / Pell / norm forms (recurrences-pell)

Summary: no new solution. One exact identity (F1) that turns r = 5 into a single thin condition. The proof that
it is the only identity of its shape rules out the Pell (indefinite) version. Exhaustive searches of F1 (r = 5)
and of powerful Pythagorean triples (r = 4) go far beyond the existing size bounds and find nothing.

## 1. Pure recurrence / unit mechanisms cannot give infinitely many (known theorems + heuristic)
- If every term is (fixed number) x (power of a unit, or an S-unit), a + b + c = e is an S-unit equation:
  finitely many non-degenerate solutions (Evertse, Schlickewei, Schmidt). No infinite family comes from units alone.
- Lucas/Pell sequences: v_p(U_n) grows with v_p(n) only for primes that already divide U_n. Each new index brings
  primitive prime divisors, which almost always appear to the first power. So a recurrence term is never
  "automatically" r-powerful, and every recurrence condition costs about N^{-(r-1)/r}. Over an exponentially growing
  index the sum converges very fast (heuristic). Classical Pell examples work only for r = 2.
- What does give free powerfulness: a quadratic norm form. As Z = X + iY runs over A^3 B^4 C^5 (a 2-dimensional
  family), X^2 + Y^2 is automatically 3-powerful. For a cubic or higher field the image is a plane in a ring of
  rank >= 3, which gives Thue-type equations and finitely many solutions.

## 2. Identity F1 (exact, expanded with sympy to 0)
    (X+Y)^5 + (Y-X)^5 + 8 Y^5 = 10 Y (X^2+Y^2)^2          (equivalently 4u^5 + 4v^5 + (u+v)^5 = 5(u+v)(u^2+v^2)^2)
notes/o3_r5.md calls Q = 5(X^2+Y^2)^2 - 4Y^4 a "2 + 2" relation. With 0 < X < Y it is in fact **3 + 1**. All three
terms on the left are 5-powerful as soon as 2 | Y. The right side is 5-powerful **iff**
- v2(Y) >= 4, v5(Y) >= 4 if 5 | Y, every other prime of Y has exponent >= 5 (Y in a set of density ~ Y^{-4/5}), and
- M = X^2 + Y^2 has v_p >= 3 for p != 5 and v_5 != 1. This condition is automatic when X + iY = A^3 B^4 C^5 F.
Parity is forced (proved by hand): X odd, Y even. The joint gcd is then 1.
So F1 leaves a single thin condition, on the linear form Y, in a 2-parameter family.

### Uniqueness / Pell excluded (proved, sylvester.py)
Take f = L * Q^2 with L linear and Q quadratic. Apply GL2(Q) so that L = Y and Q = X^2 + bXY + dY^2. The kernel of
the 3x4 catalecticant is 1-dimensional and its apolar cubic is
s (2t^2 - 2b s t + (b^2 - 2d) s^2), with discriminant -4 disc(Q). So f is a sum of three rational 5th powers of
linear forms iff -disc(Q) is a rational square, i.e. Q is a Gaussian norm form. **F1 is therefore the only identity
of the shape c1 L1^5 + c2 L2^5 + c3 L3^5 = L Q^2 (up to GL2(Q)). An indefinite Q, where Pell would make Q = +-1
automatically, never gives one.**
r = 4 analogue (sylvester_r4.py): det Cat(Q^2) = (4ad - b^2)^3 / 216 and det Cat(Y^2 Q) = -a^3 / 216. So
c1 L1^4 + c2 L2^4 = Q^2 or = L^2 Q forces Q to be a square or reducible. There is no r = 4 identity of this shape.
Other groupings of Price's 4 terms (F2: (X+Y)^5 + (Y-X)^5 + 40 X^4 Y = 2Y(Y^2+5X^2)^2, also exact, and the Q(sqrt-2)
and Q(sqrt-10) versions) leave 2 thin conditions. They were not searched.

### Search F1 (exact, exhaustive in the family)
f1_fast2.py R enumerates every Z = A^3 B^4 C^5 F with F in {1, (2+-i)^2} and N(Z) <= 2R^2, using two vectorised
regimes. It then filters Y and factors M with sympy.
Test test_f1.py: the enumeration equals brute force over all X < Y <= 7000 (8 = 8 pairs). Both regimes agree with
f1_search.py at R = 1e9 (42292 candidates).
**Result: no solution with Y <= 1e12, so none up to e = 10 Y M^2 ~ 4e61.** No candidate pair even gets past
the Y condition. There are 2029 admissible Y below 1e12.
Heuristic (pairs ~ 0.043 R^{2/3}, admissible Y ~ 8.1 R^{1/5}): the expected number of solutions with Y > R is
about 5.5 R^{-2/15}, so about 0.14 beyond 1e12. Finite, slowly converging, not a family. An infinite subfamily
would need t(3s^2 - t^2) (the Y of (s+it)^3) to be 5-powerful identically. That is a curve of hyperbolic type,
with finitely many points.

## 3. r = 4: all three terms squares  <=>  Pythagorean triples with powerful sides (proved, trivial)
a^2 is 4-powerful iff a is powerful. So an r = 4 solution made of squares is a primitive a^2 + b^2 = c^2 with
a, b, c powerful. Here c = m^2 + n^2 is the Gaussian norm (the norm-form part) and m - n, m + n, 2mn must be powerful.
pyth4.py L is exhaustive over m, n <= L. Test test_pyth4.py: brute force at L = 3000 agrees.
- L = 1e9: exactly one pair has m, n, m-n, m+n all OK: (m, n) = (2738, 529) = (2*37^2, 23^2), with
  m - n = 47^2 and m + n = 3^3 * 11^2. But c = 5 * 313 * 4969 is not powerful. **No solution**, i.e. no r = 4
  solution with all terms squares up to c^2 ~ 4e36 (the existing r = 4 search stops at 9e18).
- L = 1e10: started, stopped by the time limit (more than 25 min, about 2.2e10 pairs). Not done: it needs a sieve
  rather than pair enumeration.

## Files
sylvester.py, sylvester_r4.py (proofs of uniqueness / impossibility); f1_search.py (slow reference),
f1_fast.py, f1_fast2.py (search), test_f1.py, test_f1_fast.py; f1_*.txt outputs; pyth4.py, test_pyth4.py,
pyth4_*.txt.
