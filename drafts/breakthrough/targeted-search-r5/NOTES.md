# Angle: targeted search for new r = 5 solutions (family F), 03/12/2026

Status: **no new solution.** Family F searched exhaustively up to Y <= 1e16 (e up to ~4e81); heuristically
the family is now essentially exhausted (expected number of solutions left beyond Y = 1e16: about 0.03).

## Family choice (yield per CPU-hour)
Generic exhaustive search beyond e = 1e22: expected ~X^(-1/5) per dyadic range, cost ~ e^(2/5): useless.
S-unit families on small primes: the repo already did primes <= 37 up to 1e22; the yield decays fast.
Best 2-parameter family known (idcost.py batch, degrees 5..10, cost < 2.2): only
    F : (Y-X)^5 + (X+Y)^5 + 8 Y^5 = 10 Y (X^2+Y^2)^2,    0 < X < Y, gcd(X,Y) = 1, X+Y odd,
cost 32/15 (orbifold signature (5,3,3), chi = 2/15): finitely many expected, but ~0.02 to 0.04 per decade of Y,
far more than the generic search at the same size, and e ~ 40 Y^5 reaches enormous sizes.
F is complete for its curve: the sign pattern forces 0 < |X| < Y, and X+Y odd is forced (X, Y odd gives a non 5-powerful
term after removing the common factor 8). Solution <=> n = X^2+Y^2 cube-full (5^2 suffices), 2^4 | Y,
v5(Y) = 0 (then 25 | n) or >= 4, Y/(2^a 5^b) 5-powerful.

## Small proved fact (uniqueness of F among "three fifth powers = binary quintic")
If c1 l1^5 + c2 l2^5 + c3 l3^5 = f (l_i distinct rational binary linear forms) and f has a factorisation of cost
<= 32/15 (shapes L Q^2, L M^2 N^2, or a triple root), then up to GL2(Q) it is F.
- Triple root: impossible (a x^5 + b + c (x+u)^5 with a triple root forces a = b = c = 0; sympy + the cases s = 0, s = -u by hand).
- L Q^2 with Q of discriminant D: PGL2(Q) stabiliser of the conjugate pair acts simply transitively on P^1(Q), so
  WLOG f = Y (X^2 - D Y^2)^2. Catalecticant has rank 3, apolar form t^2 + D: splits over Q with distinct roots iff
  -D is a nonzero square, i.e. D = -1 (Q(i)), which gives F. Split case D = d^2: t^2 + d^2 never splits. (proved;
  rank 3 and kernel checked in sympy). Two rational double roots is the split case. So no other such curve exists.

## Implementation: famFc.c (C, single core)
Enumerates every cube-full n <= 2T^2 (primes 1 mod 4, 5^2 allowed) with all primitive Gaussian representations:
S = all primes <= B (B^6 >= N), L = m * p^e with one prime p > B (m from a stored list), D = n = p^3, p > B handled by
divisors: Y = |s(s^2-3t^2)| with s | Y, enumerated from the ~10^3 admissible Y. No overflow (all products bounded by
divisions; components < 2^63 for T <= 6e18).
Tests (test_famFc.sh, test_adm.c): identical rep sets with 16 | Y vs famF.py at T = 1e5, 1e6 (famF.py was tested vs brute
force); identical total rep count at 1e12 (42 889 213); admissibility predicate vs sympy on 13 530 random cases.
Speed: 1e12 in 4 s (python: 353 s), 1e14 in 255 s, 1e15 in 580 s.

## Results (famFc_runs.txt)
| T (bound on Y) | reps enumerated | solutions |
|---|---|---|
| 1e13 | 199 343 023 | 0 |
| 1e14 | 926 116 835 | 0 |
| 1e15 | 4 056 811 816 (+ D part) | 0 |
| 1e16 | 18 912 584 469 (S+D 485 s; L in 3 prime ranges covering (B, 2e10]: 1046 + 618 + 583 s) | 0 |

Heuristic expected number per decade of Y (sampled, density of admissible Y): decade 11: 0.026, 12: 0.020,
13: 0.016, 14: 0.012, 15: 0.0095 (sum of the four 1e16 runs), decay ratio ~0.75 per decade => total beyond 1e16 ~0.03.
(Heuristic; computed by the program itself, "EXPECTED" lines; in SLD mode the n = p^3 reps are not weighted,
which slightly underestimates.)

## Verdict
Dead end for F (exhausted far beyond what the heuristic leaves). A new r = 5 solution by targeted search needs a
family with orbifold chi <= 0 (none known: see sibling angles) or a different chi > 0 curve with a large constant;
the only cost <= 32/15 curve of the "three fifth powers" type is F (proved above).
