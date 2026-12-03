# Angle: sums of pure fifth powers x^5 + y^5 + z^5 = w (w 5-powerful), 03/12/2026

Status: **dead end, quantified. No solution, no family, no theorem.**

## 1. Coverage by what the repo already did (exact)
The repo's exhaustive r=5 search (e <= 1e22) contains every triple with w = x^5+y^5+z^5 <= 1e22, i.e. every z <= 19850.
So "pure fifth powers" can only add something for z > 19850. Independent check here: `pure.c` (mode 5), every
primitive triple with z <= 1500: 468 646 819 triples, 0 hits (`run_r5_1500.txt`, 21 min wall). Self-test of the 5-powerful test: `./pure 0 0` -> SELFTEST OK.

## 2. Why the family is hopeless (heuristic, computed: `heur.py`)
Cost count: 3 free parameters, w ~ z^5 must be 5-powerful (prob ~ w^{-4/5} = z^{-4}): excess 1, so the expected number
of solutions with max >= Z0 is K/Z0. With the 5-powerful constant C5 = 19.25 (prod over p < 1e7), the local factor
L = 1.148 (exact at p = 5 from residues mod 5^6; Fermat curve mod p via Hensel for p < 3000; L11 = 0.976, L31 = 0.966),
primitivity 1/zeta(3) and the shape integral I = 0.4147:  **K = 1.53**.
  z > 19850 (beyond repo):  7.7e-5 expected;  z > 1e5:  1.5e-5;  z > 1e6 (w ~ 1e30): 1.5e-6.
A search to w = 1e30 (z ~ 6e5, ~4e16 triples) would cost ~1e8 CPU-s for an expected 7e-5 solutions. Not done, on purpose.
Compare family F of the sibling (targeted-search-r5): ~0.01 expected per decade at Y ~ 1e15. F dominates by 2-3 orders.

## 3. The structural tricks of the angle do not lower the cost (proved, elementary)
* x^5+y^5 = (x+y) Phi5(x,y) with gcd(x+y, Phi5) | 5 (Phi5 = 5y^4 mod x+y). If x^5+y^5+c = e with c, e both sharing
  the factor s = x+y, 5-powerfulness of c = s*gamma forces s^4 | gamma (s coprime to 5, up to 5-adic adjustments), same
  for e, hence s^4 | Phi5: impossible for s > 5. So "x+y 5-powerful" gives no common factor to exploit: it only
  restricts the parameter space (lower yield).
* Using the identity (x+y)^5 = x^5 + y^5 + 5xy(x+y)(x^2+xy+y^2): the third term needs x, y, x+y AND x^2+xy+y^2 to be
  5-full up to 3, 5: cost 4 on 2 parameters (excess 2). Worse.
* Variants with one term k z^6 (or any fixed non-fifth exponent) leave w unstructured: cost 4/5 * deg(w) against the
  same number of free parameters; excess >= 1 again.
* Three fifth powers of independent ternary linear forms sum to a smooth Fermat quintic (irreducible): cost 4 on 3
  parameters. Dependent forms reduce to binary quintics, where the sibling proved F is the unique cost <= 32/15 case;
  planar low-genus curves on diagonal quintic surfaces have no real points (sibling curves-on-quintic-surfaces).
* Congruence sieves (exact): x^5 mod 11 in {0,+-1}, mod 25 in {0,+-1,+-7}, mod 31/41 in 7/9 classes. They only change
  constants (L_p close to 1 above); none is an obstruction: e.g. 11^5 | w is reachable (x = 0 mod 11, y + z = 0 mod 11^5).

## 4. r = 4 analogue x^4 + y^4 = w, w 4-powerful (pairs, cheap)
`pure.c` mode 4 (opposite parity forced: x, y odd gives v2(w) = 1). Not run: under the current load (~0.37M tests/s wall, niced) the strip beyond the repo bound
(y in (54700, 80000], ~8.5e8 pairs) exceeds the 25-min budget, and its expected yield is ~1e-5 like section 2. Repo r=4
search covers this for y <= ~54700 (c <= 9e18). Note (classical): w cannot be a perfect square (Fermat x^4+y^4 = z^2),
so the 4-powerful shape K = b c^2 d^3 of w must have b d > 1.

## Files
heur.py (expectation), pure.c (search + self-test), selftest.sh, run_r5_1500.txt.
