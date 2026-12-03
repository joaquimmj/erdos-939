# r4-attack: r = 4, a + b = c, a, b, c 4-powerful, gcd 1

Status: **no solution found; partial size-free theorem (Mordell-Weil sieve) for small fourth-power-free parts.**
Rigor levels are marked [proved] / [exact computation] / [heuristic].

## 1. Why there is no algebraic family (r = 4)            [proved, standard]
Let phi = a/c : C -> P^1 come from f + g = h in k(C), k alg. closed, char 0, deg phi = d, and require every point of the
three fibres over 0, 1, inf to have multiplicity >= 4 except s "free" points. Riemann-Hurwitz:
2g - 2 >= -2d + (3d - #fibres), #fibres <= s + (3d - s)/4, hence **d <= 8g - 8 + 3s**. With s = 0: g >= 2, so any
geometric family lives on a curve of genus >= 2 (finitely many rational points, Faltings). Genus 0 needs s >= 3 free
points, i.e. the parameter values must themselves be 4-powerful (circular). So, unlike r >= 6 (Price), no Price-type
or elliptic family exists for r = 4; every fixed-coefficient shape A x^4 + B y^4 = C z^4, A x^4 + B y^5 = C z^6, ...
has 1/p + 1/q + 1/r <= 3/4 < 1 (finitely many primitive solutions, Darmon-Granville).

## 2. Heuristic                                         [heuristic]
`singular.py` (singular-series model, kappa measured on the exact list, calibrated on r = 3 where it OVER-predicts ~10x):
E[#solutions, c in [1e3, 9e18]] = 1.33 (0 observed), **E[c > 9e18] = 1.4e-4**. The mass sits at balanced triples
a ~ b ~ c, so no size search can realistically find one; small-term (Thue) searches carry ~1e-6.

## 3. Size-free classification by fourth-power-free parts (fermat4.py)   [exact computation + proved rank bounds]
a = A x^4, b = B y^4, c = C z^4 (A, B, C fourth-power-free, pairwise coprime, rad(A)|x, rad(B)|y, rad(C)|z).
All triples with A <= B, A, B, C <= 100: 121781 locally impossible, 933 excluded by an elliptic quotient of rank 0,
**636 open** (f4_K100.jsonl). open_K100_H40.txt: points of height <= 40 on the open ones: none 4-powerful.

## 4. NEW: Mordell-Weil sieve on the open triples (mwsieve.py)
For each quotient Q = (a, b, c) of F (three genus-1 quartics), a good point gives P = sum n_i G_i + t on
E: Y^2 = X^3 + kX (exact model) with: 2-descent class alpha; P + T in E_1(Q_p) for p | a; P in E_1(Q_p) for p | b
(derivations in the docstring; these encode rad(A)|x etc.); at good l, (a u^4 + b)/c a 4th power mod l.
Sieve over n mod M. EMPTY on one quotient => no r = 4 solution with these fourth-power-free parts.
Soundness: rank proved (ellrank lo = hi), Sage full saturation, exact torsion; test_mwsieve.py and
test_mwsieve_points.py (43 quotients carrying genuine points satisfying their congruences: none excluded).
Triples (1, B, 1) carry the trivial points (x : 0 : x), which satisfy every congruence: not closable by sieving.

## 5. Results (03/12/2026)
- Pass 1 (LIM 3e5, 60 good primes, all 636 open triples, `ms_pass1.jsonl`, `ms_pass1.log`): **384 closed**, 252
  unresolved, 0 errors.
- Pass 2 (LIM 1.5e6, 200 primes, `ms_pass2.jsonl`): run on the first 15 unresolved only (about 80 s per triple,
  low yield): 2 more closed, (14,19,3) and (1,7,23). Stopped early on purpose.
- (1,1,17): closed by the literature. Flynn-Wetherell, "Covering collections and a challenge problem of Serre"
  (Acta Arith. 2001): the only rational points of X^4 + Y^4 = 17 Z^4 are (+-1, +-2, 1), (+-2, +-1, 1). So 17 does not divide z.
- **Total: 387 of the 636 open triples closed. 249 remain** (`unresolved_final.txt`): 23 have the form (1, B, 1),
  with trivial points, so the sieve cannot close them; 4 have a quotient whose rank is not proved.

**Theorem (computer-assisted; rank bounds unconditional through PARI ellrank, MW bases saturated by Sage):** let A <= B and C
be fourth-power-free, pairwise coprime, at most 100, and not one of the 249 triples in `unresolved_final.txt`. Then there is
no coprime a + b = c with a, b, c 4-powerful and fourth-power-free parts (A, B, C), **of any size**. This combines
fermat4 (local, or a rank-0 quotient) with the sieve.
Unresolved with max(A,B,C) <= 20: (1,5,1), (1,14,1), (1,15,1), (1,20,1), (3,13,1), (4,17,1), (13,19,2).

Rigour caveats: the sieve code has not been reviewed by anyone else. Its soundness tests pass (43 quotients that carry a
genuine admissible point: none wrongly excluded). PARI p-adic arithmetic runs at precision O(p^60), and any precision
error would raise and leave the triple unresolved. Saturation relies on Sage's EllipticCurve.saturation default, which
computes a bound and saturates at every prime up to it.

## 6. What did not work / is not worth doing
- Size searches past 9e18 are pointless (E ~ 1e-4).
- The Thue approach (smallest term <= 1e8, kernels <= 1e7) has heuristic mass ~1e-6. The run was partial (thue_K1e7_A1e8.txt).
- Algebraic families do not exist (section 1).
- The remaining "real" route to a size-free theorem is Chabauty or covering collections on the genus-3 curves F
  (as Flynn-Wetherell did for (1,1,17)), and a joint sieve over the three quotients for the r >= 2 cases.

## Files
fermat4.py (classification), search_open.py (point search), mwsieve.py (sieve), test_mwsieve*.py (soundness),
run_pass1.sh / run_pass2.sh, singular.py / calib*.py (heuristics), thue_r4.py (partial Thue search).
