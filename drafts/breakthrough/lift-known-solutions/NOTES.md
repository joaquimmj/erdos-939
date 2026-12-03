# Angle: lift the two known r = 5 solutions into families (03/12/2026)

Status: **dead end, no new solution, no family.** What is here: a reduction showing why lifting is overdetermined,
one small proved fact, and a new search for *near*-Price identities (hyperbolic profiles). The repo had only searched
pure identities. Nothing was found over Q.

## 1. What "lifting" really is
A "shape" (exponent pattern with primes promoted to variables) is a cover of the plane a+b+c = e (P^2 with the four
lines L1..L4). The extra variables are torus coordinates. The torus acts by a common character on all four terms,
so it only produces non-coprime multiples. Every shape therefore reduces to the Campana orbifold
(P^2, sum (4/5) L_i), which is of general type (K + D = O(1/5)), as the sibling angles say.
A one-parameter lift of a known point P0 = a curve C through P0 whose induced orbifold is not hyperbolic.
- The twist cover containing Kitamura is the diagonal quintic surface 17^6 x^5 + 7^6 y^5 + 3^6 7^8 z^5 = 3^7 13^7 w^5
  (point (2,7,2,1)). For Cambie it is 2^8 5^7 x^5 + 2^7 23^6 y^5 + z^5 = 3^7 w^5 (point (9,2,143,61)).
  Every plane section through P0 is a plane quintic, of genus 6 when smooth (fixing two terms gives
  A x^5 + B y^5 = C w^5). The tangent section has a node at P0 and genus <= 5. These have finitely many points.
  Lines on a diagonal quintic surface are the 75 Fermat-type lines a x^5 + b y^5 = 0 = c z^5 + d w^5. Each of them
  makes two terms of opposite sign, so no line passes through a positive point (**proved**, elementary).
- Dimension count (heuristic, standard). A rational curve of degree d in P^2 with all contacts >= 5 outside at most
  two free points: 3d - 1 parameters against 4d - N conditions, N <= (4d - 2)/5 + 2. This is overdetermined by about
  d/5 + 1, and passing through a given P0 costs 2 more conditions. For rational curves on the twist surface S through P0:
  4k parameters, 5k + 1 + 2 conditions. So curves through a *given* point exist only for special (symmetric)
  reasons, and the two known points show no such structure. None of their partial sums a+b, a+c, b+c, a-b, ... is
  powerful (factorisations computed): there is no near-degenerate structure.
- Data argument. A polynomial family through P0 with e(P0) ~ 1e11 to 1e12 and no other member below 1e22
  (exhaustive search) would need very high degree, or a very sparse parameter set (an elliptic curve of positive
  rank, where points grow exponentially). The G1/E3/E4 siblings found no such rational curve.

## 2. Proved: no conic tangent to all four lines passes through a positive point
Conics tangent to x=0, y=0, z=0: f^2x^2+g^2y^2+h^2z^2-2fgxy-2ghyz-2hfzx = 0. Tangency to x+y+z=0 iff h = -f-g
(checked with sympy). Through (a,b,c) this is a quadratic in f:g with discriminant **-16abc(a+b+c) < 0**. So the
"(3,3,3,3) conic lift" through any genuine solution is non-real.

## 3. NEW: near-Price identities (hyperbolic profiles with small excess)
Lifting a point onto a non-hyperbolic curve is hopeless (section 1). The cheapest *hyperbolic* curves are the next
best thing: finitely many points, but possibly small ones, reachable far beyond e = 1e22.
Excess delta = sum(1-1/m) - 2. The per-scale decay in e is e^(-delta/d).
- (5,5,2): Price identity, but one root may have multiplicity 3 or 4. Points: x^5 - rho y^5 squareful. delta = 1/10.
- (5,5,3): one root with multiplicity >= 2. Points: x^5 - rho y^5 3-powerful. delta = 4/15. The repo's square family
  (U+V)^2 is this type, with d = 2.
- (5,3,3): delta = 2/15.
For a large d these decay much more slowly than the general problem (e^(-1/5)). The repo had searched only the pure
case. A near-identity, if it existed over Q, would be the natural "explanation" of a sporadic solution and a
deep-search target.

Searches (mod p, primes 536870909 / 536870879; "excluded" = Groebner ideal (1) mod p, rigor mod p):
- `near_k4.py`: four terms, each with <= 1 non-free root (monomials allowed), exactly one defect root with
  multiplicity >= 2 (covers (5,5,2) and (5,5,3)). All d <= 10 (the Wronskian bound is d <= 14; d = 11..14 NOT done):
  763,543 systems. Survivors: only the calibration (t-1)^2 = t^2 - 2t + 1 (d = 2), and two d = 5 systems
  forced onto l^2 - 10l + 50 = 0 or l^2 + 2l + 2 = 0 (**non-real**, so no rational family). Log: `near_k4_Rd2_d10.log`.
- Same slice, d = 11, defect multiplicity >= 3 (profile (5,5,2)): 437,444 systems, **all excluded mod p**
  (`near_k4_Rd3_d11.log`, `DMIN=11 near_k4.py 3 11 0 1 536870909`).
- `near_general.py` (search/identities_general.py with one defect label, thresholds A0/B0 at 0 and infinity) is
  written but NOT run to completion. K = 5 with d <= 12 already has 1.59 M systems for the first structure alone,
  which is beyond this session's budget (one nice'd core, 25 min per run). A first attempt (RD = 2, all d) was
  killed with no output.

## 4. Verdict
- Lifting the known points onto non-hyperbolic curves is overdetermined: a dimension count (heuristic), with sections 1 and 2.
  Tangent and secant constructions on the twist surfaces only give curves of genus 5-6.
- Near-Price identities (one relaxed root) in the K <= 4 one-root-per-term slice: none over R, d <= 10
  (multiplicity >= 2), and d = 11 (multiplicity >= 3), mod p. Open: d = 12..14 of this slice, K >= 5, and the
  (5,3,3) profile.
- Not done (low value): twist-class deep searches on the two diagonal quintic surfaces. A meet-in-the-middle
  search would reach about e <= 1e28 for one twist class only, and the expected number of new points is far below 1.
