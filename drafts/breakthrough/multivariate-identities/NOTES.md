# Angle: multivariate / non-Price identities for r = 5 (working notes)

## 1. Reduction: every polynomial or genus-0/1 mechanism is a "special curve" (Campana orbifold picture)

A solution a + b + c = e is a point P = (a : b : c) of P^2 such that, for the four lines L1..L4 (x, y, z, x+y+z),
v_p(l_i(P)) is 0 or >= 5 for every prime p: a Campana point of the orbifold (P^2, sum_i (1 - 1/5) L_i).
K + Delta = O(-3 + 16/5) = O(1/5) is ample: the orbifold is of general type, so Campana's conjecture (orbifold
Bombieri-Lang) predicts that the solutions are not Zariski dense: all but finitely many lie on finitely many curves C,
and such a curve carries infinitely many solutions only if the induced orbifold curve is NOT of general type.

Induced multiplicity at a point Q of the normalisation of C: if the terms vanishing at Q vanish to order >= mu there,
v_p(param) >= ceil(5/mu) is needed, i.e. weight m = 5, 3, 2, 1 for mu = 1, 2, 3-4, >= 5.  Not general type means
2g - 2 + sum (1 - 1/m_Q) <= 0.  With m in {5, 3, 2} the maximal configurations are (proof: enumerate the multisets):

| name | g | weights | thresholds mu at the special points | realisation of the special points | status |
|---|---|---|---|---|---|
| P  | 0 | (5,5)       | 1, 1        | X = x^5, Y = y^5 (Price)                         | repo: no identity with K <= 6 |
| I  | 0 | (5,3,2)     | 1, 2, 3     | A x^5 + B y^3 = C z^2 (icosahedral, always infinite) | NEW, searched here |
| E3 | 0 | (3,3,3)     | 2, 2, 2     | A x^3 + B y^3 = C z^3 (needs rank > 0)           | NEW, searched here |
| E4 | 0 | (2,2,2,2)   | 3, 3, 3, 3  | four values = A_i x_i^2: genus-1 quadric intersection (needs rank > 0) | NEW, searched here |
| G1 | 1 | none        | --          | rational points of an elliptic curve (rank > 0)  | NEW, searched here |

Every other spherical/Euclidean type is dominated (its thresholds are pointwise >= those of I or E3), e.g. dihedral
(2,2,n): (3,3,1) <= I; tetra/octa (3,2,2) <= I; Pell (inf,inf) = P with a_i = b_i; (inf,2,2) <= I.
The repo's "generalised Fermat" search (identities_gfermat.py) is exactly the K = 0 slice of I and E3.
So, *conditionally on Campana's conjecture*, r = 5 has infinitely many solutions iff one of P, I, E3, E4, G1 has a
four-term identity (plus rationality, local conditions and, for E3/E4/G1, positive rank).  Rigor: heuristic/
conditional classification; the enumeration of weight multisets is elementary.

Remark (Galois twists).  Over C all three-point (four-point) special sets are Moebius equivalent, so a search over C
also covers Galois-twisted versions (e.g. Pell = P with the free pair conjugate).  For E3/E4 the genus-1 curve depends
on free twist constants A_i, so ONE rational identity on P^1 gives infinitely many candidate curves (rank > 0 for
many twists).  For G1 the curve is rigid (see 3).

## 2. Searches on P^1 (frameworks I, E3, E4), small excess
(see orbi_search.py, run logs)

## 3. G1: torsion configurations on Kubert curves
(see g1_torsion.py, g1_exact.py)

## 4. V4-symmetric identities
(see sym_search.py)

## 5. Theorem (proved, elementary): multivariate polynomial families are exactly as hard as one-variable Price identities

Setting. F_1 + F_2 + F_3 + F_4 = 0 in K[x_1..x_n] (K a field of char 0), F_i = c_i prod_j f_ij^{e_ij}, f_ij irreducible,
every e_ij >= 5, no vanishing subsum, and the map (F_1 : F_2 : F_3) non-constant ("polynomial r = 5 family").
"P-identity" = the repo's framework (four binary forms, every root of multiplicity >= 5 except at 0 and inf).
"Pure identity" = four binary forms of degree d, no vanishing subsum, no common root, EVERY root of multiplicity >= 5.

Claim. Over K: (a) a P-identity exists  <=>  (b) a pure identity exists  <=>  (c) a polynomial r = 5 family in some
number n >= 1 of variables exists. More precisely (c) => there is a one-variable identity in which every FINITE root
has multiplicity >= 5 and only the point at infinity is free (and it is pure if all F_i have the same total degree).
Proof. (b)=>(a): Moebius-move 0, inf off the roots. (a)=>(c): substitute X = x^5, Y = y^5. (b) with n=2 homogeneous
=>(c) trivially. (c)=>(b/a): restrict to a generic affine line x = p + s v (p, v in K^n; the bad set is a proper
Zariski-closed set, so K-rational choices exist). By Bertini (char 0) each f_ij(p+sv) is squarefree of degree deg f_ij,
and distinct irreducible factors have no common root (the line misses the codim-2 sets {f_ij = f_kl = 0}); so every
finite root of F_i(p+sv) has multiplicity exactly e_ij >= 5. Non-constancy and the absence of a vanishing subsum survive
on a generic line. Homogenising in (s, u) gives a P-identity with 0 not special and inf free (its exponent at inf is
deg - deg F_i); for a homogeneous family restricted to a generic line of P^{n-1}, nothing is free: pure.  QED.

Consequences.
* A "genuinely multivariate" polynomial identity gives NO new freedom: it produces a P-identity of the same degree;
  conversely every P-identity gives multivariate ones. The question "is there a polynomial family for r = 5" is the
  repo's P question with unbounded K. (Price's r = 6 identity composed with x^6, y^6 and cut by a line is a pure
  identity for r = 6 - sanity check of the statement.)
* Wronskian bound for the one-free-point case (proved as in notes/o3_identities.md: at any point at most two terms
  vanish, otherwise all four do; W(T_i,T_j,T_k) has degree 3d-6): d <= 2K - 6 + sum_i min(b_i, 2) <= 2K - 2, and for a
  pure identity d <= 2K - 6 together with K <= 4 floor(d/5), so d in {10} u {15,...,18} u [20, inf) and K >= (d+6)/2 >= 8.
  For d = 10 all inequalities are equalities: T_i = lam_i Q_i^5 with Q_i quadratic forms, i.e. CONICS on the Fermat
  quintic surface (over C the lam_i are absorbed) - exactly the planar-section case closed by the
  curves-on-quintic-surfaces angle (only the conic on sum u_i^5 = (sum u_i)^5 - no real point).
* Spherical orbifold curves are also subsumed: framework I (A x^5 + B y^3 = C z^2) composes with Klein's icosahedral
  parametrisation (f^5, H^3, T^2 with f, H, T of degrees 12, 20, 30 and simple roots) into a PURE identity of degree 60d.
  So only the Euclidean frameworks E3, E4, G1 (genus-1 curves, need positive rank) are genuinely outside P.
* Families through an auxiliary equation (Pell, norm forms of Q(zeta_5), x^2 - D y^2 = z^5, ...): if the auxiliary
  variety is rational/unirational, compose with its parametrisation -> again (c) -> P. Pell-type (two conjugate points of
  infinite weight, t = unit u, x = (u + 1/u)/2) is the P framework over C with the root set stable under u -> -1/u.
  Norm-form constructions (x - zeta y = unit * beta^5) define surfaces of general type (two quintic conditions in P^3)
  and give nothing infinite (heuristic + Bombieri-Lang).
Rigor: the equivalence and the bounds are proved (short proofs above); the remarks on auxiliary varieties are heuristic
except for the rational case.

## 6. G1: an exact elliptic four-term identity with all multiplicities 6 (rank 0, so useless) -- NEW, exact
Kubert N = 6 at t = -1/4: E: y^2 + (5/4) x y + (3/16) y = x^3 + (3/16) x^2 (conductor 30, torsion Z/6 = <T>, T = (0,0),
analytic/mwrank rank 0). With s_0 = 1, s_1 = x^2 + (4/3)x^3 - y - (8/3)xy, s_3 = (1 + 4x)^3,
s_4 = 1 + (32/3)x + (1024/27)x^2 + (4096/81)x^3 + (128/27)y + (1024/81)xy  (div s_k = 6(kT) - 6(O)):
      3 s_0 - 128 s_1 + 24 s_3 - 27 s_4 = 0     (identically in Q[x,y]; g1_exact.py, g1_n6_eval.py).
Each term vanishes only at one point, to order 6. So every rational point of E would give a 4-term relation of
6-powerful numbers (up to the primes 2,3,5) -- but E(Q) = Z/6, and at the torsion points the relation degenerates
(e.g. at 2T: 3 - 3/8 + 3/8 - 3). Any curve C over Q with a non-constant map to the image of E factors through E (normalisation
is functorial), so no twist/cover rescues it. Dead end, recorded as the only exact non-Price identity found.

## 7. K-bounded exhaustive searches in the Euclidean frameworks E3 and E4 (ksearch.py) -- NEW
ksearch.py: special points 0, -1, inf (+ unknown sigma for E4) with thresholds, nonfree roots of multiplicity >= 5,
K = number of (term, nonfree root) incidences, ALL degrees allowed by the Wronskian bound (no excess restriction).
Pruning is valid because (i) at most two terms vanish at a point (else all four do; a common root can be divided out
when the exponent differences are 0 or >= 5, otherwise the family is not arithmetically valid), (ii) three of the four
terms are independent: a three-term relation would contradict Mason-Stothers (for thresholds >= 2 at the special
points and 5 elsewhere: 3d = total multiplicity, n0 <= #specials + (3d - s)/5, d <= n0 - 2 (homogeneous Mason-Stothers) forces 2d <= 5j - 10 - s with s >= 2j (E3) or 3j (E4), j <= 3 resp. 4 used special points: 2d < 0
), so W(T_i,T_j,T_k) != 0 has degree 3d - 6 and
sum_{i,P} min(mu_iP, 2) >= d + 6, hence d <= 2K + 2*(#special incidences) - 6 <= 2K + 6 (E3) or 2K + 10 (E4).
Möbius symmetries permuting special points with equal thresholds are quotiented out (one combo per orbit).
Each system: Groebner basis with saturation (lambdas, distinct roots, roots off the special points) over
GF(536870909); if not (1) then GF(536870879), then exactly over Q. Calibration: with multiplicity 2 instead of 5
(RR=2) and thresholds (1,1,1) / (2,2,2) the code finds the expected relations ((t+1)^2 = t^2 + 2t + 1, families with
(t-rho)^2, ...).
Results (rigor: "mod p" = ideal is (1) modulo the prime 536870909, as in the repo's K = 5/6 runs):
* E3 (thresholds 2,2,2; A x^3 + B y^3 = C z^3): K = 0..3, all degrees (d <= 12): 67 252 systems, **no survivor**,
  no hard case (ks_E3_K3.log, 5.5 min).
* E4 (thresholds 3,3,3,3, sigma unknown; four values A_i x_i^2 on a genus-1 quadric intersection): K = 0, 1 (d <= 12):
  28 191 systems, no survivor (ks_E4_K01.log). K = 2: complete for d <= 12 (141 175 systems; run stopped inside d = 13
  for the time limit, d = 13, 14 NOT done): exactly one survivor (ks_E4_K2.log), solved
  exactly (e4_solve.py, e4_verify.py):
      (t - s)^6 - (9 + 4s)(t + s)^6 + 500(2 + s)(t + 1)^3 + 4(2 + s) t^3 (t + 5)^3 = 0,   s = sqrt 5
  (expanded to 0 exactly over Q(sqrt5); also the image with sigma = -5/4). The two sixth powers are Galois conjugate,
  and no Moebius map makes the six points {+-sqrt5, 0, -1, -5, inf} rational (cross-ratio (sqrt5, 0; -1, inf) =
  1 + sqrt5). So it gives NO rational family: it is another avatar of the repo's sqrt5 identity (K = 4, s = 0) and
  serves as a positive control of the search.
* I (thresholds 1 at 0, 3 at -1, 2 at inf; A x^5 + B y^3 = C z^2, always infinitely many points): K = 0..3, all
  degrees (d <= 12): 266 304 systems, no survivor, no hard case (ks_I_K3.log, 7 min).  (I is a slice of P by section 5.)

## 8. Verdict for this angle
Multivariate polynomial identities are not a new mechanism (section 5: equivalent to one-variable P-identities with
<= 1 free point; spherical orbifold curves also reduce to P). The only genuinely different mechanisms are the genus-1
ones (E3, E4, G1), which need positive rank. Small-K exhaustive searches there found only irrational (sqrt5) or rank-0
(Kubert N = 6, conductor 30) identities. No new r = 5 solution, no family. Open: E3 K >= 4, E4 K = 2 (d = 13, 14) and
K >= 3, G1 with non-torsion divisor configurations.
