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
