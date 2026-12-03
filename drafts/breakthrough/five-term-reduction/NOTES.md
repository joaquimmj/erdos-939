# Angle: five-term reduction (turn 4-/5-term relations into the 3 + 1 shape), 03/12/2026

Status: **no new solution, no family. Dead end, with one new exact/mod-p classification (section 3).**
Rigor labels on every claim: [proved], [exact] (exact computation over Q or a number field), [mod p], [heuristic].

## 1. Every mechanism listed for this angle reduces to frameworks already searched  [proved / heuristic]
Mechanisms considered: (a) Price-type relation with 5 terms in which two terms merge into one r-powerful term on a
sub-family; (b) a term that is r-powerful only on a thin set (t = u^5 + c, t over a Pell/norm solution set, t over a
recurrence); (c) the route (X+Y)^5 = (X-Y)^5 + 2Y Q(X,Y), Q = 5X^4 + 10X^2Y^2 + Y^4.
- (a), and (b) with an algebraic thin set: the sub-family is a curve (or a rational/unirational variety) in parameter
  space. Composing with its parametrisation turns the 5-term relation into a 4-term polynomial identity, and by
  drafts/breakthrough/multivariate-identities/NOTES.md section 5 [proved there] into a one-variable P-identity. A Pell
  set is a conic with two conjugate points at infinity (P over C); t = u^5 + c makes the point t = c free (P after a
  Moebius map). So no mechanism of this kind is new: it is a P/I/E3/E4/G1 identity in disguise.
- (b) with a recurrence: if every term is (fixed) x (S-unit), Evertse-Schlickewei-Schmidt gives finitely many
  non-degenerate solutions. If the terms are polynomials in t = a^n, the identity must hold on a Zariski-dense set,
  hence identically: again P with free points 0, infinity.
- Counting heuristic, valid for any of these: for a binary-form family T1 + T2 + T3 = T4 in (X, Y) of height <= H, the
  expected number of solutions is about H^(2 - S), S = sum over points of P^1 of c(mu), mu = smallest positive
  multiplicity of a term there, c(1) = 4/5, c(2) = 2/3, c(3) = c(4) = 1/2, c(>= 5) = 0 (an irreducible factor of
  degree m counts m points). Norm-form or Pell restrictions that make a factor automatically powerful do not change S:
  they cost exactly the density they save. S < 2 is spherical (Beukers: then a polynomial parametrisation exists, so
  an identity exists), S = 2 is genus 1 (needs rank), S > 2 gives finitely many (expected). [heuristic, standard]
- (c) concretely: 2Y Q has S = 4/5 + 4 * 4/5 for (X, Y) free. Writing 2YQ = A + B with A, B 5-powerful numbers for
  random (X, Y): expected count ~ sum_H H^2 * (H^5)^(2/5 - 1) = sum H^-1 per dyadic block (converges). [heuristic]
  Polynomially: see section 2.

## 2. Degree 5 (linear forms): the 2 + 2 and 3 + 1 shapes are impossible  [exact over Q]
`pure_plus.py N k np p CMAX`: identities F_1^5 + .. + F_np^5 + G_1 + .. + G_{4-np} = 0 of binary forms of degree
5k, F_i arbitrary forms of degree k (constants absorbed over C), G_j = lam_j * prod l_P^{e_j(P)} supported on <= 3
fixed points (0, 1, inf) plus unknown points rho, with Campana cost S <= 2 (this includes the frameworks P (5,5),
I (5,3,2), E3 (3,3,3), E4 (2,2,2,2), dihedral, and all their sub-configurations). Non-degeneracy by Rabinowitsch
variables: lam_j != 0, rho distinct and off 0, 1, F_i pairwise non-proportional (random combination of 2x2 minors),
no vanishing pair subsum (evaluated at a random t). Groebner basis, ideal (1) = no identity.
- np = 3, k = 1 (3 patterns) and np = 2, k = 1 (22 patterns): **all (1), exactly over Q** (k1_np3_QQ.log,
  k1_np2_QQ.log; also mod 32003). So: **no identity (aX+bY)^5 + (cX+dY)^5 = G1 + G2 with G1, G2 binary quintics of
  total cost <= 2**, in particular none of the form (X+Y)^5 - (X-Y)^5 = A + B; and no c1 L1^5 + c2 L2^5 + c3 L3^5 = G
  with cost(G) <= 2. The np = 3 case also has a two-line proof: cost <= 2 forces G = M^4 N or M^3 N^2 (the only
  quintic shapes with S < 2 besides L^5), whose Waring ranks are 5 and 4 > 3.
- Calibration: N = 2 (squares) finds the expected relations (both patterns survive, dimension 3 = O(3) symmetry).

## 3. Degree 10, shape 3 + 1: c1 Q1^5 + c2 Q2^5 + c3 Q3^5 = G, Q_i binary quadratic forms, cost(G) <= 2
This is the "three pure terms + one defective term" shape (the 3 + 1 shape with the three summands automatically
5-powerful), K >= 6 root incidences, in frameworks I / E3 / E4 / D; the existing ksearch.py runs stop at K = 3 and the
repo's P runs at K = 6 (P only). The direct Groebner formulation (pure_plus.py 5 2 3) did not finish in 6 min for one
pattern, so the problem was recast geometrically.

**Reformulation [proved].** Over C put x = F1, y = F2, z = F3 (constants absorbed). If F1, F2, F3 are linearly
independent without common root, (F1 : F2 : F3) is a birational parametrisation of a smooth conic C in P^2 and
G = -Phi|_C, Phi = x^5 + y^5 + z^5. So the pattern of G (multiplicities of its roots, summing to 10) is the
intersection divisor C . X with the Fermat quintic curve X: Phi = 0. The 14 patterns with cost <= 2 are
(1,1,8) (1,2,7) (1,3,6) (1,4,5) (1,9) (2,2,6) (2,3,5) (2,4,4) (2,8) (3,3,4) (3,7) (4,6) (5,5) (10).
Degenerate cases [proved]: (i) a common root r of the F_i is a common root of all four terms (joint gcd > 1, not
arithmetically valid; after division it is the k = 1 case, section 2). (ii) F_i spanning a 2-dim space: the image is
a line L, G = h o phi with h = Phi|_L and phi of degree 2. The Hessian of Phi is c (xyz)^3, so the only flexes of X are
the 15 points with xyz = 0, all hyperflexes, and their tangent lines are x = -zeta y etc., on which two F_i are
proportional with F_i^5 + F_j^5 = 0 (vanishing subsum). Otherwise h has >= 3 roots of multiplicity <= 2, at most two
are branch points of phi, and the pull-back costs >= 4/3 + 1/2 + 1/2 > 2. (iii) A smooth conic has contact <= 2 with X
at a hyperflex (X is locally y = a x^5 + ..., the conic y = b x^2 + ..., b != 0). Every point of X with a zero
coordinate is a hyperflex, so all points of contact >= 3 lie in the chart z = 1, y != 0 used below.

**Patterns with a point of multiplicity >= 6 [exact over Q and Q(2^(1/5))].** `sextactic.py`: along X, d/dx is the
derivation D(x) = 1, D(y) = -x^4/y^4; the conic coefficients with contact >= m at P solve M_m(P) c = 0 with rows
D^n(monomials)/n!. det M_6 = 0 on X (exact, in Q[x,y,1/y]/(Phi)) gives exactly: the 5 hyperflexes x = 0 of the chart
and the 75 points with two equal fifth powers of coordinates (x^5 = z^5, y^5 = -2z^5 and permutations), the sextactic
points, one Aut(X)-orbit (mu_5^2 x| S_3). `osc_conic.py` at P = (1 : a : 1), a^5 = -2: rank M_6 = 5, rank M_7 = 6
(contact 7 impossible), the osculating conic is smooth and C . X = 6P + (4 simple points) (an irreducible quartic
factor over Q(a)), cost 3.2 > 2. Hence **the nine patterns with a part >= 6 do not occur.**

**Patterns (1,4,5) (2,3,5) (2,4,4) (3,3,4) (5,5) [mod p].** Each needs two distinct points P1, P2 with contact >= 4 at
P1 and >= 3 at P2. `two_point.py p`: the seven 6x6 minors of [M_4(P1); M_3(P2)] with Phi(P1) = Phi(P2) = 0, saturated by
P1 = P2: zero-dimensional, vdim 2070 (mod 32003). `two_point_post.py p`: for one point of every prime component (over
GF(p^n)), the conic(s) and the full intersection multiset. Result mod 32003: 44 singular conics (double bitangents,
hyperflex tangent pairs), 116 smooth conics with C . X of type (4,3,1,1,1) (cost 3.4), and 13 components of smooth
conics of type **(5,5)**, nothing else (two_point_post_32003.log). Mod 65521: same vdim 2070 and the same two smooth types only
((4,3,1,1,1) and (5,5); component counts 50/110/50 differ because splitting depends on p) (two_point_post_65521.log).
The (5,5) conics are the positive control: if C . X = 5P + 5Q, the line l = PQ restricted to C has divisor P + Q,
so Phi = c l^5 on C and (x : y : z : mu l) is a PLANAR conic on the Fermat surface sum u_i^5 = 0. By
curves-on-quintic-surfaces/NOTES.md these are the conics in the 9-node plane sections (sum u_i = 0 and its Aut-images),
which have no real point over Q. (Check: P = (omega : omega^2 : 1) gives such a conic, the one of that note.)

**Theorem (3 + 1 shape in degree 10; part >= 6 exact, the rest mod 32003 and mod 65521).** There is no identity
c1 Q1^5 + c2 Q2^5 + c3 Q3^5 = G of binary forms over C, with Q_i quadratic, no vanishing subsum, no common root of
all four terms, and G of Campana cost <= 2 (types P, I, E3, E4, D and sub-configurations), except G = lam (L1 L2)^5,
i.e. all four terms pure fifth powers, and those come from the planar conic on the Fermat surface, which has no real
point. **Over Q there is therefore no r = 5 family of this shape.**
Cost: sextactic.py ~2 min, two_point.py ~10 min per prime (one core, nice 19).

## 4. What did not work / not done
- Direct Groebner bases in the coefficients (pure_plus.py at k = 2) are too slow (> 6 min for one pattern, did not
  finish; alarm() does not interrupt libsingular std). The geometric recast above replaced it for np = 3.
- np = 2 at k = 2 (two pure quadratic fifth powers + two defective terms, the degree-10 version of the 2YQ route):
  678 patterns, not run (too slow with the coefficient formulation). The subset with no free roots is K = 4 in the
  I / E3 frameworks; running ksearch.py (multivariate-identities) with KMAX = 4 would cover it and more.
- np = 3 at k = 3 (rational plane cubics with prescribed contact with X, degree 15): not done. Dimension count
  (rational curves of degree k: 3k - 1 parameters; a cost <= 2 pattern imposes >= 4k conditions) says overdetermined
  by >= k + 1 for every k; only Fermat-specific coincidences (like the (5,5) conic) can occur.

## Verdict
Five-term / merging / thin-set mechanisms are not a new source of r = 5 families: algebraic ones are P/I/E/G1
identities (proved reduction), arithmetic ones are heuristically finite. The new computation closes the natural
"three automatic fifth powers + one defective term" shape in degrees 5 (exact) and 10 (part exact, part mod p),
showing that the only near-miss is the known non-real Fermat conic.
