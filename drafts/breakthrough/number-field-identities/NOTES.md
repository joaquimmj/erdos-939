# Angle: number-field identities that descend to Q (r = 5)

Status: dead end for descent (proved), plus computations. No new solution, no family.

## 0. The sqrt5 identity, rewritten
With G(X, Y) = X^4 + 10 X^2 Y^2 + 5 Y^4 (exact, by expansion):
    (X+Y)^5 + (X-Y)^5 = 2 X G,        (X + sY)^5 - (X - sY)^5 = 10 s Y G      (s = sqrt5).
Eliminating G gives the K = 4 identity of notes/o3_identities.md. So it says: the binary quartic G is the norm form
N_{Q(zeta5)/Q}-type quartic (u^5 + v^5)/(u + v) in two linear coordinate systems, one rational (u, v = X +- Y) and one
conjugate pair (X +- sY). Every term in the identity is "half" of a Galois-symmetric object; that is exactly why it is
not rational. Same mechanism behind all the Q(sqrt5)/golden identities found by sibling angles (E4 identity, h = 1
elliptic identity, (2,2,2,2) identity): 5-fold structure lives over Q(zeta5)^+ = Q(sqrt5).

## 1. Galois descent criterion (proved, elementary)
Let sum l_i T_i = 0 be a four-term identity over Qbar with no vanishing sub-sum, T_i binary forms. A rational relation
between rational 5-powerful values needs the terms themselves (up to scalars) to be Q-forms, in any coordinates:
(a) Substitution / composition. If (X, Y) = (f(s), g(s)) (rational functions over any field) makes every ratio
    T_i/T_j lie in Q(s), then the closure D of the image of t -> (T1/T4, T2/T4, T3/T4) is a curve defined over Q.
    For the sqrt5 identity, sigma(D) = D would need a Moebius tau with u(tau t) = u(t), v(tau t) = sigma(v)(t)
    (u = ((t+1)/(t-1))^5, v = ((t+s)/(t-s))^5): tau fixes 1 and -1 (zeros to zeros, poles to poles), so
    tau(t) = (t + k)/(1 + k t), and must swap +-s: tau(s) = -s gives k = -s/3, then tau(-s) = -s/2 != s.
    Contradiction: **no substitution of any kind (polynomial, rational, over any number field) turns the sqrt5
    identity into a Q-identity.**
(b) Twisted forms (conic models, Galois-twisted coordinates, conjugate free points). On any Q-form of P^1 the
    divisor of each term must be Galois-stable; a term with one non-free root makes that root a rational point.
    The four non-free roots 1, -1, s, -s are each alone in their term, so on a twisted model they would be four
    rational points, with rational cross-ratio. Cross-ratio is twist-invariant and equals an irrational number here
    (cross-ratio (1, -1; s, -s) = ((s-1)/(s+1))^2 = (7 - 3s)/2, irrational). **No twisted form either.** (Same argument as o3_identities.md,
    extended to non-trivial Q-forms and to the free points being swapped: t -> sqrt5/t is a combinatorial symmetry
    of the configuration but the cocycle condition fails, tau tau^sigma = (t -> -t) != id.)
(c) General principle: the roots of a rational identity fall into Galois orbits inside classes of labels with
    identical incidence lists (term, exponent). Configurations where every class is a singleton have only rational
    roots. Hence configurations with no "pairable" labels are completely covered by F_p searches with roots in F_p;
    configurations with pairable labels are not (see section 3).

## 2. Sporadic specialisations of the sqrt5 identity (exact)
`sporadic_sqrt5.py`: all t in Qbar at which the four terms have rational ratios. Resultant
F(u, v) = Res_t(u(t-1)^5 - (t+1)^5, v(t-s)^5 - (t+s)^5) = F0 + s F1; rational (u, v) need F0 = F1 = 0:
zero-dimensional, solutions (u, v) = (1, 1), (-1, 1), (-1, -1) only. These are t = infinity, t = 0, and the
four roots of G(t, 1) = t^4 + 10 t^2 + 5, where T1 = -T2 and T3 = -T4 (vanishing sub-sums). **No algebraic point
t gives a non-degenerate rational relation**, so not even a single sporadic r = 5 solution comes out of the sqrt5
identity by specialisation (exact computation).

## 3. Closing the Galois gap of the F_p enumerations (mod 13, exhaustive)
Gap found in ../homotopy-k7 (Session 3-4 F_p searches, `modp2/modp3`): roots are enumerated in F_p, so a RATIONAL
identity having an irreducible quadratic factor is missed at every prime where that factor is inert (e.g. t^2 - 2 is
inert at both primes used, 13 and 19). The COLL mode does not help.
Fact (proved, 1(c) + degree count): in a rational identity, the roots of a Galois orbit share their incidence list
(term, exponent), so an orbit of size m sits in one term with total degree >= 5m. For the lists run there
(d <= 11 < 15) every orbit has size <= 2: roots are rational or come in conjugate pairs with a rational quadratic.
So, at a good prime p, each pair is split (seen by homotopy-k7's distinct-root run) or inert. `variants.py` makes,
for each configuration, every nonempty set of disjoint "pairable" label pairs (identical incidence lists); `modq.c`
enumerates each designated pair as an F_p-IRREDUCIBLE monic quadratic (other labels as before, same filters and exact
rank test). Normalisation: rational labels -> 1, -1, 2 (dimG of them), otherwise the first pair is normalised by the
remaining F_p-scalings/translations (s = 1 or (s, n) = (0, -g)). Positive control `cal_R2.txt` (threshold 2, relation
4(t^2+1)^2 + 5(t^2-1)^2 + (t^2-2)^2 + (t^2+3)^2 = 0 mod 11 with two inert quadratics): found.
Together with homotopy-k7's p = 13 distinct-root runs this covers every splitting pattern at p = 13.

## 4. Session 2: sporadic descent closed by Kummer theory (proved)
Question: at an algebraic point of a non-rational identity, can the four terms become proportional to rational numbers
(a "sporadic" rational relation)? General fact (proved): if the ratio curve D (image of t -> (T1:T2:T3:T4) in the plane
sum = 0) is not Galois-stable, D(Q) is contained in D cap D^sigma, at most deg(D)^2 points. So each non-rational
identity gives at most finitely many rational relations; they could still be NEW r = 5 solutions. Status of the two
identities known with K <= 6 (the only ones for K <= 5, by the repo's exact classification):
(a) sqrt5 identity (K = 4): exact computation of section 2 (only degenerate points). Independent Kummer proof
    (`kummer/kummer_check.py`): with mu = (t+1)/(t-1), nu = (t+s)/(t-s), mu^5, nu^5 in Q and
    mu nu (1-s) - mu (1+s) + nu (1+s) + (s-1) = 0. Radicals of distinct classes of Q*/Q*^5 are linearly independent over
    Q(zeta5) (Q*/Q*^5 -> Q(zeta5)*/Q(zeta5)*^5 is injective: x^5 - m irreducible, degree 5 does not divide 4).
    Classes 0, A, B, A+B must pair up in zero-sum groups: A = 0 forces mu = (3 - s)/2 (irrational real, but mu in
    zeta^i Q), B = 0 forces nu = (1-s)/(1+s) (same), A = -B or A = B leave singletons. So A = B = 0 and
    mu = zeta^i m, nu = zeta^j n with m, n in Q: solved exactly, only (m, n) = (+-1, +-1) and the four points with
    mu^5 = nu^5 = -1, i.e. t = 0, oo and the roots of t^4 + 10 t^2 + 5 (vanishing sub-sums). Same as section 2.
(b) conic / tetrahedral identity (K = 6, 7, 8 models; it is x^5 + y^5 + z^5 = (x+y+z)^5 on q = x^2+y^2+z^2+xy+yz+zx = 0,
    because (x+y+z)^5 - x^5 - y^5 - z^5 = 5 (x+y)(y+z)(z+x) q, checked exactly). **Theorem: no algebraic point of q = 0
    gives a non-degenerate rational relation.** Proof: scale x = 1; need y^5, z^5, w^5 in Q (w = 1+y+z). Write
    y = zeta^i b^(1/5), z = zeta^j c^(1/5), classes B, C in F5 = Q*/Q*^5 locally. q(1,y,z) = 1 + y + z + y^2 + yz + z^2
    has monomial classes 0, B, C, 2B, B+C, 2C; by Kummer independence each class group must sum to 0, so no singleton:
    if B != 0, C != 0 the class 0 needs C = -B and then B, -B, 2B, -2B are 4 singletons; if exactly one of B, C is 0
    the class 2B (or 2C) is a singleton. So B = C = 0: y, z in zeta^. Q, then w in Q(zeta5) with w^5 in Q gives w in
    zeta^k Q, and 1 + zeta^i m + zeta^j n - zeta^k l = 0 is a relation among <= 4 fifth roots of unity with rational
    coefficients; any 4 distinct ones are Q-independent, so the coefficients cancel per root: x = -y, y = -z, w = 0
    (Fermat quintic, trivial), or all four on one root (q(1, m, n) = 0 over R: impossible, q definite). QED.
    So all four known non-rational identities of this family (sqrt5, conic = rot4 = K7 config 30) are useless even
    sporadically, and every Price-type identity over Qbar with K <= 5 is.

## 5. Symmetric (group-orbit) identities: which can descend, and a search of the rational ones
Lemma (proved). Let T1..T4 in Q[X,Y] be the terms of a rational identity and G the group of Moebius maps (over Qbar)
permuting the terms up to scalars. For g in G and sigma in Gal(Qbar/Q), sigma(g) induces the same permutation as g
(apply sigma to g.T_i ~ T_pi(i)), so sigma(g) g^-1 lies in the kernel N of G -> S4. If N = 1 (e.g. the identity is
not a pull-back), G is a finite subgroup of PGL2(Q): cyclic of order 1, 2, 3, 4, 6 or dihedral of order 4, 6, 8, 12
(Beauville, Finite subgroups of PGL2(K)); A4, S4, A5 need -1 to be a sum of two squares. Hence:
- the conic/tetrahedral identity (A4 acting on 4 terms, stabiliser Z3) can never have a rational analogue of the same
  symmetry type, whatever the degree (A4/S4-orbit ansatz: dead over Q, proved);
- a rational identity whose symmetry acts transitively on the 4 terms is a Z4-orbit (regular), a V4-orbit (regular)
  or a D4-orbit (cosets of a non-central involution, contains a regular Z4). D6 acts on 4 terms through V4.
V4 in PGL2(Q) preserving the free set {0, oo}: <t -> -t, t -> c/t>, c in Q*; over C one may take c = 1, and the sqrt5
identity IS the V4-orbit of Y (X + sY)^5... with c = sqrt5 (t -> sqrt5/t maps X+Y to X+sY up to scalars): its
symmetry group is defined over Q(sqrt5), not over Q, which is a second proof that it is not rational.
Z4 in PGL2(Q): fixed points conjugate in Q(i), so the identity must be pure (no free points), cf. rot4.
Search (v4orbit/v4scan.py, v4exact.py; z4scan.py): F = Y^b prod_e P_e^e, terms F, F(-t), F(1/t)t^d, F(-1/t)t^d;
rank <= 3 iff one character projection vanishes: f_i + e2 f_(d-i) = 0 for all i of parity e1 (d even; for d odd the
lift is D4 and the span has dimension 4 or <= 2). Unknowns = coefficients of the P_e (n roots), equations ~ d/4: the
excess is ~ n/4, far smaller than in the general K = 4n search, so large K is cheap.
Results (mod p = 1000003 Groebner + minimal primes; a nonempty ideal is classified per component as DEGEN (another
character also vanishes: two terms proportional), MERGED (repeated/shared roots; COMMON4 = a root common to all four
terms, i.e. a smaller relation times a common factor), GENUINE):
- V4, n <= 2 (exponents 5..7, b <= 6): GENUINE = the sqrt5 identity (n = 1, b = 1; C-model root rho^4 = 1/5) and the
  rot4/tetrahedral identity (n = 2, P = t^2 + c1 t + c0, c1^2 + 2c1 + 2 = 0, roots (1-i)(1+-sqrt3)/2). Calibration OK.
- V4, n = 3 (exponents 5..7, b <= 8): GENUINE = only sqrt5 o (t -> t^3) (P = t^3 + c0, c0^4 = 1/5). Rest DEGEN/COMMON4.
- V4, n = 4 (exponents 5..6, b <= 6): **no GENUINE**; 52 DEGEN components, 20 MERGED, all COMMON4.
- Z4 (C-model t -> it, pure), n = 2..6 (exponents 5..6), p = 1000003 and p = 1000033 (= 1 mod 4, which also allows the
  COMMON4 test, z4_p1mod4.txt): GENUINE = rot4 (n = 2) and rot4 o (t -> t^3) (n = 6) only. Everything else is DEGEN or
  COMMON4 (e.g. P = (t^4 + a) Q: the rotation-invariant factor is common to all four terms). Example of such a fake
  hit at n = 4, checked by hand (z4id.py, exact over Q(zeta8): G = (t^4+1)^5 (t-z^3)(t-z^5), all four terms share (t^4+1)^5,
  the quotient relation has exponents 1: not a Price identity).
So no rational symmetric (Z4 / V4 / D4-orbit) identity in these ranges; every identity found is one of the two known
non-rational ones or a composition of them. (mod one prime: an identity over Qbar could only be missed if 1000003 is
bad for it.)

## 6. A NEW non-rational identity: K = 20, degree 26, over Q(w), w^4 = -125/3 (exact)
Found by the V4 scan at n = 5 (mod p), coefficients reconstructed, then verified EXACTLY (`v4orbit/k20_verify.py`,
Sage over the number field K = Q(w), 3w^4 + 125 = 0; the sum expands to 0):
    P(X, Y) = X^5 + w X^4 Y - (6/5) w^2 X^3 Y^2 + (18/25) w^3 X^2 Y^3 - 3 X Y^4 + (w/5) Y^5,
    Y P(X, Y)^5 - Y P(-X, Y)^5 - X P(Y, X)^5 - X P(Y, -X)^5 = 0      [F - F(-X,Y) - F(Y,X) + F(Y,-X), F = Y P^5]
P is irreducible over K (and squarefree), the four terms share no root, rank exactly 3 (relation (1, -1, -1, 1)).
So: four terms, each = free factor X or Y times the fifth power of an irreducible quintic: K = 20 non-free root
incidences (20 distinct roots), s = 0, d = 26. Not a pull-back (26 = k d' with d' >= 6 impossible), so it is a
genuinely new member of the family, far beyond the K <= 8 range of the general searches. Subfields of K: Q(sqrt-15) only.
**Not rational (proved):** 0 and oo are the only free points and have unique incidence lists, so any Q-model fixes
them: t = lambda tau. Rationality of the terms Y P(lambda X, Y)^5 and X P(Y, lambda X)^5 (coefficient ratios of
P(lambda X, Y) and of P(Y, lambda X)) forces w/lambda in Q and w lambda in Q, so w^2 in Q; but w^2 = +-sqrt(-125/3).
(Equivalently the V4 must be <t -> -t, t -> c/t> with c rational, Lemma of section 5.)
Meaning: with X = x^5, Y = y^5 it is a degree-26 rational curve on the diagonal quintic surface
A^5 - B^5 - C^5 - D^5 = 0 (A = y P(x^5, y^5), ..., D = x P(y^5, -x^5)) over Q(w) -- a parametric solution of
A^5 = B^5 + C^5 + D^5 over a quartic field (r = 5, 3 + 1 terms, even with pure fifth powers), but not over Q.
Shape: the sqrt5 identity is the n = 1 member (F = Y (X + rho Y)^5, rho^4 = 1/5); this one is n = 5, b = 1, same
character (-1, -1). Sporadic rational points of this identity: finitely many (Bezout), not computed.
Coverage of the V4 n = 5 pass: P^5 alone (grp ((5,5))), b = 0..5, all characters: complete; GENUINE = the K = 20
identity above and sqrt5 o (t -> t^5) (b = 5) only. Mixed exponents (5,4)(6,1), (5,3)(6,2), (5,2)(6,3), ...: partial
(several 40-60 s TIMEOUTs, then Singular died with "halt 14" under the memory cap). n >= 6: not done (the alarm-based
timeouts corrupt Singular's state; a per-system subprocess driver is needed). Rational V4 test for any future hit:
in the C-model (c = 1) the coefficients must satisfy f_i/f_j * lambda^(i-j) in Q for one lambda with lambda^2 in Q.

## 7. Summary of this angle (both sessions)
- Descent of non-rational identities to Q: impossible by substitution/composition (any field), by twisted forms, and
  sporadically (exact for sqrt5 and, by Kummer theory, for the conic/tetrahedral identity). Proved.
- Symmetry lemma: a rational identity's symmetry group lies in PGL2(Q) (when it acts faithfully on the terms): no
  A4/S4/A5-orbit identities over Q; the transitive rational types are Z4, V4, D4 only.
- Z4/V4 orbit searches (rational-capable types) up to K = 16-24: nothing rational; they recover sqrt5, rot4 and their
  compositions, and found one NEW non-rational identity (K = 20, d = 26, over Q((-125/3)^(1/4)), section 6).
- Galois-pair gap of the F_p enumerations closed at p = 13 for K7 ex<=3, K7 ex4 small, K8 ex2 (section 3).
No new r = 5 solution, no rational family, nothing for r = 4.
Files (session 2): kummer/kummer_check.py; v4orbit/{v4scan.py, v4exact.py, z4scan.py, z4id.py, z4one.py, k20_verify.py,
v4pure5.py, chain.sh, chain5.sh} and outputs scan_n*.txt, exactp_n*.txt, exact_n2.txt, z4_*.txt, pure5*.txt.
