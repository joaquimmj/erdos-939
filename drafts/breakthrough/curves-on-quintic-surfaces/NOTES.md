# Curves of genus <= 1 on diagonal quintic surfaces: the planar case (02/12/2026)

Status: **complete classification of planar curves of geometric genus <= 1, over C and over Q. Dead end for r = 5:
no such curve over Q has a real point, apart from the trivial lines.** Exact computation + short proofs below.

## Setting
Over C every diagonal surface S(a): sum a_i x_i^5 = 0 is the Fermat quintic F: sum u_i^5 = 0 (u_i = a_i^{1/5} x_i).
A curve C over Q on S(a) that is not a line spans a plane, which is then Q-rational. In x-coordinates (after rescaling
x_i by rationals) every Q-plane with all coefficients nonzero is sum x_i = 0 on a surface sum g_i x_i^5 = 0, g in Q^4.

## Theorem (nodes of plane sections)
Let H: sum beta_i u_i = 0 with all beta_i != 0. The singular points of F cap H are the points u_i = eps_i q_i
(q_i^4 = beta_i fixed, eps in mu_4^4/mu_4) with sum eps_i b_i = 0, b_i := beta_i q_i (so b_i^4 = beta_i^5).
Proof: grad F = (5u_i^4) proportional to beta; the point is then on F by Euler. They are all **ordinary nodes**: the
Hessian diag(u_i^3) restricted to beta^perp has radical {v : A v in C beta = C A u} = C u, since all u_i != 0.
So N(b) := #{eps : eps.b = 0} is the number of nodes, and for an irreducible section the geometric genus is 6 - N.
A non-line component of degree d of a plane section has genus <= 1 only if N >= 6 (d = 2, 3, 4) or N >= 5 (d = 5),
because components meet transversally (all singularities are nodes): d(5-d) nodes between components, plus
self-nodes for d = 4, 5.

## Computation (`planes_fast.py`, exact Gaussian-integer arithmetic)
Every b with N(b) >= 5 is the kernel of a rank-3 triple of eps vectors, or lies on a line annihilated by >= 5 eps.
Enumerating all 41 664 triples and all 2-dim spans (`planes_N5.txt`): **exactly two classes** (up to diag(mu_4^4),
S_4), no 1-parameter family:
1. b ~ (1,1,1,1), 9 nodes: H: sum u_i = 0 on F. Section = 3 lines + the conic
   x^2+y^2+z^2+xy+yz+zx = 0 (x^5+y^5+z^5-(x+y+z)^5 = -5(x+y)(y+z)(z+x)(x^2+...)). Over Q: the Fermat surface itself;
   the conic is **positive definite: no real point**.
2. b^4 ~ (1,1,-1/4,-1/4), 6 nodes. Q-model: surface x1^5 + x2^5 = 4(x3^5 + x4^5), plane x1+x2+x3+x4 = 0.
   Section = the trivial line x1+x2 = 0 = x3+x4 plus a quartic with 2 nodes, **geometric genus 1** (Sage: Curve.genus),
   q = x^4+3x^3y+5x^2y^2+3xy^3+y^4+4x^3z+12x^2yz+12xy^2z+4y^3z+8x^2z^2+16xyz^2+8y^2z^2+8xz^3+8yz^3+4z^4.
   q is **positive definite** (min on the unit sphere ~0.105 > 0, 2e6 random samples; no rational point with
   coordinates <= 30 either): no real point, so no rational point.
Validation: with NMIN = 4 the script finds the 1-parameter families b = (1,-1,c,-c) etc. (pencils of planes through
the standard lines, line + quartic = 4 nodes), as it must (`planes_N4.txt`).

Planes with a zero coefficient (through a vertex of the coordinate tetrahedron): section = cyclic quintic cover
y^5 = f of a line, f a binary quintic that is a sum of <= 3 fifth powers of linear forms. Genus <= 1 forces f = l1^a l2^b
(a+b = 5, 1 <= a,b <= 4) or f = l^5 (5 lines). Waring rank of x^4y is 5 and of x^3y^2 is 4 (rank x^a y^b = a+1, a >= b),
both > 3: impossible. (Hand argument, standard Waring-rank fact cited, not recomputed.)

**Corollary.** On any diagonal quintic surface over Q, every curve of geometric genus <= 1 contained in a plane is a
line or has no real point. Hence plane sections give **no** r = 5 family. Any genus 0/1 curve useful for r = 5 has
degree >= 4 and spans P^3 (e.g. a rational curve of degree >= 4, a space elliptic quartic = intersection of two quadrics,
or higher).

## Side result useful for the K = 6 classification (search/identities_general.py)
The conic of case 1, parametrised with a zero of x at t = 0 and a zero of y at t = oo (`conic_k6.py`, exact over
Q(omega)), is a genuine four-term Price-type identity with **K = 6**, structure ((0,),(1,),(2,3),(4,5)), d = 10,
pattern ((0,(5,)),(5,(5,)),(0,(5,5)),(0,(5,5))):
  x = -2 s (s+1), y = 2 (s+1/3), z = (2w+2)(s+2w/3+1/3)(s-w/3+1/3), w4 = -2w (s-2w/3-1/3)(s+w/3+2/3), sum of 5th powers = 0.
In /home/user/k6out this is `K6_part3.txt: MODHARD ((0,), (1,), (2, 3), (4, 5)) 2 10 ...`, and `MH_part3.txt` has
**TIMEOUT** for it. So that system must NOT end up excluded: it is a positive control. (Not defined over Q: the
conic has no real point; the identity cannot be made rational, it is not a counterexample to anything claimed over Q.)
Its images under Aut(F) give further K = 6 identities over Q(zeta_15); any "no identity for K = 6 over C" claim is false.

## Not done
Non-planar curves (space elliptic quartics = complete intersections of two quadrics, rational curves of degree >= 4).
Literature check on curves of low genus on the Fermat quintic beyond lines (Schuett-Shioda-van Luijk on lines) not done.
