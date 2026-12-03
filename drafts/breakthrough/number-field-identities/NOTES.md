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
