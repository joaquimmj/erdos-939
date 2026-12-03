# Elliptic-function-field identities for r = 5 (03/12/2026)

Status: **dead end for Q, with exact proofs for the two least-overdetermined classes (h = 1, and symmetric h = 2).
Side result (geometric): the Fermat quintic surface F5 contains a genus-1 curve of degree 5 that is not planar.
It comes from an explicit four-term identity on an elliptic curve with j = -25/2 over Q(sqrt5), and that curve has rank 0 there.**

## Framework (proved)
Let C be a curve of geometric genus 1 on a diagonal quintic surface S(a): sum a_i x_i^5 = 0, with C not a line. Let
B = image of C under (x_i) -> (a_i x_i^5) in the plane X1+..+X4 = 0. Then C -> B is abelian (a subgroup of mu5^3) with
inertia of order 1 or 5. Riemann-Hurwitz excludes genus(B) = 0, because then n*4/5 = 2. So B is elliptic, C -> B is unramified,
and the functions v_i = a_i x_i^5 / (a_4 x_4^5) on B have all orders divisible by 5. Equivalently: sections s_1..s_4 of a line bundle L
on B with div s_i = 5 A_i, A_i effective of degree h, sum lam_i s_i = 0, with no 3-term subrelation (a 3-term relation is
impossible: degree-5 map totally ramified over 3 points). Over Q every A_i must be Q-rational and
[A_i] - [A_j] lies in E(Q)[5], which is either 0 or Z/5. E(Q) then needs positive rank. Values s_i(P) are c_i * (5th power) with
c_i in a finite set (Kummer map), which gives 5-powerful terms.
Function-field abc (genus-1 Wronskian/Pluecker, d/omega has no zeros): sum_v (e1+e2-3)(v) = 3H with H = 5h. This is
**not** violated by any configuration. In genus 1 the budget is 3H, against 3H-6 in genus 0, so abc alone excludes nothing.
Dimension count: the space of configurations has dimension 4h, there are 5h conditions, so the expected dimension is -h.
Symmetric configurations under the negation iota (A2 = iota A1, A4 = iota A3) split into even and odd parts and lower
the number of conditions. This makes h = 1 and h = 2 exactly determined.
If E(Q)[5] = 0, all A_i are linearly equivalent, so the s_i are 5th powers of sections of L(D). For h = 2 this is impossible
(binary quintics: 4 fifth powers of linear forms are independent). For h = 3 C is planar, which is the sibling `curves-on-quintic-surfaces`
case (planar classification: no real points).

## h = 1 (complete, exact): `h1_exact.py`, `h1_golden.py`
Over Q: A_i = P_i in E(Q) with P_i - P_1 in E(Q)[5] = <P>. Translate so the configuration is {P,2P,3P,4P}
(all 4-subsets of <P> are translates). Use Tate normal form E_b: y^2+(1-b)xy-by = x^3-bx^2 with f_k in L(5O), div 5(kP)-5O.
The gcd of the 4x4 minors is **b^2 - b - 1**. So there is no rational b, and **no h = 1 family over Q (proved)**.
For b = golden ratio phi: **f_P - f_2P - f_3P + f_4P = 0** (checked exactly: reduced to 0 modulo the curve). Here j(E) = -25/2.
E is not CM. Sage 2-descent gives rank E(Q(sqrt5)) = 0, so there are only finitely many points even over Q(sqrt5).
Geometric corollary: F5 (over Qbar) contains the image of the 5-cover where the f_k become 5th powers. It is a genus-1 curve
of degree 5, not a line. It is also non-planar, given the sibling planar classification.
Mechanism: the identity says odd(f_P) = odd(f_2P), which is ONE condition on the 1-parameter X1(5).

## h = 2, negation-symmetric (complete for these cases, exact): `h2_sym.py`, `h2_S2.py`
S1: A2 = iota A1, A4 = iota A3, A1 in |O+k1 P|, A3 in |O+k3 P|. The identity holds iff odd parts are proportional: 3 equations in (b,m1,m3).
(k1,k3) = (1,1),(1,2),(2,2) (the others by symmetry; the counts for (1,2) and (1,3) agree: 26 points each over Qbar).
The solution sets are 0-dimensional (8, 26, 8 points), and every prime component over Q has degree >= 2: **no rational point**.
S2: A1, A2 iota-invariant ({Q,-Q}), A3/iota A3 a pair. The identity holds iff the even part of s_A3 has binary Waring rank <= 2
(3x3 minors of the Hankel matrix). k=1: components of degree 3 (b = 3), 16 and 12. k=2: 3 (b = -1/3), 12 and 16. **No rational point**
(b = 3 and b = -1/3 are rational, but there m is a root of an irreducible cubic, so A3 is not Q-rational).
Gap: the symmetry centre was taken as the origin of the Tate model. A Q-rational configuration whose centre is
not Q-rational would have j in Q but b irrational. This gap is **closed**: b is an invariant of (Pic^0(E), class of P), so it does not depend on the origin or centre.
A Q-configuration needs that class in E(Q)[5], hence b in Q. In `j_check.py` the S1 b-polynomials have degrees 2, 2+2+6 and 2: all irrational.
Their j values are partly rational (-24389/12, -102400/3, -25/2), so these are Q-curves whose 5-torsion point is defined only over a quadratic field.
For S2, the b-polynomial factors have degrees 1 (b = 3, -1/3), 4 and 6. `b3_check.py`: at b = 3 the even part is E3 = (X-a)(X-c)^4. That is
**tangential**, i.e. Waring rank 5: a closure artefact, not an identity. E_3 also has rank 0 over Q. (b = -1/3 is the
b -> -1/b image of b = 3; I did not recheck it separately.)
**Conclusion: no Q-rational four-term identity with h = 1, or with h = 2 and negation symmetry (exact computation).**

## Not done / remaining
- Non-symmetric h = 2: expected dimension -2. The earlier mod-p scan `scan_h.py` (p = 31) finds hits; the F_p-rational
  "neg-sym" hits should be reductions of the S1/S2 points above. Not cross-checked.
- h >= 3 with torsion classes: overdetermined by >= 1 even with symmetry (odd-part count floor((5h-3)/2) vs 2h-1 params).
