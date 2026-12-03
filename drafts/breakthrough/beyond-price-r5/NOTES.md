# Angle beyond-price-r5: Price-type identities beyond P^1 (03/12/2026)

Status: **no r = 5 solution, no family.** New exact elliptic identities, all useless over Q (rank 0 or not over Q),
a short proof that degree-10 two-contact elliptic identities need rational 5-torsion, and a bug found in a
sibling script. Rigor tags: [proved], [exact], [mod p], [heuristic].

## 0. Where Price-type identities can live
Price for r >= 6: (X+Y)^r - (X-Y)^r = sum over odd j of 2 C(r,j) X^{r-j} Y^j, with X = x^r, Y = y^r. That is ceil(r/2)+1
terms, which is at most r-2 only when r >= 6. For r = 5 there are 4 terms on the right, one too many (notes/o3_r5.md).
The sibling multivariate-identities angle proved that every polynomial family, in any number of variables, restricts
to a one-variable P-identity, and that spherical orbifold curves compose into P. So a family that is not of P type
must be a genus-1 curve: G1 (E with four sections of one line bundle, all zeros of order >= 5) or E3/E4. Here:
**G1 over Q, classified by contact type.** Each of the four lines of P^2 (x, y, z, x+y+z) meets the image of E in
contact points of multiplicity >= 5, adding up to d.

## 1. Single contact (one point per line, order d), d = 5..12. For d <= 9 this is FORCED (5 + 5 > d).
Over Q each contact point is fixed by Galois, so it is rational. With P_1 = O, the T_i = P_i - P_1 lie in E(Q)[d]. By
Mazur the group they generate is Z/N (N <= 10, 12) or Z/2 x Z/2N (N <= 4). So the problem is a finite list of
one-parameter families: Kubert curves, plus the curves where the 2-torsion splits.
`g1_cc.py` (pure Python, mod p) covers every Mazur group, every 4-subset {O, T2, T3, T4} and every d in 5..12
divisible by the exponent. The local expansion is checked by an assertion. Runs at p = 211 and 401 (`scan_full.log`).
`jclass.py` explains **every** hit (0 unexplained) as the reduction of one of three identities:
* **Z/6, d = 6**, Kubert t = -1/4, conductor 30, rank 0. Already in multivariate-identities §6.
* **Z/4, d = 8**, NEW [exact, `z4_exact.py`]. E: y^2 + xy + y/2 = x^3 + x^2/2 (b = -1/2), minimal model
  y^2 = x^3 + x + 2, conductor 56, E(Q)_tors = Z/4. With f_k in L(8O), div f_k = 8(kT) - 8O:
    f1 = 2x^4 + 2x^3 - 4x^2y + x^2 - 2xy - y,  f2 = (2x+1)^4,  f3 = 4x^4 + 12x^3 + 8x^2y + 10x^2 + 4xy + 4x + 2y + 1,
    1 - 4 f1 + f2 - 2 f3 = 0 on E (checked: zero after reduction modulo the curve equation).
  Each term has a single zero, of order 8, so this is even an "8-powerful" four-term identity. But the analytic rank is
  0 (PARI), hence rank 0 by Kolyvagin, so only the torsion points remain and the identity is useless.
* **Golden, Z/5, d = 5** [exact, `golden_g1.py`]. Tate form at b^2 = b + 1 (over Q(sqrt5), j = -25/2, a twist of
  50a1). Here 1, f1..f4 (div f_k = 5(kT) - 5O) span only a 3-dimensional space:
    1 + f2 - f3 - f4 = 0  and  f1 + (2b+1) f2 - (b+1) f3 - b f4 = 0  on E.
  This explains the gcd b^2 - b - 1 found by multivariate-identities/g1_torsion5.py, which their notes do not record.
  Over Q at most one of the five lines is rational: the others come in conjugate pairs, and j(b) = -25/2 has no
  rational root b (factorisation in `jfib.py`). So it gives no relation over Z. It belongs to the same "sqrt5 world" as
  the repo's K = 4 identity on P^1 and the E4 survivor.
Conclusion [mod p, two primes; the chance of an accidental hit per subset is ~ p^-(d-3)]: **no single-contact G1
identity of degree <= 12 over Q has positive rank.** For d <= 9 this covers every G1 identity over Q.

## 2. Two contact points, d = 10 [proved, short]
Say every term has div f_i + D = 5P_i + 5P_i', with D a rational divisor of degree 10 and P_i != P_i'. Then
{P_i, P_i'} is Galois-stable, so s_i = P_i + P_i' is in E(Q) and 5 s_i = sum(D). Hence s_i - s_j is in E(Q)[5].
**If E(Q)[5] = 0** then all s_i equal one point s. Take i(P) = s - P, with E/i = P^1, and replace D by the linearly
equivalent, i-invariant divisor 5Q + 5(s - Q), with Q not fixed by i. Then f_i o i = +-f_i. An odd f_i would need odd
order at the 4 fixed points of i, but f_i has order 0 there. So every f_i = g_i o pi, with g_i a binary quintic having
one 5-fold root: g_i = l_i^5. Four fifth powers of distinct linear forms are linearly independent, so there is no
identity. Mixed single-contact terms (10P ~ D) force 2P = s, a fixed point, and again g = l^5.
So a degree-10 G1 identity over Q needs E(Q)[5] != 0, that is the Tate family E_b (1 parameter). Not searched:
the contact points are then free, and the parameter count is over-determined by 2.

## 3. Twists do not help [proved]
On a quadratic twist, rational points P satisfy sigma P = -P, so f_T(sigma P) is a constant times f_{-T}(P). The terms
are individually rational only if every T_i = -T_i, i.e. T_i in E[2]. Then f_T = (x - e_T)^{d/2}, and the identity
becomes four (d/2)-th powers of linear forms on P^1, which are independent for d/2 >= 3. So the rank-0 identities of
§1 cannot be moved to positive-rank twists.

## 4. Bug in a sibling script
multivariate-identities/g1_torsion.py (and g1_torsion5.py, whose branch is unused because its points have Fy != 0)
uses `X = X + F(X,Y)*iF` in the local expansion where Fy = 0. That is Newton's step with the wrong sign, and it happens
exactly at the 2-torsion points. With that sign the expansion fails the check F(X,Y) = 0 (an assertion in this
directory's test). So their **negative** mod-p results for even N, on subsets that contain the 2-torsion point, are
unreliable. Their exact Z/6 identity was verified separately and is not affected. §1 re-covers the single-contact part
with the corrected sign.

## 5. Verdict
The "beyond Price" mechanisms over Q reduce to:
* P on P^1: the repo's K <= 6 exclusions;
* E3/E4 (sibling);
* G1. In G1, single contact gives rigid torsion curves, all found and all of rank 0, and degree-10 two contact needs
  rational 5-torsion.
The only genuinely open G1 territory is d >= 10 with free contact points on Tate curves E_b (d = 10), or with contact
types (5,6), (5,7), (6,6), ... (d >= 11). There the parameter count is over-determined by 2 to 3, so solutions can
only come from special symmetry, as with the golden and Kubert identities. Nothing was found that targets r = 5 over Z.

## Files
g1_cc.py (scanner; CONTROL=1 for cyclic Z/N), scan_full.log, cc_101.log, cc_more.log (the last two are earlier runs
made with the sign bug: superseded), jclass.py, z4_exact.py, golden_g1.py, jgold.py, jfib.py, z4_check.py (symbolic,
too slow: abandoned), g1_full5.py and g1_single.py (Sage versions, too slow under load: abandoned, no result).
