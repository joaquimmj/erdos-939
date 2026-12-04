# Angle: non-symmetric pure genus-1 relations (h = 2, d = 10, and beyond) — exact classification

Status (in progress, see bottom for the final summary).

## Setting (from elliptic-function-field/NOTES.md, reproved here in coordinates)
A Q-rational four-term relation sum lam_i s_i = 0 of sections of a degree-5h line bundle on an elliptic curve E/Q, with
div s_i = 5 A_i (A_i effective, degree h, Q-rational), gives an infinite r = 5 family when rank E(Q) > 0.
5A_i ~ 5A_j forces [A_i] - [A_j] in E(Q)[5]; if that group is 0, the s_i are 5th powers of sections of one bundle
(h = 2: four binary quintic 5th powers, independent; h = 3: plane cubic, the planar case of curves-on-quintic-surfaces).
So E(Q) has a point T of order 5: E = E_b, y^2 + (1-b)xy - by = x^3 - bx^2, b in Q, T = (0,0).
Over Qbar, translate so that the bundle is O(5h O): then each A_i has sum(A_i) = k_i T (k_i in Z/5), and
s_i in L(5h O) with divisor 5A_i - 5h O. b is an invariant of (E, T) (translation does not change it), so a Q-rational
relation gives a rational root b of the b-polynomial computed below. Class patterns (k_1..k_4) are taken up to the affine
group of Z/5 (translation by rational torsion, T -> uT; u = +-2 sends b -> -1/b, which preserves rationality):
h = 2: [0001], [0011], [0012], [0014], [1234]  ([0000] impossible, checked).

Coordinates (setup.py, gen.py): k = 0: s = N^5 with N in L(hO); k != 0: s = N^5 chi_k / (x - x_kT)^5, N in L((h+1)O)
vanishing at -kT, div chi_k = 5kT - 5O (chi_k computed exactly by power series; the division is exact and asserted).
Each N is a point of P^{h-1}; charts = first nonzero coordinate (exhaustive stratification). Unknowns: b, chart
coordinates, lam_2..lam_4 (lam_1 = 1), saturation variable z with
z * b (b^2 - 11b - 1) * lam_2 lam_3 lam_4 * prod_{equal classes} (m_i - m_j) = 1.
Genus-1 abc forbids 3-term relations (a degree-n map totally ramified to order 5 over 3 points violates Riemann-Hurwitz),
so a genuine relation has all lam_i != 0, and removing the trivial "s_1 = s_2, s_3 = s_4" pieces loses nothing.

## h = 2 (d = 10): complete, exact (msolve over Q, multimodular, elimination of all variables but b)
`run2.py 2 ...` -> `out_run2_h2.txt`. Every (pattern, chart):
| pattern | b-polynomial over Q (all charts) | rational b |
|---|---|---|
| 0001 | unit ideal (no solution) | none |
| 0011 | b^2 + b - 1 (chart 0000) | none |
| 0012 | unit ideal | none |
| 0014 | (b^4 - 27b^3 + 139b^2 + 412b + 2536)(b^6 - 3b^5 - 65b^4 + 60b^3 + 2440b^2 - 608b + 384) | none |
| 1234 | b^2 - b - 1 (charts with oo: the h = 1 golden identity, plus a positive-dimensional family over it = translated h = 1 identity times a common 5th power); remaining 0-dim part (GOLD=1 saturation): (b^2 - 4b - 1)(b^6 + 13b^5 - 30b^4 + 435b^3 + 30b^2 + 13b - 1) | none |
The 1234 chart-0000 system is positive-dimensional (golden family), msolve -e crashed on it; its b-polynomial was
obtained instead from mod-p rational parametrisations at 4 primes (bpoly_modp.py, characteristic polynomial of b),
CRT + rational reconstruction from 2 primes, checked at the 2 others (crt_b.py; bp_1234_0000_h2.txt).
Cross-checks: the 0011 polynomial reduces mod 41 to the curve j = 21 where the completeness-critic scan found its [0,0,1,1]
hits; the 0014 factors (degrees 4, 6) are the S2 polynomials of elliptic-function-field; b^2 - 4b - 1 and the sextic
(degrees 2 + 6) match the S1 polynomial degrees there. Singular (exact, over Q) agrees on 0001 and 0011.

**Theorem (exact computation; msolve over Q).** There is no Q-rational four-term relation of sections of a degree-10
bundle on an elliptic curve over Q whose divisors are all 5 times effective divisors (equivalently: every zero of every
term has order 5 or 10). In particular the critic's mod-p candidates b = 91/53, -53/91, 137/128, -128/137 carry no identity
(they are not roots of any of the b-polynomials above); all mod-p hits are reductions of the irrational configurations
over Q(sqrt5) (b^2 +- b - 1, b^2 - 4b - 1), and the degree 4, 6, 6 fields.
