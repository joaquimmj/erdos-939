# Angle: genus-1 fibrations / elliptic curves for r = 5 (03/12/2026)

Status: **no new solution, no family.** One small theorem (proved), several exact/mod-p negative computations,
one rational-but-useless identity (rank 0 curve). Details and rigor levels below.

## 0. Reduction (what "a genus 1 family" must look like)
A family of solutions a+b+c = e along a curve is a map from a curve C to the plane a+b+c=e in P^3 (= P^2 with four
lines L1..L4). Writing f_i = L_i|C, the values at P in C(Q) are 5-powerful outside a finite set S of primes iff at every
point Q of the normalisation where some f_i vanishes, the "induced orbifold multiplicity" m_Q = ceil(5/mu_Q) (mu_Q =
contact order) can be met by the points P. Infinitely many points need the orbifold (C~, sum (1-1/m_Q) Q) to be
non-hyperbolic (Faltings + Campana/abc heuristics):
- g(C~) = 1: every contact >= 5 (pure genus 1, no free points at all);
- g(C~) = 0: profile of points with m_Q >= 2 is spherical ((5,5) = Price setting of the repo, (2,2,n), (2,3,3), (2,3,4),
  (2,3,5)) or parabolic ((2,2,2,2), (3,3,3), (2,4,4), (2,3,6)); parabolic profiles are exactly the "genus-1 fibrations":
  the Campana points come from the genus-1 curves u = b1^3 s1^2, v = b2^3 s2^2, ... (one curve per cube-part choice).
So "choose shapes so that the remaining equation is genus 0/1" is equivalent to finding a 4-term relation of one of
these kinds. Plain shapes A x^p + B y^q = const (fix other variables) have genus >= 2 for p >= 5: useless.

Wronskian count on a genus-1 base (Wronskian of 3 sections of degree d has degree 3d, no -6): with all contacts >= 5,
4d - 2N <= 3d, N <= 4d/5 : NOT contradictory, so pure genus 1 is not excluded by abc-for-function-fields.
Parameter count (pure genus 1, term divisors D_i, n_i distinct points, deg d): parameters sum n_i - 3 (positions,
+1 modulus, -1 translation, -3 linear equivalences D_i ~ D_1), conditions d - 3 (4 sections of a d-dim space
dependent). Since sum n_i <= 4d/5, always overdetermined by >= d/5: solutions only from special (symmetric) structure.

## 1. Pure genus 1, one point per line (d <= 9, or d = 10, 12 single points) -- exact over Q(t)
D_i = d*P_i, so P_i - P_j in E(Q)[d]: torsion. `pureE/torsion_hyperflex.py`, `pureE/z2fam.py`: for each Kubert family
(rational point T of order 5,6,7,8,9,10,12; Z/2xZ/4, Z/2xZ/6), all 4-subsets of the torsion points, gcd of the 4x4 minors
in Q[t] (exact). Results (`pureE/out_*.txt`):
- d=5 (Z/5): every 4-subset dependent iff t^2 - t - 1 = 0 (t = golden ratio): a plane quintic of genus 1 with FIVE
  5-fold tangent lines, over Q(sqrt5) only.
- d=6 (Z/6): subsets {O,T,3T,4T} (and its negative) dependent iff t = -1/4: **rational**. E: y^2+5/4xy+3/16y = x^3+3/16x^2,
  minimal model y^2+xy+y = x^3+x+2 (conductor 30, j = 357911/2160). A genuine 4-term relation of functions with single
  6-fold zeros -> would give 6-powerful (!) 3+1 solutions, but **rank E(Q) = 0** (Sage), E(Q) = Z/6: useless.
- d=7, 9, 12: no rational t (12: only degenerate t = 1; 10: only the degenerate t^2-3t+1 = 0 of the parametrisation).
- d=8 (Z/8): {O,2T,4T,6T} iff an irreducible quartic in t. Z/2xZ/4, Z/2xZ/6: only singular fibres or irrational t.
So: **the only pure genus-1 single-point relation over Q is on 30a-type curve of rank 0.** (Z/2xZ/8 not run; Z/2xZ/6,
d=12 partially run, killed for time.)

## 2. Theorem (orbit relations under a rational point of prime order) -- proved
Let E/Q, T in E(Q) of prime order l >= 5, l | d, h in L(dO) defined over Q, and A f = (f o tau_T) * phi with
div phi = d(-T) - d(O) (phi over Q), H_k = A^k h (the functions with divisors div h translated by kT).
If four of the H_k are linearly dependent, then all H_k are proportional (div h is T-invariant).
Proof. A is Q-linear on L(dO) with A^l = mu in Q*. Over Qbar, h = sum h_rho over the eigenvalues rho (rho^l = mu);
sum_{k in S} c_k A^k h = 0 iff p(rho) = 0 for all rho in J = {rho : h_rho != 0}, p(z) = sum_S c_k z^k. Writing
rho = lambda*zeta^j this is the 4 x |J| matrix (zeta^{jk}) times diag(lambda^k); by Chebotarev's theorem every square
minor of the l x l Fourier matrix (l prime) is nonzero, so |J| <= 3. J is Galois-stable (h and A are rational). If mu is
not an l-th power, z^l - mu is irreducible, one orbit of size l >= 5. If mu = lambda^l, orbits are {lambda} and the
l-1 >= 4 others. Hence J = {lambda}: h is an eigenvector, A h = lambda h. QED
This explains the sqrt5 phenomena: the d=5 golden-ratio curve above, the d=10 orbit search below, the repo's K=4 identity
and the e2 identity are all symmetric under order-5 structures and are forced into Q(sqrt5) (subfield of Q(zeta5) where
the Galois orbit {1,2,3,4} splits as {1,4},{2,3}). For composite orders (4, 6, 8, 10, 12) the obstruction weakens
(e.g. Z/6 gives the rank-0 example above).

## 3. d = 10 orbits of (x-a)^5 under Z/5 -- mod p scan
`pureE/orbit10_modp.py`: (t, a) in F_p^2 with rank{H_0..H_4} <= 3. p = 1009: two solutions, t = 242, 763 (t t' = -1,
t + t' = -4: t^2 + 4t - 1 = 0, t = -2 +- sqrt5); p = 1013 (5 non-residue): none. Consistent with the theorem: over Q only
sqrt5. (mod p evidence; the theorem makes it rigorous that no rational solution exists.)

## 4. Genus-0 base with parabolic / spherical orbifold profiles (`prof.py`, Gröbner mod two primes)
Earlier pass of this angle (files `e1_K*.txt`, `e2_K*.txt`, `ico_K*.txt`, `dih_K*.txt`): four terms
T_i = c_i t^a0 (t-1)^a1 [oo^ainf] prod (t - r_j)^e_j, thresholds ceil(5/m) at the special points, 5 at extra roots,
Wronskian-filtered (sum of point costs <= 3d - 6), every pattern up to K extra-root incidences.
- (3,3,3) parabolic [thresholds 2,2,2], K <= 3: 3 112 systems, 0 survivors.
- (2,3,5) icosahedral [2,3,1], K <= 3 (also covers (2,3,3), (2,3,4), (2,4,4), (2,3,6) since thresholds coincide): 2 955 systems, 0.
- (2,2,n), n >= 5 dihedral [3,3,1], K <= 3: 710 systems, 0.
- (2,2,2,2) parabolic [3,3,3 + a 4th point with threshold 3], K <= 3: 240 systems, 3 mod-p survivors = one identity
  (t-1)^3 + l2 t^3 (t-5/4)^3 + l3 (t-r1)^6 + l4 (t-r2)^6 = 0 with r1, r2, l3, l4 conjugate in Q(sqrt5)
  (`verify_e2.py`, exact): terms 3 and 4 are Galois-conjugate, so it gives nothing over Q. K = 4 run interrupted (partial, 0).
These are mod-p exclusions (two 29-bit primes), not exact proofs.

## 5. Arithmetic needed if a parabolic identity existed (not reached)
For (2,2,2,2) with branch points 0,1,lam,oo: need X, Z, X-Z, X-lam Z all powerful (each p-adic valuation 0 or >= 2),
which is a union over cube parts (b1..b4) of genus-1 curves b1^3 s1^2 - b2^3 s2^2 = b3^3 s3^2, b1^3 s1^2 - lam b2^3 s2^2
= b4^3 s4^2; one curve with a rational point of infinite order and the right local behaviour at the primes of the
coefficients would suffice. Not needed since no rational identity was found.

## 6. Nitaj / Cohn / Walsh models, and why they do not transfer directly
r = 3 (a+b=c, 3-powerful) is solved through cubic curves a X^3 + b Y^3 = c Z^3 (genus 1, Cohn 1998: start from one
solution a+b=c, i.e. the point (1,1,1); Walsh 2024: x^3+y^3 = p^4 z^3 with positive rank). The r = 5 analogue is the
diagonal quintic SURFACE A x^5 + B y^5 + C z^5 = D w^5 with (1,1,1,1) from a known solution (Kitamura, Cambie). It is
of general type; genus <= 1 curves on it through (1,1,1,1) would be needed. Plane curves are excluded by the
classification in ../curves-on-quintic-surfaces; non-plane curves are open there. Lines need coefficient ratios to be
+-5th powers: Kitamura's classes mod 5th powers are 17, 7, 3*7^3, 3^2*13^2: no such pairs, no lines.

## 7. V4-orbit ansatz for the (2,2,2,2) profile (`v4orbit/`) -- mod p scans + exact elimination
Equivalently: pure genus-1 relations on y^2 = x(x-1)(x-lam) whose four term divisors are the translates of one
[-1]-symmetric divisor by E[2]. On the x-line: h = X^A0 (X-Z)^A1 (X-lam Z)^AL Z^AI prod (X - a_i Z)^m_i and its images
under the Klein group V4 = {x -> lam/x, (x-lam)/(x-1), lam(x-1)/(x-lam)}; relation = rank of the 4 forms <= 3.
(The first Gröbner version `v4orbit.py` was too slow; `v4scan.py` scans lam in F_p and takes gcds in F_p[a].)
Validity: if all four branch exponents A are > 0, the product B^3 of the branch forms divides every term (gcd != 1):
excluded (this produced a spurious genus-0 family 3a^5 - 5(lam+1)a^4 + 10 lam a^3 - 5 lam^2 a + lam^3 + lam^2 = 0, with
rational points e.g. (lam, a) = (125/4, 15/4), for the pattern (3,3,3,4; 5), useless for that reason: after removing
B^3 the terms are L_g * M_g^5 with L_g linear, i.e. the hyperbolic (5,5,5,5) profile).
Results, one extra root (R = 1), branch exponents in {0,3..6}, m in 5..10, N = deg <= 18, p = 41 (+ p = 31, 43, 61 to N <= 12):
- Z^3 (X - aZ)^5 (N = 8): exact solutions (`exact_pat.py`): 175a^2 + 154a - 5 = 0 (and S3-images), field Q(sqrt21),
  lam in Q(sqrt21). Not rational, and cannot be made rational (each term carries one branch point, so the 4 branch
  points would be rational with irrational cross-ratio lam).
- Z^5 (X - aZ)^5 (N = 10): 3a^2 - 3a + 1 = 0 (Q(sqrt-3)), the known conic on the Fermat quintic (cf. curves-on-quintic-surfaces).
- nothing else valid. A rational solution would reduce to a hit mod 41 (mod-p evidence, not proof).
Two extra roots (R = 2, `v4scan2.py`, p = 41, N <= 16, branch exponents in {0,3,4}, (m1,m2) in {(5,5),(5,6),(6,6),(5,7)}):
no hit except (0,0,0,3;5,6) at the same lam as the sqrt21 solution (an extension of it, irrational). Pattern
(0,3,3,0;5,5) not reached (time limit). `v4orbit/s2_41.txt`.

## 8. Z/4 orbits (Galois-admissible composite order), d = 16 -- mod p scan
`pureE/orbit4_modp.py`: E_t with rational 4-torsion T (Tate b = t, c = 0), base h = (x-a)^5 (x - x(2T))^3 [kind A],
(x-a)^5 [B], (x-a)^8 [C]; rank of the 4 translates <= 3. A, B: hits only at isolated t that vary with p (p = 211: 1,
p = 223: 2, p = 227: 0) -> no rational (t, a). C: only the degenerate a = 0 and a = 2t families (orbits with repeated
divisors). Mod-p evidence only.

## Bottom line
- Proved: Theorem of section 2 (no 4-term relation among translates of one rational function by a rational point of
  prime order >= 5); reduction of section 0.
- Exact over Q: single-point pure genus-1 relations exist over Q only on the conductor-30 curve (rank 0) [Z/5..Z/10, Z/12,
  Z/2xZ/4, Z/2xZ/6 d=6 checked]; V4 R=1 patterns Z^3(X-aZ)^5 and Z^5(X-aZ)^5 have only sqrt21 / sqrt-3 solutions.
- Mod p: no rational V4-orbit (2,2,2,2) identity with <= 2 extra roots and degree <= 16-18; no rational Z/4 orbit
  identity at d = 16; parabolic/spherical profile searches K <= 3 empty except the Q(sqrt5) identity.
No r = 5 solution, no family. The recurring obstruction: every symmetric configuration that does solve the
overdetermined system lives in a quadratic field (sqrt5, sqrt21, sqrt-3) or on a rank-0 curve.
