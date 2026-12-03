# homotopy-k7: numerical search for four-term Price-type identities, K = 7 (and K = 6 MODHARD, K = 8)

Status: work in progress, results below are labelled (exact / numerical / heuristic).

## Method
- Framework of notes/o3_identities.md: T1+T2+T3+T4 = 0, T_i = l_i t^a_i prod (t-rho)^e, e >= 5, 0 and infinity free.
- Unknowns: free roots (one root normalised; two or three when the configuration has a larger symmetry group,
  all a_i = 0 and/or all b_i = 0), lambda_2..lambda_4. Equations: F(t_j) = 0 at d+1 points of the unit circle
  (equivalent to F = 0 since deg F <= d).
- Solver (`nsolve.py`): batched complex Levenberg-Marquardt from random starts (numpy), then Gauss-Newton refinement at 60
  digits (mpmath). A solution is kept only if the 60-digit residual is < 1e-45, the refined point stays within 1e-6 of
  the double-precision one, roots are distinct / nonzero / finite, all lambda != 0, and no two-term sub-sum vanishes.
  (Spurious near-degenerate minima, e.g. roots coalescing at +-1, are rejected by this; see out_K4.txt SPURIOUS lines.)
- Excess = (#equations) - (#unknowns) = d - L - 2 + dim G, dim G = 1 (t -> ct), +1 if all a_i = 0, +1 if all b_i = 0.
  For K = 7: excess >= 2 for every configuration (L <= 7, d >= 10). A solution needs a "reason" (symmetry, geometry).

## Symmetric configurations (`symenum.py`)
For K = 7 the only possible nontrivial symmetry of an identity fixing {0, inf} is an involution iota: t -> c/t
(normalised c = 1): t -> -t forces K even (incidences pair up without fixed points), t -> zeta_n t with n >= 3 forces
n | K (term orbits of size n or pullbacks). iota-symmetric configurations: involution sigma on terms, involution pi on
root labels, fixed labels = +-1, pairs (z, 1/z); F is then (anti)palindromic and only ~d/2 equations are independent.
Counts for r = 5 (configs by excess = effective equations - unknowns):
- K = 5: excess 1..6 (8k configs); K = 6: one config of excess 0, 79 of excess 1; K = 7: 70 structures,
  2 configs of excess 0, 38 of excess 1, 530 of excess 2, 3256 of excess 3, 214k in total.

## Calibration
- K = 4, iota-symmetric, excess <= 1 (311 configs): finds exactly the known sqrt(5) identity (11 equivalent labellings),
  nothing else. (out_K4.txt)
- K = 5 iota-symmetric excess <= 2 (175 configs): nothing (consistent with the exact K = 5 closure). (out_K5.txt)

## K = 6: nonrational identities exist (independent numerical rediscovery; exact check)
iota-symmetric K = 6, excess <= 1 (80 configs, out_K6.txt): 11 configs with genuine solutions (60-digit residual < 1e-45),
all of "conic type" (d = 10, every exponent a, b, e a multiple of 5): they are placements of the classical identity
  x^5 + y^5 + z^5 = (x+y+z)^5  on the conic  x^2+y^2+z^2+xy+yz+zx = 0
(curves-on-quintic-surfaces/NOTES.md found the same conic independently). Exact form found here (sympy, expanded to 0):
  (t^2 - t - 2)^5 + w (w^2 t^2 - w t - 2)^5 + w^2 (w t^2 - w^2 t - 2)^5 + 243 t^5 = 0,   w = exp(2 pi i/3)
(the 3-section of A = (t^2-t-2)^5: the coefficients of t^2 and t^8 of A vanish, that of t^5 is -81).
This is the K6 system `MODHARD ((), (0, 1), (2, 3), (4, 5)) 1 10 ((5, ()), (0, (5, 5)), (0, (5, 5)), (0, (5, 5)))`
(K6_part*, still pending in the MODHARD pass): it must NOT come out excluded. Not real (conic positive definite).
Numerical pass over the pending K = 6 MODHARD systems of excess 3-4 (151 of the 4553 not yet excluded; S = 1000 starts):
only two configs with solutions, both conic placements (out_K6mh_ex34.txt).

## Session 2 (03/12/2026, container restarted: earlier chains were killed)
### Solver calibration on the general (non-symmetric) set-up (`run.py`, `calrate.py`)
- K = 4 general configs of excess 1 (gcfg_K4_ex1.txt, 14 configs): the sqrt(5) identity is found in all 6 configs that
  contain it (out_gK4_cal.txt). 
- K = 6 conic identity as a general config of excess 3 (gcfg_K6_conic_cal.txt): found, but the hit rate is only
  ~0.4-0.6 % of random starts (4-6 per 1000, independent of the iteration count 150-500). So a numerical run with
  S = 500 starts misses an isolated solution orbit with probability ~ e^-2 per config: the earlier numerical K = 7
  general negatives (excess 2: 10 configs, S = 4000: 0 solutions; excess 3: 60 configs only) are evidence, not proof.

### New exact slice: identities symmetric under t -> -t (`negsym.py`), the symmetry of Price's identity
Terms permuted by t -> -t (sigma on terms, fixed-point-free pi on root labels, roots (z, -z)), relation F(-t) = eps F(t).
Unknowns: one z per root pair (first = 1) and one lambda per term orbit: tiny systems, decided exactly over Q (Singular).
Calibration: R = 3 finds (t+1)^3 - (t-1)^3 = 6t^2 + 2 and (t+1)^4 - (t-1)^4 = 8t^3 + 8t; R = 5, K = 4 finds the sqrt(5)
identity (which is t -> -t symmetric). R = 5, K = 6: 68 535 systems, no survivor (consistent with the K = 6 classification).
R = 5, K = 8: 2 548 128 systems (`neg8/`, chain_neg8.sh), see results below.

### Exact K = 8 identity with the order-4 rotation t -> i t (`rot4.py`, `rot4_verify.py`, exact sympy expansion = 0)
A rotation symmetry t -> zeta t of order n >= 3 needs n | K (shown before); for K = 8, n = 4, all four terms are
A(i^j t) with the same a, b, so a = b = 0 and d = 10 by the Wronskian bound, A = (t-1)^5 (t-rho)^5, and some residue
class of exponents mod 4 must have all coefficients 0. Exact: class 3 (t^3, t^7) vanishes iff rho = -1 (degenerate:
A(-t) = A(t)) or rho^2 + 4 rho + 1 = 0. So
      sum_{j=0..3} i^j A(i^j t) = 0,   A(t) = (t - 1)^5 (t + 2 - sqrt 3)^5        (verified: expands to 0)
a genuine K = 8 identity over Q(zeta_12), 8 distinct non-free roots {i^k, i^k (sqrt3 - 2)}, a = b = 0 (so it is a
relation between fifth powers of four binary quadratic forms Q_j, homogeneously sum c_j Q_j(X, Y)^5 = 0).
**Not rational, proof (exact):** with D = discriminant and J the polar form of the discriminant on binary quadratics,
the GL2-invariants of the four forms are J_jk^2/(D_j D_k) = 1/9 for all j != k and J_jk J_kl J_lj/(J_jj J_kk J_ll) = -1/27
(`rot4_inv.py`): the normalised Gram matrix is that of a regular tetrahedron (diag 1, off-diagonal of modulus 1/3), which
is definite (Gershgorin). If some Moebius change of variables (any change, 0 and infinity play no role since a = b = 0)
made the four forms real, their Gram matrix would be a real form of the polar of 4ac - b^2, which has signature (1, 2):
impossible. So no real, a fortiori no rational, model exists.

## Session 3 (03/12/2026): exhaustive F_p search per configuration (`modp/modp2.c`, `modp/drive.py`)
Why: the LM solver's hit rate on a known isolated solution is only ~0.3 % per random start (re-measured: 6/2000 on the
conic config for sigma 0.2-1.0 and 200-600 iterations; variable projection 0/2000), so numerical negatives are weak.
Method (exact over F_p, per configuration): first dimG labels fixed to 1, -1, 2 (as in setup_general), the other
u = L - dimG labels run over all of F_p^* (pairwise distinct). Filter by two 4x4 determinants (term values at 4 points),
then exact rank of the (d+1) x 4 evaluation matrix (p > d). HIT = rank 3 with all four lambdas nonzero (minimal relation).
- Any identity over Q (a fortiori a rational Price-type identity) reduces to an F_p-point of its configuration for every
  p outside a finite set (denominators, coalescing roots, lambdas vanishing mod p, normalisation hitting 0/inf). So two
  primes make missing a rational identity very unlikely; one prime already detects it unless p is one of those bad primes.
- An identity over a number field F is seen at p iff p has a degree-1 prime in F (e.g. half the primes for a quadratic F).
- Spurious F_p hits: expected ~ p^(-excess) per configuration (rank <= 3 is codim d - 2 in u = d - 2 - excess unknowns).
Calibration (all three known non-rational identities found, nothing else):
- K = 4 excess 1 (14 configs), p = 19 (5 is a square mod 19): sqrt(5) identity in exactly the 6 configs where the numerical
  run found it (configs 2, 4, 5, 8, 9, 11), no other hit.
- K = 6 conic config, p = 19 (= 1 mod 3): 16 hits (the solution orbit); p = 23 (= 2 mod 3): 0 hits, as it must.
- K = 8 rot4 config (all a = b = 0, d = 10), p = 37 (= 1 mod 12): 16 hits.
Speed: ~3.6e6 root tuples/s on an idle core (19^6 tuples in 0.7 s); ~6x slower here under nice -n 19 (cores saturated).

### K = 7, general configurations of excess <= 3, p = 19 (exact over F_19; `modp/K7_ex23_p19.txt`)
All 1382 configurations of `gcfg_K7_ex2.txt` + `gcfg_K7_only3.txt` (10 of excess 2, 1372 of excess 3; u = 5-6 free
roots), 1.21e10 root tuples in total. **Only one configuration has F_19-points: config 30**
`(3, ((0,1),(2,3),(4,5),(6,)), 10, ((0,(5,5)),(0,(5,5)),(0,(5,5)),(0,(5,))))` (16 hits, two 8-point orbits).
Explained exactly: (i) mod 19 the four quadratic forms of each hit (fourth one Y(X - rho6 Y)) have all normalised
pairwise invariants J^2/(D D') = 1/9, i.e. it is the tetrahedral (conic = rot4) identity with one of its 8 roots sent to
infinity; (ii) `modp/lift.py` over Q: the ideal of config 30 is 0-dimensional of degree 16, every root lies in Q(sqrt -3)
(r6 = +-1/3, the other roots are roots of x^2 + 1/3, x^2 -+ 2x + 7/3; l2, l3 primitive cube roots of 1, l4 = +-32).
Remark (exact): the K = 6 conic identity and the K = 8 rot4 identity are the same identity up to Moebius: for the conic
placement the four forms are the lines x, y, z, x+y+z restricted to the conic q = x^2+y^2+z^2+xy+yz+zx, and with the dual
quadric q^-1 = (1/2)[[3,-1,-1],[-1,3,-1],[-1,-1,3]] their normalised Gram entries are all -1/3 or 1/3: the regular
tetrahedron of the rot4 invariants. K = 6, 7, 8 = how many of its 8 roots sit at 0 / infinity.
**Consequence (exact mod 19 + spurious-free):** no K = 7 Price-type identity of excess <= 3 over any number field in
which 19 has a degree-1 prime, except the tetrahedral one; in particular none over Q unless 19 is a bad prime for it
(second prime: see below).
