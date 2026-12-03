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
