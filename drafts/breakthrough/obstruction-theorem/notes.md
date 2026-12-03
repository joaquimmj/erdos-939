# Obstruction theorems for four-term Price-type identities, r = 5

Setting as in notes/o3_identities.md: a *proper identity* is l1 T1 + l2 T2 + l3 T3 + l4 T4 = 0, all l_i != 0,
T_i = t^{a_i} prod_rho (t - rho)^{e_{i,rho}} (binary forms of degree d, b_i = d - deg T_i), e >= 5 at every nonzero
root ("non-free root"), 0 and infinity free, no point where all four vanish, no two T_i proportional.
K = number of (term, nonzero root) incidences, N1 / N2 = roots carried by one / two terms.

## Theorem A (K cannot be bounded over C; the obstruction must be arithmetic) — PROVED
If (T_i) is a proper identity over a field F with invariants (d, K), then (T_i(t^n)) is a proper identity over F
with invariants (nd, nK): each (t - rho)^e becomes prod_{z^n = rho} (t - z)^e (n distinct simple roots, still
exponent e >= 5), t^a becomes t^{na}; a common zero tau of all T_i(t^n) would give tau^n a common zero (or a_i > 0
for all i); a vanishing subsum or proportional pair would already exist for n = 1.
Applied to the K = 4 identity over Q(sqrt5) (o3_identities.md) this gives proper identities over C with K = 4n for
every n. Consequences:
1. "K is bounded" is FALSE over C.  No inequality between (d, K, exponents, a, b) that holds for all complex
   identities can bound K: Wronskian/Pluecker (incl. Theorem B below), Riemann-Hurwitz on projections,
   Brownawell-Masser, Zannier, Cartan's second main theorem, orbifold Bogomolov-Miyaoka-Yau are all field-blind and
   are all satisfied by sqrt5 o t^n (checked for Theorem B and RH: excess 2(n-1) >= 0, plucker.py / rh.py).
2. Over Q: an identity exists iff a *primitive* one exists (not of the form f(t^n), n >= 2; f has the same
   coefficients, so is over Q too).  Exhaustion "no identity with K <= K0" therefore shows every Q-identity has a
   primitive core with K > K0 — never more.  A full proof for r = 5 needs an argument that uses Q (e.g. Galois:
   conjugate roots must sit in the same term with the same exponent, which sqrt5 violates).
3. Why the general machinery is blind here (heuristic/standard computations):
   - Cartan SMT for a curve P^1 -> P^2 meeting 4 lines with multiplicity >= m (truncation level 2):
     defect sum 4(1 - 2/5) = 2.4 < 3: no contradiction.  For s = 1 (one monomial: L4 met only at 0, infinity):
     1 + 3(1 - 2/5) = 2.8 < 3: still none.
   - Orbifold (P^2, sum (1 - 1/5) L_i): K + Delta = H/5, c1^2 = 1/25, c2 = 1 - 4/5 + 6/25 = 11/25: far from
     Bogomolov's c1^2 > c2, so no finiteness of rational/C^* orbifold curves from Lu-Miyaoka type bounds.
   - Even for s = 1 (where NO complex identity is known, so a geometric proof is not ruled out by Theorem A) the
     linear cone of all these inequalities is non-empty: 3 terms with k simple 5-fold roots each, a = b = 0,
     T4 = t^m, d = 5k satisfies Pluecker (15k - 6 >= 9k + r0 + r_inf) and RH.  Only the parameter count
     (equations d + 1 = 5k + 1 vs unknowns 3k + 2) speaks against it — that is a heuristic, not a proof.

## Lemma 1 (non-degeneracy) — PROVED
In a proper identity V = span(T_i) has dimension 3, any three T_i are independent, and V has no base point.
Proof. No base point: no common zero. If dim V = 2: four pairwise independent members of a base-point-free pencil,
f = T1/T2 : P^1 -> P^1 of degree d with four distinct fibres; a point lies in one fibre only, so at most one
a_i > 0 and one b_i > 0, and Riemann-Hurwitz gives 2d - 2 >= sum_i (d - n_i) >= 4d - K - 2, i.e. K >= 2d; but
4d >= sum deg >= 5K: contradiction (K >= 1).  If dim V = 3 and T1, T2, T3 were dependent, l4 T4 in their span
(dimension <= 2) gives dim V <= 2.  dim V = 1 contradicts pairwise independence.

## Theorem B (sharp local Pluecker inequality) — PROVED
For P in P^1 let o(P) = (ord_P T_1, ..., ord_P T_4) and let nu_1 < nu_2 < nu_3 be the vanishing orders of V at P,
r(P) = nu_1 + (nu_2 - 1) + (nu_3 - 2).  Pluecker for the base-point-free g^2_d on P^1:  sum_P r(P) = 3d - 6.
Two facts restrict nu given o: (i) each o_i is one of the nu_j; (ii) #{j : nu_j >= v} >= min(#{i : o_i >= v}, 3)
for every v (Lemma 1).  Let rmin(o) be the least r allowed (+inf if none).  Then
            sum_{P in {0, inf} U nonzero roots} rmin(o(P))  <=  3d - 6.
Explicit values: single root (0,0,0,mu): mu - 2; shared root (0,0,mu,mu'): mu + mu' - 3 (+1 if mu = mu');
a root in three terms, or a unique minimum among the a_i (or b_i): impossible; at 0: rmin(a) >= sum a_i - 3
(max of sum a - rmin(a) is 3, at a = (0,0,1,2); brute force a in [0,8]^4).
Corollary: d <= 2 N1 + 3 N2 - 6 + c0 + c_inf - #{shared roots with equal exponents}, c0 = sum a_i - rmin(a) <= 3,
c_inf likewise.  Strictly sharper than the repo's d <= 2K - 6 + sum min(a_i, 2) + sum min(b_i, 2)
(K = N1 + 2 N2; the min-sums can reach 6 each).  Checked: sqrt5 identity has excess 0 (all equalities); 695 random
exact relations, pointwise r(P) >= rmin(o(P)) never violated (test_rmin.py).

## Computation: the K = 6 MODHARD residue
results/kgen: 9148 MODHARD systems (7845 distinct keys parsed), of which 2719 were still TIMEOUT/STUCK after
decide_modhard + decide_sp (status in results/kgen/MH_*, SP_* at the time of reading).
apply_modhard.py: Theorem B excludes 2579 of the 2719 (no Groebner basis needed, rigorous given Theorem B).
The Riemann-Hurwitz test on the six projections T_i/T_j (rh.py) excludes nothing more.
140 remain (remaining_after_tests.txt): structures ((0,),(1,),(2,3),(4,5)) [105] and ((),(0,1),(2,3),(4,5)) [35],
d = 11, Pluecker excess 0 (123) or 1 (17).  Consistency: Theorem B never "excludes" a pattern known to be realizable
(sqrt5 pattern passes), and among systems already decided ONE it excludes 4844 of 5126.
decide_wr.py: lambda-free ideal (4x4 minors + Wronskian divisibility forced by rmin) for the 140; see RESULTS below.

## RESULTS of decide_wr.py (lambda-free Wronskian-divisibility ideal)
Sound (sqrt5 pattern: ideal != (1), dimension 0, in 0.1 s), but on the remaining d = 11 six-root systems it did not
finish within 240 s (with minors) / 400 s (without minors) at nice 19 on a saturated machine.  Not pursued further.
Cross-check with the newest /home/user/k6out/SP_part*.txt: 7 of the 140 are now ONE there, 109 TIMEOUT there;
so the residue of the K = 6 mod-p classification is at most 133 systems, all in the two all-distinct-root
structures above, d = 11.

## Files
plucker.py (rmin, excess; self-tests), rh.py (projection RH test), test_rmin.py (random exact check),
apply_modhard.py (filter the MODHARD list), remaining_after_tests.txt (140 systems), decide_wr.py, prune_stats.py
(enumeration-level pruning count; too slow at nice 19 on the big structures, no result).
