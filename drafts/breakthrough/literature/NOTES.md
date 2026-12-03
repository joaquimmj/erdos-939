# Angle: literature (03/12/2026)

Status: **no new solution, no family.** The useful output is the list of sources below, a few short proved remarks, and one
new exact search slice (lopsided solutions by continued fractions), which found nothing. Rigor is marked on every claim.

## 1. What the literature says (read 03/12/2026)
erdosproblems.com cannot be reached from this session (DNS blocked). The local copy `notes/raw/forum_thread_939.html`
(14/11) still has 9 comments, and comments are suspended. GitHub search finds only three repos: this one,
KitaKen1/erdos-939 (Kitamura's check of his solution, plus a one-template search; nothing else) and
yooeonwoo/erdos-939-powerful-sums-lean (Lean: Price r >= 6, Nitaj r = 3; nothing on r = 4, 5).
**No new r = 4 or r = 5 solution or family appears anywhere up to Dec 2026.** Papers in `papers/` (pdf + txt):

| source | content | use for #939 |
|---|---|---|
| Browning–Verzobio, arXiv:2608.24512 (08/2026) "Sums of three powerful numbers" | a+b = c with a p-full, b q-full, c r-full = Campana points on (P^1, Δ_{p,q,r}); unconditional power-saving upper bound N(B) ≪ B^{2/r − η_r + ε}, η_r = 1/r² + O(r^{-5/2}) when p = q = r; uniform bound on generalized Fermat surfaces | the only unconditional result on r = 4: the count up to B is O(B^{1/2−η}). Says finiteness is out of reach. Nothing constructive |
| Gasbarri–Guo–Wang, arXiv:2401.13186; Guo–Nguyen–Sun–Wang, arXiv:2106.15881 | Campana conjecture over FUNCTION FIELDS for toric orbifolds with multiplicity >= ℓ (ℓ effective but huge, not explicit) | the right theorem for "Price identities" (see 2) |
| Hölzl–Kleine–Stephan, arXiv:2409.13439 (J. Aust. MS 2025) | Ramaekers' strong n-conjecture (pairwise coprime, no vanishing subsum, quality → 1) is false for n >= 5; open for n = 4 | see 3 |
| Bajpai–Bennett–Chan, arXiv:2302.03113 | abc ⇒ A∞(k) = 2 for k >= 4 (APs of coprime k-full); constructions for k = 2, 3 only | an AP x0 + x2 = 2 x1 needs one term to carry 2: same rigidity as r = 4 |
| Walsh, arXiv:2404.03970 | r = 3 via x³ + y³ = p^4 z³ and multiples (3pk)P on Y² = X³ − 432p²: the p-adic condition p | z holds on a finite-index subgroup | the "positive rank + component group" trick; for r = 5 it needs a genus-1 curve, see sibling angles genus1-fibrations, elliptic-function-field, curves-on-quintic-surfaces |
| van Doorn 2605.06697, Narumi–Tachiya 2512.07438, Beyer de Ryke 2609.35772 (#940) | APs / gaps / density of k-full | nothing for 939 |

Not reachable (blocked): Browkin–Brzeziński (Math. Comp. 1994), erdosproblems.com, Nitaj's page.

## 2. Function-field Campana theorem and Price identities (proved remarks, using the literature)
A "Price identity" T1 + T2 + T3 = T4 in C[t] with every root of multiplicity >= 5 except at S = {0, ∞} is a C(t)-point of
the orbifold (P², Σ (1 − 1/5) L_i) that is a Campana (Δ, S)-point. GNSW / GGW Thm 1.9 (D0 = three coordinate lines,
D = the fourth line, in general position) gives an ℓ and an EXCEPTIONAL CLOSED SET Z such that, for multiplicity >= ℓ,
every Campana point of large height outside Z has the fourth term almost reduced (truncated counting ≈ full counting).
Since t → t^N keeps S and multiplies heights by N, a Price identity outside Z would give points of unbounded height:
**for r >= ℓ (ineffective) every 3+1 Price identity lies on the finitely many curves of Z.**
Two consequences:
- (proved) This can never settle r = 5 by geometry alone: over C there IS a 3+1 Price identity for r = 5, the repo's
  5√5·Y[(X+Y)^5 + (X−Y)^5] = X[(X+√5 Y)^5 − (X−√5 Y)^5] (notes/o3_identities.md, K = 4). So Wronskian / Brownawell–Masser /
  Corvaja–Zannier / GNSW-type arguments over an algebraically closed field cannot exclude r = 5 Price identities; any
  exclusion must use the field of definition. The repo's K <= 6 work is consistent with this: it excludes over Q.
- (proved, elementary) The √5 identity cannot be made rational by ANY substitution X = X(s), Y = Y(s) in Q(√5)(s) that
  makes the four terms rational up to a common factor: the ratio T1/T2 = ((X+Y)/(X−Y))^5 rational forces (X+Y)/(X−Y)
  rational (Q(√5)(s) has no 5th roots of unity, so F^5 = σ(F)^5 gives F = σ(F)), so X/Y ∈ Q(s); then T3/T4 rational
  forces (u + √5)/(u − √5) ∈ Q(s) for u = X/Y ∈ Q(s), impossible.

Actionable (not done; research-level): an EFFECTIVE Corvaja–Zannier gcd bound for G = 1 + x + y with the arithmetic of Q
built in, i.e. excluding curves not defined over Q. Without the field of definition it is false (√5 identity).

## 3. Pairwise coprimality (observation, exact)
Both known r = 5 solutions are NOT pairwise coprime as 4-tuples (a, b, c, −e): Kitamura shares 2 (a, c) and 7 (b, c);
Cambie shares 2 (a, b) and 3 (a, e). A 4-tuple of 5-powerful numbers has quality >= 5/4 (rad <= max^{4/5}), so
**Ramaekers' conjecture for n = 4 (open; HKS disprove it only for n >= 5) implies finitely many pairwise-coprime r = 5
solutions** (conditional, immediate). The Browkin–Brzeziński n-conjecture (gcd 1 only) gives nothing: its limsup is 2n−5 = 3 > 5/4
(Cambie's remark in the thread). So the solutions that are hardest to rule out are exactly the non-pairwise-coprime ones,
which is what both known examples are.

## 4. Mechanisms considered (formulas; all dead or reduced)
- **Vieta / HKS Remark 5 type** (exact identity, sympy): (x+y)^5 = x^5 + y^5 + 5xy(x+y)(x²+xy+y²).
  Reduction (proved): gcd(x,y) = 1 makes x, y, x+y, Q = x²+xy+y² pairwise coprime; v3(Q) <= 1, and 5 ∤ Q (−3 is not a
  square mod 5). So 5xy(x+y)Q 5-powerful forces 3 ∤ Q, and x, y, x+y 5-powerful except that one of them may have v5 = 4
  (to absorb the factor 5): all three are 4-powerful, i.e. an r = 4 solution x + y = (x+y). By the repo (none with
  c <= 9e18, none with small-prime support), this family gives nothing with (x+y)^5 <= 6e94. Same for
  (x+y+z)^5 − x^5 − y^5 − z^5 = 5(x+y)(y+z)(z+x)(x²+y²+z²+xy+yz+zx) (5 terms: r = 6 territory).
- **AP of k-full** (BBC): N + (N+2d) = 2(N+d); a 3+1 r = 5 relation inside an AP forces 2N = (e−a−b−c)d, so all terms share
  d/2: not coprime. Dead (proved, one line).
- **Norm forms** (Cohn/Walsh style, Z[i], Z[ζ3], Z[ζ5]): x^5 + y^5 = (x+y)·N(x + ζ5 y); x + ζ5 y = γ^5 imposes two quintic
  equations in four unknowns (general type), and N(5-powerful) only re-parametrises a subset of 5-powerful numbers with
  the same density X^{1/5}: no density gain (heuristic, standard). Reduced to sibling angles.
- **Two 3-term relations sharing a term** (T1+T2 = W = −(T3+T4), Belyi pairs with a common polar divisor): equivalent to the
  full 4-term problem (W arbitrary); nothing new.
- **Three free fifth-power variables** (T_i = c_i X^a Y^b Z^c Π L^e): the source orbifold (P², (4/5)(X+Y+Z)) is Fano
  (K + Δ = O(−3/5)) and the target is of general type; a dominant orbifold map would increase the orbifold Kodaira dimension
  (Campana): impossible. Only curves remain (= sibling classification P, I, E3, E4, G1).

## 5. New exact search: lopsided solutions by continued fractions (`convergents_r5.py`)
Write c = C z^5, e = D w^5 with C, D fifth-power-free, rad(C) | z, rad(D) | w (every 5-powerful number has this form) and
m := a + b = D w^5 − C z^5 > 0.
**Lemma (proved).** If 0 < m < 2.5 C^{4/5} D^{1/5} z^3 then w/z (reduced) is a convergent of θ = (C/D)^{1/5}.
Proof: w^5 − (θz)^5 = m/D > 0 and w^5 − (θz)^5 >= 5(θz)^4 (w − θz), so 0 < w/z − θ <= m/(5 D θ^4 z^5) < 1/(2z²); Legendre.
(gcd g = gcd(w,z): the reduced pair has m/g^5 and the bound only gets weaker.)
If e > E0 = 1e22 (beyond the repo's exhaustive range) then z^5 > (E0 − M)/C, and with M = 1e13 the lemma's hypothesis
holds for every pair (asserted in the code). So the scan is **complete** for: e > 1e22, two summands with a + b <= 1e13,
the third summand and the sum with fifth-power-free parts C, D <= K, and z <= 1e100 (e up to ~1e500).
Controls: the decomposition test finds (a, b) for both known solutions (m = 2749728951 and 666152110287); they are not
convergents (they are not lopsided: the lemma's hypothesis fails for them), as expected; a run with the radical conditions
relaxed exercises the convergent/g-loop pipeline (result below).
Results (exact, one run each): K = 250 (58 322 ordered pairs, 187 s, `convergents_run.txt`) and **K = 600 (335 820 pairs,
766 s, `convergents_run_K600.txt`): no hit.** The relaxed control (C, D < 40, radical conditions off) gives 8 hits, all valid sums.
So: **no r = 5 solution with e > 1e22, a + b <= 1e13, the other summand C z^5 and the sum D w^5 with C, D <= 600 and
z <= 1e100.** Heuristically this was expected (the number of (z, w) with |D w^5 − C z^5| <= M converges and sits at small z),
so it is a new exact slice, not a real chance at a solution.
Identities quoted here are checked by `identities_check.py` (sympy expands all three to 0).

## 6. Verdict
No new mechanism from the literature survives. The literature agrees with the repo: infinitude for r = 5 needs a special
curve (Campana), r = 4 finiteness follows from abc, and the best unconditional statement is Browning–Verzobio's upper
bound. The one theorem-shaped lead is §2 (effective function-field Campana with the field of definition), and the √5
identity shows that a purely geometric version is false for r = 5.
