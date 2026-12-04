# Referee report: mathematics and numbers (paper v1, 4 December 2026)

Scope: every theorem, proposition and number in `paper/erdos939.tex` and `paper/sections/*.tex`, checked against the
repository (notes/, drafts/breakthrough/*/NOTES.md, results/, search/, lean/) and by small re-computations of my own.
I did not edit the paper. I did not re-run the long searches or the Gröbner pipelines.

Overall: the paper is careful. Every number I could trace matches its source, and the computer claims are labelled
honestly. Every displayed identity re-expands to 0. I found one proof step that is wrong although its claim is true,
two proofs with gaps, one missing hypothesis, and one gap in the evidence for Conjecture conj:k6. There are also about
a dozen overstatements or imprecise sentences. None of them changes the headline results.

---

## A. Must fix (wrong arguments, gaps, missing hypotheses)

**A1. thm:k20 (identities.tex): the primitivity argument is false.** The proof says "26 = nd' with d' ≥ 6 is
impossible for n ≥ 2". This is wrong, because 26 = 2·13. The claim itself is true, and the fix is easy: T_1 = Y·P(X,Y)^5
contains X^25·Y and X^24·Y^2 with nonzero coefficients (P has the terms X^5 and w·X^4·Y). So T_1 is not a polynomial in
X^n, Y^n for any n ≥ 2. I checked the exponents with sympy: the top X-degrees of Y·P^5 are 25, 24, 23, 22.

**A2. thm:k4 (identities.tex): gap in the "substitutions" half of the proof.** The proof applies σ (the conjugation of
√5) to F = (X+Y)/(X−Y). This assumes F ∈ Q(√5)(u), but the statement allows any f, g ∈ Q̄(u). For example F = ζ_5·G
with G ∈ Q(u) has F^5 ∈ Q(u). The claim is still true. A correct argument:
- F^5 ∈ Q(u) forces F = β·P with P ∈ Q(u) and β^5 ∈ Q. A fifth power in Q̄(u) of an element of Q(u) is c·P^5 over Q,
  because the conjugate roots of a Q-irreducible factor share its multiplicity.
- In the same way, G := (v+√5)/(v−√5) = γ·Q with γ^5 ∈ Q.
- So γQ is a Möbius transform of βP: γQ = ((1+√5)βP + (1−√5)) / ((1−√5)βP + (1+√5)).
- P and Q are non-constant elements of Q(u), so this map must be defined over Q up to a scalar.
- The ratio of two of its entries then forces β ∈ Q·(3−√5)/2 = Q·φ^{-2}. But φ^{-10} ∉ Q, which contradicts β^5 ∈ Q.

The Möbius half of the proof (rational cross-ratio) is correct. The cross-ratio value (7−3√5)/2 is correct.

**A3. thm:multi (identities.tex): (c)⇒(a) needs "no irreducible factor common to all four F_i".** If one f divides all
four F_i, a general line meets {f = 0} in points where all four restricted terms vanish. That is a base point, which
Definition def:price forbids. Dividing by f^{min e} can leave exponents in 1..4. For example (5,5,6,6) becomes
(0,0,1,1), and at such a point r_min = 0, so it acts as an extra free point. The source (multivariate-identities/NOTES.md
§5) has the same gap. Fix: add "gcd(F_1, …, F_4) = 1" to (c). This is natural, because a family with a common factor
cannot give joint gcd 1. With that hypothesis, the codimension-2 argument in the proof suffices. Also, Remark
rem:relevance says "every one-parameter polynomial family of solutions produces such an identity". That holds only for
families in which powerfulness holds identically, i.e. (c), with all exponents ≥ 5 as polynomials. A family whose values
merely happen to be 5-powerful is not covered. Restrict the sentence.

**A4. prop:k6(d) and conj:k6: the positive-control system is not shown to have no rational point.** The system
((0),(1),(2,3),(4,5)), K6_part3 loc 2, has a zero-dimensional ideal over Q (notes/o3_identities.md). The paper proves
the following:
- the conic identity is one of its points (over Q(ω));
- the conic identity cannot be made rational, and gives no sporadic rational relation (thm:kummer).

Nothing shows that the *other* points of this 0-dimensional ideal are non-rational. The second NOTONE system is fine: it
is settled by p2² + p2·p3 + p3² in its Gröbner basis. Fix: compute a lexicographic Gröbner basis or primary decomposition
over Q of the positive-control ideal, and show that it has no Q-point, or that all its points are in the Aut-orbit of the
conic identity. Otherwise say in the paper that this system is undecided over Q (143 + 1 systems).

**A5. thm:tetra: "definite" is wrong, though the argument survives.** The normalised Gram matrix (diagonal 1,
off-diagonal −1/3 after sign normalisation) has eigenvalues 4/3 (three times) and 0. It is positive *semi*definite of
rank 3, as it must be for four vectors in a 3-dimensional space. I recomputed the invariants: J²/(D_jD_k) = 1/9 for all
j ≠ k, and the triple invariant is −1/27. The argument is correct once the wording is fixed. Rank 3 means the four
vectors span the 3-space, and there the form would be definite. That is impossible for signature (1,2), and also for
(2,1) if all D_j < 0. That case should be mentioned, because D_jD_k > 0 only says that all the D_j have the same sign.

## B. Should fix (overstatements, wrong small facts)

**B1. prop:k78 (a)–(b) are stated as facts ("contain no Price-type identity") but rest on F_p-point counts.**
- (a) has "no F_23-point" for part 120 (45,528 systems) and the 27 timeouts.
- (b) is F_23/F_31 only.
- Rem:fpgap says that the Galois gap (inert quadratic root pairs) was closed only for (c) and for K = 8 of excess 2 at
  p = 13, not for (a) and (b).

Fix: rephrase as "no F_p-point (evidence)" for those parts. Also, the gap closure in modq.c enumerates inert pairs with
the other labels distinct. As far as I can tell from the notes, it does not combine an inert pair with collisions mod
13. A rational identity with both features is not covered. A small residual gap; worth a sentence.

**B2. The F_1 conditions (§6.3, after eq:f1) are slightly wrong.** The sentence "v_5(Y) = 0 or ≥ 4, …, X²+Y² cube-full
away from 5 (with v_5 ≠ 1)" allows v_5(Y) = 0 together with 5 ∤ X²+Y². In that case v_5(RHS) = 1, so the term is not
5-powerful. Correct condition: if 5 ∤ Y then 25 | X²+Y². The code is right: famFc.c, line 43, requires has25 when
v5 = 0. So only the text is affected.

**B3. The Mordell proposition (§6.5).** "No new solution exists, of any size" holds only for the 63,922 decided curves,
not for the 615 undecided ones. Also, Kitamura's control lies outside the box: b, c > 10^5 and A³E²N ≫ 10^8. Say that it
is a separate end-to-end test (generalized-fermat-shapes/NOTES.md).

**B4. prop (r4_quartic, §7.2) omits an undecided case.** The source says that among the 531 positive-rank classes there
is "one 76-digit w (A = 1, B = 34, D = 1) undecided (not factored)". The paper says "none gives a solution". Add the
exception.

**B5. pyth4 (§7.2 and Table tab:searches): the completeness bound is overstated.** Exhaustion over m, n ≤ 10^9 covers
every primitive triple with c = m²+n² ≤ 10^18, i.e. c² ≤ 10^36. It does not cover c² ≲ 4·10^36: c up to 2·10^18 is only
partly covered.

**B6. thm:k20: the non-rationality is proved only for Möbius maps fixing {0, ∞}.** The theorem says so. The sentence
"0 and ∞ … have different incidence lists, so a Q-model fixes them" adds nothing, and is not quite right: t ↦ λ/t swaps
the free points and only permutes the terms. Either delete it or say "fixes or swaps them; the swap permutes T_1 ↔ T_3,
T_2 ↔ T_4 and the same argument applies".

**B7. prop:h1 is labelled "exact", but "geometrically, F contains a non-planar genus-one curve of degree 5" also
depends on two other things:**
- the computer-assisted planar classification (prop:planar), for non-planarity;
- a degree computation for the 5-cover, which is not given.

Label that sentence accordingly, or add the derivation.

**B8. prop:mwsieve: say that the sieve code has had no second reviewer.** The source (r4-attack/NOTES.md) says "the sieve
code has not been reviewed by anyone else". The only safeguard is its soundness test on 43 quotients. The "exact" label
should carry this single-implementation caveat, as is done for the 10^22 search.

**B9. lem:nondeg uses R ≥ 3,** through 4d ≥ R·K together with K ≥ 2d. Definition def:price allows R ≥ 2, and the
calibrations use R = 2, 3. Add "R ≥ 3" to the lemma, and hence to Lemma lem:wronskian and Theorem thm:plucker, which use
it. All results are for R = 5, so nothing else changes.

## C. Minor / nits

- **C1. §5.2, example of a surface S(a).** The example 17^6x^5 + 7^6y^5 + 3^6·7^8z^5 = 3^7·13^7w^5 does not have
  fifth-power-free coefficients, although the sentence before says it does. The fifth-power-free model is
  17x^5 + 7y^5 + 3·7^3z^5 = 3^2·13^2w^5 at (34, 49, 42, 39). These are the classes used in prop:kummerNS, which are
  correct, and I checked the rank k = 3 for both solutions.
- **C2. prop:f1unique proof.** The normalisation Q = X² + bXY + dY² assumes Y ∤ Q. The case L | Q (a triple root,
  L³M²) is missing. It is excluded in targeted-search-r5/NOTES.md, or simply by the Waring rank of x³y², which is 4.
  Add one line.
- **C3. prop:cf.** "Both known solutions are correctly not found (they are not lopsided)". They are not found because
  e < 10^22, which is outside the range. Reword.
- **C4. rem:price5.** "The quartic is not of the form α(·)² + β(·)⁴ with α, β > 0" is too vague to check. State the
  precise claim, or drop it and keep the two completions of the square, which I verified.
- **C5. The elliptic quartic over Q(√5) (§5.4).** Give the reason it has no real point, as in the source: one of the
  discriminants s² − 4uv, t² − 4u₂u₃ is negative definite.
- **C6. prop:kubert.** Kolyvagin is used without a reference. "Analytic rank 0" is numerical (L(E,1) ≠ 0), unless it
  is cited from LMFDB (30.a, 56.a).
- **C7. prop:k6(a).** 619,267,868 is the sum of the 59 distinct structure counts in counts_R5_K6.txt; I recomputed it.
  The per-part "done" counters in K6_part*.txt cannot be summed, because they are cumulative and reset at restarts. A
  spot check shows that the four parts' counts of the first two structures add exactly to 20,154,475. Say that the
  figure comes from the counts file.

## D. What I verified (all passed)

**Known solutions and Price's identity**
- search/verify.py: both r = 5 solutions pass every check (exact sum, three factorisations, certified primes,
  5-powerful, joint gcd 1). Neither is pairwise coprime. The shared primes match Table tab:known: Kitamura has 2 in (a,c)
  and 7 in (b,c); Cambie has 2 in (b,c) and 3 in (c,e).
- The decimal values in Table tab:known are correct. The r = 6 example and the Price r = 6 family (B = 30, q = 31) pass.
- Price's identity (eq:price) expands to 0 for r = 2..9. The r = 5 factorisation 2Y(5X⁴+10X²Y²+Y⁴) and both completions
  of the square are correct. The term count ⌈r/2⌉+1 is right for r = 6, 7.
- The sketch of thm:price matches lean/Erdos939/Price.lean, which splits the j = 3 term into splitCount = r/2 − 2 terms.
  The joint-gcd argument is sound.
- Nitaj's triple and the second 3-powerful ABC@Home triple (c = 3,518,958,160,000 < 10^18, gcd 1) are correct.

**Search results**
- All search figures match results/:
  - N = 329,544, 3,519 segments, 11,016 s and 9,792 s;
  - primes ≤ 37: N = 152,136, 757 segments, 2,103 s, Kitamura only;
  - r = 4: N = 436,945, 1,570 s and 509 s;
  - generator counts 122,594, 72,736, 436,945 and 8,348;
  - S-unit counts 1,663,449 and 432,408, with 562 and 1,068 controls;
  - the square/cube S-unit lists and the square family.
- prop:cf: Legendre condition re-derived. The hypothesis m < 2.5·C^{4/5}·D^{1/5}·z³ holds for e > 10^22, m ≤ 10^13 and
  any C ≥ 1 (minimum ≈ 4·10^13 at C = 1).
- "1.4·10^6 5-powerful numbers below 10^30 on the 8 smallest primes": I recomputed it as 1,430,616.
- The near-miss table: all 7 relations hold, with gcd 1, e ≤ 10^14 and the stated scores. The 1,080 count matches the
  source.
- Heuristic numbers match the sources: 0.223, 2.04, 0.6, 0.1–0.3, 1.53, 7.7·10^-5, 1.33, 1.4·10^-4, 0.03.
- The F_1 search: the reps add up to about 1.9·10^10. The prime ranges cover (B, 2·10^10], which is enough for cube-full
  n ≤ 2·10^32 (the case n = p³ is handled by the DIV part).
- r4-attack: 121,781 / 933 / 636 / 384 + 2 + 1 = 387 closed / 249 left / 23 of the form (1,B,1) / 4 of unproved rank.

**Identities**
- check_identities.py: all 12 checks OK. Independently, with sympy:
  - the tetrahedral identity Σ i^j A(i^j t) = 0;
  - the K = 20 identity modulo 3w⁴+125;
  - the conic identity modulo ω²+ω+1;
  - the factorisation of (x+y+z)^5 − x^5 − y^5 − z^5.
- K = 6 pipeline:
  - 9,148 MODHARD lines;
  - pass 2: 4,874 ONE, 4,183 TIMEOUT, 22 STUCK;
  - pass 3 (final): 3,252 ONE, 951 TIMEOUT, 2 NOTONE;
  - 4,874 + 3,252 = 8,126.
- thmB_filter.py re-run: 808 excluded and 143 left (139 + 4), in degrees 10/11/12 (2/52/89). Both NOTONE systems have
  excess 0.
- plucker.py:
  - r_min agrees with Remark rem:rmin, e.g. (0,0,5,5) → 8, (0,0,5,7) → 9, (0,5,5,5) → impossible;
  - the search bound max(o)+4 is sufficient;
  - excess is 0 for the √5, conic and tetrahedral identities and 12 for K = 20, matching "equality for the first three".
- Counts in the classification that match the notes:
  - K = 3: 33,963 systems;
  - K = 4, s = 0: 881,468 systems, 44 survivors of which 43 are trivial, and 14 = Bell(4) − 1 partitions;
  - K = 4, s = 1: 1,128,014 systems;
  - K = 5: 26 structures, 36,098,358 systems;
  - the 16 hard K = 5 systems, decided exactly;
  - the K = 8 symmetric slice: 2,548,128 systems, part 120 of 45,528, 27 timeouts;
  - 213,965 and 1,382 configurations.

**Geometry**
- quartic_posdef.py re-run: certified on 83,580 boxes. The quartic in the script is exactly the residual factor of
  x1⁵ + x2⁵ − 4x3⁵ − 4(x1+x2+x3)⁵ after x1 + x2, which I factored with sympy. The interval arithmetic is correct,
  including even powers across 0.
- The discriminant −16abc(a+b+c) in the conic-tangency lemma: recomputed.
- j(E_b) = −25/2 at b = φ: recomputed.
- Conductors 30 and 56, torsion Z/6 and Z/4, analytic rank 0 for both curves of prop:kubert: recomputed with PARI.

**Proofs re-derived and found correct, apart from the points above**
- §2: lem:shape.
- §4:
  - lem:hajos and prop:mono, including the 3|A| ≤ 2|B| step;
  - lem:nondeg, under R ≥ 3;
  - lem:wronskian;
  - thm:plucker: conditions (i)–(ii) and the Plücker formula 3d − 6 for g^2_d on P^1;
  - thm:compose;
  - thm:kummer: the class analysis in F_5 and the linear independence of four roots of unity;
  - thm:sym: Hilbert 90 and Beauville's list.
- §5:
  - lem:lines;
  - lem:nodes;
  - cor:planar: the node count δ(5−δ), the genus bounds, the cyclic-cover genus and the Waring ranks;
  - lem:galoisclass;
  - thm:orbit: A^ℓ = μ, Chebotarev minors, the Galois orbits of z^ℓ − μ;
  - thm:twocontact.
- §6:
  - thm:ramaekers;
  - thm:abc4;
  - prop:vieta: in fact x, y, x+y, x²+xy+y² are pairwise coprime; v_3 ≤ 1 and −3 is a non-residue mod 5;
  - prop:f1unique: the apolar cubic and the discriminant −4·disc(Q).
- §7: thm:r4family: d ≤ 8g − 8 + 3s.

## E. Not checked
- The Singular/sympy Gröbner runs, the 10^22 and 9·10^18 searches, and prop:planar (41,664 triples).
- The NS enumeration (prop:ns), and the discriminant 5^12.
- The h = 2 scan, the profiles and 31-shape scans, and the mod-p V_4 scans.
- The completeness of the external lists (vKM, ABC@Home), and the literature statements (Degtyarev, Browning–Verzobio,
  HKS).
- The main Lean project was not rebuilt. The commit 8a71e6b is not verified.
