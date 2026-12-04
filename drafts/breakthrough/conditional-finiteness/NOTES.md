# Angle: conditional finiteness (04/12/2026)

Status: **no new solution, no family, no unconditional theorem.** This angle produces (i) clean conditional statements with
full proofs for the paper (abc, Baker's explicit abc, n-term conjectures, Vojta, Campana), and (ii) an **independent full
re-run** of the external claim "no primitive 4-full a + b = c with max(a, b) <= 10^22" (royvanrijn/jacobian-research).
Every claim is labelled: **proved** (complete argument here), **proved, conditional on X**, **exact computation**,
**numerical**, **heuristic**.

Notation. An r = 5 solution is a + b + c = e with a, b, c, e positive 5-powerful integers and gcd(a, b, c) = 1 (joint gcd,
the Erdős condition). An r = 4 solution is a + b = c, a, b, c positive 4-powerful, gcd(a, b) = 1 (hence pairwise coprime;
a = 1 allowed). rad(n) = product of the primes dividing n; N(P) := rad of the product of the terms.

Basic facts used throughout (proved, one line each).
- (F1) If n is r-powerful then rad(n)^r <= n, i.e. rad(n) <= n^{1/r}.
- (F2) A gcd of r-powerful numbers is r-powerful (v_p(gcd) = min v_p >= r or 0).
- (F3) In an r = 5 solution every prime divides at most two of a, b, c, e (if it divides three of the four it divides the
  fourth, hence a, b, c). Both known solutions share primes: Kitamura 2 (a, c) and 7 (b, c); Cambie 2 (a, b), 3 (a, e).

---------------------------------------------------------------------------------------------------------------------------
## 1. r = 4 under abc (proved, conditional on abc)

**abc conjecture.** For every eps > 0 there is K_eps such that coprime positive a + b = c satisfy c <= K_eps rad(abc)^{1+eps}.

**Lemma 1.1 (proved).** For an r = 4 solution, N := rad(abc) satisfies N^4 <= abc <= c^3/4, so
c >= 4^{1/3} N^{4/3}; equivalently the abc quality q = log c / log N is > 4/3.
Proof. a, b, c pairwise coprime, so rad(abc) = rad(a)rad(b)rad(c) and (F1) gives N^4 <= abc. And ab <= ((a+b)/2)^2 = c^2/4.

**Theorem 1.2 (proved, conditional on abc).** For every eps in (0, 1/3), every r = 4 solution satisfies
    c <= ( K_eps^4 / 4^{1+eps} )^{1/(1-3 eps)};
e.g. eps = 1/6 gives c <= K_{1/6}^8 / 4^{7/2} < K_{1/6}^8. In particular there are only finitely many r = 4 solutions.
Proof. c <= K_eps N^{1+eps} <= K_eps (c^3/4)^{(1+eps)/4}, so c^{(1-3eps)/4} <= K_eps 4^{-(1+eps)/4}. QED.
Dependence: only on one abc constant K_eps with eps < 1/3; any "abc with exponent kappa" (c << N^kappa) with kappa < 4/3
suffices. Exponents >= 4/3 do not: there are hundreds of abc triples of quality > 4/3 (max known 1.6299, Reyssat),
and Baker's explicit form only gives c < N^{7/4} unconditionally-in-shape (Laishram–Shorey Thm 1), which is not enough
by itself. The same argument gives nothing for r = 3 (quality > 1 only) — consistent with Nitaj's r = 3 examples.

**Theorem 1.3 (proved, conditional on Baker's explicit abc conjecture; numerical constant).** Baker (Publ. Math. Debrecen
65 (2004), as stated in Laishram–Shorey, Acta Arith. 155 (2012), Conj. 1.2): for pairwise coprime positive a + b = c,
c < (6/5) N (log N)^w / w!, N = rad(abc), w = omega(N). Under this conjecture **every r = 4 solution has c < 10^34237**
(and N < 10^25678).
Proof. Lemma 1.1 + Baker give 4^{1/3} N^{1/3} < (6/5)(log N)^w / w!  (*), with N >= p_1 ... p_w (primorial).
Put F(L, w) = log(6/5) + w log L - log w! - (log 4)/3 - L/3 (L = log N); (*) is F(log N, w) > 0. F is concave in L with
maximum at L = 3w. `baker_r4.py` (mpmath, 30 digits; bisection) computes for each w the right end L_max(w) of {F > 0}
when admissible (log p_w# < L_max), and the bound log c < log(6/5) + L + w log L - log w! at L = L_max. The maximum over
w is at w = 5994: log10 N <= 25677.2, log10 c < 34236.47 (`baker_r4_out.txt`). Tail (`baker_tail.py`, float): for all
w with p_w < 2e7 (1 270 607 values) D(w) = F(log p_w#, w) > 0 only for w <= 5994; beyond, log p_w# >= 3w so F is
decreasing in L and D(w) <= G(w) := F(w(log w + log log w - 1.01), w) (Robin's bound theta(p_w) >= w(log w + loglog w
- 1.0073), w >= 2), G < 0 at all sampled w up to 1e7 and at 1e8, 1e9, 1e12, and dG/dw = loglog w + 1 - (log w)/3 + o(1) < 0
for w > 1e6. Rigor: the per-w computation is floating point with 30 digits (numerical, not interval arithmetic); the
tail is a float check plus an asymptotic derivative argument. Consistency check: Laishram–Shorey's table gives, for
eps = 1/3, c < kappa N^{4/3} with kappa < 1 once N >= e^63727, which with Lemma 1.1 alone gives N < e^63727 and
c < N^{7/4} < 10^48433; our bound is sharper and consistent with it (log N_max = 59124 < 63727).
Comment: 10^34237 is astronomically beyond any search (repo/external: 2e22), so explicit abc does not finish r = 4.

## 2. r = 5 and the n-term abc conjectures

### 2.1 What each n-term conjecture says (proved implications / non-implications)
For a 4-tuple (a, b, c, -e) from an r = 5 solution, (F1) gives rad(abce) <= rad(a)rad(b)rad(c)rad(e) <= (abce)^{1/5}
< e^{4/5}, i.e. the 4-term quality log e / log rad(abce) is > 5/4 (shared primes only lower the radical further).
So an n = 4 abc of the form "e << rad^{kappa+eps}" implies finiteness iff kappa < 5/4.

(a) **Browkin–Brzeziński n-conjecture** (Math. Comp. 62 (1994)): gcd 1, no vanishing subsum, exponent 2n - 5 = 3 for
n = 4. 3 > 5/4: **implies nothing** for r = 5. Worse (proved): BB themselves showed the exponent 2n - 5 cannot be lowered
under these hypotheses, so **no** conjecture with only "gcd 1 + no vanishing subsum" hypotheses and exponent < 5/4 is
true; under the Erdős hypotheses (joint gcd 1) no such "n-term abc" can ever decide r = 5. General r (r - 2 summands,
n = r - 1 terms, quality > r/(r-1)): BB decides only if (2n-5)(r-1)/r < 1, i.e. 2r^2 - 10r + 7 < 0, i.e. never for r >= 5
(for r = 4, n = 3, it is abc itself). Consistent with Price's infinite families for r >= 6. (Remark: for 3+1 sums of
r-powerful numbers, BB would give finiteness for r >= 13.)

(b) **Ramaekers / strong n-conjecture** (pairwise coprime, no vanishing subsum, limsup quality 1; open for n = 4,
disproved for n >= 5 by Hölzl–Kleine–Stephan, arXiv 2409.13439): implies **finitely many pairwise coprime r = 5
solutions** (abc-data angle; proved, conditional). Positive terms ⇒ no vanishing subsum. Both known solutions are not
pairwise coprime; so the exhaustive search (e <= 1e22) gives no pairwise coprime solution at all.

(c) **The correct n-term statement is Vojta's** (Zariski-closed exceptional set instead of hypotheses on subsums or gcds):
see §3. BB's extremal examples come from polynomial identities, i.e. lie on curves, which is exactly what the Vojta
exceptional set absorbs; Price's r >= 6 families likewise.

### 2.2 What plain (3-term) abc does say about r = 5 (new, proved conditional on abc)
**Proposition 2.2 (proved, conditional on abc).** For every delta > 0 there is C_delta such that for every r = 5 solution,
every pair {x, y} of summands and z the third summand, with g = gcd(x, y) and h = gcd(z, e):
    x + y >= C_delta^{-1} · e^{3/5 - delta} · g^{4/5} · rad(h).
Consequences (all for all but finitely many solutions, any delta > 0): (i) no lopsided solutions: the two smallest summands
satisfy x + y >= e^{3/5-delta}; (ii) every pairwise gcd of summands is <= e^{1/2+delta}; (iii) rad(gcd(z, e)) <=
e^{2/5+delta}. So the primes shared between terms (forced by §2.1(b) under Ramaekers) must have product < e^{1/2+o(1)} per pair.
Proof. g and h are coprime (a common prime would divide x, y, z), both divide x + y = e - z. Put X = (x+y)/h, Y = z/h,
Z = e/h. Then X + Y = Z and X, Y, Z are pairwise coprime: a prime p | X, Y divides x + y and z, hence e, hence h; then
v_p(z) > v_p(h) = min(v_p z, v_p e) forces v_p(e) = v_p(h), so p ∤ Z, contradicting X + Y = Z. Bounds:
rad(X) <= rad(g) · (x+y)/(gh) <= g^{1/5}(x+y)/(gh) (F2, F1; (x+y)/h = g · ((x+y)/(gh))), and
rad(YZ) <= rad(z)rad(e)/rad(h) <= (ze)^{1/5}/rad(h) <= e^{2/5}/rad(h). abc for (X, Y, Z) with eps:
e/h <= K_eps [ (x+y) g^{-4/5} e^{2/5} / (h rad h) ]^{1+eps}, hence, using h >= 1,
e^{(3 - 2eps)/5} <= K_eps (x+y)^{1+eps} g^{-4(1+eps)/5} rad(h)^{-(1+eps)}. Take the (1+eps)-th root and eps small. QED.
Refinement (same proof, keeping radicals): with u := (x+y)/(gh) (an integer), rad(X) <= g^{1/5} rad(u), so
rad(u) >= C_delta^{-1} e^{3/5-delta} g^{-1/5} rad(h)/h for all but finitely many solutions; when g = h = 1 this says
rad(x+y) >> e^{3/5-delta}: the sum of any two summands must be far from powerful.
Data (`pairs_known.py`, exact): Kitamura's pair (7^11, 2^5 3^6 7^8) has g = 7^8 = e^{0.607}: it violates (ii) and has
"abc-slack" -0.086 < 0 — it is one of the finitely many exceptions allowed, i.e. it comes from the abc triple
(7^11 + 2^5 3^6 7^8) + 2^5 17^6 = 3^7 13^7 of quality 1.335 (abc-data angle). All other pairs of both solutions have
positive slack (`pairs_known_out.txt`). Heuristic reading: shared primes are what made Kitamura's solution possible, and
abc says they cannot be "too large" infinitely often.
Relation to the literature angle's convergent scan (a + b <= 1e13, e > 1e22): (i) predicts exactly that such lopsided
solutions are finite under abc (1e13 ≈ (1e22)^{0.59}).

## 3. Vojta / Campana: infinitude needs a special curve (proved, conditional)

### 3.1 Setting
P = (a : b : c) in P^2(Q) with primitive coordinates; lines L1 = x, L2 = y, L3 = z, L4 = x + y + z (four lines in general
position: no three concurrent, so D = L1 + ... + L4 is a simple normal crossings divisor). h(P) = log max(|a|, |b|, |c|).
The r = 5 solutions are exactly the points with all four L_i(P) > 0 and each L_i(P) 5-powerful, i.e. the positive
(Z-)Campana points of the orbifold (P^2, Δ), Δ = sum (1 - 1/5) L_i; K + Δ = -3H + (16/5)H = H/5 is ample: **general type**.

**Truncated Vojta conjecture** (Vojta, "A more general abc conjecture", IMRN 1998; for rational points over Q): X smooth
projective, D snc, A ample, eps > 0: there are a proper Zariski-closed Z and C with
N^{(1)}_D(P) >= h_{K+D}(P) - eps h_A(P) - C for all P in X(Q) \ (Z ∪ D). For X = P^2 this is the natural "4-term abc
with exceptional set" (N^{(1)}_D(P) = log rad of the product of the L_i(P) in primitive coordinates).

### 3.2 Theorem 3.1 (proved, conditional on truncated Vojta for (P^2, D)) — any r >= 4
Let r >= 4, n = r - 1 hyperplanes L_1 = x_1, ..., L_{r-2} = x_{r-2}, L_{r-1} = x_1 + ... + x_{r-2} in P^{r-3}. Then all
but finitely many r-solutions (r - 2 positive r-powerful summands, joint gcd 1, r-powerful sum) lie in a proper
Zariski-closed subset Z_r of P^{r-3}.
Proof. K + D = -(r-2)H + (r-1)H = H. For a solution, N^{(1)}_D(P) = log rad(x_1 ... x_{r-2} e) <= (1/r) sum log L_i(P)
<= ((r-1)/r) h(P) + log(r-2)/r (e <= (r-2) max x_i). Vojta with eps = 1/(2r): (1 - 1/(2r)) h - C <= ((r-1)/r) h + O(1),
so h(P) <= 2r(C + O(1)) outside Z: finitely many (Northcott). QED.
For r = 4 (P^1, three points) the exceptional set is finite and this is abc again (§1). For r >= 6 the theorem is
consistent with Price: his families lie on curves (in Z_r).

### 3.3 Theorem 3.2 (proved, conditional on truncated Vojta for (P^2, D) and on abc) — r = 5
If there are infinitely many r = 5 solutions, there is an irreducible curve C ⊂ P^2, **defined over Q**, not a component
of D, containing infinitely many solutions, whose normalization ν: C~ -> C with the induced Campana orbifold
Δ_C = sum_Q (1 - 1/m_Q) Q,   m_Q := max_{i : μ_i(Q) > 0} ceil(5 / μ_i(Q))   (μ_i(Q) = order of vanishing of L_i∘ν at Q)
satisfies χ(C~, Δ_C) := 2 - 2g(C~) - sum_Q (1 - 1/m_Q) >= 0. Since m_Q ∈ {1, 2, 3, 5} (contact 1 -> 5, 2 -> 3,
3-4 -> 2, >= 5 -> 1), the possibilities are exactly:
- **g = 1, Δ_C = 0**: every branch of C at every point of C ∩ D has contact order >= 5 with each line through it;
- **g = 0, spherical** (χ > 0): at most two orbifold points with any m (this contains the Price-type "P" setting of the
  repo, two special points 0, ∞), or (2,2,2), (2,2,3), (2,2,5), (2,3,3), (2,3,5);
- **g = 0, parabolic** (χ = 0): (2,2,2,2) or (3,3,3).
(No other profile: (2,5,5), (3,3,5), (2,2,2,3) have Σ(1-1/m) > 2; (2,3,4), (2,4,4), (2,3,6) cannot occur since 4 and 6 are
not values of ceil(5/μ) — as noted by the completeness critic.)
Proof.
1. By Theorem 3.1 all but finitely many solutions lie on Z, a finite union of curves and points; so one irreducible
   component C of Z contains infinitely many solutions. C is not in D (points of D have a zero coordinate). C is defined
   over Q: its Galois conjugates are curves containing the same infinitely many rational points, so equal to C.
2. (Induced Campana condition.) Take a regular proper model of C~ over Z[1/S] for a finite set S of primes such that ν
   extends to a morphism to P^2_{Z[1/S]}, the points Q of supp ν^*D are étale-separated sections, and the pull-back of
   each L_i has horizontal part Σ_Q μ_i(Q) Q̄ and no vertical part. For p ∉ S and a solution P = ν(P~):
   v_p(L_i(P)) = Σ_Q μ_i(Q) · i_p(P~, Q), with i_p the local intersection number on the model, and at most one Q with
   i_p > 0 (separated sections). As L_i(P) is 5-powerful, i_p(P~, Q) > 0 forces μ_i(Q) i_p(P~, Q) >= 5 for every i with
   μ_i(Q) > 0, i.e. i_p(P~, Q) >= m_Q. So P~ is an S-Campana point of (C~, Δ_C).
3. If g(C~) >= 2: finitely many rational points (Faltings), contradiction. If g <= 1 and χ < 0: abc implies finiteness of
   S-Campana points (Lemma 3.3), contradiction. Hence χ >= 0; the list is the enumeration of
   Σ(1 - 1/m_Q) <= 2 - 2g with m_Q ∈ {2, 3, 5} (exact enumeration, by hand). QED.

**Lemma 3.3 (proved, conditional on abc; Elkies' Belyi argument, cf. Campana's remark that abc implies the orbifold
Mordell conjecture for curves).** Let (C, Δ) be an orbifold curve over Q, smooth projective C, Δ = Σ(1 - 1/m_Q)Q with
χ = 2 - 2g - Σ(1 - 1/m_Q) < 0, S finite. Then C has finitely many S-Campana points.
Proof. Belyi: a finite f: C -> P^1 over Q of degree n, unramified outside {0, 1, ∞}, with supp Δ ⊂ F := f^{-1}{0, 1, ∞}.
Riemann–Hurwitz (all ramification in F, Σ_{Q∈F} e_Q = 3n): |F| = n + 2 - 2g. For an S-Campana point P not in F write
f(P) = u/w, v = w - u, (u, v, w) coprime integers; then for p ∉ S' (S' ⊃ S finite, model of f), v_p(uvw) > 0 implies
i_p(P, Q) > 0 for some Q ∈ F, and i_p(P, Q) >= m_Q (m_Q = 1 off supp Δ). Hence
log rad(uvw) <= Σ_{Q∈F} N_Q(P)/m_Q + O(1), N_Q(P) = Σ_p i_p(P, Q) log p <= h_Q(P) + O(1)
(counting function <= Weil height), and h_Q = (1/n) h_{f^*(∞)} + O(sqrt h) for a degree-1 divisor (height machine; O(1)
if g = 0). With H := h(f(P)): log rad(uvw) <= (H/n) Σ_{Q∈F} 1/m_Q + O(sqrt H) = (H/n)(|F| - Σ(1 - 1/m_Q)) + O(sqrt H)
= (1 + χ/n) H + O(sqrt H). abc: H <= (1 + eps) log rad(uvw) + O_eps(1). With χ < 0 and eps < -χ/(2n), H is bounded;
Northcott. QED.

**Variant (proved, conditional).** Step 1 only needs "the solutions are not Zariski dense", which is Campana's orbifold
non-density conjecture for (P^2, Δ) of general type (Campana-point form: Abramovich; Abramovich–Várilly-Alvarado,
J. Théor. Nombres Bordeaux 30 (2018), arXiv:1608.05651, show it follows from Vojta's conjecture). So:
**Campana non-density for (P^2, Δ) + abc ⇒ the same conclusion.**

### 3.4 What this means for the repo (heuristic reading of proved conditional statements)
- The repo's identity searches are exactly the g = 0 branch of Theorem 3.2: a rational C~ ≅ P^1 parametrised by four
  binary forms F_i = L_i ∘ ν with every root of multiplicity >= 5 except at the orbifold points, whose contacts give the
  thresholds ceil(5/m)... (P = two-point profile (5,5)-type, prof.py = three/four-point profiles, G1/E3/E4 and the
  genus1-fibrations "pure genus 1" = the g = 1 branch; parabolic (2,2,2,2), (3,3,3) = g = 0 with χ = 0, arithmetic via
  genus-1 covers). So **under Vojta + abc, the identity programme is complete as a strategy**: infinitely many r = 5
  solutions ⇒ a Q-rational curve of one of these finitely many orbifold types with infinitely many solutions. The repo's
  negative results then become partial evidence for finiteness (they exclude small K / small degree only).
- Converse (not claimed): such a curve over Q need not carry infinitely many solutions (positivity, local conditions at
  the primes of S). For two-point profiles with forms in (u, v) it does as soon as u, v can be taken 5-powerful with the
  right local behaviour at S (Price's mechanism for r >= 6).
- Spherical curves do NOT reduce to finitely many polynomial parametrisations (Beukers/Edwards apply to fixed coefficients
  A x^p + B y^q = C z^r; Campana points allow the 5-free parts to vary), so a g = 0 curve can yield infinitely many
  solutions without any one-parameter polynomial identity in 5-powerful substitutions. (Remark, proved: squarefull
  t = a^2 b^3 with b squarefree arbitrary is not a finite union of twists of t = s^2.)
- **Bombieri–Lang (per surface).** Writing each term as A x^5 with A 5-free and rad(A) | x, each solution is a rational
  point of a diagonal quintic surface A x^5 + B y^5 + C z^5 = D w^5 (general type). Bombieri–Lang gives, for each fixed
  (A, B, C, D), finiteness outside finitely many curves of genus <= 1 on that surface; but there are infinitely many
  coefficient classes and a solution determines its own class, so even uniform versions (Caporaso–Harris–Mazur/Hassett
  type bounds per surface) give **no** finiteness for r = 5. The orbifold formulation (Theorem 3.2) is the right one.

## 4. External claim: r = 4 exhaustive to max(a, b) <= 1e22 (royvanrijn/jacobian-research) — re-verification

Source read: `research/arithmetic/ERDOS_939_PRIMITIVE_FOUR_FULL_TRIPLES.md` (copy in ../abc-data/data/web/) and their
checker `verify_erdos_939_bounded.cpp` (fetched to `ext/`, read only, not run). Claim: B = 1e22, 2 671 046 summands
(4-full <= B), 3 191 130 targets (4-full <= 2B), 3 567 244 702 581 unordered pairs, 798 439 545 154 surviving a local
filter at 2 and 3 (mod 16·81), 318 157 exact 4-full sums among them, **0 primitive triples**; SHA-256 of the sorted
16-byte LE lists f3629b89… (summands), fc56c926… (targets).

Reading of their code (no defect found): recursive enumeration of 4-full numbers (increasing primes, exponents >= 4);
buckets by residue mod 1296; local rule "not both even, not both divisible by 3, sum even ⇒ 16 | sum, 3 | sum ⇒ 81 | sum"
(correct necessary conditions); per-residue Bloom-type bit filter (unset bit ⇒ absent, set bit ⇒ exact hash lookup);
gcd test. Pairs i <= j once.

Our independent check (`r4check.c`, written from scratch, different algorithm: per-residue-class **sorted merge**, no
hashing or filters):
- **List generation (exact):** our own recursion gives the same counts 2 671 046 / 3 191 130, and the **SHA-256 of our
  lists equals both published digests** (byte-identical lists). Counts independently confirmed by a non-enumerative
  formula (`count4full.py`: #{n <= X} = Σ_{D = b^5 c^6 d^7} floor((X/D)^{1/4}), b, c, d squarefree pairwise coprime;
  self-checked against the definition for X <= 1e6) — `count4full_out.txt`.
- **Tests (exact):** `test_r4check.py`: k = 4, B = 1e9: number of 4-full sums (2307) and hits (0) equal brute force;
  k = 3 list, B = 1e10: finds Nitaj's 271^3 + 756249048 = 776151559 and agrees with brute force (34 799 sums).
- **Full re-run:** RESULT_PLACEHOLDER

What can be cited: see §5.

## 5. Statements for the paper (clean)
SUMMARY_PLACEHOLDER

## Files
- `r4check.c` (+ `run_full.sh`, outputs `full1e22/chunk_*.txt`), `test_r4check.py` (+ `_out.txt`), `count4full.py`
  (+ `_out.txt`), `ext/` (external checker source, read only).
- `baker_r4.py`, `baker_r4_out.txt`, `baker_tail.py`, `baker_tail_out.txt` (Theorem 1.3).
- `pairs_known.py`, `pairs_known_out.txt` (Proposition 2.2 data).
