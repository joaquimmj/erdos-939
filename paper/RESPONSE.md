# Response to the two referee reports on paper v1 (4 December 2026)

Reports: `paper/referee_math.md` (mathematics) and `paper/referee_presentation.md` (presentation and literature).
Every point is listed below with what was done. Points not adopted, or adopted only in part, say why.

## Mathematics report

### A. Must fix
- **A1 (thm:k20, primitivity).** Fixed. The wrong "26 = nd'" argument is replaced by this one: T_1 contains X^25·Y and
  X^24·Y^2, with coefficients 1 and 5w (checked again with sympy). So T_1 is not of the form X^aY^b·g(X^n, Y^n) for any n ≥ 2.
- **A2 (thm:k4, substitutions).** Fixed as suggested, with one change. New Lemma `lem:fifthroot`: a fifth root of a
  constant times an element of k(u) is a constant times an element of k(u). It gives F = βP and G = γQ. A Galois argument
  then shows that the Möbius map N with Q = N(P) is rational up to a scalar. The ratios of its entries force
  β, γ ∈ Q^×·φ^{-2} and γβ ∈ Q, which contradicts φ^4 ∉ Q. The change: we do not use β^5 ∈ Q. The terms are only
  assumed proportional to elements of Q(u), so β^5 is known only up to the unknown constants κ_i, and the contradiction
  does not need it.
- **A3 (thm:multi).** Fixed:
  - Added the hypothesis gcd(F_1, …, F_4) = 1 to (c).
  - Added the base-point argument to the proof.
  - Added a sentence explaining why the statement fails without the hypothesis.
  - rem:relevance now covers only families where 5-powerfulness holds identically.
- **A4 (prop:k6(d), conj:k6).** Resolved by a proof instead of a Gröbner computation. Sympy is too slow for this ideal,
  and Singular/Sage are not available in this session.
  - In the positive-control system ((0),(1),(2,3),(4,5)) with pattern ((0,(5)),(5,(5)),(0,(5,5)),(0,(5,5))), every
    term is a constant times the fifth power of a binary quadratic form: Y(X−Y), X(X−rY), and the two quadratics. The
    same holds for the other NOTONE system.
  - New Corollary `cor:quadfifth`: no Price-type identity over Q has this shape. If the four quadratic forms span a
    3-dimensional space, they parametrise a smooth conic over Q with rational points. That conic lies in a plane
    section of a diagonal quintic over Q, which contradicts Cor. `cor:planar`. If they span a smaller space, we get four
    dependent fifth powers of linear forms, which is impossible.
  - So *no* point of either system is rational, not only the conic identity.
  - This rests on the computer-assisted Prop. `prop:planar`, and is labelled so.
  - We also added to the proof of `cor:planar` the real-structure step it used implicitly. The real models of the planes
    in an Aut(F)-orbit differ only by a permutation, because two real vectors that differ by fifth roots of unity are
    equal up to permutation.
  - The undecided count stays at 143.
- **A5 (thm:tetra).** Fixed:
  - The proof now says "positive semidefinite of rank 3".
  - The surjectivity argument shows that the form would be definite on the real 3-space.
  - The case where all D_j < 0 is covered by working with B = εJ.
  - It notes that the invariants are unchanged by scaling and by GL_2.
  - It explains why the Q_j can be taken real (Lemma `lem:fifthroot` over R).

### B. Should fix
- **B1 (prop:k78).** Adopted:
  - The title is now "partly exact, mostly F_p evidence".
  - (a) and (b) now say what is exact and what is only F_p evidence.
  - rem:fpgap says that the gap was not closed for (a) and (b).
  - rem:fpgap also says that modq.c enumerates inert pairs only with the other roots pairwise distinct (checked in the
    header comment of modq.c), so inert pair + collision is not covered.
- **B2 (F_1 conditions).** Fixed. The text now states the conditions:
  - v_2(Y) ≥ 4;
  - either v_5(Y) ≥ 4, or 5 ∤ Y and 25 | X²+Y²;
  - every prime p ≠ 2, 5 of Y has v_p(Y) ≥ 5;
  - every prime p ≠ 5 of X²+Y² has exponent ≥ 3.

  The text also gives the one-line derivation and notes that famFc.c implements these conditions.
- **B3 (Mordell).** Fixed:
  - "Of any size" is now limited to the 63,922 decided curves.
  - The 615 other curves are stated as undecided.
  - The Kitamura control is now a separate end-to-end test outside the box.
  - While checking it, we found that the source value k ≈ −5·10^16 is wrong: k = −7^3·39^2·N ≈ −7.06·10^16 (recomputed,
    and the stated point satisfies the equation). Corrected.
- **B4 (r4_quartic).** Added the exception: one undecided 76-digit w (A=1, B=34, D=1), not factored.
- **B5 (pyth4).** Fixed. The search is complete for hypotenuse ≤ 10^18, i.e. largest term c ≤ 10^36, and only partly
  covers larger ones. Table 2 is fixed too.
- **B6 (thm:k20, free points).** Adopted the second option. The statement now covers every Möbius map preserving {0,∞}.
  The proof notes that X↔Y swaps T_1↔T_3 and T_2↔T_4, so the case t ↦ λ/t reduces to t ↦ λt.
- **B7 (prop:h1).** The geometric sentence about the degree-5 non-planar curve is moved to a separate Remark. The Remark
  says that the sentence comes from the source notes, that it depends on prop:planar, and that the degree computation is
  not reproduced here. The Proposition keeps only the exact claims.
- **B8 (prop:mwsieve).** Added the caveat that the code is a single implementation with no second reviewer.
- **B9 (R ≥ 3).** Added to lem:nondeg, lem:wronskian and thm:plucker. The proof of lem:nondeg now reads 4d ≥ RK ≥ 2Rd.

### C. Minor
- **C1.** The Kitamura surface example is now 17x^5 + 7y^5 + 3·7^3z^5 = 3^2·13^2w^5 at (34, 49, 42, 39). Re-derived by
  hand; it agrees with Kitamura's own "Equivalently" line in the thread.
- **C2.** Added the case L | Q: either Waring rank 4 > 3, or L^5, which gives four independent fifth powers.
- **C3.** Reworded: the known solutions are not found because e < 10^22, outside the range.
- **C4.** Dropped the vague α(·)²+β(·)⁴ claim. Kept the two completions of the square.
- **C5.** Gave the reason. At a real point both discriminants s²−4(αs²+βst+γt²) and t²−4(δs²+εst+φt²) are ≥ 0. One of them is
  negative definite: the first for the displayed curve, the second for its conjugate. We checked the signs of the
  coefficients and discriminants numerically with sympy.
- **C6.** Cited Kolyvagin together with modularity (BCDT). The rank statement is now labelled as resting on a numerical
  L-value. We did not cite LMFDB, because we could not check the labels from this session.
- **C7.** The text now says that 619,267,868 is the sum of the 59 structure counts in counts_R5_K6.txt, and that the
  per-part counters cannot be added.

## Presentation report

### 0. Build
- **Hyperref warnings.** All section titles with math now use `\texorpdfstring`. The build log now has 0 "Token not
  allowed" warnings.
- **Underfull box.** One harmless underfull box remains, in the appendix table. We left it.

### 1. Must fix
1. **Browning–Verzobio.** Adopted.
   - The paper now says that Theorem 1.1 covers p = q = r only for r large, and that r = 4 comes from their Corollary 4.4.
   - We evaluated Cor. 4.4 ourselves from the local copy of arXiv:2608.24512
     (`drafts/breakthrough/literature/papers/2608.24512.txt`):
     - κ_{4,4} = ρ_{4,4} = 1;
     - Λ_4(0) = 3/22, Λ_4(1) = 1/4;
     - η_1(4,4,4) = (1/5)·min(1/4 − 3/22, 1/2 − 1/4) = 1/44.
   - This confirms the referee's value, so N(B) ≪ B^{21/44+ε}. The text says that the value is our evaluation of their
     formulas.
   - η_0 ≤ 1/148 under either reading of the layout of their formula, so η = 1/44.
   - "Strongest" is softened to "the main unconditional counting result for r = 4 that we know of".
   - The Abramovich–Várilly-Alvarado route (Campana ⇒ finiteness) is added.
2. **Mordell proposition.** Fixed (see B3). The phrase "exact modulo the correctness of Sage/PARI" is removed. A single
   sentence in §1.4 now says that every computer-assisted statement presupposes the correctness of its software.
3. **Credit to Cambie for the Ramaekers link.** Added in §1.2, §6.1 and the acknowledgements. Checked against the saved
   thread: post of 13 Oct 2025, 13:00, by StijnC, answering Dogmachine.
4. **Ramaekers citation.** Added the original. We follow HKS's own reference [8]: "Bachelor's thesis, Eindhoven
   University of Technology, 2009", not "MA thesis" as in the report. The HKS entry is completed with J. Aust. Math. Soc.
   119 (2025), 61–81, from the arXiv journal_ref. We also note that Theorem 6.1 gives the same 5/4 as HKS's bound for
   n ≥ 6.
5. **"Proof" labels in §6.7.**
   - "Three free fifth-power variables" and "arithmetic progressions" are relabelled as heuristic. We did not write out a
     Campana-theory proof.
   - The "Observation" in rem:jointgcd is now explicitly a heuristic.

### 2. Bibliography
- **Er76d.** Replaced by the full reference (Proc. Fifth Manitoba Conf., Congr. Numer. 16 (1976), 25–44). The entry says
  that the identification comes from secondary sources. erdosproblems.com is unreachable, and the saved HTML loads its
  bibliography dynamically, so we could not check it.
- **vKM Memoirs version. Not added.** We could not verify it: Crossref is blocked, arXiv has no journal_ref, and the
  data repository README does not mention it. The arXiv reference is kept. Add it once it is verified.
- **Walsh.** The entry already uses Erd\H{o}s, so no change was needed.
- **FC939.** Added the pinned commit b576d52 from lean/lakefile.toml.
- **Repository.** The entry now names commit 8a71e6b for the computations, and says that paper/ arrives in a later
  commit. We could not cite a tag, because this agent may not run git operations. The owner should tag the release commit
  and update the entry.
- **Added references:**
  - Abramovich–Várilly-Alvarado (JTNB 30, 2018), taken from Browning–Verzobio's bibliography;
  - Beukers (Duke 1998), for Klein's parametrisations;
  - Lang (Bull. AMS 1986), for Bombieri–Lang;
  - Kolyvagin (1988) and BCDT (2001);
  - Hajós (Mat. Lapok 4, 1953);
  - Arbarello–Cornalba–Griffiths–Harris, for the Plücker formula;
  - Reznick, *On the length of binary forms*, for Sylvester's theorem;
  - Kitamura's verification repository (URL from the saved thread);
  - the Lean repository yooeonwoo/erdos-939-powerful-sums-lean (from the literature survey notes).

  The Aristotle Lean file is cited as "linked from Price's comment in [EPforum]".
- **Not added.** Lander–Parkin and the Adamczewski Lean formalisation of HKS were optional, and we did not verify them.
- **Bibliographic details from memory.** We wrote these from memory and could not check them online in this session:
  Beukers, Lang, Kolyvagin, BCDT, Hajós (the Hungarian "Solution of Problem 41"), ACGH, and Reznick (Dev. Math. 31,
  pp. 207–232). They are standard, but should be checked before submission.

### 3. Prior work
- The intro now says that the live page could not be re-read after the 14 November copy.
- It mentions neutrally Kitamura's AI disclosure (Codex 5.5), which we checked in the saved thread.

### 4. Structure
- **Labels.** prop:mono, prop:f1unique and prop:vieta are renamed thm:mono, thm:f1unique and thm:vieta. New labels:
  lem:conictangent, prop:ellquart, prop:mordell, prop:r4quartic, prop:pyth4, heur:other, heur:r4, rem:funcfield,
  rem:jointgcd, conj:working.
- **"Theorem B".** thm:plucker is now called "Theorem B" in its header and in Table 1.
- **Abstract.**
  - Added "up to Möbius normalisation" and "two primes per system".
  - Part (iii) is slightly shortened. It now says "using Degtyarev's theorem" and "conditionally on Campana's conjecture".
  - The new corollary is mentioned, with its computer-assisted dependence.
- **Table 1.**
  - The r = 4 sieve entry is now "386 by sieve + 1 by Flynn–Wetherell; one program".
  - New row for Cor. cor:quadfifth.
- **K=6 proposition.** Added that each system is tested at two primes and that the pair depends on the structure.
- **Rank 37 / discriminant 5^12.** The scripts are now named (lines.py, nslattice.py).
- **"This explains why…"** is now an informal Remark (rem:sqrt5why).
- **methods.tex** is renamed sections/backmatter.tex.
- **Abstract length.** About 300 words (counted with LaTeX markup). We kept it, because each part carries a status qualifier that the rigour
  convention requires.

### 5. Notation
- Added §2.1 Notation, which lists the overloaded symbols.
- The quartic in the proof of cor:planar is renamed Φ.
- The ramification weight is renamed wt(P).
- K_ε in the abc proof is renamed C_ε.
- **Not renamed:** e, s, w, h, F, r. They are disambiguated by the notation paragraph and by context. Renaming them would
  touch the source scripts' vocabulary (e.g. "h = 1 / h = 2" families, w in e = Dw^5) that readers will cross-check.

## Remaining caveats (not fixed by this revision)
- **K = 6.** 143 systems are undecided, and the classification is modulo two primes per system, not exact over Q.
- **New corollary.** Cor. cor:quadfifth depends on the computer-assisted Prop. prop:planar (41,664 triples in exact
  Gaussian-integer arithmetic). No referee re-ran that computation.
- **prop:k78 (a), (b).** These remain F_p evidence.
- **Bibliography.** The vKM Memoirs reference and the Er76d details are unverified against primary sources. Several
  bibliographic details listed above were written from memory.
