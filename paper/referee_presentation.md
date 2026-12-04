# Referee report: presentation and literature (paper v1, 4 December 2026)

Scope: structure, clarity, notation, bibliography, the account of prior work, and the build. I did not check the
mathematics or re-run any computation, and I made no edits to the paper.

## 0. Build

- A copy of `paper/` built in a scratch directory with `latexmk -pdf -interaction=nonstopmode erdos939.tex`. The build
  exits with 0 and gives 25 pages, with no errors, no undefined references or citations and no overfull boxes.
- 23 warnings `hyperref: Token not allowed in a PDF string`. They come from math in section titles, for example
  "Shapes of $r$-powerful numbers", "$K=6$: ...", "The case $r=4$" and "Beyond $K=6$". Fix them with
  `\texorpdfstring{$r$}{r}` and similar. Otherwise the PDF bookmarks are garbled.
- There is 1 harmless underfull box ("lines 56--56").
- All 31 bibliography entries are cited, and every `\cite` key resolves.

## 1. Must fix (accuracy of statements about the literature or the data)

1. **Browning–Verzobio and r = 4 (rfour.tex §7.1; intro §1.3).** The paper says they "prove a power-saving upper bound ...
   (exponent 2/r−η_r in their notation)". In arXiv:2608.24512, Theorem 1.1 gives the symmetric case p=q=r (with
   η_r = 1/r² + O(r^{-5/2})) only **for all sufficiently large r**. As written, the sentence suggests that r=4 is covered
   by that statement. The r=4 case has to come from their **Corollary 4.4**. My own computation from their definitions
   needs re-checking:
   - κ_{4,4} = ρ_{4,4} = 1, so η₀ < 0;
   - η₁(4,4,4) = (1/5)·min(1/4 − Λ₄(0), 1/2 − Λ₄(1)) = (1/5)(1/4 − 3/22) = **1/44**;
   - hence N(B) ≪ B^{1/2 − 1/44 + ε} = B^{21/44+ε}.

   Cite Corollary 4.4 with this explicit exponent, or say "for r large; r = 4 via their Cor. 4.4". Also, "the strongest
   unconditional statement relevant to r=4" is an opinion. Soften it to "the main unconditional counting result we know of".
2. **The Mordell-curve proposition (arithmetic.tex, §6.5) overstates.** It says "64,537 curves, 63,922 decided ...,
   615 undecided), no new solution exists, of any size". With 615 curves undecided, "of any size" holds only for the
   decided curves. Rewrite it, for example: "on the 63,922 decided curves there is no new solution of any size; the
   615 remaining curves are undecided." Also, the qualifier "exact modulo the correctness of Sage/PARI" is used only
   here, although every computer-assisted proposition depends on its software. Either drop it or state it once in §1.4.
3. **Prior work on the Ramaekers connection is not credited.** In the forum thread (13 Oct 2025), Dogmachine asked
   whether the n-conjecture gives finiteness. Cambie answered that Ramaekers' variant, if true, would have answered it,
   but that HKS disproved it. He added that one would need extra structure "like ... pairwise large gcd's". Theorem
   6.1 (`thm:ramaekers`) is a sharpened, pairwise-coprime form of this remark. §1.3 and §6.1 should cite that exchange
   (`\cite{EPforum}`). At present the thread is cited only for the solutions and Price.
4. **Ramaekers' conjecture is attributed to `\cite{HKS}` (§6.1).** Cite the original: C. Ramaekers, *The abc-conjecture
   and the n-conjecture*, MA thesis, Eindhoven University of Technology, 2009. Keep HKS for the disproof. Complete the HKS entry
   as *J. Aust. Math. Soc.* **119** (2025), 61–81 (confirmed on arXiv:2409.13439). The HKS abstract gives lim sup ≥ 5/4
   for n ≥ 6 and ≥ 5/3 for odd n ≥ 5, and says nothing about n = 4. This matches "open for n=4". It is worth noting
   that Theorem 6.1 would give the same 5/4 at n = 4.
5. **Mechanisms list (§6.7) marks claims "proof" with no proof.** "Three free fifth-power variables ... \status{proof,
   Campana's theory}" and "Arithmetic progressions ... \status{proof, one line}" break the rigour convention of §1.4.
   Either give the argument, cite a precise statement, or relabel them as heuristic. The same applies to
   "\status{Observation.} An infinite family ... is expected to share primes", which is a heuristic and sits inside a Remark.

## 2. Bibliography (checked where reachable)

Confirmed against arXiv: BrowningVerzobio (title "Sums of three powerful numbers", Browning and Verzobio, arXiv:2608.24512,
25 Aug 2026; it treats a+b=c with p-, q-, r-full terms as Campana points on P¹), HKS, Degtyarev, GasbarriGuoWang, GNSW,
Walsh24 and vKM. These match the ids, authors and titles in the paper.

- Degtyarev: J. Number Theory 147 (2015) 454–477 is correct. His theorem covers every m coprime to 6, so m = 5 is
  included. The abstract says "modulo Degtyarev's theorem" and §5.4 says "modulo \cite{Degtyarev}". This is a published
  theorem, so "using" reads better than "modulo", which suggests a conditional result.
- GasbarriGuoWang: v2 dated 3 Nov 2025; no journal reference on arXiv.
- GNSW: v3 dated 19 Oct 2023; no journal reference on arXiv.

From memory, consistent with the standard sources: Nitaj95, Cohn98, DarmonGranville, BrowkinBrzezinski, Mason,
Stothers, BrownawellMasser, ESS, Faltings, Mazur, Campana (Ann. Inst. Fourier 54 (2004)), CCG, Beauville, FlynnWetherell
(the curve x⁴+y⁴=17z⁴ is exactly Serre's challenge, so the (1,1,17) closure is correctly attributed), SSvL,
StevenhagenLenstra, ErdosSzekeres. I found nothing wrong in these.

Entries to fix or complete:

- **Er76d** is a placeholder ("reference [Er76d] (1976) in the bibliography of \cite{EP939}"). On erdosproblems.com and
  formal-conjectures, [Er76d] is P. Erdős, *Problems and results on number theoretic properties of consecutive integers
  and related questions*, Proc. Fifth Manitoba Conf. Numer. Math. (1975), Congressus Numerantium XVI (1976), 25–44.
  Check this against the site's reference list; I could not reach erdosproblems.com from this session.
- **vKM**: add the published version, *Mem. Amer. Math. Soc.* 286 (2023), no. 1419. This is from memory; please verify.
- **Walsh24**: the title spells "Erdös" with an umlaut. Keep the arXiv spelling or normalise it, but be consistent with
  "Erd\H{o}s" elsewhere.
- **FC939**: add the commit or date read. The Lean statement has changed over time (commits 23e0351 and 8fff9a7 are
  recorded in `notes/phase0.md`).
- **repo**: the GitHub repository is public. Cite a tag or commit, because the paper cites many `drafts/breakthrough/...`
  paths that may move. The version history says "commit 8a71e6b", but `paper/` itself is not in that commit.

Missing references (suggested):

- C. Ramaekers (thesis, see item 1.4).
- D. Abramovich and A. Várilly-Alvarado, *Campana points, Vojta's conjecture, and level structures on semistable abelian
  varieties*, J. Théor. Nombres Bordeaux 30 (2018), 525–532. This is the reference Browning–Verzobio use for
  "Campana ⇒ N(B)=O(1) when 1/p+1/q+1/r<1". It gives a second conditional finiteness route for r = 4 next to
  Theorem 6.2 (abc).
- F. Beukers, *The Diophantine equation Ax^p+By^q=Cz^r*, Duke Math. J. 91 (1998), 61–88, for "Klein's parametrisations"
  of the spherical cases (§5.1, §8 item 1). Currently uncited.
- Bombieri–Lang: Conjecture 5.1 names it but cites only Campana. Add, for example, S. Lang, *Hyperbolic and Diophantine
  analysis*, Bull. AMS 14 (1986).
- Kolyvagin (with Gross–Zagier and modularity) for "analytic rank 0, hence rank 0 by Kolyvagin" (Prop. `prop:kubert`).
- G. Hajós (1953) for Lemma 4.1, or a textbook source.
- A source for the Plücker formula for linear series (for example Arbarello–Cornalba–Griffiths–Harris, or Eisenbud–Harris),
  used in Theorem `thm:plucker`.
- A source for Sylvester's theorem on binary forms, in the form valid over Q (for example B. Reznick, *On the length of
  binary forms*), used in Theorem `prop:f1unique`.
- §1.3 mentions "a check of Kitamura's solution by its author" and "a Lean formalisation of Price's construction and of
  Nitaj's r=3 result" without citations. Cite them (Kitamura's verification repository is linked in the thread), or drop
  them. The same goes for the Aristotle Lean file linked in Price's comment.
- Optional: Lander–Parkin (the problem page quotes their counterexample to Euler's conjecture, a natural foil for
  "pure fifth powers"). Optional: a 2026 Lean formalisation of the HKS disproof (arXiv:2610.16323, Adamczewski). I only
  saw this in a search result and did not check it.

## 3. Account of prior work (intro)

Accurate against the saved copy of the page and thread (`notes/raw/`, 14 Nov 2026):

- Nitaj, Cohn and Walsh for the third question.
- Cambie's r = 5, 7, 8 examples, including 5 summands for r = 8.
- Kitamura's example (25 May 2026).
- Cambie's searches (r=4, max(a,b) ≤ 10¹⁴; r=5, d < 10¹⁶ except when all pairwise gcds exceed 1) and his "do not dare
  to guess".
- Price's construction (24 May 2026), "came from GPT-5.5 Pro", autoformalised by Aristotle.
- Comments suspended; page last edited 28 May 2026.

The credits match README.md and REPORT.md.

Suggestions:

- Add the Ramaekers/n-conjecture exchange (item 1.3).
- Kitamura's comment carries an AI disclosure (search with Codex 5.5). Given the paper's own AI statement, a neutral
  mention is consistent but optional.
- I could not re-read the live erdosproblems.com page (the host is blocked in this session). Say "as of 14 November 2026"
  without implying a re-check on 4 December 2026, or re-check before release.
- The Darmon–Granville and Faltings uses in §7 are correct for fixed coefficients. Campana's conjecture is cited
  correctly as a conjecture, and the reduction that depends on it is labelled Heuristic 5.2, which is good.

## 4. Structure and clarity

- The overall organisation works: results table, rigour conventions, AI statement, then the sections in a logical order.
  The status tags in theorem headers are a strength.
- **Labels and environments.** Three Theorems carry `prop:` labels (`prop:mono`, `prop:f1unique`, `prop:vieta`). Rename
  them to `thm:`. Several statements have no label and cannot be referenced: the conic-tangency lemma (§5.2), the
  elliptic quartic over Q(√5) (§5.4), the Mordell proposition (§6.5), the two r = 4 propositions after `prop:mwsieve`,
  the "other families" heuristic and the §7 heuristic.
- **"Theorem B".** The script `thmB_filter.py` and the internal reports call `thm:plucker` "Theorem B", but the paper
  never does. Either name it in the statement ("Theorem B (sharp local Plücker inequality)") or rename the script.
- **Abstract.**
  - It is long, about 270 words; consider trimming (iii).
  - "the only one, over C, is an identity over Q(√5)" should add "up to Möbius normalisation", as in Prop. `prop:k45`.
  - It says "a classification modulo two primes" for K=6, but structures 1–4 and the rest use different prime pairs.
    "modulo two primes per system" is more precise.
- **Table 1.** "closes 387 of 636" includes the (1,1,17) case closed by Flynn–Wetherell, which is a citation, not a
  computation. Write "386 by computer + 1 by \cite{FlynnWetherell}" as in the proposition.
- **The K=6 proposition.** Part (a) uses "two primes" with two different pairs. A short sentence stating that each system
  is tested at two primes (which pair depends on the structure) would avoid confusion. The required wording ("no identity
  over Q", Conjecture `conj:k6`) is respected, and §4.4 explicitly refutes an "over C" statement.
- **Unlabelled factual claims.** "Its rank is 37 and its discriminant 5¹² (recomputed)" (§5.4) should name the script.
  "This explains why the symmetric genus-one identities ... live over Q(√5)" (§5.5) is informal; label it as a remark.
- **Back matter.** "Acknowledgements and credits" and "Version history" sit at the end of §8 (methods.tex) before the
  appendix. That is fine, but rename the file or the section: `methods.tex` contains no methods, and the methods
  statement is §1.5.

## 5. Notation

These symbols are overloaded. None is wrong in context, but some collide within a page or two.

- **q**: the conic q (§4.4, §5.3), **the quartic "q(x,y,z)" in the proof of Cor. `cor:planar`**, the quality q(a) (§6.1)
  and the prime q in Price's construction. The quartic/conic clash in the same proof is the worst case: rename the
  quartic, for example Φ.
- **K**: the number of root incidences, K_ε in the abc proof, and the canonical class K_{P²}.
- **e**: the sum in (1.2), and the exponents e_{iρ} and e_{ij}.
- **s**: the number of monomials (§4), free points in Theorem `thm:r4family`, and s = u₀+u₁ (§5.4).
- **w**: in e = Dw⁵, in w⁴ = −125/3, and the ramification weight w(P).
- **h**: h ∈ L(dO), the "h=1/h=2" families, and h⁰.
- **F**: the Fermat quintic F, the family F₁, and the finite field 𝔽.
- **r**: the problem parameter, r_min, and g^r_d; R is the threshold.

Suggestion: add a short notation paragraph in §2, and rename the quartic and the ramification weight.

## 6. Not checked

- I could not reach erdosproblems.com, the formal-conjectures pages or the GitHub API for van Rijn's repository. Those
  points rely on the saved copies in `notes/raw/` and on the paper's own hedges.
- The vKM Memoirs reference and the Er76d details are from memory or a search snippet.
- The η(4,4,4) = 1/44 value in item 1.1 is my own reading of Browning–Verzobio's §4 formulas and needs checking.
- I checked the arithmetic of the near-miss table (all 7 relations, the log e/log k values, e ≤ 10¹⁴) and of the
  Appendix B solutions; all are correct.
