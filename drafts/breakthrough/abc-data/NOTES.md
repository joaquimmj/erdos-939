# abc-data angle: mining the ABC@Home lists (02/12/2026)

Status: **no new solution; cross-checks only.** Everything below is exact computation on downloaded data. Completeness
claims rest on the ABC@Home project, not on anything rechecked here.

## Data obtained
- `data/abctriples_below_1018.gz` (187 MB): the 14 482 065 abc triples (rad(abc) < c, coprime) with c < 10^18, the
  ABC@Home list, published as **complete**; the line count matches the published 14 482 065.
- `data/big_triples.gz` (139 MB): 9 345 651 abc triples with 10^18 <= c < 2^63. **Not complete** (ABC@Home stopped in 2015;
  a Leiden thesis says so). Total 23 827 716, the published figure.
- Source: pub.math.leidenuniv.nl/~smitbde//abc/<file> (static files answer; every index.php page, including the "good
  triples" quality tables q > 1.4, answers 503, as in REPORT "Piste C"). Wikipedia, web.archive.org, Nitaj's page,
  rekenmeemetabc.nl, the Leiden repository are blocked by this session's network. So **no list of high-quality triples
  with c > 2^63 was obtained**; only the five top-quality triples in arXiv:2610.03212 and the Sha tables of
  arXiv:2111.07794 (all have a prime to the first power, hence irrelevant).

## Why the lists are exhaustive for this problem
If a + b = c, coprime, and a, b, c are r-powerful with r >= 3, then rad(abc) <= (abc)^{1/r} <= (abc)^{1/3} < c (as a, b < c).
So every such triple is an abc triple and is in the list when c < 10^18 (a = 1 included).

## Filters
- `scripts/filter_triples.py`: exact r-powerful test (r = 3, 4, 5) for n < 2^63: strip primes < 1000, the cofactor must be
  1 or a perfect k-th power with k >= r (proof in the docstring; self-test against sympy.factorint on 3000 numbers).
- `scripts/near_miss.py`: 4-defect (product of p^e with 0 < e < 4) of each term, exact when < 1000.

## Results
| list | triples | all 3-powerful | all 4-powerful | all 5-powerful |
|---|---|---|---|---|
| c < 1e18 (complete) | 14 482 065 | 2 | 0 | 0 |
| 1e18 <= c < 2^63 (partial) | 9 345 651 | 0 | 0 | 0 |
(`below1e18_filter.txt`, `big_triples_filter.txt`)

The two 3-powerful triples (verified by search/verify.py with r = 3, `verify_r3.txt`):
- 271^3 + 2^3·3^5·73^3 = 919^3 (Nitaj 1995)
- 3^4·29^3·89^3 + 7^3·11^3·167^3 = 2^7·5^4·353^3
These are exactly the two terms of OEIS A297867 (flagged "more"). Consequence (conditional on ABC@Home completeness):
**A297867 has no further term below 10^18**, and there is no coprime 3-powerful a + b = c with 10^18 <= c < 2^63 among
the 9.3 M known triples there.

For Erdős 939:
- r = 4: no coprime 4-powerful a + b = c with c < 10^18 (independent of the repo's search, which reached 9e18) and none in
  the partial list up to 2^63 = 9.22e18 (slightly beyond 9e18, but that list is not complete: no claim).
- r = 3-term relations only; the lists say nothing about the four-term r = 5 equation. The repo's exhaustive search to
  e <= 1e22 already dominates anything below 2^63.

Side remark on r = 5: in Kitamura's solution, (7^11 + 2^5·3^6·7^8) + 2^5·17^6 = 3^7·13^7 is itself an abc triple of
quality 1.335 (the grouped term is 7^8·23671); none of the six groupings of Cambie's solution is an abc hit (q <= 1.044,
and that one has gcd 3^7). So "3 + 1 groupings" of r = 5 solutions are not systematically abc triples: mining abc lists
cannot be a complete method for r = 5.

## r = 4 near misses (`near_miss_r4.txt`)
See the file: all triples with total 4-defect <= 999 over the 23.8 M triples, and the count of triples with at least two
exactly 4-powerful terms. Largest ones are listed in the final report.

## What would help
The q > 1.4 tables (de Smit, ~240 triples, c up to ~10^30+) and "Reken mee met ABC" results above 2^63 could not be
fetched (server 503 / host blocked). A 4-powerful triple has quality >= 4/3, so those tables are the natural next filter
once pub.math.leidenuniv.nl/~smitbde/abc/index.php comes back (or nitaj / wikipedia / archive.org become reachable).

# Round 2 (03/12/2026): curated tables, OEIS, n-term literature

## Curated de Smit tables (good q>=1.4, merit, unbeaten), c up to 12 484 digits
- Source: the Leiden pages still answer 503; mirrors of the three HTML pages found on GitHub (raw.githubusercontent.com,
  repo elliptic-curve-data/ec-data-S6, scripts/abc_constant/abc-{quality,merit,unbeaten}.html; the good table also mirrored
  in numberdb/numberdb-data). Saved in `data/web/`. Good table dated 2019-03-02, 241 triples.
- `scripts/curated_tables.py` (exact): parses factorisations, recovers the unprinted cofactor 'BIG' from a+b=c (it is never
  in two terms), checks a+b=c and gcd 1 for all rows, valuations recomputed on the full integers. 539 distinct triples.
  Output `curated_tables_out.txt`:
  r=3: 518 certified excluded, 21 undecided; r=4: 524 excluded, 15 undecided; r=5: 525 excluded, 14 undecided.
  No triple is certified r-powerful for any r in {3,4,5}.
- The 15 r=4-undecided triples (`data/big_cofactors.txt`, `big_cofactors_pari.txt`, `big_ecm_out.txt`) are all huge
  "merit/unbeaten" triples (c from 182 to 12 484 digits, q <= 1.096) where b and c are fully factored and are even
  5-powerful, and a = (shown part)·BIG with BIG of 144..12 329 digits. PARI: no BIG is a perfect power; all tested ones
  (<= 5024 digits) are BPSW-composite; trial division to 1e7 finds 2259353^1 · 3339143^1 (q=1.0121) and 6971303^1
  (q=1.0102): those two rows are now certified excluded -> **13 rows remain undecided at r=4** (no prime < 1e7 divides
  BIG; ECM/MPQS 150 s found nothing on the 144/210/345/727-digit ones). Heuristic only: a 4-powerful BIG with no prime
  < 1e7 that is not a perfect power has a prime <= BIG^(1/8); nothing suggests it, and these triples have q ~ 1.0-1.1
  computed with rad(BIG) = BIG.
- Independent cross-check: royvanrijn/jacobian-research (GitHub, research/arithmetic/ERDOS_939_PRIMITIVE_FOUR_FULL_TRIPLES.md,
  copied to data/web/) reports the same tables: 539 triples, 529 exclusions, 10 left (different certification rules).

## OEIS (`scripts/oeis_filter.py`, `oeis_filter_out.txt`), exact, small numbers only
A225426 + A130510/A130511 (2538 abc-hits, c <= 1e6): no all-3-powerful or all-4-powerful triple.
A376143/A376144/A376149 (161 abcd quadruples a=+-1, d <= 1.45e7): one all-3-powerful (-1 + 323433 + 6865625 = 7189057,
i.e. 1 + 7189057 = 323433 + 6865625), none 4- or 5-powerful. A297867 (3-powerful sums) = the two r=3 triples above.
Everything here is far below the repo's exhaustive bounds: no information.

## External facts found (for the team)
1. **r = 4 has been searched further than the repo**: royvanrijn/jacobian-research reports an exhaustive search with
   max(a,b) <= 10^22 (2 671 046 summands, 3.6e12 pairs, two generators), zero primitive triples; plus: all-squares
   cases to c <= 1e40 / 1e30 / 1e34, fixed-coefficient quartics Ax^4+By^4=Cz^4 (A,B,C <= 1e6, z <= 1.5e5), and a Cohn
   cubic-tangent map T with a proof that a 4-full image of T has height > 1e72/27. (Not re-verified here.)
2. Browning-Verzobio, "Sums of three powerful numbers", arXiv 2608.24512 (Aug 2026): power-saving upper bounds for
   primitive a+b=c with a,b,c p-,q-,r-full (r=4 case: N_4(X) << X^{2/5+eps} quoted by royvanrijn).
3. Strong n-conjectures (Hölzl-Kleine-Stephan, arXiv 2409.13439, J. Aust. Math. Soc. 2025; 2503.05296; Lean 2610.16323):
   for pairwise coprime n-tuples the known lower bounds are Q_B(n) >= 3/2 (odd n >= 5, Konyagin), Q_U(n) >= 5/3 (odd n>=5),
   >= 5/4 (n >= 6); **for n = 4 only Q_B(4) >= 1 is known, and Ramaekers's conjecture Q_R(4) = 1 is open.**

## Small theorem (proved, two lines)
If x+y+z = w has infinitely many solutions in PAIRWISE coprime 5-powerful positive integers, then Q_{R(4)} >= 5/4,
disproving Ramaekers's conjecture for n = 4 (open; 2409.13439 disproves it only for n >= 5).
Proof: (x,y,z,-w) is pairwise coprime; a proper 0/1-subsum vanishing would need -w plus a proper subset of {x,y,z}
summing to w, impossible since all are positive; rad(xyzw) <= (xyzw)^{1/5} < w^{4/5}, so quality > 5/4.
Likewise infinitely many r = 4 solutions contradict abc (classical). With only joint gcd 1 (the Erdos condition) the
relevant set is Browkin-Brzezinski A(4), where Q_A(4) >= 3 is already known, so no conjecture is in tension.
Data: both known r=5 solutions are NOT pairwise coprime (Kitamura shares 2 and 7, Cambie shares 2 and 3; verify.py),
and their 4-tuple qualities are 2.807 (Kitamura) and 1.809 (Cambie). The repo's exhaustive search therefore shows
**no pairwise coprime r = 5 solution with e <= 1e22**. Heuristically, pairwise coprime r = 5 solutions should be finite
(Ramaekers / Vojta-type expectation), so an infinite r = 5 family is expected to need shared primes between terms,
as in Price's r >= 6 identity (terms share the primes of the coefficients) and in both known solutions.
