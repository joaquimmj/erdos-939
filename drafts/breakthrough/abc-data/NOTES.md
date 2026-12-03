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
