# Near-misses for r = 5 (angle: near-misses-r5)

Status: exact computation (enumeration) + heuristic (random-model calibration). No new solution, no family.

## What was computed (exact)
Relations a + b + c = e, gcd(a,b,c) = 1, a,b,c distinct, all > 1, where three of the four terms are 5-powerful and the
fourth is k*f with f 5-powerful, k 5-free (all exponents <= 4), gcd(k,f)=1, 1 <= k <= 1000, all terms <= 1e14.
- gen.py X K  -> P.txt (5-powerful <= X, via search/rpow.py), Q.txt (k*f, k)
- nm.c        -> meet in the middle: q - c in {a+b} (bad term = e) and q + c in {e-b} (bad term among a,b,c); gcd filter in C
- post.py     -> dedupe, factor, score = log(e)/log(k); ranked_1e14.txt (1080 relations), ranked_1e13.txt
- stats.py, expect.py -> octave statistics, random-model expectation (expect_1e14.txt, octaves 10..43)
Regression: k = 1 rows recover exactly the two known solutions (Kitamura, Cambie) and nothing else (e <= 1e14), consistent
with REPORT.md.  Run: `nice -n 19 python3 gen.py 1e14 1000; gcc -O2 -o nm nm.c; nice -n 19 ./nm 100000000000000 > hits_1e14.txt;
python3 post.py hits_1e14.txt > ranked_1e14.txt` (~4 min, ~1.5 GB).

## Best near-misses (score log e / log k)
    17.67 k=3   2^11 + 37^5 + 3*2^26 = 3^6*13^5                      (e = 2.7e8)
    14.01 k=5   2^5*3^9 + 3^5*5^6 + 5*2^6*11^7 = 7^5*13^5
    12.01 k=13  2^6*7^5 + 13*2^8*59^5 + 3^6*7^5*11^6 = 3^6*127^5
    11.51 k=13  2^5*3^5 + 3^8*7^10 + 13*2^9*59^5 = 137^6
    11.46 k=15  2^8*3^6*17^5 + 2^5*43^7 + 463^5 = 15*17^10
    11.38 k=11  2^9*3^11 + 11^10 + 11*3^7*31^5 = 2^7*89^5
    11.28 k=8   2^11*3^8 + 2^3*5^5*7^5 + 3^6*29^5 = 109^5
No k = 2, 4, 6 near-miss at all (expected count ~1-2 each, so not significant).

## Distribution of the bad cofactor (1080 relations)
- position of the bad term: smallest 298, middle 229, largest 214, sum e 268: no preference beyond size effects.
- k mostly a single prime to the first power (largest primes >= 20 at exponent 1: 771 occurrences); k = p^4 rare (3 cases, all k=625).
- bad prime also dividing another term: 11 of 401 prime-k cases, random expectation ~14.5 (sum of 3/p): no excess.
- skeleton (number of primes >= 7 at exponent >= 5 per term): 221 relations use only {2,3,5} apart from k (S-unit regime),
  302 have one large prime, etc. 677/1080 contain a perfect 5th power term (largely the small-prime terms).
- no exponent pattern recurs with varying parameters; no two relations look like specialisations of one polynomial identity.

## Random-model calibration (heuristic, but calibrated on data)
For the bad term = e, expected count per octave [2^b, 2^(b+1)) = |Q in octave| * #{triples a<=b<=c of P with sum in octave} / 2^b.
Observed coprime near-misses / expected is flat across octaves 17..43 (0.15-0.34, mean 0.22 for b >= 24; the factor is the
coprimality/local density), i.e. **no octave shows an excess**, as a hidden polynomial family would produce (its count grows like
a power of X while the random expectation per octave is flat-to-decreasing here).
Same model with Q replaced by P (k = 1), times 0.223: **expected number of exact r = 5 solutions with e <= 2^44 = 2.04;
observed 2.** Expected per octave at 2^43: 0.045, decreasing ~5%/octave in this range (asymptotically 2^(-1/5)).
Extrapolation: expected ~0.6 new solutions in (2^44, 1e22] (observed 0, P ~ 0.5), and ~0.1-0.3 beyond 1e22.
So the two known solutions are exactly what a structureless random model predicts; the data give no hint of an infinite family
(and mildly favour finiteness, as a heuristic only).

## Completion attempts
A near-miss with constant k can be "completed" only inside a polynomial family where the bad term carries a free variable
to exponent >= 4 (substitute x -> k x, as in Price); that is the identity search done by other agents. In the data no group of
near-misses shares a parametrisable shape, so no family to complete was found. Dead end for this angle, with the evidence above.
