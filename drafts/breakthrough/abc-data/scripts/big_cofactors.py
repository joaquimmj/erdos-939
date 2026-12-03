"""For the 15 undecided curated triples (one term = shown part * BIG): test BIG with PARI (cypari2):
perfect power?, BPSW probable prime?, smallest prime factor below 1e7 and its exponent. Usage: python -I scripts/big_cofactors.py data/big_cofactors.txt"""
import sys, cypari2
pari = cypari2.Pari(); pari.allocatemem(400 * 10**6)
sys.set_int_max_str_digits(10**6)
for line in open(sys.argv[1]):
    q, i, n = line.split(); n = pari(n)
    f = pari.factor(n, 10**7)
    small = [(int(f[0][j]), int(f[1][j])) for j in range(len(f[0])) if f[0][j] < 10**7]
    psp = pari.ispseudoprime(n) if len(str(n)) < 6000 else 'skipped'
    print(q, 'digits', len(str(n)), 'ispower', pari.ispower(n), 'BPSW', psp, 'small factors', small, flush=True)
