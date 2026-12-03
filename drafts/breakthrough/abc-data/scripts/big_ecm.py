"""Try to find a prime factor of each BIG cofactor (<= 1200 digits) with PARI factor() under a time limit; any prime p found
with v_p(BIG) < 4 certifies that the term is not 4-powerful (BIG coprime to the shown primes was checked by construction:
shown factors are exact valuations, see curated_tables.py). Usage: python -I scripts/big_ecm.py data/big_cofactors.txt SECONDS"""
import sys, cypari2
pari = cypari2.Pari(); pari.allocatemem(400 * 10**6)
sys.set_int_max_str_digits(10**6)
T = int(sys.argv[2])
for line in open(sys.argv[1]):
    q, i, n = line.split()
    if len(n) > 1200: continue
    pari(f'N={n}')
    try: r = pari(f'alarm({T}, factor(N))')
    except BaseException: r = 0
    if r == 0 or type(r) is int:
        print(q, len(n), 'digits: no factorisation within', T, 's', flush=True); continue
    fs = [(int(r[0][j]), int(r[1][j]), bool(pari.ispseudoprime(r[0][j]))) for j in range(len(r[0]))]
    print(q, len(n), 'digits: factors (p digits, exponent, BPSW prime):', [(len(str(p)), e, ok) for p, e, ok in fs], flush=True)
