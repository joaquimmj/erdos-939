"""Filter de Smit's curated abc tables (good q>=1.4, merit, unbeaten; HTML mirrors in data/web/) for r-powerful triples.
Usage: python3 -I scripts/curated_tables.py data/web/elliptic*.html
Each row gives a, b, c as factor lists; 'BIG' = an unprinted cofactor. If exactly one term has BIG it is recovered from a+b=c.
Per term and r in (3,4,5): 'no' is CERTIFIED (a proven prime p with v_p(term) < r, the valuation computed on the full value
when known), 'yes' = fully factored and r-powerful, '?' = undecided (cofactor unknown or unfactored)."""
import re, sys, html
sys.set_int_max_str_digits(10**6)
from math import gcd, prod
from sympy import isprime, factorint

def cell(s):
    s = html.unescape(re.sub(r'<sup>(\d+)</sup>', r'^\1', s)).replace('​', ' ').replace('·', ' ')
    out = []
    for b, _, e in (tok.partition('^') for tok in s.split()):
        if b == '': out[-1] = (out[-1][0], out[-1][1] * int(e))   # 'BIG ^3' (sup detached from BIG)
        else: out.append((b, int(e) if e else 1))
    return out

def rows(path):
    s = open(path).read()
    for tr in re.findall(r'<tr><td>\s*\d+<td>.*?(?=<tr>|</table>)', s, re.S):
        cells = re.findall(r'<td class="abcnum">(.*?)(?=<td|$)', tr, re.S)
        q = re.findall(r'<td>(\d\.\d+)', tr)
        yield (float(q[0]) if q else None), [cell(c) for c in cells[-3:]]

def shown(fs):
    return prod(int(b) ** e for b, e in fs if b != 'BIG')

def vp(n, p):
    k = 0
    while n % p == 0: n //= p; k += 1
    return k

def small_defect(n, r, B=10**6):
    """True if a prime p < B (trial division, gmpy2) divides n with v_p(n) < r: certifies n is not r-powerful"""
    import gmpy2
    p = gmpy2.mpz(2); n = gmpy2.mpz(n)
    while p < B:
        if n % p == 0:
            k = 0
            while n % p == 0: n //= p; k += 1
            if k < r: return True
        p = gmpy2.next_prime(p)
    return False

def term_status(fs, full):
    """dict r -> 'yes'/'no'/'?' ; full = exact value or None"""
    primes = {}
    for b, e in fs:
        if b == 'BIG': continue
        for p, k in (factorint(int(b)) if not isprime(int(b)) else {int(b): 1}).items(): primes[p] = primes.get(p, 0) + k * e
    hasbig = any(b == 'BIG' for b, _ in fs)
    out = {}
    if full is not None:
        val = {p: vp(full, p) for p in primes}
        cof = full
        for p, e in val.items(): cof //= p ** e
    else:
        val, cof = primes, None   # valuations are lower bounds only
    for r in (3, 4, 5):
        if any(e < r for e in val.values()) and full is not None: out[r] = 'no'
        elif full is not None and cof == 1: out[r] = 'yes'
        elif full is not None and cof > 1 and len(str(cof)) < 400 and isprime(cof): out[r] = 'no'
        elif full is not None and cof > 1 and small_defect(cof, r): out[r] = 'no'
        else: out[r] = '?'
    return out, cof

def main():
    seen = {}
    for path in sys.argv[1:]:
        for q, terms in rows(path):
            assert len(terms) == 3
            bigs = [i for i, t in enumerate(terms) if any(b == 'BIG' for b, _ in t)]
            v = [shown(t) for t in terms]
            if len(bigs) == 1:
                i = bigs[0]
                v[i] = v[0] + v[1] if i == 2 else v[2] - v[1 - i]
                assert v[i] % shown(terms[i]) == 0
            full = v if len(bigs) <= 1 else [None if i in bigs else v[i] for i in range(3)]
            if None not in full:
                assert full[0] + full[1] == full[2] and gcd(full[0], full[1]) == 1, terms
                key = tuple(full)
            else: key = str(terms)
            if key not in seen or (seen[key][0] or 0) < (q or 0): seen[key] = (q, terms, full)
    print(f'# distinct triples: {len(seen)}  (unrecoverable BIG in >= 2 terms: {sum(None in s[2] for s in seen.values())})')
    cnt = {}
    for key, (q, terms, full) in seen.items():
        st = [term_status(t, f) for t, f in zip(terms, full)]
        for r in (3, 4, 5):
            res = 'excluded' if any(s[r] == 'no' for s, _ in st) else ('SOLUTION' if all(s[r] == 'yes' for s, _ in st) else 'undecided')
            cnt[(r, res)] = cnt.get((r, res), 0) + 1
            if res != 'excluded' and r == 4:
                print(f'r={r} {res}: q={q} terms={terms} cofactor_digits={[len(str(c)) if c else c for _, c in st]}')
    for k in sorted(cnt): print('#', k, cnt[k])

if __name__ == '__main__':
    main()
