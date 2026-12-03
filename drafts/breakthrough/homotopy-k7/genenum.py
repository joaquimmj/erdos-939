"""Enumerate general (non-symmetric) four-term configurations for r = R, K incidences, with excess
   ex = (d+1) - (#unknowns) = d - L - 2 + dimG,  dimG = 1 (t -> ct), 2 if all a_i = 0 or all b_i = 0 (affine), 3 if both.
Writes configs with ex <= MAXEX as (ex, st, d, pat).  Each root lies in 1 or 2 terms.  Equal-structure terms ordered.
usage: genenum.py R K MAXEX out"""
import itertools, sys
from symenum import structures

def exps(k, d, R):
    for es in itertools.product(range(R, d+1), repeat=k):
        if sum(es) > d: continue
        for a in range(d - sum(es) + 1): yield a, es

if __name__ == '__main__':
    R, K, MAXEX = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); out = open(sys.argv[4], 'w')
    from collections import Counter
    tot = Counter()
    for st in structures(K):
        L = 1 + max(x for t in st for x in t)
        dmin = max(R*len(t) for t in st)
        for d in range(dmin, 2*K + 6 + 1):
            if d - L - 2 + 1 > MAXEX: break
            for pat in itertools.product(*[list(exps(len(t), d, R)) for t in st]):
                A = [a for a, _ in pat]; B = [d - a - sum(es) for a, es in pat]
                if min(A) or min(B) or d > 2*K - 6 + sum(min(a, 2) for a in A) + sum(min(b, 2) for b in B): continue
                if any(st[i] == st[j] and pat[i] <= pat[j] for i in range(4) for j in range(i)): continue
                dimG = 1 + (max(A) == 0) + (max(B) == 0)
                ex = d - L - 2 + dimG
                if ex > MAXEX: continue
                if max(B) == 0 and max(A) > 0: continue          # t -> 1/t image of an all-a-zero config
                tot[ex] += 1; out.write(repr((ex, st, d, pat)) + '\n')
    out.close(); print(sorted(tot.items()))
