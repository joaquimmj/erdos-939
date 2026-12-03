"""Enumerate iota-symmetric (t -> 1/t) four-term Price-type configurations for r = R, K incidences.
A configuration: structure st (4 label tuples), involution sigma on terms, involution pi on labels with pi(st[i]) = st[sigma(i)],
labels fixed by pi take value +1 / -1 (first fixed label +1 wlog, by t -> -t), other labels come in pairs (rho, 1/rho).
Exponents: e(sigma i, pi x) = e(i, x) >= R; a_{sigma i} = b_i; min a = 0; Wronskian bound on d.
Each root lies in 1 or 2 terms (a root in 3 terms forces the 4th to vanish there)."""
import itertools, sys
sys.setrecursionlimit(10000)

def structures(K):
    """a label is determined by the set of terms containing it (size 1 or 2): structure = multiset of such sets, up to S4"""
    subs = [(i,) for i in range(4)] + list(itertools.combinations(range(4), 2))
    seen = set()
    def rec(k, rem, acc):
        if rem == 0: yield list(acc); return
        if k == len(subs): return
        for n in range(rem // len(subs[k]) + 1):
            yield from rec(k + 1, rem - n*len(subs[k]), acc + [subs[k]]*n)
    for labs in rec(0, K, []):
        best = None
        for order in itertools.permutations(range(4)):
            inv = {o: j for j, o in enumerate(order)}
            c = tuple(sorted(tuple(sorted(inv[i] for i in S)) for S in labs))
            if best is None or c < best: best = c
        if best in seen: continue
        seen.add(best)
        st = tuple(tuple(x for x, S in enumerate(best) if i in S) for i in range(4))
        yield st

def involutions(n):
    def rec(rem):
        if not rem: yield {}; return
        x = rem[0]
        for m in rec(rem[1:]):
            yield {**m, x: x}
        for y in rem[1:]:
            r2 = [z for z in rem[1:] if z != y]
            for m in rec(r2): yield {**m, x: y, y: x}
    return list(rec(list(range(n))))

def sym_data(st):
    L = 1 + max(x for t in st for x in t)
    for sig in involutions(4):
        for pi in involutions(L):
            if any(tuple(sorted(pi[x] for x in st[i])) != st[sig[i]] for i in range(4)): continue
            fixed = [x for x in range(L) if pi[x] == x]
            if len(fixed) > 2: continue
            val = {x: (1 if k == 0 else -1) for k, x in enumerate(fixed)}
            yield sig, pi, val

def patterns(st, sig, pi, val, R, K, maxunk=None, maxex=None):
    """yield (d, pat) with pat = tuple of (a_i, (e_ix for x in st[i]))"""
    # free exponent variables: one per orbit of incidences (i,x) under (sig, pi)
    inc = [(i, x) for i in range(4) for x in st[i]]
    orb = {}; reps = []
    for (i, x) in inc:
        if (i, x) in orb: continue
        j = (sig[i], pi[x]); orb[(i, x)] = len(reps); orb[j] = len(reps); reps.append((i, x))
    tos = [i for i in range(4) if sig[i] >= i]   # term orbit reps
    dmin = max(R*len(t) for t in st)
    for d in range(dmin, 2*K + 6 + 1):
        if maxex is not None and (d + 1)//2 - maxunk > maxex: break
        for es in itertools.product(range(R, d+1), repeat=len(reps)):
            E = [sum(es[orb[(i, x)]] for x in st[i]) for i in range(4)]
            if max(E) > d: continue
            # a_i for orbit reps; fixed terms need a = b => d - E even
            ok = True
            for i in range(4):
                if sig[i] == i and (d - E[i]) % 2: ok = False
                if E[sig[i]] != E[i]: ok = False
            if not ok: continue
            ranges = []
            for i in tos:
                if sig[i] == i: ranges.append([(d - E[i])//2])
                else: ranges.append(range(d - E[i] + 1))
            for av in itertools.product(*ranges):
                A = [0]*4
                for i, a in zip(tos, av):
                    A[i] = a
                    if sig[i] != i: A[sig[i]] = d - E[i] - a
                B = [d - A[i] - E[i] for i in range(4)]
                if min(A) or min(B) < 0: continue
                if d > 2*K - 6 + sum(min(a, 2) for a in A) + sum(min(b, 2) for b in B): continue
                pat = tuple((A[i], tuple(es[orb[(i, x)]] for x in st[i])) for i in range(4))
                # swapped pair with iota-stable roots and a = b gives identical terms (up to sign)
                if any(sig[i] != i and tuple(sorted(pi[x] for x in st[i])) == st[i] and A[i] == B[i]
                       and all(es[orb[(i, x)]] == es[orb[(i, pi[x])]] for x in st[i]) for i in range(4)): continue
                yield d, pat

def eps_and_eqs(st, sig, pat, val, d):
    """effective number of equations for the palindromic sum; None if inconsistent (mixed signs)"""
    s = set()
    for i in range(4):
        if sig[i] == i:
            e1 = sum(e for x, e in zip(st[i], pat[i][1]) if val.get(x) == 1)
            s.add((-1)**e1)
    if len(s) > 1: return None
    pairs = (d + 1)//2
    if not s: return min(pairs + (d % 2 == 0), pairs)   # eps free: pick the better sign
    eps = s.pop()
    return pairs + (1 if (d % 2 == 0 and eps == 1) else 0)

if __name__ == '__main__':
    R, K = int(sys.argv[1]), int(sys.argv[2]); MAXEX = int(sys.argv[3]); out = open(sys.argv[4], 'w')
    from collections import Counter
    tot = Counter(); nst = 0
    for st in structures(K):
        nst += 1
        for sig, pi, val in sym_data(st):
            npairs = sum(1 for x in pi if pi[x] > x)
            norb = len([i for i in range(4) if sig[i] >= i])
            for d, pat in patterns(st, sig, pi, val, R, K, npairs + norb - 1, MAXEX):
                q = eps_and_eqs(st, sig, pat, val, d)
                if q is None: continue
                ex = q - (npairs + norb - 1)
                tot[ex] += 1
                if ex <= MAXEX: out.write(repr((ex, st, sig, pi, val, d, pat)) + '\n')
    out.close(); print('structures', nst, 'configs by excess (eqs - unknowns):', sorted(tot.items()))
