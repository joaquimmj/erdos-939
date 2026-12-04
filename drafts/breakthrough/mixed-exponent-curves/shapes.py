"""Shape lifts of the two known r=5 solutions (angle mixed-exponent-curves).
Kitamura (2025): 2^5*17^6 + 7^11 + 2^5*3^6*7^8 = 3^7*13^7 ; Cambie: 2^8*3^10*5^7 + 2^12*23^6 + 11^5*13^5 = 3^7*61^5.
A lift: promote a subset of the prime-power factors p^e to (t - rho)^e (rho a non-free root), keep the rest in the
constant lambda_i, and add free factors t^a_i s^b_i (0 and infinity free, as in notes/o3_identities.md / Price).
Same prime in two terms: same root (shared) or two roots. Composite exponents may split (7^11 = 7^5 7^6 etc.).
Wronskian bound (o3_identities, valid with shared roots): d + 6 <= 2K + sum min(a_i,2) + sum min(b_i,2).
Output: one config per line: name st pat d excess K L   (st = label tuples per term, pat = (a_i, exps_i))."""
import itertools, sys
SH = {  # term -> list of (prime, exponent); variants for splits
 'kit': [[[(2,5),(17,6)], [(7,11)], [(2,5),(3,6),(7,8)], [(3,7),(13,7)]],
         [[(2,5),(17,6)], [(7,5),(7,6)], [(2,5),(3,6),(7,8)], [(3,7),(13,7)]]],
 'cam': [[[(2,8),(3,e1)] + ([(3,5)] if e1 == 5 else []) + [(5,7)], [(2,x),(2,y)] if y else [(2,x)], [(11,5),(13,5)], [(3,7),(61,5)]]
         for e1 in (10, 5) for (x, y) in ((12, 0), (5, 7), (6, 6))],
}
def fix(v):  # drop placeholder zero splits
    return [[f for f in t if f[1]] for t in v]
def configs(name, KMIN=0):
    out = set()
    for var in SH[name]:
        var = fix(var)
        facs = [(i, p, e, j) for i, t in enumerate(var) for j, (p, e) in enumerate(t)]
        for k in range(1, len(facs) + 1):
            if k < KMIN: continue
            for S in itertools.combinations(facs, k):
                # sharing: for each prime, factors of it in distinct terms may be identified (one per term pair)
                byp = {}
                for f in S: byp.setdefault(f[1], []).append(f)
                opts = []
                for p, fs in byp.items():
                    # set partitions of fs into blocks with factors from distinct terms, blocks of size <= 2
                    def parts(lst):
                        if not lst: yield []; return
                        h, rest = lst[0], lst[1:]
                        for q in parts(rest): yield [[h]] + q
                        for i, g in enumerate(rest):
                            if g[0] != h[0]:
                                for q in parts(rest[:i] + rest[i+1:]): yield [[h, g]] + q
                    opts.append(list(parts(fs)))
                for choice in itertools.product(*opts):
                    blocks = [b for c in choice for b in c]
                    lab = {}
                    for li, b in enumerate(blocks):
                        for f in b: lab[f] = li
                    terms = [sorted((lab[f], f[2]) for f in S if f[0] == i) for i in range(4)]
                    out.add(tuple(tuple(t) for t in terms))
    return out
def canon(terms):
    """canonical relabelling (labels in order of first use) after sorting terms; returns st, exps"""
    # shortcut: dedupe only up to relabelling of roots in order of first use (term order kept: no term symmetry used);
    # duplicate systems cost time only, never correctness
    m = {}
    for t in terms:
        for x, _ in t: m.setdefault(x, len(m))
    return tuple(tuple(sorted((m[x], e) for x, e in t)) for t in terms)
    best = None
    L = 1 + max((x for t in terms for x, _ in t), default=-1)
    for order in itertools.permutations(range(4)):
        for perm in itertools.permutations(range(L)):
            c = tuple(tuple(sorted((perm[x], e) for x, e in terms[o])) for o in order)
            first = []
            for t in c:
                for x, _ in t:
                    if x not in first: first.append(x)
            if first != sorted(first): continue
            if best is None or c < best: best = c
    return best
def systems(terms):
    K = sum(len(t) for t in terms); L = 1 + max((x for t in terms for x, _ in t), default=-1)
    E = [sum(e for _, e in t) for t in terms]
    if sum(1 for t in terms if not t) >= 2: return   # Prop. 1 of o3_identities: at most one monomial
    for d in range(max(E), 2*K + 7):
        for A in itertools.product(*[range(d - E[i] + 1) for i in range(4)]):
            B = [d - E[i] - A[i] for i in range(4)]
            if min(A) or min(B): continue
            if d + 6 > 2*K + sum(min(a, 2) for a in A) + sum(min(b, 2) for b in B): continue
            pat = tuple((A[i], tuple(e for _, e in terms[i])) for i in range(4))
            if len(set(zip(map(tuple, terms), A))) < 4: continue  # identical terms
            yield d, pat, d - L - 1, K, L
if __name__ == '__main__':
    KMIN = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    seen = set(); tot = {}
    for name in ('kit', 'cam'):
        for terms in sorted(configs(name, KMIN)):
            c = canon([list(t) for t in terms])
            if c in seen: continue
            seen.add(c)
            st = tuple(tuple(x for x, _ in t) for t in c)
            for d, pat, ex, K, L in systems([list(t) for t in c]):
                pat = tuple((a, tuple(e for _, e in c[i])) for i, (a, _) in enumerate(pat))
                tot[(name, K)] = tot.get((name, K), 0) + 1
                print(name, st, pat, d, ex, K, L, sep='|')
    print('#', sorted(tot.items()), file=sys.stderr)
