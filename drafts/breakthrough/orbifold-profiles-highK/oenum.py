"""Point-centric enumerator of four-term orbifold identities  sum_i lam_i T_i = 0  (r = 5, Erdos #939).
Rewrite of genus1-fibrations/prof.py (same mathematics, much faster enumeration, exact Wronskian cost).

T_i = prod_{special P} (t - P)^{a_iP} * prod_{extra j} (t - rho_j)^{e_ij}, homogeneous of degree d
(the exponent at infinity is d - deg).  Special points: 0, 1, inf (+ optionally a 4th point 's' with unknown position).
Exponents at a special point P are 0 or >= TH[P]; extra roots (unknown positions) have exponents >= 5.
TH = ceil(5/m) relation: Campana multiplicity m = 2 -> contact >= 3, m = 3 -> >= 2, m = 5 -> >= 1.
K = number of (term, extra root) incidences.

Necessary conditions used (proved, see NOTES.md):
 (a) at every point at most two terms vanish (else all four do, and a common factor can be removed);
 (b) Wronskian/Pluecker: sum_P c_P <= 3d - 6 with c_P = max(0, e-2) (one term), e+e'-3 (two terms, e != e'),
     2e-2 (two terms, e = e');
 (c) no two terms with identical divisors.
Canonical forms: up to permutation of the four terms, relabelling of the extra roots, and the Moebius
symmetries permuting special points of equal threshold (S3 on {0,1,inf} acts by t -> 1-t, 1/t, ...).
usage: python3 oenum.py th0 th1 thinf [th4] K   -> prints the number of systems per degree
"""
import itertools, sys, os
RX = int(os.environ.get('RX', 5))   # threshold at extra roots (5 for r = 5; lower values only for calibration)

def compositions(total, lows):
    """tuples x with sum total, x_k >= lows[k]"""
    if not lows:
        if total == 0: yield ()
        return
    for x in range(lows[0], total - sum(lows[1:]) + 1):
        for rest in compositions(total - x, lows[1:]): yield (x,) + rest

def point_cost(es):
    es = [e for e in es if e]
    if len(es) == 1: return max(0, es[0] - 2)
    if len(es) == 2:
        a, b = es; return 2*a - 2 if a == b else a + b - 3
    return 0

# Moebius maps permuting {0,1,inf}: as permutations of special indices (0 -> '0', 1 -> '1', 2 -> 'inf')
S3 = [(0, 1, 2), (1, 0, 2), (2, 1, 0), (0, 2, 1), (1, 2, 0), (2, 0, 1)]

def systems(TH, K, dmax=None):
    """TH: thresholds of the special points (list, index 3 = the unknown 4th point if present).
    yields (d, terms) with terms = tuple of 4 (special exps tuple, extra dict {label: e}), canonical."""
    NS = len(TH)
    sym = [p for p in S3 if all(TH[p[i]] == TH[i] for i in range(3))]
    seen = set()
    # support patterns of specials: for each special point, the set of terms vanishing there (size 0..2)
    subsets = [()] + [(i,) for i in range(4)] + list(itertools.combinations(range(4), 2))
    # extra roots: each label is in 1 or 2 terms; K incidences
    def extra_structs():
        for n2 in range(K // 2 + 1):
            n1 = K - 2*n2
            pairs = list(itertools.combinations(range(4), 2))
            for sing in itertools.combinations_with_replacement(range(4), n1):
                for dbl in itertools.combinations_with_replacement(pairs, n2):
                    yield [(i,) for i in sing] + list(dbl)
    for ex in extra_structs():
        for sp in itertools.product(subsets, repeat=NS):
            # upper bound on d from the Wronskian: s_P <= 3 (two terms), 2 (one term), 0 (unused)
            smax = sum({0: 0, 1: 2, 2: 3}[len(s)] for s in list(sp) + ex)
            dhi = smax - 6
            if dmax: dhi = min(dhi, dmax)
            for d in range(1, dhi + 1):
                # lower bounds per term slot
                slots = [[] for _ in range(4)]  # (kind, key, low)
                for P, s in enumerate(sp):
                    for i in s: slots[i].append(('s', P, TH[P]))
                for j, s in enumerate(ex):
                    for i in s: slots[i].append(('x', j, RX))
                if any(sum(lo for _, _, lo in sl) > d for sl in slots): continue
                # infinity is special index 2: its exponent is d - (finite degree); we treat inf as a slot too,
                # so every term's exponents (all slots) must sum to exactly d.
                lists = [list(compositions(d, [lo for _, _, lo in sl])) for sl in slots]
                if any(not l for l in lists): continue
                for combo in itertools.product(*lists):
                    E = {}
                    for i in range(4):
                        for (kind, key, lo), e in zip(slots[i], combo[i]): E[(kind, key, i)] = e
                    cost = 0
                    for P, s in enumerate(sp): cost += point_cost([E[('s', P, i)] for i in s])
                    for j, s in enumerate(ex): cost += point_cost([E[('x', j, i)] for i in s])
                    if cost > 3*d - 6: continue
                    terms = [(tuple(E.get(('s', P, i), 0) for P in range(NS)),
                              {j: E[('x', j, i)] for j, s in enumerate(ex) if i in s}) for i in range(4)]
                    key = canon(terms, len(ex), sym)
                    if key is None or key in seen: continue
                    seen.add(key)
                    yield d, key

def canon(terms, L, sym):
    best = None
    for p in sym:
        for lp in itertools.permutations(range(L)):
            T = []
            for sx, xd in terms:
                s2 = tuple(sx[p[k]] for k in range(3)) + tuple(sx[3:])
                T.append((s2, tuple(sorted((lp[j], e) for j, e in xd.items()))))
            c = tuple(sorted(T))
            if best is None or c < best: best = c
    if len(set(best)) < 4: return None   # two identical terms
    return best

if __name__ == '__main__':
    a = [int(x) for x in sys.argv[1:]]
    TH, K = a[:-1], a[-1]
    from collections import Counter
    c = Counter(d for d, _ in systems(TH, K))
    print(TH, K, dict(sorted(c.items())), 'total', sum(c.values()))
