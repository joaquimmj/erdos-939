"""Galois-pair variants of the general four-term configurations of ../homotopy-k7 (format (ex, st, d, pat)).
In an identity defined over Q every term is a Q-form, so Gal(Qbar/Q) permutes the non-free roots preserving the
incidence (term, exponent) lists. Two labels can be a conjugate pair (an irreducible Q-quadratic factor) only if
their incidence lists coincide. homotopy-k7/modp enumerates all roots in F_p, so it misses rational identities
having a quadratic factor that is irreducible mod p. A variant = a nonempty set of disjoint pairable label pairs,
each pair replaced by one irreducible-mod-p quadratic factor (mod-p search in modq.c).
Output lines for modq: id d nf  factors...  4 terms.   Factor: 'L v' (v = fixed value or 0 = free)
or 'Q mode c0' (mode 0: all monic irreducible (t-c0)^2+s(t-c0)+n; 1: s in {0,1}; 2: s = 0, n = -g, g a non-residue).
Normalisation (Moebius over F_p preserving 0/inf structure, dimG = 1 + [all a=0] + [all b=0], as in homotopy-k7):
rational labels fixed to 1, -1, 2 first; if dims remain, the first pair is normalised (mode 1 / mode 2)."""
import sys, ast, itertools

def matchings(items):
    """all sets of disjoint pairs (including empty) inside a list"""
    if len(items) < 2: yield []; return
    a, rest = items[0], items[1:]
    yield from matchings(rest)                       # a unpaired
    for i, b in enumerate(rest):
        for m in matchings(rest[:i] + rest[i+1:]): yield [(a, b)] + m

def variants(cfg):
    ex, st, d, pat = cfg
    L = 1 + max(x for t in st for x in t)
    inc = {x: tuple(sorted((i, e) for i in range(4) for y, e in zip(st[i], pat[i][1]) if y == x)) for x in range(L)}
    classes = {}
    for x in range(L): classes.setdefault(inc[x], []).append(x)
    per = [list(matchings(c)) for c in classes.values()]
    A = [a for a, _ in pat]; B = [d - a - sum(es) for a, es in pat]
    dimG = 1 + (max(A) == 0) + (max(B) == 0)
    for combo in itertools.product(*per):
        pairs = [p for m in combo for p in m]
        if not pairs: continue
        paired = {x for p in pairs for x in p}
        rat = [x for x in range(L) if x not in paired]
        k = min(len(rat), dimG); m = dimG - k
        fac = []; idx = {}
        for j, x in enumerate(rat):
            idx[x] = len(fac); fac.append('L %d' % ([1, -1, 2][j] if j < k else 0))
        for j, (x, y) in enumerate(pairs):
            mode = 0; c0 = 0
            if j == 0 and m >= 1:
                if k == 0: mode = 1 if dimG == 1 else 2
                elif k == 1: mode, c0 = 1, 1          # scaling about the fixed point 1 (dimG >= 2 here)
            idx[x] = idx[y] = len(fac); fac.append('Q %d %d' % (mode, c0))
        terms = []
        for i in range(4):
            fs = {}
            for x, e in zip(st[i], pat[i][1]): fs[idx[x]] = e      # a pair's two labels have the same exponent
            terms.append('%d %d ' % (pat[i][0], len(fs)) + ' '.join('%d %d' % (f, e) for f, e in fs.items()))
        free = sum(1 for f in fac if f == 'L 0') + 2*sum(1 for f in fac if f == 'Q 0 0') + sum(1 for f in fac if f.startswith('Q 1'))
        yield pairs, d, fac, terms, free

if __name__ == '__main__':
    tot = 0; nv = 0
    for k, line in enumerate(open(sys.argv[1])):
        cfg = ast.literal_eval(line)
        for j, (pairs, d, fac, terms, free) in enumerate(variants(cfg)):
            nv += 1; tot += 19**free
            print(k*100 + j, d, len(fac), ' '.join(fac), ' '.join(terms))
    print('variants', nv, 'approx tuples at p=19', '%.3g' % tot, file=sys.stderr)
