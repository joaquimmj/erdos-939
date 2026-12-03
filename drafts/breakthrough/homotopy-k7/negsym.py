"""Four-term Price-type identities symmetric under t -> -t (the symmetry of Price's identity (t+1)^r -+ (t-1)^r = ...).
Configuration: structure st (symenum.structures: each label in 1 or 2 terms), involution sigma on terms, fixed-point-free
involution pi on labels (pi x = label of -rho_x) with pi(st[i]) = st[sigma i]; exponents constant on incidence orbits,
a_{sigma i} = a_i. Relation F(-t) = eps F(t): lambda_{sigma i} = eps (-1)^(d - b_i) lambda_i, fixed terms need
(-1)^(d - b_i) = eps. Unknowns: one value z per label pair (z, -z), first z = 1; one lambda per term orbit, first = 1.
Exact decision over Q (Singular slimgb): ideal of the coefficients of F, saturated by z's nonzero, z_i != +-z_j, lambdas.
usage: negsym.py R K out [maxsec [part nparts]]  (parts split the structures)"""
import itertools, sys, time
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from symenum import structures, involutions

def sym_data(st):
    L = 1 + max((x for t in st for x in t), default=-1)
    if L % 2: return
    for sig in involutions(4):
        for pi in involutions(L):
            if any(pi[x] == x for x in range(L)): continue
            if any(tuple(sorted(pi[x] for x in st[i])) != st[sig[i]] for i in range(4)): continue
            yield sig, pi

def patterns(st, sig, pi, R, K):
    inc = [(i, x) for i in range(4) for x in st[i]]
    orb = {}; reps = []
    for (i, x) in inc:
        if (i, x) in orb: continue
        orb[(i, x)] = len(reps); orb[(sig[i], pi[x])] = len(reps); reps.append((i, x))
    dmin = max(R*len(t) for t in st)
    for d in range(dmin, (2*K + 6 if R >= 5 else 8) + 1):
        for es in itertools.product(range(R, d + 1), repeat=len(reps)):
            E = [sum(es[orb[(i, x)]] for x in st[i]) for i in range(4)]
            if max(E) > d: continue
            tos = [i for i in range(4) if sig[i] >= i]
            for av in itertools.product(*[range(d - E[i] + 1) for i in tos]):
                A = [0]*4
                for i, a in zip(tos, av): A[i] = a; A[sig[i]] = a
                B = [d - A[i] - E[i] for i in range(4)]
                if min(A) or min(B): continue
                if R >= 5 and d > 2*K - 6 + sum(min(a, 2) for a in A) + sum(min(b, 2) for b in B): continue
                if R >= 5 and sum(1 for t in st if not t) > 1: continue   # Prop. 1: at most one monomial (r = 5)
                pat = tuple((A[i], tuple(es[orb[(i, x)]] for x in st[i])) for i in range(4))
                # a term equal to its own image (up to sign) paired with another term: identical terms
                if any(sig[i] != i and st[i] == st[sig[i]] and pat[i] == pat[sig[i]] and
                       all(pi[x] in st[i] for x in st[i]) and
                       all(es[orb[(i, x)]] == es[orb[(i, pi[x])]] for x in st[i]) for i in range(4)): continue
                yield d, pat

if __name__ == '__main__':
    R, K = int(sys.argv[1]), int(sys.argv[2]); out = open(sys.argv[3], 'a'); MAXSEC = float(sys.argv[4]) if len(sys.argv) > 4 else 60
    from sage.all import QQ, PolynomialRing
    from cysignals.alarm import alarm, AlarmInterrupt, cancel_alarm
    n = nsurv = nto = 0; t0 = time.time(); seen = set()
    import os, resource; COUNT = os.environ.get('COUNT') == '1'; SKIP = int(os.environ.get('SKIP', 0))
    part, npart = (int(sys.argv[5]), int(sys.argv[6])) if len(sys.argv) > 6 else (0, 1)
    for nst, st in enumerate(structures(K)):
        if nst % npart != part: continue
        L = 1 + max((x for t in st for x in t), default=-1)
        for sig, pi in sym_data(st):
            pairs = sorted((x, pi[x]) for x in range(L) if pi[x] > x)
            tos = [i for i in range(4) if sig[i] >= i]
            names = ['z%d' % k for k in range(1, len(pairs))] + ['l%d' % k for k in range(1, len(tos))] + ['w']
            P = PolynomialRing(QQ, names); G = P.gens()
            zs = [P(1)] + list(G[:len(pairs) - 1]); ls = [P(1)] + list(G[len(pairs) - 1:-1]); w = G[-1]
            val = {}
            for k, (x, y) in enumerate(pairs): val[x] = zs[k]; val[y] = -zs[k]
            tt = PolynomialRing(P, 't').gen()
            sat = P(1)
            for k in range(len(pairs)):
                sat *= zs[k]
                for j in range(k): sat *= (zs[k] - zs[j])*(zs[k] + zs[j])
            for l in ls[1:]: sat *= l
            for d, pat in patterns(st, sig, pi, R, K):
                B = [d - pat[i][0] - sum(pat[i][1]) for i in range(4)]
                for eps in (1, -1):
                    if any(sig[i] == i and (-1)**(d - B[i]) != eps for i in range(4)): continue
                    lam = [None]*4
                    for k, i in enumerate(tos):
                        lam[i] = ls[k]
                        if sig[i] != i: lam[sig[i]] = eps*(-1)**(d - B[i])*ls[k]
                    key = (st, tuple(sorted(sig.items())), tuple(sorted(pi.items())), d, pat, eps)
                    n += 1
                    if COUNT or n <= SKIP: continue
                    if resource.getrusage(resource.RUSAGE_SELF).ru_maxrss > 1500000 or time.time() - t0 > 1000:   # Singular leaks / wall limit: checkpoint and exit
                        out.write(f'CHECKPOINT {n-1}\n'); out.flush(); sys.exit(3)
                    if n % 2000 == 0: out.write(f'PROGRESS {nst} {n} {time.time()-t0:.0f}s\n'); out.flush()
                    F = 0
                    for i in range(4):
                        f = lam[i]*tt**pat[i][0]
                        for x, e in zip(st[i], pat[i][1]): f *= (tt - val[x])**e
                        F += f
                    I = P.ideal([c for c in F.list() if c != 0] + [1 - w*sat])
                    try:
                        alarm(MAXSEC); gb = I.groebner_basis('libsingular:slimgb'); cancel_alarm()
                    except AlarmInterrupt:
                        nto += 1; out.write(f'TIMEOUT {key}\n'); out.flush(); continue
                    if any(g.is_constant() and g != 0 for g in gb): continue
                    nsurv += 1
                    out.write(f'SURVIVOR {key} dim={I.dimension()} gb={list(gb)[:12]}\n'); out.flush()
    out.write(f'FINISHED R={R} K={K}: {n} systems, {nsurv} survivors, {nto} timeouts, {time.time()-t0:.0f}s\n')
    out.flush(); out.close()
