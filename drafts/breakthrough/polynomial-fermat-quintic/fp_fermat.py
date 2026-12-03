# Over F_p: find all relations  m1 q1^5 + m2 q2^5 + m3 q3^5 + m4 q4^5 = 0, q_i binary forms of degree k
# (distinct projective points of P(S^k)), all m_i != 0.  A Q-rational identity (q_i in Q[t]) reduces to one of
# these for every good prime p > 5k.  q1 runs over PGL2(F_p)-orbit representatives of squarefree forms
# (types of factorisation), q2 over all of P(S^k); (q3,q4) found by hashing the images in V / <v1,v2>.
# Usage: fp_fermat.py p k
import sys, itertools, numpy as np
p, k = int(sys.argv[1]), int(sys.argv[2]); D = 5*k
inv = np.zeros(p, dtype=np.int64); inv[1:] = [pow(i, p-2, p) for i in range(1, p)]
def projpoints(n):  # P^n(F_p) normalised: first nonzero coord = 1
    out = []
    for lead in range(n+1):
        for rest in itertools.product(range(p), repeat=n-lead):
            out.append([0]*lead + [1] + list(rest))
    return np.array(out, dtype=np.int64)
Q = projpoints(k)                      # coefficient vectors (degree k binary forms), N x (k+1)
N = len(Q)
def pmul(A, B):  # rowwise polynomial product mod p
    n, a, b = A.shape[0], A.shape[1], B.shape[1]
    C = np.zeros((n, a+b-1), dtype=np.int64)
    for i in range(a):
        C[:, i:i+b] += A[:, i:i+1]*B
    return C % p
Q2 = pmul(Q, Q); Q4 = pmul(Q2, Q2); V = pmul(Q4, Q)   # coefficients of q^5, N x (D+1)
key = {tuple(r): i for i, r in enumerate(Q)}
def proj_normalise(M):
    nz = (M != 0)
    has = nz.any(axis=1)
    first = np.argmax(nz, axis=1)
    lead = M[np.arange(len(M)), first]
    return (M*inv[lead][:, None]) % p, has
def rref(B):
    B = B.copy() % p; piv = []; r = 0
    for c in range(B.shape[1]):
        rows = [i for i in range(r, B.shape[0]) if B[i, c]]
        if not rows: continue
        B[[r, rows[0]]] = B[[rows[0], r]]
        B[r] = B[r]*inv[B[r, c]] % p
        for i in range(B.shape[0]):
            if i != r and B[i, c]: B[i] = (B[i] - B[i, c]*B[r]) % p
        piv.append(c); r += 1
        if r == B.shape[0]: break
    return B[:r], piv
# representatives for q1: one squarefree form of each factorisation type, up to PGL2(F_p)
import sympy
def factype(row):
    x = sympy.symbols('x'); f = sympy.Poly(list(map(int, row)), x, modulus=p)
    degs = []
    if row[0] == 0: degs.append(1)                # root at infinity (leading coeff 0)
    fac = f.factor_list()[1] if f.degree() > 0 else []
    for g, e in fac: degs += [g.degree()]*e
    return tuple(sorted(degs)), all(e == 1 for g, e in fac) and not (row[0] == 0 and row[1] == 0)
reps = {}
for i, r in enumerate(Q):
    tp, sqf = factype(r)
    if sqf and tp not in reps: reps[tp] = i
    # shortcut: only squarefree types (one of four terms is squarefree when the Wronskian bound is used; for k<=3, see NOTES)
print('p', p, 'k', k, 'N', N, 'q1 types', {t: list(Q[i]) for t, i in reps.items()}, flush=True)
sols = []
TYPES = sys.argv[3].split(";") if len(sys.argv) > 3 else None
for tp, i1 in reps.items():
    if TYPES and str(tp).replace(" ", "") not in TYPES: continue
    for i2 in range(N):
        if i2 == i1: continue
        B, piv = rref(V[[i1, i2]])
        if len(piv) < 2: continue
        Wm = (V - V[:, piv] @ B) % p
        keep = [c for c in range(D+1) if c not in piv]
        Wm = Wm[:, keep]
        Wn, has = proj_normalise(Wm)
        idx = np.nonzero(has)[0]
        _, inverse, counts = np.unique(Wn[idx], axis=0, return_inverse=True, return_counts=True)
        inverse = np.asarray(inverse).ravel()
        for g in np.nonzero(counts > 1)[0]:
            members = idx[inverse == g]
            for i3, i4 in itertools.combinations(members, 2):
                sols.append((tp, i1, i2, int(i3), int(i4)))
print('relations found (with repetitions):', len(sols))
seen = set()
for tp, *ids in sols:
    s = frozenset(ids)
    if s in seen: continue
    seen.add(s)
    print(tp, [list(Q[i]) for i in ids])
