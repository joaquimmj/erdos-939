"""Mod-p scan for genus-1 four-term identities  sum_i lam_i s_i = 0,  div(s_i) = 5 A_i - (poles),  A_i effective of degree h.

Framework (see NOTES.md): an infinite r = 5 family coming from E(Q) with terms c_i g_i^5 needs Q-rational divisors A_i of
degree h with 5A_i all linearly equivalent, so [A_i] = [D] + k_i T with T in E(Q)[5] (cyclic).  Here T has order 5 and the
classes are D_k = (h-1)O + P_k, P_k = P_0 + kT.  A_i in |D_{k_i}|  <->  sigma in P(L(D_{k_i})).  Section
s = sigma^5 * psi_k in L(5(h-1)O + 5P_0) with div psi_k = 5P_k - 5P_0, psi_k(z) = f_{5,kT}(z - P_0) (Miller function).
Functions are represented by their values at >= 5h+1 points of E(F_p) (injective on that Riemann-Roch space).
We list every 4-subset of these vectors of rank 3 (a four-term relation; 3-term ones are impossible by genus-1 abc).

usage: scan_h.py p h [mode]   mode = 'T' (default: classes differ by 5-torsion) ; output one line per hit.
"""
import sys, itertools
import numpy as np
from sage.all import GF, EllipticCurve, Integer

p = int(sys.argv[1]); h = int(sys.argv[2])
F = GF(p)

def iso_key(A, B):
    return min(((u**4 * A) % p, (u**6 * B) % p) for u in range(1, p))

def LmO(m):
    """basis of L(mO) as (i, j) monomials x^i y^j"""
    if m <= 1: return [(0, 0)]
    return [(i, j) for j in (0, 1) for i in range(m) if 2*i + 3*j <= m]

def main():
    seen = set(); ncurves = 0; nconf = 0; hits = 0
    for A in range(p):
        for B in range(p):
            if (4*A**3 + 27*B**2) % p == 0: continue
            k = iso_key(A, B)
            if k in seen: continue
            seen.add(k)
            E = EllipticCurve(F, [A, B]); n = E.order()
            if n % 5: continue
            ncurves += 1
            pts = [P for P in E.points() if not P.is_zero()]
            T5 = [P for P in pts if P.order() == 5]
            subs = []
            for T in T5:
                grp = {tuple(m*T) for m in range(5)}
                if not any(grp == g for g, _ in subs): subs.append((grp, T))
            allpts = [E(0)] + pts
            for _, T in subs:
                Hs = {tuple(h*P + m*T) for P in allpts for m in range(5)}
                reps = []; covered = set()
                for P in allpts:
                    if tuple(P) in covered: continue
                    reps.append(P); covered |= {tuple(P + E(list(Q))) for Q in Hs}
                for P0 in reps:
                    nconf += 1
                    hits += scan(E, T, P0, pts)
    print(f"# p={p} h={h}: curves with 5|#E: {ncurves}, (E,T,P0) configurations: {nconf}, hits: {hits}", flush=True)

def scan(E, T, P0, pts):
    Pk = [P0 + k*T for k in range(5)]
    bad = {tuple(P) for P in Pk} | {tuple(-P) for P in Pk}
    S = [z for z in pts if tuple(z) not in bad]
    if len(S) < 5*h + 3:
        print(f"# skip (few points) E={E.a_invariants()} P0={P0.xy() if not P0.is_zero() else 'O'}"); return 0
    S = S[:5*h + 6]
    xs = np.array([int(z[0]) for z in S], dtype=np.int64); ys = np.array([int(z[1]) for z in S], dtype=np.int64)
    vecs = []; labels = []
    for k in range(5):
        P = Pk[k]
        if P.is_zero(): basis = [(xs**i * ys**j) % p for (i, j) in LmO(h)]
        else:
            basis = [(xs**i * ys**j) % p for (i, j) in LmO(h - 1)] if h >= 2 else [np.ones(len(S), dtype=np.int64)]
            if h >= 2:
                xk, yk = int(P[0]), int(P[1])
                inv = np.array([pow(int(v), p - 2, p) for v in (xs - xk) % p], dtype=np.int64)
                basis.append(((ys + yk) * inv) % p)
        Bm = np.array(basis, dtype=np.int64)
        if k == 0: psi = np.ones(len(S), dtype=np.int64)
        else:
            kT = k*T
            psi = np.array([int(kT._miller_(z - P0, Integer(5))) for z in S], dtype=np.int64)
            assert all(psi != 0)
        d = len(basis)
        for c in proj_points(d):
            sig = (np.array(c, dtype=np.int64) @ Bm) % p
            s = (pow_mod(sig, 5) * psi) % p
            vecs.append(s); labels.append((k, c))
    V = np.array(vecs, dtype=np.int64)
    return find_rank3(V, labels, E, T, P0)

def pow_mod(a, e):
    r = np.ones_like(a)
    for _ in range(e): r = (r * a) % p
    return r

def proj_points(d):
    for lead in range(d):
        for tail in itertools.product(range(p), repeat=d - lead - 1):
            yield (0,)*lead + (1,) + tail

def inv_mod(a): return pow(int(a) % p, p - 2, p)

def normalize_rows(R):
    """scale each row so its first nonzero entry is 1; zero rows stay zero"""
    nz = R != 0
    first = np.where(nz.any(1), nz.argmax(1), -1)
    lead = R[np.arange(len(R)), np.maximum(first, 0)]
    invs = np.array([inv_mod(v) if v else 0 for v in lead], dtype=np.int64)
    return (R * invs[:, None]) % p, first

def find_rank3(V, labels, E, T, P0):
    N, m = V.shape; hits = 0
    Vn, _ = normalize_rows(V)
    # duplicate vectors would mean equal divisors: should not happen
    for i in range(N):
        vi = V[i]
        for j in range(i + 1, N):
            vj = V[j]
            # pick 2 columns where [vi; vj] is invertible
            M2 = None
            for a in range(m):
                for b in range(a + 1, m):
                    det = (vi[a]*vj[b] - vi[b]*vj[a]) % p
                    if det: M2 = (a, b, det); break
                if M2: break
            if M2 is None: continue  # proportional (impossible: distinct divisors)
            a, b, det = M2; di = inv_mod(det)
            W = V[j+1:]
            # coefficients alpha, beta with W[:,[a,b]] = alpha*vi[[a,b]] + beta*vj[[a,b]]
            alpha = ((W[:, a]*vj[b] - W[:, b]*vj[a]) % p) * di % p
            beta = ((W[:, b]*vi[a] - W[:, a]*vi[b]) % p) * di % p
            R = (W - alpha[:, None]*vi[None, :] - beta[:, None]*vj[None, :]) % p
            Rn, first = normalize_rows(R)
            zero = np.where(first < 0)[0]
            for z in zero:
                print("THREE-TERM", E.a_invariants(), labels[i], labels[j], labels[j+1+z], flush=True)
            keys = {}
            for idx in np.where(first >= 0)[0]:
                key = Rn[idx].tobytes()
                if key in keys:
                    l1, l2 = j + 1 + keys[key], j + 1 + idx
                    ks = [labels[t][0] for t in (i, j, l1, l2)]
                    print("HIT", "p=%d h=%d" % (p, h), "E=", E.a_invariants()[3:], "j=", E.j_invariant(), "T=", T.xy(),
                          "P0=", (P0.xy() if not P0.is_zero() else 'O'), "classes=", ks,
                          "sigmas=", [labels[t][1] for t in (i, j, l1, l2)], flush=True)
                    hits += 1
                else: keys[key] = idx
    return hits

main()
