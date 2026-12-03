"""Numerical solver (batched complex Levenberg-Marquardt from random starts) for one iota-symmetric configuration
(see symenum.py): unknowns z_k (one per pair of labels {x, y}, values z, 1/z) and lambda_2..lambda_4 (lambda_1 = 1).
Equations: F(t_j) = 0 at N = d+1 points of the unit circle (equivalent to F = 0 since deg F <= d)."""
import numpy as np

def setup(st, sig, pi, val, d, pat):
    L = 1 + max((x for t in st for x in t), default=-1)
    pairs = sorted((x, pi[x]) for x in range(L) if pi[x] > x)
    # each label -> ('c', value) | ('z', k) | ('i', k)
    lab = {}
    for x, v in val.items(): lab[x] = ('c', float(v))
    for k, (x, y) in enumerate(pairs): lab[x] = ('z', k); lab[y] = ('i', k)
    terms = [(pat[i][0], [(lab[x], e) for x, e in zip(st[i], pat[i][1])]) for i in range(4)]
    return terms, len(pairs)

def roots_of(terms, z):
    """z: (S, p) -> list per term of list of (S,) root arrays"""
    out = []
    for a, fs in terms:
        r = []
        for (kind, v), e in fs:
            if kind == 'c': r.append(np.full(z.shape[0], v, complex))
            elif kind == 'z': r.append(z[:, v])
            else: r.append(1/z[:, v])
        out.append(r)
    return out

def evaluate(terms, p, z, tpts):
    """T: (S, 4, N) term values; D: (S, 4, N, p) d T / d z"""
    S, N = z.shape[0], tpts.shape[0]
    T = np.empty((S, 4, N), complex); D = np.zeros((S, 4, N, p), complex)
    for i, (a, fs) in enumerate(terms):
        val = np.ones((S, N), complex) * tpts[None, :]**a
        dl = np.zeros((S, N, p), complex)
        for (kind, v), e in fs:
            if kind == 'c': val = val * (tpts[None, :] - v)**e
            elif kind == 'z':
                zz = z[:, v][:, None]; val = val * (tpts[None, :] - zz)**e; dl[:, :, v] += -e/(tpts[None, :] - zz)
            else:
                zz = z[:, v][:, None]; val = val * (tpts[None, :] - 1/zz)**e; dl[:, :, v] += e/(zz*(zz*tpts[None, :] - 1))
        T[:, i] = val; D[:, i] = val[:, :, None]*dl
    return T, D

def lm(terms, p, d, S=256, iters=150, rng=None, z0=None):
    rng = rng or np.random.default_rng()
    N = d + 1
    tpts = np.exp(2j*np.pi*(np.arange(N) + 0.37)/N)
    if z0 is None:
        mod = np.exp(rng.normal(0, 1.0, (S, p))); arg = rng.uniform(0, 2*np.pi, (S, p))
        z = mod*np.exp(1j*arg)
    else: z = z0.copy(); S = z.shape[0]
    T, D = evaluate(terms, p, z, tpts)
    # initial lambdas: least squares of T_0 + sum lam_i T_i = 0
    lam = np.empty((S, 3), complex)
    for s in range(S): lam[s] = np.linalg.lstsq(T[s, 1:].T, -T[s, 0], rcond=None)[0]
    mu = np.full(S, 1e-2)
    def resid(T, lam): return T[:, 0] + np.einsum('si,sin->sn', lam, T[:, 1:])
    r = resid(T, lam); cost = np.sum(abs(r)**2, 1)
    for it in range(iters):
        lamf = np.concatenate([np.ones((S, 1)), lam], 1)
        Jz = np.einsum('si,sinp->snp', lamf, D)
        J = np.concatenate([Jz, np.transpose(T[:, 1:], (0, 2, 1))], 2)   # (S, N, p+3)
        JH = np.conj(np.transpose(J, (0, 2, 1)))
        A = JH @ J; g = JH @ r[:, :, None]
        diag = np.einsum('sii->si', A).real
        Am = A + (mu[:, None]*(diag + 1e-12))[:, :, None]*np.eye(p+3)[None]
        try: step = -np.linalg.solve(Am, g)[:, :, 0]
        except np.linalg.LinAlgError: break
        zn = z + step[:, :p]; lamn = lam + step[:, p:]
        with np.errstate(all='ignore'):
            Tn, Dn = evaluate(terms, p, zn, tpts); rn = resid(Tn, lamn); cn = np.sum(abs(rn)**2, 1)
        good = np.isfinite(cn) & (cn < cost)
        z[good] = zn[good]; lam[good] = lamn[good]; T[good] = Tn[good]; D[good] = Dn[good]; r[good] = rn[good]; cost[good] = cn[good]
        mu = np.where(good, mu/3, mu*4); mu = np.clip(mu, 1e-15, 1e12)
    lamf = np.concatenate([np.ones((S, 1)), lam], 1)
    scale = np.sqrt(np.sum(np.abs(lamf[:, :, None]*T)**2, (1, 2)))
    return z, lam, np.sqrt(cost)/np.maximum(scale, 1e-300), T

def validate(terms, z, lam, T, tol=1e-6):
    """True iff roots distinct, nonzero, finite; lambdas nonzero; no vanishing sub-sum of 2 terms"""
    S = z.shape[0]; ok = np.ones(S, bool)
    R = roots_of(terms, z)
    allr = {}
    for i, (a, fs) in enumerate(terms):
        for ((kind, v), e), rv in zip(fs, R[i]): allr[(kind, v)] = rv
    vals = list(allr.values())
    for v in vals: ok &= np.isfinite(v) & (abs(v) > tol) & (abs(v) < 1/tol)
    for i in range(len(vals)):
        for j in range(i):
            ok &= abs(vals[i] - vals[j]) > tol*np.maximum(1, np.maximum(abs(vals[i]), abs(vals[j])))
    lamf = np.concatenate([np.ones((S, 1)), lam], 1)
    W = lamf[:, :, None]*T; nrm = np.sqrt(np.sum(abs(W)**2, 2))
    tot = nrm.max(1)
    ok &= (nrm.min(1) > tol*tot)
    for i, j in [(0, 1), (0, 2), (0, 3)]:
        ok &= np.sqrt(np.sum(abs(W[:, i] + W[:, j])**2, 1)) > tol*tot
    return ok

def refine(terms, p, d, z0, lam0, dps=60, iters=40):
    """Gauss-Newton in mpmath; returns (z, lam, relative residual, max step of last iteration)"""
    import mpmath as mp
    mp.mp.dps = dps
    N = d + 1
    tp = [mp.expjpi(2*(k + mp.mpf('0.37'))/N) for k in range(N)]
    z = [mp.mpc(complex(c)) for c in z0]; lam = [mp.mpc(1)] + [mp.mpc(complex(c)) for c in lam0]
    def ev(z):
        T = [[None]*N for _ in range(4)]; D = [[[0]*p for _ in range(N)] for _ in range(4)]
        for i, (a, fs) in enumerate(terms):
            for k, t in enumerate(tp):
                v = t**a; dl = [0]*p
                for (kind, w), e in fs:
                    if kind == 'c': v *= (t - w)**e
                    elif kind == 'z': v *= (t - z[w])**e; dl[w] += -e/(t - z[w])
                    else: v *= (t - 1/z[w])**e; dl[w] += e/(z[w]*(z[w]*t - 1))
                T[i][k] = v; D[i][k] = [v*x for x in dl]
        return T, D
    res = None; stepn = None
    for it in range(iters):
        T, D = ev(z)
        r = mp.matrix([sum(lam[i]*T[i][k] for i in range(4)) for k in range(N)])
        scale = mp.sqrt(sum(abs(lam[i]*T[i][k])**2 for i in range(4) for k in range(N)))
        res = mp.norm(r)/scale
        if res < mp.mpf(10)**(-dps + 8): break
        J = mp.matrix(N, p + 3)
        for k in range(N):
            for j in range(p): J[k, j] = sum(lam[i]*D[i][k][j] for i in range(4))
            for i in range(1, 4): J[k, p + i - 1] = T[i][k]
        JH = J.transpose_conj()   # regularised normal equations: also fine on positive-dimensional solution sets
        A = JH*J
        for j in range(p + 3): A[j, j] += mp.mpf(10)**(-dps//2)*(1 + abs(A[j, j]))
        step = mp.lu_solve(A, -(JH*r))
        stepn = mp.norm(step)
        z = [z[j] + step[j] for j in range(p)]; lam = [lam[0]] + [lam[i] + step[p + i - 1] for i in range(1, 4)]
    return z, lam[1:], res, stepn

FIXVALS = [1.0, -1.0, 0.37 + 1.21j]
def setup_general(st, d, pat):
    """non-symmetric configuration: first dimG labels fixed (1, -1, generic), the others free"""
    L = 1 + max((x for t in st for x in t), default=-1)
    A = [a for a, _ in pat]; B = [d - a - sum(es) for a, es in pat]
    dimG = 1 + (max(A) == 0) + (max(B) == 0)
    lab = {}; p = 0
    for x in range(L):
        if x < dimG: lab[x] = ('c', FIXVALS[x])
        else: lab[x] = ('z', p); p += 1
    terms = [(pat[i][0], [(lab[x], e) for x, e in zip(st[i], pat[i][1])]) for i in range(4)]
    return terms, p

def lm_vp(terms, p, d, S=256, iters=150, rng=None, z0=None, sig=0.7):
    """variable projection: lambdas re-optimised (least squares) at every step, LM on the roots only"""
    rng = rng or np.random.default_rng()
    N = d + 1
    tpts = np.exp(2j*np.pi*(np.arange(N) + 0.37)/N)
    if z0 is None: z = np.exp(rng.normal(0, sig, (S, p)))*np.exp(1j*rng.uniform(0, 2*np.pi, (S, p)))
    else: z = z0.copy(); S = z.shape[0]
    def state(z):
        T, D = evaluate(terms, p, z, tpts)
        nrm = np.sqrt(np.sum(abs(T)**2, 2))                       # column norms (S, 4)
        Tn = T/nrm[:, :, None]; Dn = D/nrm[:, :, None, None]
        M = np.transpose(Tn[:, 1:], (0, 2, 1))                    # (S, N, 3)
        Q, _ = np.linalg.qr(M)
        b = Tn[:, 0]

        proj = np.einsum('snk,sn->sk', np.conj(Q), b)
        r = b - np.einsum('snk,sk->sn', Q, proj)                  # residual of T0 off span(T1..T3)
        # lambdas (normalised): solve M mu = -b in least squares via R
        mu = np.linalg.solve(np.conj(np.transpose(M, (0, 2, 1))) @ M + 1e-300*np.eye(3), -(np.conj(np.transpose(M, (0, 2, 1))) @ b[:, :, None]))[:, :, 0]
        lamn = np.concatenate([np.ones((S if z.shape[0] == S else z.shape[0], 1)), mu], 1)
        Jz = np.einsum('si,sinp->snp', lamn, Dn)
        Jp = Jz - Q @ (np.conj(np.transpose(Q, (0, 2, 1))) @ Jz)
        return r, Jp, mu, nrm, T
    r, J, mu, nrm, T = state(z); cost = np.sum(abs(r)**2, 1); lmb = np.full(S, 1e-2)
    for it in range(iters):
        JH = np.conj(np.transpose(J, (0, 2, 1))); A = JH @ J; g = JH @ r[:, :, None]
        diag = np.einsum('sii->si', A).real
        Am = A + (lmb[:, None]*(diag + 1e-14))[:, :, None]*np.eye(p)[None]
        try: step = -np.linalg.solve(Am, g)[:, :, 0]
        except np.linalg.LinAlgError: break
        zn = z + step
        with np.errstate(all='ignore'):
            try:
                rn, Jn, mun, nrmn, Tn = state(zn); cn = np.sum(abs(rn)**2, 1)
            except np.linalg.LinAlgError: break
        good = np.isfinite(cn) & (cn < cost)
        z[good] = zn[good]; r[good] = rn[good]; J[good] = Jn[good]; mu[good] = mun[good]; nrm[good] = nrmn[good]; T[good] = Tn[good]; cost[good] = cn[good]
        lmb = np.where(good, lmb/3, lmb*4); lmb = np.clip(lmb, 1e-15, 1e12)
    lam = mu*nrm[:, :1]/nrm[:, 1:]          # back to unnormalised lambdas (lambda_1 = 1)
    return z, lam, np.sqrt(cost), T
