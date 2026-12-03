#!/home/user/sage-venv/bin/python
# Curve classes D on the Fermat quintic F fixed by a group G of line permutations, degree n in [nmin, nmax]:
#   D.H = n, D.L >= 0 (75 lines), D^2 = 2pa - 2 - n, 0 <= pa <= (n-1)(n-2)/2.
# G = <sigma_3 (Galois, zeta10 -> zeta10^3)> + diagonal automorphisms diag(zeta5^v) for v in the list given.
# Enumeration: exact slicing D = n' x0 + y (y in the H-orthogonal part of the invariant lattice, negative definite),
# Fincke-Pohst with centre in C (./fp), exact integer checks afterwards in Python.
# Exclusion: D.c < 0 for an exact irreducible curve c != D:  75 lines, 125 conics, 2250 elliptic quartics (exact via
# Aut-images of the 90 explicit ones, see aut.py), 75 plane quartics H - L.
# Usage: classes.py nmin nmax [v0,v1,v2,v3 ...]   (e.g. 0,0,0,1)
import sys, re, pickle, subprocess
from collections import Counter
from sage.all import load, matrix, ZZ, QQ, vector, identity_matrix, gcd, xgcd
nmin, nmax = int(sys.argv[1]), int(sys.argv[2])
V = [tuple(int(a) for a in s.split(',')) for s in sys.argv[3:]]
M, h, T, bQ, idx = load('../ns.sobj')
P = pickle.load(open('perms.pkl', 'rb'))
X = (M.change_ring(QQ).inverse() * T.change_ring(QQ))      # 37 x 75: coordinates of the lines
cols = X.pivots(); Xb = X.matrix_from_columns(cols)
def Pmat(pm):           # action on coordinates: line s -> line pm[s]
    Xp = matrix(QQ, 37, 75); 
    for s in range(75): Xp.set_column(pm[s], X.column(s))
    Pm = Xp.matrix_from_columns(cols) * Xb.inverse()
    assert Pm * X == Xp and Pm.denominator() == 1
    Pm = Pm.change_ring(ZZ); assert Pm.transpose() * M * Pm == M; return Pm
gens = [P['gal'][3]] + [P['diag'][tuple((e - v[0]) % 5 for e in v)] for v in V]
Inv = None
for pm in gens:
    Ker = (Pmat(pm) - identity_matrix(ZZ, 37))
    Inv = Ker.left_kernel().basis_matrix() if False else Ker   # placeholder
# invariant vectors x (row vectors, action x -> x * Pm^T?) : coordinates transform as column vectors: x' = Pm x.
A = matrix(ZZ, 0, 37)
for pm in gens: A = A.stack(Pmat(pm) - identity_matrix(ZZ, 37))
Inv = A.right_kernel_matrix()     # rows: Z-basis (saturated) of the invariant sublattice
r = Inv.nrows()
Mi = Inv * M * Inv.transpose(); hi = Inv * h; Ti = Inv * T
g0 = gcd(list(hi))
print('group: sigma_3 +', V, ' invariant rank', r, ' gcd(D.H) =', g0, flush=True)
# x0 with x0.h = g0 ; K = kernel of h
Kb = matrix(ZZ, [list(hi)]).right_kernel_matrix()           # (r-1) x r, rows
# solve x0: integer combination
from sage.all import vector as vec
x0 = matrix(ZZ, [list(hi)]).solve_right(vector(ZZ, [g0])) if False else None
Hm, U = matrix(ZZ, [list(hi)]).transpose().hermite_form(transformation=True)  # U * hi^T = (g0,0,..)
x0 = U.row(0); assert x0 * hi == g0
Gk = -(Kb * Mi * Kb.transpose()); assert Gk.is_positive_definite()
bk = Kb * Mi * x0                     # (k_i . x0)
x0sq = x0 * Mi * x0
# exact exclusion curves, as 37-coordinate vectors
exc = []
for line in open('../classes_n2.txt'):
    if line.startswith('CAND'): exc.append(('conic', vector(QQ, [int(a) for a in re.findall(r'-?\d+', line.split(' x ')[1])])))
Tq = T.change_ring(QQ); piv = Tq.pivots(); Tb = Tq.matrix_from_columns(piv)
for wv in pickle.load(open('exact_elliptic_all.pkl', 'rb')):
    xc = Tb.solve_left(vector(QQ, [wv[k] for k in piv])); assert xc * Tq == vector(QQ, wv); exc.append(('ell', xc))
hx = M.change_ring(QQ).inverse() * vector(QQ, h)
for s_ in range(75): exc.append(('H-L', hx - X.column(s_)))
for s_ in range(75): exc.append(('line', X.column(s_)))
EM = M.change_ring(QQ) * matrix(QQ, [c for _, c in exc]).transpose()      # D.c = xfull * EM
EM = EM.change_ring(ZZ); EX = matrix(ZZ, [c for _, c in exc]) if all(c.denominator() == 1 for _, c in exc) else None
kinds = [k for k, _ in exc]
Gi = Gk.change_ring(QQ).inverse()
import os
fpbin = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'fp')
allsurv = []
for n in range(nmin, nmax + 1):
    if n % g0: continue
    t = n // g0
    # D = t x0 + y Kb ; D^2 = t^2 x0sq + 2 t bk.y - y^T Gk y ;  centre c = t Gk^-1 bk
    c = t * Gi * bk
    Rr = t*t*x0sq + t*t*(bk * Gi * bk) + 2 + n
    Aline = (Kb * Ti).transpose(); a0 = t * (x0 * Ti)
    inp = '%d %d\n' % (r - 1, 75) + ' '.join(str(float(a)) for a in Gk.list()) + '\n' + ' '.join(repr(float(a)) for a in c) + '\n' \
          + repr(float(Rr)) + '\n' + ' '.join(str(a) for a in Aline.list()) + '\n' + ' '.join(str(a) for a in a0) + '\n'
    pr = subprocess.run([fpbin], input=inp, capture_output=True, text=True)
    out = []
    for ln in pr.stdout.split('\n'):
        if not ln.strip(): continue
        y = vector(ZZ, [int(a) for a in ln.split()])
        x = t * x0 + y * Kb
        assert x * hi == n and min(x * Ti) >= 0
        s = x * Mi * x
        if (s + 2 + n) % 2: continue
        pa = (s + 2 + n) // 2
        if not (0 <= pa <= (n-1)*(n-2)//2): continue
        xf = x * Inv
        dc = xf * EM
        neg = [kinds[k] for k in range(len(kinds)) if dc[k] < 0 and not (vector(QQ, xf) == exc[k][1])]
        known = [kinds[k] for k in range(len(kinds)) if vector(QQ, xf) == exc[k][1]]
        tag = ('known:' + known[0]) if known else (('neg' + sorted(set(neg))[0]) if neg else 'ok')
        out.append((pa, s, tag, tuple(x * Ti), tuple(xf)))
    print('n', n, pr.stderr.strip(), 'candidates', len(out), sorted(Counter((pa, s, tg) for pa, s, tg, w, xf in out).items()), flush=True)
    for pa, s, tg, w, xf in out:
        if tg == 'ok': allsurv.append((n, pa, s, w, xf))
tagname = 'G' + ('_'.join(''.join(map(str, v)) for v in V) if V else '0')
pickle.dump(allsurv, open('surv_%s_%d_%d.pkl' % (tagname, nmin, nmax), 'wb'))
print('survivors (ok) by (n, pa, D2):', sorted(Counter((n, pa, s) for n, pa, s, w, xf in allsurv).items()))
