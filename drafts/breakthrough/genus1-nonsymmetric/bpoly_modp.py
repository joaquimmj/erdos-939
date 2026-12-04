"""Characteristic polynomial of b on the 0-dimensional solution set, mod p, from msolve's rational parametrization
(over F_p msolve prints w(A) and x_i = v_i(A) [sign checked against the known 0014 b-polynomial]).
usage: bpoly_modp.py PATTERN CHART H p   (env GOLD=1 adds the golden saturation).  Appends to bp_<pat>_<chart>_h<H>.txt"""
import sys, os, subprocess
from sage.all import GF, PolynomialRing, matrix, sage_eval
from gen import system, system_h
SIGN = int(os.environ.get('SIGN', '1'))
def charpoly_b(pat, chart, H, p):
    r = system_h(pat, chart, H) if (H > 2 or os.environ.get('NEWH') == '1') else system(pat, chart, H)
    if r is None: return None
    names, eqs = r
    fn = f'ms/bp_{pat}_{chart}_{H}_{p}.ms'
    with open(fn, 'w') as f:
        f.write(','.join(names) + f'\n{p}\n' + ',\n'.join(str(e).replace(' ', '') for e in eqs) + '\n')
    subprocess.run(f'ulimit -v 3000000; nice -n 10 msolve -f {fn} -o {fn}.out', shell=True, check=True)
    txt = open(fn + '.out').read().strip().rstrip(':')
    os.remove(fn); os.remove(fn + '.out')
    if txt.startswith('[-1]'): return 'EMPTY'
    if txt.startswith('[1,'): return 'POSDIM'
    d = sage_eval(txt.replace('\n', ''))
    _, nv, deg, vars_, lin, (_, q) = d[1]
    F = GF(p); RA = PolynomialRing(F, 'A')
    w = RA(q[0][1]); assert q[1] == [0, [1]], q[1]
    nz = [i for i, c in enumerate(lin) if c != 0]
    if len(nz) == 1 and vars_[nz[0]] == 'b':
        vb = RA.gen() * F(lin[nz[0]])**-1
    else:
        others = [v for i, v in enumerate(vars_) if not (len(nz) == 1 and i == nz[0])]
        vb = SIGN * RA(q[2][others.index('b')][0][1])
    Q = RA.quotient(w); e = Q(vb)
    M = matrix(F, [list((e * Q(RA.gen()**i)).lift()) + [0]*(deg - 1 - (e * Q(RA.gen()**i)).lift().degree()) for i in range(deg)])
    cp = M.charpoly('b')
    return cp
if __name__ == '__main__':
    pat, chart, H, p = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    cp = charpoly_b(pat, chart, H, p)
    if isinstance(cp, str): res = cp
    else: res = ' '.join(str(c) for c in cp.list()) + ' | factor-degrees ' + str(sorted((f.degree(), e) for f, e in cp.factor()))
    with open(f'bp_{pat}_{chart}_h{H}.txt', 'a') as f: f.write(f'{p}: {res}\n')
    print(p, res[-300:])
