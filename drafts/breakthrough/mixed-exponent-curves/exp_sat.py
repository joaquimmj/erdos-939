import sys, time, ast
sys.argv = ['ms.py', 'x', '/dev/null', '0', '1', '200']
exec(open('ms.py').read().split("if __name__ == '__main__':")[0])
import sympy as sp
l = open('hard1.txt').readline(); f = l.strip().split('|')
st, pat, L = normalise(ast.literal_eval(f[1]), ast.literal_eval(f[2]), int(f[3]))
v, e = system(st, pat, L, PR[0])
r = sp.symbols('r1:%d' % L); l2, l3, l4, w = sp.symbols('l2 l3 l4 w')
for mode in ('lam_roots', 'lam_only', 'multi'):
    eqs = e[:-1]; vs = list(v)
    if mode == 'lam_roots': eqs = eqs + [sp.expand(1 - w*l2*l3*l4*sp.prod(r))]
    elif mode == 'lam_only': eqs = eqs + [1 - w*l2*l3*l4]
    else:
        rts = [1] + list(r); ws = []
        for i in range(1, L):
            for j in range(i):
                z = sp.Symbol('z%d_%d' % (i, j)); ws.append(z); eqs = eqs + [sp.expand(1 - z*(rts[i] - rts[j]))]
        eqs = eqs + [sp.expand(1 - w*l2*l3*l4*sp.prod(r))]; vs = vs + ws
    t0 = time.time(); res = run(vs, eqs, PR[0]); print(mode, res, round(time.time() - t0, 1), flush=True)
