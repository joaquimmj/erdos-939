"""Decide shape systems with msolve (F4, Berthomieu-Eder-Safey El Din) over F_p: output [-1] = no solution over the
algebraic closure of F_p.  System as in decide.py (Rabinowitsch variable w for nonzero distinct roots, nonzero lambdas).
usage: ms.py infile outfile part nparts TIMEOUT [p1,p2]   (restart-safe)"""
import sys, os, subprocess, ast, tempfile
inf, outf, part, nparts, TO = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5])
PR = [int(x) for x in sys.argv[6].split(',')] if len(sys.argv) > 6 else [1073741789, 1073741783, 1073741741, 1073741723]
import sympy as sp
def normalise(st, pat, d):
    """remove the extra symmetry when 0 or infinity carries no root of any term: all b = 0 -> t -> 1/t; all a = 0 ->
    put root label 0 at t = 0 (it joins the a-exponents); then again for infinity (label moved into b)."""
    A = [a for a, _ in pat]; B = [d - a - sum(es) for a, es in pat]
    if max(B) == 0 and max(A) > 0: pat = tuple((d - a - sum(es), es) for a, es in pat); A, B = B, A
    def move(st, pat, lab, to_zero):
        nst, npat = [], []
        for i in range(4):
            ls = list(st[i]); es = list(pat[i][1]); a = pat[i][0]
            if lab in ls:
                k = ls.index(lab); e = es.pop(k); ls.pop(k)
                if to_zero: a += e
            nst.append(tuple(x - (x > lab) for x in ls)); npat.append((a, tuple(es)))
        return tuple(nst), tuple(npat)
    if max(A) == 0:
        st, pat = move(st, pat, 0, True)
        if max(B) == 0: st, pat = move(st, pat, 0, False)   # label (old 1) now 0 -> infinity: drop it (degree d kept)
    L = 1 + max((x for t in st for x in t), default=-1)
    return st, pat, L
def system(st, pat, L, p):
    r = sp.symbols('r1:%d' % L) if L > 1 else (); l2, l3, l4, w, t = sp.symbols('l2 l3 l4 w t')
    rts = [sp.Integer(1)] + list(r); lam = [1, l2, l3, l4]
    F = 0
    for i in range(4):
        a, es = pat[i]; f = t**a
        for x, e in zip(st[i], es): f *= (t - rts[x])**e
        F += lam[i]*f
    Pl = sp.Poly(sp.expand(F), t)
    eqs = [c for c in Pl.all_coeffs() if c != 0]
    s = l2*l3*l4
    for i in range(1, L):
        s *= rts[i]
        for j in range(i): s *= rts[i] - rts[j]
    eqs.append(sp.expand(1 - w*s))
    vars_ = list(r) + [l2, l3, l4, w]
    return vars_, eqs
def run(vars_, eqs, p):
    with tempfile.TemporaryDirectory(dir='/tmp') as td:
        fi, fo = os.path.join(td, 'in.ms'), os.path.join(td, 'out.ms')
        with open(fi, 'w') as f:
            f.write(','.join(map(str, vars_)) + '\n' + str(p) + '\n')
            f.write(',\n'.join(str(e).replace('**', '^') for e in eqs) + '\n')
        try:
            subprocess.run(['msolve', '-f', fi, '-o', fo], timeout=TO, check=True, capture_output=True)
        except subprocess.TimeoutExpired:
            return 'TIMEOUT'
        except subprocess.CalledProcessError as e:
            return 'ERROR'
        o = open(fo).read().strip()
        return 'EMPTY' if o.startswith('[-1]') else ('POSDIM' if o.startswith('[1,') else 'POINTS')
if __name__ == '__main__':
    done = set()
    if os.path.exists(outf):
        for l in open(outf):
            if l.split()[0].isdigit(): done.add(int(l.split()[0]))
    out = open(outf, 'a')
    for n, l in enumerate(open(inf)):
        if n % nparts != part or n in done: continue
        f = l.strip().split('|'); st, pat, L = normalise(ast.literal_eval(f[1]), ast.literal_eval(f[2]), int(f[3]))
        res = []
        for p in PR:
            v, e = system(st, pat, L, p); res.append(run(v, e, p))
            # one EMPTY decides (mod p); msolve run time varies a lot with p, so a TIMEOUT moves on to the next prime;
            # a solution (POINTS/POSDIM) is confirmed at one more prime and then logged for exact analysis
            if res[-1] == 'EMPTY' or res.count('POINTS') + res.count('POSDIM') >= 2: break
        out.write(f'{n} {" ".join(res)} {l.strip()}\n'); out.flush()
