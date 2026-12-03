"""Mordell-Weil sieve with the r = 4 radical conditions, for the 'search' triples of run_quartic (rank >= 1).

Point of C: A x^4 + B y^4 = D w^2 from an r = 4 solution  ->  P on E_k : Y^2 = X^3 + kX, k = D^2 A B,
X = al u^2, Y = al u v (al = DA, u = x/y, v = D w / y^2), and the conditions are (proved in NOTES.md, sec. 3):
   p | A :  x = 0 mod p               ->  P + T0 in E_1(Q_p)    (T0 = (0,0); X(P + T0) = k / X(P))
   p | B :  y = 0 mod p               ->  P in E_1(Q_p)
   p | D, p odd :  p^2 | w            ->  2P in E_1(Q_p)       (P is p-adically close to a 2-torsion point (+-sqrt(-k), 0))
 E_1 = {v_p(X) < 0} (formal group, a subgroup for this integral model).  Each condition only depends on the class of P
 in E(Q_p)/E_1, of order <= 4p here (additive reduction), so on n mod t_p for P = sum n_i G_i + T.  Plus the 2-descent
 coset delta(P) = al.  If no (n mod lcm, T) satisfies everything, C has no point coming from r = 4: PROVED, given that
 G_i generate E(Q) (rank proved by 2-descent, generators saturated -- both recorded by r4_quartic).
usage: sieve.py IN.jsonl OUT.jsonl"""
import sys, json, math, itertools
import r4_quartic as R
from r4_quartic import pari
from sage.all import QQ

PREC = 60


def padic_pt(P, p):
    if P is None or P.is_zero(): return pari('[0]')
    return pari(f'[{P[0]} + O({p}^{PREC}), {P[1]} + O({p}^{PREC})]')


def sieve(A, B, D, LMAX=3 * 10**6):
    al = D * A; k = al * D * B; kk, s = R.fourth_free(k)
    C = R.curve(kk)
    if not (C['rl'] == C['ru'] and C['sat']): return 'unproved_mw'
    gens = [(G[0] * s**2, G[1] * s**3) for G in C['gens']]
    T = [None] + [(t[0] * s**2, t[1] * s**3) for t in C['T'][1:]]
    r = len(gens)
    target = R.core(al)

    def dcl(P):
        if P is None: return 1
        return R.core(k) if P[0] == 0 else R.core(P[0])
    gcl = [dcl(G) for G in gens]; tcl = [dcl(t) for t in T]
    conds = [('A', p) for p in R.rad_primes(A)] + [('B', p) for p in R.rad_primes(B)] + \
            [('D', p) for p in R.rad_primes(D) if p != 2]
    if not conds: return 'no_conditions'
    per = []  # per condition: (periods t_i, allowed set of (n mod t, T index))
    for kind, p in conds:
        E = pari.ellinit([0, 0, 0, k, 0], pari(f'O({p}^{PREC})'))
        T0 = pari(f'[0, O({p}^{PREC})]')

        def ok(Q):
            if kind == 'A': Q = pari.elladd(E, Q, T0)
            elif kind == 'D': Q = pari.ellmul(E, Q, 2)
            return len(Q) == 1 or int(pari.valuation(Q[0], p)) < 0
        gp = [pari(f'[{G[0]} + O({p}^{PREC}), {G[1]} + O({p}^{PREC})]') for G in gens]
        ts = []
        for G in gp:
            t = next((t for t in range(1, 4 * p + 5) if (lambda Q: len(Q) == 1 or int(pari.valuation(Q[0], p)) < 0)(pari.ellmul(E, G, t))), None)
            if t is None: return 'order_fail'
            ts.append(t)
        if math.prod(ts) * len(T) > LMAX: return 'box_too_big'
        allowed = set()
        for ti, t in enumerate(T):
            base = pari('[0]') if t is None else pari(f'[{t[0]} + O({p}^{PREC}), {t[1]} + O({p}^{PREC})]')
            for n in itertools.product(*[range(t_) for t_ in ts]):
                Q = base
                for ni, G in zip(n, gp):
                    if ni: Q = pari.elladd(E, Q, pari.ellmul(E, G, ni))
                if ok(Q): allowed.add((n, ti))
        per.append((ts, allowed))
    L = [2 for _ in range(r)]
    for ts, _ in per: L = [math.lcm(a, b) for a, b in zip(L, ts)]
    if math.prod(L) * len(T) > LMAX: return 'lcm_too_big'
    for ti in range(len(T)):
        for n in itertools.product(*[range(l) for l in L]):
            c = tcl[ti]
            for ni, gc in zip(n, gcl):
                if ni % 2: c = R.mulclass(c, gc)
            if c != target: continue
            if all((tuple(ni % t_ for ni, t_ in zip(n, ts)), ti) in allowed for ts, allowed in per):
                return 'survives'
    return 'SIEVED'


def main():
    inp, out = sys.argv[1], sys.argv[2]
    done = set()
    try:
        for l in open(out): j = json.loads(l); done.add((j['A'], j['B'], j['D']))
    except FileNotFoundError:
        pass
    with open(out, 'a') as f:
        for l in open(inp):
            j = json.loads(l)
            if j['status'] != 'search' or (j['A'], j['B'], j['D']) in done: continue
            try:
                res = sieve(j['A'], j['B'], j['D'])
            except Exception as e:  # p-adic precision trouble etc. -> undecided
                res = 'error:' + type(e).__name__
            f.write(json.dumps(dict(A=j['A'], B=j['B'], D=j['D'], rl=j['rl'], sieve=res)) + '\n'); f.flush()


if __name__ == '__main__':
    main()
