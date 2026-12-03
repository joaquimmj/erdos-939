#!/home/user/sage-venv/bin/python
# Does the genus-1 curve Gamma (unique kernel member, projection fam f) lift to a quartic curve on F?
# Mod p: ideal (F, G(u_a/u_b, u_c/u_d) * u_b^n u_d^n) in GF(p)[u0..u3], saturated by (u_a,u_b) and (u_c,u_d);
# print the minimal associated primes with their degree and dimension.  Usage: liftcheck.py repsfile n p
import sys, re
from sage.all import GF, matrix, PolynomialRing, Curve
exec(open('gridcheck.py').read().split('from collections import Counter')[0])
pairs = [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]
S = PolynomialRing(Fp, 'u0,u1,u2,u3', order='degrevlex'); U = S.gens()
Fe = sum(u**5 for u in U)
for l in open(sys.argv[1]):
    if not l.startswith('CAND pa 1'): continue
    w = [int(a) for a in re.findall(r'-?\d+', l.split(' x ')[0].split('fam0')[1].replace('fam1', ' ').replace('fam2', ' '))]
    for f in range(3):
        A = [w[25*f + 5*i: 25*f + 5*i + 5] for i in range(5)]
        Ker = matrix(Fp, conds(A)).right_kernel()
        if Ker.dimension() != 1: continue
        v = Ker.basis()[0]; (a, b), (c, d) = pairs[f]
        Gh = sum(v[m] * U[a]**e1 * U[b]**(n-e1) * U[c]**e2 * U[d]**(n-e2) for m, (e1, e2) in enumerate(mons))
        I = S.ideal([Fe, Gh])
        I = I.saturation(S.ideal([U[a], U[b]]))[0].saturation(S.ideal([U[c], U[d]]))[0]
        P = I.minimal_associated_primes()
        print('class fam%d:' % f, [(Q.dimension(), Q.hilbert_polynomial()) for Q in P], flush=True)
        for Q in P[:1]: print('   first component gens:', Q.gens()[:6], flush=True)
        break
