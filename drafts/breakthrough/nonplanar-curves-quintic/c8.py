#!/home/user/sage-venv/bin/python
# The D4-symmetric octic C on the Fermat quintic: residual of L u L' in F cap Q, Q = u0^2+u0u3+u3^2-u1^2-u1u2-u2^2
# (member t = -1 of d4pencil.py).  Nodes (exact), absolute irreducibility checks mod p.
from sage.all import QQ, GF, PolynomialRing, matrix, factor
def setup(K):
    R = PolynomialRing(K, 'u0,u1,u2,u3', order='lex'); u0,u1,u2,u3 = U = R.gens()
    F = sum(u**5 for u in U); Q = u0**2 + u0*u3 + u3**2 - u1**2 - u1*u2 - u2**2
    IL = R.ideal([u0+u1, u2+u3]).intersection(R.ideal([u0+u2, u1+u3]))
    I = R.ideal([Q, F]).quotient(IL)
    return R, U, I
R, U, I = setup(QQ)
Jm = matrix(R, [[g.derivative(u) for u in U] for g in I.gens()])
Sg = (I + R.ideal(Jm.minors(2))).saturation(R.ideal(U))[0]
print('nodes: HP', Sg.hilbert_polynomial())
for P in Sg.minimal_associated_primes():
    print('  node orbit: HP', P.hilbert_polynomial(), 'gens', P.gens())
for p in [7, 11, 13, 19, 29, 31, 41, 59, 61]:
    Rp, Up, Ip = setup(GF(p))
    print('p', p, 'components over F_p HP:', [c.hilbert_polynomial() for c in Ip.minimal_associated_primes()])
