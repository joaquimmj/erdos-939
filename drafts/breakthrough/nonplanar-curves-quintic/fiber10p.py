#!/home/user/sage-venv/bin/python
# Decompose the singular fibre lam=1 of the genus-6 pencil mod p (p = 1 mod 5): absolute components.
import sys
from sage.all import GF, PolynomialRing
p = int(sys.argv[1]); k = int(sys.argv[2]) if len(sys.argv) > 2 else 1
K = GF(p**k, 'a'); R = PolynomialRing(K, 'u0,u1,u2,u3'); u0,u1,u2,u3 = U = R.gens()
LAM = int(sys.argv[2]) if len(sys.argv) > 2 else 1
F = sum(u**5 for u in U); G1 = u1*u3**2 + u0**2*u2; G2 = u0*u1**2 + u2**2*u3
I = R.ideal([F, G1 + LAM*G2]).saturation(R.ideal([G1, G2]))[0]
for P in I.primary_decomposition():
    print('hilb', P.hilbert_polynomial(), 'gens', [g for g in P.gens() if g.degree() <= 2])
