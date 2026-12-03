import sys, itertools
from sage.all import QQ, PolynomialRing, matrix
A = tuple(map(int, sys.argv[1:5])); m = int(sys.argv[5])
P = PolynomialRing(QQ, 'lam,a,w'); lam, a, w = P.gens(); S = PolynomialRing(P, ['X','Z']); X, Z = S.gens()
N = sum(A) + m
h = lambda X, Z: X**A[0]*(X-Z)**A[1]*(X-lam*Z)**A[2]*Z**A[3]*(X-a*Z)**m
fs = [h(X,Z), h(lam*Z,X), h(X-lam*Z,X-Z), h(lam*X-lam*Z,X-lam*Z)]
M = matrix(P, [[f.monomial_coefficient(X**i*Z**(N-i)) for f in fs] for i in range(N+1)])
mins = M.minors(4)
I = P.ideal(mins + [1 - w*lam*(lam-1)*a*(a-1)*(a-lam)])
J = I.elimination_ideal([w])
print('dim', J.dimension())
for c in J.minimal_associated_primes(): print(c.gens())
