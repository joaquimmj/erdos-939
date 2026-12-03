# GL2-invariants of the 4 quadratic forms Q_j = (X - i^-j Y)(X - i^-j rho Y): J_jk^2/(D_j D_k) must be rational
# (and more) if a Moebius change of variables made all four forms rational.
from sympy import sqrt, I, nsimplify, simplify, expand, radsimp
rho = -2 + sqrt(3)
def form(j):
    u = I**(-j); return (1, -(u + u*rho), u*u*rho)
Q = [form(j) for j in range(4)]
D = lambda q: expand(q[1]**2 - 4*q[0]*q[2])
J = lambda p, q: expand(2*p[0]*q[2] + 2*p[2]*q[0] - p[1]*q[1])
for j in range(4):
    for k in range(j+1, 4): print(j, k, radsimp(simplify(J(Q[j], Q[k])**2/(D(Q[j])*D(Q[k])))))
G = [[J(Q[j], Q[k]) for k in range(4)] for j in range(4)]
import itertools
for j, k, l in itertools.combinations(range(4), 3):
    print('cycle', j, k, l, radsimp(simplify(G[j][k]*G[k][l]*G[l][j]/(G[j][j]*G[k][k]*G[l][l]))))
for j in range(4): print('G', [radsimp(simplify(G[j][k])) for k in range(4)])
