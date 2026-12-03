#!/home/user/sage-venv/bin/python
# Exact classes (intersection vectors with the 75 lines) of the exact elliptic quartics of the symmetric ansatz
# u0u1 = p(s,t), u2u3 = q(s,t) (all 60 nontrivial solutions, over Q(zeta10)), and of their images under the
# coordinate permutations; check which Galois-fixed degree-8 survivors are E + E' with E, E' exact.
import re, itertools
from sage.all import CyclotomicField, PolynomialRing, QQ, matrix
K = CyclotomicField(10); z = K.gen(); B = [z**(2*k+1) for k in range(5)]
R = PolynomialRing(K, 'a,b,c,d,e,f'); a,b,c,d,e,f = R.gens()
T = PolynomialRing(R, 's,t'); s, t = T.gens()
p = a*s**2 + b*s*t + c*t**2; q = d*s**2 + e*s*t + f*t**2
Q5 = s**5 - 5*p*s**3 + 5*p**2*s + t**5 - 5*q*t**3 + 5*q**2*t
eqs = [Q5.monomial_coefficient(s**(5-k)*t**k) for k in range(6)]
sols = [S for S in R.ideal(eqs).variety() if S[e] != 0]
print('solutions over Q(zeta10) with e != 0:', len(sols))
S4 = PolynomialRing(K, 'u0,u1,u2,u3'); U = S4.gens()
pairs = [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]
lineq = []
for P, ((A0, B0), (C0, D0)) in enumerate(pairs):
    for i in range(5):
        for j in range(5): lineq.append([U[A0] - B[i]*U[B0], U[C0] - B[j]*U[D0]])
def wvec(I):
    out = []
    for L in lineq:
        hp = S4.ideal(list(I.gens()) + L).saturation(S4.ideal(U))[0].hilbert_polynomial()
        if hp.degree() > 0: return None      # contains a line: degenerate (reducible) solution
        out.append(int(hp))
    return tuple(out)
classes = []
TT = PolynomialRing(K, 's,t'); s_, t_ = TT.gens()
good = []
for S in sols:
    D1 = s_**2 - 4*(S[a]*s_**2 + S[b]*s_*t_ + S[c]*t_**2); D2 = t_**2 - 4*(S[d]*s_**2 + S[e]*s_*t_ + S[f]*t_**2)
    sq = lambda D: any(m % 2 == 0 for g, m in D.factor()) or D.degree() < 2
    if sq(D1) or sq(D2) or D1.gcd(D2).degree() > 0: continue
    good.append(S)
print('smooth genus-1 solutions (D1, D2 squarefree, coprime):', len(good))
for S in good:
    for perm in [(0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)]:
        V = [U[perm[k]] for k in range(4)]
        ss, tt = V[0] + V[1], V[2] + V[3]
        I = S4.ideal([V[0]*V[1] - (S[a]*ss**2 + S[b]*ss*tt + S[c]*tt**2), V[2]*V[3] - (S[d]*ss**2 + S[e]*ss*tt + S[f]*tt**2)])
        w = wvec(I)
        if w is None: print('degenerate?'); continue
        classes.append(w)
print('distinct exact classes:', len(set(classes)), ' degrees (row sums):', set(sum(w[:5]) for w in classes))
C = set(classes)
E = [tuple(int(x) for x in re.findall(r'-?\d+', l.split(' x ')[0].split('fam0')[1].replace('fam1', ' ').replace('fam2', ' ')))
     for l in open('../open_n4.txt') if l.startswith('CAND pa 1')]
print('exact classes among the 2250 candidates:', len(C & set(E)))
for l in open('../galois_classes_out.txt'):
    if 'SURVIVOR pa 1' not in l: continue
    w = tuple(int(x) for x in re.findall(r'-?\d+', l.split(' w ')[1]))
    print('survivor = E + Eprime with both exact:', any(tuple(x - y for x, y in zip(w, c)) in C for c in C))

import pickle
pickle.dump(sorted(C), open('exact_elliptic_classes_rerun.pkl', 'wb'))
