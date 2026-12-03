# analyze F_p relations printed by fp_fermat.py: rank of the 4 forms, factorizations, multipliers
import sys, re
from sage.all import GF, matrix, PolynomialRing, vector
p = int(sys.argv[1]); F = GF(p); R = PolynomialRing(F, 't'); t = R.gen()
for line in open(sys.argv[2]):
    if not line.startswith('('): continue
    rows = re.findall(r'\[((?:np\.int64\(\d+\)(?:, )?)+)\]', line.split(') ', 1)[1])
    Q = [[int(x) for x in re.findall(r'\((\d+)\)', r)] for r in rows]
    k = len(Q[0]) - 1
    M = matrix(F, Q)
    polys = [sum(c*t**(k-i) for i, c in enumerate(q)) for q in Q]  # dehomogenised (leading coeff 0 => root at inf)
    V = matrix(F, [[ (P**5)[j] for j in range(5*k+1)] for P in polys])
    ker = V.left_kernel().basis()
    print('rank forms', M.rank(), '| kernel', [list(v) for v in ker], '|', [P.factor() for P in polys])
