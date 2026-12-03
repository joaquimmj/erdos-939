#!/home/user/sage-venv/bin/python
# The 75 lines of the Fermat quintic F: u1^5+u2^5+u3^5+u4^5 = 0 and their intersection (Gram) matrix.
# Line (P, i, j), P in {(0,1|2,3),(0,2|1,3),(0,3|1,2)}: u_a = b_i u_b, u_c = b_j u_d (b^5 = -1).
# L^2 = -3 (adjunction, K_F = H), L.L' = 1 if distinct lines meet, else 0.  Saves gram75.sobj, lines75.sobj.
from sage.all import CyclotomicField, matrix, ZZ, save
K = CyclotomicField(10); z = K.gen(); B = [z**(2*k+1) for k in range(5)]
pairs = [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]
lines = []
for P, ((a, b), (c, d)) in enumerate(pairs):
    for i in range(5):
        for j in range(5):
            r1 = [0]*4; r1[a] = 1; r1[b] = -B[i]
            r2 = [0]*4; r2[c] = 1; r2[d] = -B[j]
            lines.append(((P, i, j), matrix(K, [r1, r2])))
n = len(lines); G = matrix(ZZ, n, n)
for s in range(n):
    for t in range(n):
        if s == t: G[s, t] = -3
        else: G[s, t] = 1 if matrix(K, list(lines[s][1]) + list(lines[t][1])).det() == 0 else 0
print('rank', G.rank(), 'row sums', set(sum(G.row(s)) for s in range(n)))
save(G, 'gram75'); save([l[0] for l in lines], 'lines75')
