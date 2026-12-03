#!/home/user/sage-venv/bin/python
# NS(F) of the Fermat quintic = Z-span of the 75 lines (Degtyarev, arXiv:1305.3073, m prime to 6).
# Builds a Z-basis (37 classes, given as integer combinations of lines), its Gram matrix M, the vector h = (H.e_k),
# and the 37x75 matrix T with (e_k . L) .  Saves ns.sobj = (Bc, M, h, T).
from sage.all import load, save, matrix, QQ, ZZ, identity_matrix
G = load('gram75.sobj')
# Q-basis of lines: greedy
idx = []
for s in range(75):
    if matrix(QQ, [G.row(i) for i in idx + [s]]).rank() == len(idx) + 1: idx.append(s)
assert len(idx) == 37
Gb = G.matrix_from_rows_and_columns(idx, idx).change_ring(QQ)
# coordinates of every line in the Q-basis: L_s = sum_k C[s,k] L_idx[k]  <=>  G[s, idx] = C[s] * Gb
C = matrix(QQ, [Gb.solve_left(G.row(s)[idx] if False else matrix(QQ, [G[s, i] for i in idx])).row(0) for s in range(75)])
den = C.denominator(); print('denominator of line coordinates', den)
# Z-span of rows of C: HNF of den*C
Hm = (den * C).change_ring(ZZ).echelon_form()
Hm = matrix(ZZ, [r for r in Hm.rows() if r != 0])
basisQ = Hm.change_ring(QQ) / den          # 37 x 37: basis vectors in Q-coords of idx lines
assert basisQ.nrows() == 37
M = basisQ * Gb * basisQ.transpose()
assert M.denominator() == 1; M = M.change_ring(ZZ)
# each basis class as an integer combination of the 75 lines: solve x * C = basisQ row
Bc = matrix(ZZ, [C.solve_left(basisQ.row(k)).change_ring(ZZ) if C.solve_left(basisQ.row(k)).denominator() == 1 else None for k in range(37)]) if False else None
T = basisQ * matrix(QQ, [[G[i, s] for s in range(75)] for i in idx])   # (e_k . L_s)
assert T.denominator() == 1; T = T.change_ring(ZZ)
# H = sum of the 5 lines (0,0,j), j = 0..4: lines 0..4
hvec = sum(T.column(s) for s in range(5))
assert all(sum(T.column(s) for s in range(5*i, 5*i+5)) == hvec for i in range(15))
print('det M', M.det(), 'signature check: eigen', sorted([round(float(e), 3) for e in M.change_ring(QQ).charpoly().roots(ring=__import__('sage.all').all.RDF, multiplicities=False)])[-3:])
save((M, hvec, T, basisQ, idx), 'ns')
