#!/home/user/sage-venv/bin/python
# Are the 6 Galois-fixed degree-8, p_a = 1 survivors sums E1 + E2 of two elliptic-quartic classes (p_a = 1, D^2 = -4)?
import re
E = []
for l in open('open_n4.txt'):
    if l.startswith('CAND pa 1'):
        E.append(tuple(int(a) for a in re.findall(r'-?\d+', l.split(' x ')[0].split('fam0')[1].replace('fam1', ' ').replace('fam2', ' '))))
Es = set(E); print(len(E))
for l in open('galois_classes_out.txt'):
    if 'SURVIVOR pa 1' not in l: continue
    w = tuple(int(a) for a in re.findall(r'-?\d+', l.split(' w ')[1]))
    dec = [(i, E.index(tuple(a - b for a, b in zip(w, e)))) for i, e in enumerate(E) if tuple(a - b for a, b in zip(w, e)) in Es]
    print('survivor: decompositions as E_i + E_j:', len(dec), dec[:4])
