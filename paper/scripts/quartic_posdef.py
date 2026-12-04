"""Rigorous check that the plane quartic q of the 6-node plane section (paper, Prop. planar (2)) is positive definite.
q is homogeneous, so it suffices to show q > 0 on the six faces of the cube max(|x|,|y|,|z|) = 1.
Each face is subdivided recursively; on a box, q is bounded below by exact interval arithmetic (Fractions).
A box is accepted when the interval lower bound is > 0. Prints the number of boxes; asserts success."""
from fractions import Fraction as Fr
import itertools
Q = {(4,0,0):1,(3,1,0):3,(2,2,0):5,(1,3,0):3,(0,4,0):1,(3,0,1):4,(2,1,1):12,(1,2,1):12,(0,3,1):4,
     (2,0,2):8,(1,1,2):16,(0,2,2):8,(1,0,3):8,(0,1,3):8,(0,0,4):4}
def ipow(lo, hi, k):
    if k == 0: return (Fr(1), Fr(1))
    c = [lo**k, hi**k]
    if k % 2 == 0 and lo < 0 < hi: return (Fr(0), max(c))
    return (min(c), max(c))
def imul(a, b):
    p = [a[0]*b[0], a[0]*b[1], a[1]*b[0], a[1]*b[1]]; return (min(p), max(p))
def lower(box):
    tot = Fr(0)
    for (i, j, k), c in Q.items():
        v = imul(imul(ipow(*box[0], i), ipow(*box[1], j)), ipow(*box[2], k))
        tot += c * v[0]
    return tot
boxes = 0
def check(box, depth=0):
    global boxes
    if lower(box) > 0: boxes += 1; return True
    assert depth < 40, box
    # split the widest free coordinate
    w = [b[1]-b[0] for b in box]; i = max(range(3), key=lambda t: w[t]); m = (box[i][0]+box[i][1])/2
    b1 = list(box); b2 = list(box); b1[i] = (box[i][0], m); b2[i] = (m, box[i][1])
    return check(b1, depth+1) and check(b2, depth+1)
one, I = Fr(1), (Fr(-1), Fr(1))
for axis, sign in itertools.product(range(3), (1, -1)):
    box = [I, I, I]; box[axis] = (sign*one, sign*one); assert check(box)
print('q is positive definite: certified on', boxes, 'boxes')
