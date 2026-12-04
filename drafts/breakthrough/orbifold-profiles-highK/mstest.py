import sys, os, time, subprocess
sys.argv = ['x', '2', '3', '1', '4']
exec(open('odecide.py').read().split('t0 = time.time()')[0])
SCR = os.environ.get('SCR', '/tmp')
def ms_one(I, tl=600):
    P = I.ring(); f = SCR + '/in.ms'
    with open(f, 'w') as fh:
        fh.write(','.join(map(str, P.gens())) + '\n' + str(P.base_ring().characteristic()) + '\n')
        fh.write(',\n'.join(str(g) for g in I.gens()) + '\n')
    t = time.time()
    r = subprocess.run(['msolve', '-g', '1', '-f', f, '-o', SCR + '/out.ms'], timeout=tl, capture_output=True)
    out = open(SCR + '/out.ms').read()
    return out, time.time() - t
terms = (((0, 0, 0), ((0, 5), (1, 5))), ((0, 3, 0), ((2, 7),)), ((2, 0, 0), ((3, 8),)), ((3, 5, 2), ()))
I = build(GF(536870909), 10, terms)
out, tt = ms_one(I); print(out[:300], tt)
os.environ['X']='1'
def ms2(I):
    P = I.ring(); f = SCR + '/in.ms'
    with open(f, 'w') as fh:
        fh.write(','.join(map(str, P.gens())) + '\n' + str(P.base_ring().characteristic()) + '\n')
        fh.write(',\n'.join(str(g) for g in I.gens()) + '\n')
    subprocess.run(['msolve', '-g', '2', '-f', f, '-o', SCR + '/out.ms'], capture_output=True)
    return open(SCR + '/out.ms').read()
print(ms2(I)[-200:])
R = PolynomialRing(GF(536870909), 'x,y'); x, y = R.gens()
print(ms2(R.ideal([x**2 - y, x*y - 1]))[-300:])
print(ms2(R.ideal([x**2 - y, x - 1, y - 2]))[-300:])
