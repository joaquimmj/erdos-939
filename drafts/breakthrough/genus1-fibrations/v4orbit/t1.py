import sys, time; sys.argv=['x','1','5']
src=open('v4orbit.py').read().split('n = cand = 0')[0]; exec(src)
for pat in [(0,0,0,0,(5,)),(3,0,0,0,(5,)),(3,3,0,0,(5,)),(0,0,0,0,(8,))]:
    t0=time.time(); print(pat, nonempty(run(F1,pat)), f'{time.time()-t0:.1f}s', flush=True)
