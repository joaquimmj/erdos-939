import sys, time, runpy
sys.argv = ['orbi_search.py'] + sys.argv[1:4]
g = runpy.run_path('orbi_search.py', run_name='lib')
for d in range(5, int(sys.argv[3]) + 1):
    t0 = time.time(); n = sum(1 for _ in g['systems'](d)); print(sys.argv[1], 'd', d, 'systems', n, f'{time.time()-t0:.1f}s', flush=True)
