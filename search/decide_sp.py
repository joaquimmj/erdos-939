# Third pass on K=6 systems left TIMEOUT/STUCK by decide_modhard.py. A pair of roots with equal exponents in one term,
# (t - r)^e (t - r')^e = (t^2 - s t + p)^e, is replaced by (s, p): the swap r <-> r' disappears and the Groebner basis
# is much smaller. Saturation: p != 0, s^2 != 4p, and every pair of factors coprime (resultants).
# usage decide_sp.py out.txt in1.txt [in2.txt ...] (the MH_part files; patterns read from the matching K6_part files)
import sys, re, ast, glob, os
out, ins = sys.argv[1], sys.argv[2:]
sys.argv = ['x', '5', '6', '0', '1']
exec(open(__file__.replace('decide_sp.py', 'identities_general.py')).read().split('import os, ast')[0])
from cysignals.alarm import alarm, AlarmInterrupt, cancel_alarm
from sage.all import GF, PolynomialRing
T_LIMIT = int(os.environ.get('SPT', 60))
k=GF(536870909)
def system(st, pat):
    # variables: one per single root label (label 0 -> 1), (s,p) per pair term with equal exponents, else two roots
    names=[]; roots={}; quad={}
    for i,(labs) in enumerate(st):
        es=pat[i][1]
        if len(labs)==2 and es[0]==es[1]: quad[i]=(f's{i}',f'p{i}'); names+=[f's{i}',f'p{i}']
        else:
            for x in labs:
                if x!=0 and x not in roots: roots[x]=f'r{x}'; names.append(f'r{x}')
    names+=['l2','l3','l4','w']
    R=PolynomialRing(k,names); g=dict(zip(names,R.gens())); T=PolynomialRing(R,'t'); t=T.gen()
    rv=lambda x: R(1) if x==0 else g[roots[x]]
    F=0; lam=[R(1),g['l2'],g['l3'],g['l4']]; factors=[]  # factors: ('lin',rho) or ('quad',s,p)
    for i,labs in enumerate(st):
        a,es=pat[i]; f=t**a
        if i in quad:
            s_,p_=g[quad[i][0]],g[quad[i][1]]; f*=(t*t-s_*t+p_)**es[0]; factors.append(('q',s_,p_))
        else:
            for x,e in zip(labs,es): f*=(t-rv(x))**e; factors.append(('l',rv(x)))
        F+=lam[i]*f
    sat=g['l2']*g['l3']*g['l4']
    for j,fa in enumerate(factors):
        if fa[0]=='l': sat*=fa[1]
        else: sat*=fa[2]*(fa[1]**2-4*fa[2])
        for fb in factors[:j]:
            if fa[0]=='l' and fb[0]=='l': sat*=fa[1]-fb[1]
            elif fa[0]=='q' and fb[0]=='q':
                sat*=(t*t-fa[1]*t+fa[2]).resultant(t*t-fb[1]*t+fb[2])
            else:
                q,l=(fa,fb) if fa[0]=='q' else (fb,fa); sat*=l[1]**2-q[1]*l[1]+q[2]
    return R.ideal([c for c in F.list() if c!=0]+[1-g['w']*sat])
def load_pats(f):   # loc numbers are per part: read patterns only from the K6 file matching this MH file
    pats = {}
    for l in open(f.replace('MH_part', 'K6_part')):
        m = re.match(r'MODHARD (\(.*?\)\)) (\d+) (\d+) (.*)', l.strip())
        if m: pats[(m[1], m[2])] = (int(m[3]), m[4])
    return pats
done = set(' '.join(l.split()[1:]).split(')) ')[0] + ')) ' + l.split(')) ', 1)[1].split()[0] for l in open(out)) if os.path.exists(out) else set()
for f in ins:
    pats = load_pats(f)
    for l in open(f):
        m = re.match(r'(TIMEOUT|STUCK) (\(.*\)\)) (\d+)', l.strip())
        if not m or f'{m[2]} {m[3]}' in done: continue
        d, ps = pats[(m[2], m[3])]; st = ast.literal_eval(m[2]); pat = ast.literal_eval(ps)
        with open(out + '.cur', 'w') as fc: fc.write(f'{m[2]} {m[3]}')
        try: alarm(T_LIMIT); r = 'ONE' if is_one(system(st, pat)) else 'NOTONE'; cancel_alarm()
        except AlarmInterrupt: r = 'TIMEOUT'
        with open(out, 'a') as fo: fo.write(f'{r} {m[2]} {m[3]}' + (f' {d} {pat}' if r == 'NOTONE' else '') + '\n')
open(out + '.cur', 'w').close()
print('FINISHED', flush=True)
