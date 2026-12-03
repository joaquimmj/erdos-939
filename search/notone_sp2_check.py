# Exact check over Q of the NOTONE line in SP_part2 (structure ((),(0,1),(2,3),(4,5))): the Groebner basis contains p2^2+p2*p3+p3^2, so p2/p3 = omega, no rational point (same Q(omega) identity as K6_part3 MODHARD loc 2, other chart)
# Third pass on K=6 systems left TIMEOUT/STUCK by decide_modhard.py. A pair of roots with equal exponents in one term,
# (t - r)^e (t - r')^e = (t^2 - s t + p)^e, is replaced by (s, p): the swap r <-> r' disappears and the Groebner basis
# is much smaller. Saturation: p != 0, s^2 != 4p, and every pair of factors coprime (resultants).
# usage decide_sp.py out.txt in1.txt [in2.txt ...] (the MH_part files; patterns read from the matching K6_part files)
import sys, re, ast, glob, os

sys.argv = ['x', '5', '6', '0', '1']
__file__='/home/user/erdos-939/search/decide_sp.py'
exec(open(__file__.replace('decide_sp.py', 'identities_general.py')).read().split('import os, ast')[0])
from cysignals.alarm import alarm, AlarmInterrupt, cancel_alarm
from sage.all import GF, PolynomialRing
T_LIMIT = int(os.environ.get('SPT', 60))
from sage.all import QQ
k=QQ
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

st=((), (0, 1), (2, 3), (4, 5)); pat=((5, ()), (0, (5, 5)), (0, (5, 5)), (0, (5, 5)))
I=system(st,pat); print(I.ring().gens()); print('dim',I.dimension())
G=I.groebner_basis(); print(len(G))
for g in G: print(g)
