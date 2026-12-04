# Build the polynomial systems of the K=6 TIMEOUT list (timeouts.txt) for external solvers (msolve).
# System construction copied from search/decide_sp.py (pair of equal-exponent roots -> (s, p)) and
# search/identities_general.py (Field.ideal), i.e. the Price-type four-term identity search of notes/o3_identities.md.
# Modes: 'sp' = decide_sp form, 'full' = plain roots form. Ring built over any base field k.
import ast
from sage.all import PolynomialRing, GF, QQ
def parse(line):
    head, pat = line.split('|')[:2]; p, loc, d, st = head.split(None, 3)
    return int(p), int(loc), int(d), ast.literal_eval(st.strip()), ast.literal_eval(pat.strip())
def system(st, pat, k, sp=True, sat_var=True):
    names=[]; roots={}; quad={}
    for i,labs in enumerate(st):
        es=pat[i][1]
        if sp and len(labs)==2 and es[0]==es[1]: quad[i]=(f's{i}',f'p{i}'); names+=[f's{i}',f'p{i}']
        else:
            for x in labs:
                if x!=0 and x not in roots: roots[x]=f'r{x}'; names.append(f'r{x}')
    names+=['l2','l3','l4'] + (['w'] if sat_var else [])
    R=PolynomialRing(k,names); g=dict(zip(names,R.gens())); T=PolynomialRing(R,'t'); t=T.gen()
    rv=lambda x: R(1) if x==0 else g[roots[x]]
    F=0; lam=[R(1),g['l2'],g['l3'],g['l4']]; factors=[]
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
            elif fa[0]=='q' and fb[0]=='q': sat*=(t*t-fa[1]*t+fa[2]).resultant(t*t-fb[1]*t+fb[2])
            else:
                q,l=(fa,fb) if fa[0]=='q' else (fb,fa); sat*=l[1]**2-q[1]*l[1]+q[2]
    eqs=[c for c in F.list() if c!=0]
    return R, eqs, sat, g
def msolve_input(R, eqs, sat, g, p, sat_var=True):
    polys = eqs + ([1 - g['w']*sat] if sat_var else [sat])
    return ','.join(map(str, R.gens())) + '\n' + str(p) + '\n' + ',\n'.join(str(f).replace(' ', '') for f in polys) + '\n'
