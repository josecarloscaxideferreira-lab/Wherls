"""Exact certificates for 'budget >= 1' levels: case analysis on the masks of the capacity-binding primes + an exact LP dual per branch."""
import json, math, sys, itertools
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog
import cg_search as cs
from audit_masks import *
key=lambda e:f"{e[0]}:{e[1]}"
def rows_for(v,ev,T,Fo):
    rows=[];rhs=[];names=[]
    for e in ev:
        a=[1 if e in v[j][1] else 0 for j in T]
        if e in Fo: rows+=[a,[-t for t in a]]; rhs+=[1,-1]; names+=[("eq+",key(e)),("eq-",key(e))]
        else: rows.append(a); rhs.append(1); names.append(("cov",key(e)))
    for p in EXCEPTIONAL:
        a=[-1 if (v[j][0]==p and v[j][2]=='e') else 0 for j in T]
        if any(a): rows.append(a); rhs.append(-1); names.append(("cap",p))
    for k in range(len(T)): a=[0]*len(T); a[k]=-1; rows.append(a); rhs.append(-1); names.append(("ub",k))
    return rows,rhs,names
def make(w,N,primes):
    N,v,ev,T,Fo=cs.setup(w,N); Fo=set(Fo); m=len(T); DL=cs.LAST_DUALS
    base,brhs,bnames=rows_for(v,ev,T,Fo)
    groups={p:[k for k,j in enumerate(T) if v[j][0]==p and v[j][2]=='e'] for p in primes}
    branches=[]
    for choice in itertools.product(*[[None]+groups[p] for p in primes]):
        rows=[r[:] for r in base]; rhs=list(brhs); names=list(bnames)
        for p,ch in zip(primes,choice):
            for k in groups[p]:
                a=[0]*m
                if k==ch: a[k]=1; rows.append(a); rhs.append(1); names.append(("fix1",k))
                else: a[k]=-1; rows.append(a); rhs.append(0); names.append(("fix0",k))
        G=np.array(rows,float); g=np.array(rhs,float)
        r=linprog(np.ones(m),A_ub=-G,b_ub=-g,bounds=(0,None),method="highs")
        far=False
        if r.status==2:                      # infeasible branch: exact Farkas multipliers (G^T y <= 0, g.y > 0)
            far=True; fr=linprog(-g,A_ub=G.T,b_ub=np.zeros(m),bounds=(0,1),method="highs"); y=fr.x
        else:
            assert r.status==0,("branch LP not optimal",choice); y=-np.array(r.ineqlin.marginals)
        done=None
        for den in (10**2,10**3,10**4,10**6):
            yy=[F(float(t)).limit_denominator(den) for t in y]
            lim=0 if far else 1; need=0 if far else N
            if all(t>=0 for t in yy) and all(sum(yy[i]*rows[i][j] for i in range(len(rows)))<=lim for j in range(m)) and sum(yy[i]*rhs[i] for i in range(len(rows)))>need:
                done=yy; break
        assert done,("could not certify branch",choice)
        branches.append({"farkas":far,"choice":[None if c is None else int(c) for c in choice],"y":[[list(map(str,names[i])),str(done[i])] for i in range(len(rows)) if done[i]!=0]})
    return {"N":N,"primes":list(primes),"duals":[{"w":{key(e):str(t) for e,t in W.items()},"lam":{str(p):str(t) for p,t in LAM.items()}} for W,LAM in DL],"branches":branches}
if __name__=="__main__":
    c=cs.c; out={}
    for w in sys.argv[2:]:
        N=(math.ceil(F(c[w]["q_lp"]))+1) if sys.argv[1]=="second" else int(sys.argv[1])
        import os; primes=tuple(int(x) for x in os.environ["PRIMES"].split(",")) if "PRIMES" in os.environ else ((11,) if L==10 else (7,13))
        ct=make(w,N,primes); ct["q_lp"]=c[w]["q_lp"]; out[w]=ct; print(w,"N =",N,"| branches",len(ct["branches"]),"| stored duals",len(ct["duals"]),flush=True)
    json.dump(out,open(f"second_level_certs_L{L}.json","w"))
