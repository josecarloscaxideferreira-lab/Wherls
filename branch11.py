"""Branch on the choice of the (single) prime-11 mask; in each branch fix x and solve the LP over the remaining allowed masks."""
import json, math, sys
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog
import cg_search as cs
from audit_masks import *
def run(w,N,primes=(11,)):
    N,v,ev,T,Fo=cs.setup(w,N); m=len(T); Fo=set(Fo)
    A=[];b=[]                                    # rows in >= form as ( -G x <= -g )
    for e in ev:
        a=[1.0 if e in v[j][1] else 0.0 for j in T]; A.append([-t for t in a]); b.append(-1.0)
        if e in Fo: A.append(a); b.append(1.0)
    for p in EXCEPTIONAL:
        a=[1.0 if (v[j][0]==p and v[j][2]=='e') else 0.0 for j in T]
        if any(a): A.append(a); b.append(1.0)
    groups={p:[k for k,j in enumerate(T) if v[j][0]==p and v[j][2]=='e'] for p in primes}
    import itertools
    opts=[[None]+groups[p] for p in primes]
    out=[]
    for choice in itertools.product(*opts):
        bounds=[(0,1)]*m
        for p,ch in zip(primes,choice):
            for k in groups[p]: bounds[k]=(1,1) if k==ch else (0,0)
        r=linprog(np.ones(m),A_ub=np.array(A),b_ub=np.array(b),bounds=bounds,method="highs")
        out.append((choice,None if r.status!=0 else round(r.fun,4)))
    return N,m,len(Fo),out
if __name__=="__main__":
    c=cs.c
    for w in sys.argv[1:]:
        N=math.ceil(F(c[w]["q_lp"]))+1
        N,m,nf,out=run(w,N)
        vals=[x for _,x in out]
        print(f"{w}: second level N={N}, allowed {m}, forced {nf}; branches on the prime-11 mask: {len(out)}; LP bounds per branch: {vals}",
              "-> every branch exceeds N (or is LP-infeasible)" if all(x is None or x>N+1e-7 for x in vals) else f"-> branches NOT closed: {sum(1 for x in vals if x is not None and x<=N+1e-7)}",flush=True)
