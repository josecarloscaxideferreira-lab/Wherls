import json, math, time, random
from fractions import Fraction as F
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
import cg_certs as cc, cg_search as cs
from audit_masks import *
from stageC_lib import build, check_cover
from wheel_semantic import wheel_check
c=cs.c; random.seed(11)
eps1=sorted([w for w,r in c.items() if r["status"]=="lp_feasible" and r["q_dp"] is not None and r["q_dp"]-math.ceil(F(r["q_lp"]))==1])
sample=random.sample(eps1,40); out={}; t0=time.time(); fail=[]
for w in sample:
    if time.time()-t0>235: break
    N=math.ceil(F(c[w]["q_lp"]))
    try: ct=cc.build_cert(w,N)
    except Exception as ex: ct=None
    if not ct: fail.append(w); continue
    d=tuple(map(int,w)); v=build(d); ev=event_list(d); nm=len(v); q=c[w]["q_dp"]
    A=[[1.0 if e in m else 0.0 for p,m,k in v] for e in ev]; lo=[1.0]*len(ev); hi=[np.inf]*len(ev)
    for p in EXCEPTIONAL: A.append([1.0 if (pp==p and k=='e') else 0.0 for pp,m,k in v]); lo.append(0); hi.append(1)
    mr=milp(np.ones(nm),constraints=LinearConstraint(np.array(A),lo,hi),integrality=np.ones(nm),bounds=Bounds(0,1),options={"time_limit":60})
    cover=[j for j,x in enumerate(mr.x) if x>0.5]; assert len(cover)==q and check_cover(v,ev,cover,size=q)
    W,x0=wheel_check(d,cover,v,ev); ct["wheel"]={"primes":sorted(v[j][0] for j in cover),"W":str(W),"x0":str(x0)}; out[w]=ct
json.dump(out,open("cg_certs_L14.json","w"))
from collections import Counter
print("sampled eps=1 classes:",len(sample),"| certificates built:",len(out),"| no cut/Farkas certificate:",len(fail),fail[:5],"| types:",dict(Counter(("Farkas" if v.get("farkas") else f"{len(v['cuts'])} cut(s)") for v in out.values())),f"{time.time()-t0:.0f}s")
