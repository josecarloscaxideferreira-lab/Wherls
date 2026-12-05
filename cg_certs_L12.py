import json, math, time
from fractions import Fraction as F
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
import cg_certs as cc, cg_search as cs
from audit_masks import *
from stageC_lib import build, check_cover
from wheel_semantic import wheel_check
c=cs.c; out={}; t0=time.time()
ws=[w for w,r in sorted(c.items()) if r["status"]=="lp_feasible" and r["q_dp"] is not None and r["q_dp"]>math.ceil(F(r["q_lp"])) and w!="173797971793"]
for w in ws:
    if time.time()-t0>230: print("time cap"); break
    N=math.ceil(F(c[w]["q_lp"]))
    try: ct=cc.build_cert(w,N)
    except Exception as ex: ct=None; print(w,"error",str(ex)[:50])
    if not ct: print(w,"N =",N,": no cut/Farkas certificate found"); continue
    d=tuple(map(int,w)); v=build(d); ev=event_list(d); nm=len(v); q=c[w]["q_dp"]
    A=[[1.0 if e in m else 0.0 for p,m,k in v] for e in ev]; lo=[1.0]*len(ev); hi=[np.inf]*len(ev)
    for p in EXCEPTIONAL: A.append([1.0 if (pp==p and k=='e') else 0.0 for pp,m,k in v]); lo.append(0); hi.append(1)
    mr=milp(np.ones(nm),constraints=LinearConstraint(np.array(A),lo,hi),integrality=np.ones(nm),bounds=Bounds(0,1),options={"time_limit":60})
    cover=[j for j,x in enumerate(mr.x) if x>0.5]; assert len(cover)==q and check_cover(v,ev,cover,size=q)
    W,x0=wheel_check(d,cover,v,ev); ct["wheel"]={"primes":sorted(v[j][0] for j in cover),"W":str(W),"x0":str(x0)}; out[w]=ct
    print(w,"N =",N,"| first-level certificate:",("Farkas" if ct.get("farkas") else f"{len(ct['cuts'])} cut(s)"),"| wheel",q,"primes",flush=True)
json.dump(out,open("cg_certs_L12.json","w"))
