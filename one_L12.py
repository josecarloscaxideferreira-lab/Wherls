import json, math, numpy as np, time
from scipy.optimize import milp, LinearConstraint, Bounds
import cg_certs as cc, cg_search as cs
from audit_masks import *
from stageC_lib import build, check_cover
from wheel_semantic import wheel_check
w="173797971793"; c=cs.c; N=26; t=time.time()
ct=cc.build_cert(w,N); print("certificate:",None if not ct else ("Farkas" if ct.get("farkas") else f"{len(ct['cuts'])} cut(s)"),f"{time.time()-t:.0f}s",flush=True)
if ct:
    d=tuple(map(int,w)); v=build(d); ev=event_list(d); nm=len(v); q=c[w]["q_dp"]
    A=[[1.0 if e in m else 0.0 for p,m,k in v] for e in ev]; lo=[1.0]*len(ev); hi=[np.inf]*len(ev)
    for p in EXCEPTIONAL: A.append([1.0 if (pp==p and k=='e') else 0.0 for pp,m,k in v]); lo.append(0); hi.append(1)
    mr=milp(np.ones(nm),constraints=LinearConstraint(np.array(A),lo,hi),integrality=np.ones(nm),bounds=Bounds(0,1),options={"time_limit":100})
    cover=[j for j,x in enumerate(mr.x) if x>0.5]; assert len(cover)==q and check_cover(v,ev,cover,size=q)
    W,x0=wheel_check(d,cover,v,ev); ct["wheel"]={"primes":sorted(v[j][0] for j in cover),"W":str(W),"x0":str(x0)}
    old=json.load(open("cg_certs_L12.json")); old[w]=ct; json.dump(old,open("cg_certs_L12.json","w")); print("added with a",q,"prime wheel")
