import json, math, numpy as np
from fractions import Fraction as F
from scipy.optimize import milp, LinearConstraint, Bounds
import cg_certs as cc, cg_search as cs
from audit_masks import *
from stageC_lib import build, check_cover
from wheel_semantic import wheel_check
c=cs.c; L_=L
targets={6:[("113113",7),("119119",7),("173173",8),("179179",8),("799799",8)],10:[("1197911979",12),("1173333997",21)]}[L_]
out={}
for w,N in targets:
    ct=cc.build_cert(w,N); assert ct and ct.get("farkas"),w
    d=tuple(map(int,w)); v=build(d); ev=event_list(d); nm=len(v); q=c[w]["q_dp"]
    A=[[1.0 if e in m else 0.0 for p,m,k in v] for e in ev]; lo=[1.0]*len(ev); hi=[np.inf]*len(ev)
    for p in EXCEPTIONAL: A.append([1.0 if (pp==p and k=='e') else 0.0 for pp,m,k in v]); lo.append(0); hi.append(1)
    mr=milp(np.ones(nm),constraints=LinearConstraint(np.array(A),lo,hi),integrality=np.ones(nm),bounds=Bounds(0,1))
    cover=[j for j,x in enumerate(mr.x) if x>0.5]; assert len(cover)==q and check_cover(v,ev,cover,size=q)
    W,x0=wheel_check(d,cover,v,ev); ct["wheel"]={"primes":sorted(v[j][0] for j in cover),"W":str(W),"x0":str(x0)}; out[w]=ct; print(w,"Farkas certificate + wheel of",q,"primes",flush=True)
json.dump(out,open(f"farkas_certs_L{L_}.json","w"))
