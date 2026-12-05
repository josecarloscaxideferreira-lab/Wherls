"""Alarm-guarded sample of half-periodic classes (d_i = d_{i+L/2}) at large L. Exact LP/s_min certificates; q_DP by MILP; wheel verified."""
import json, math, random, time, signal, os
from fractions import Fraction as F
from itertools import combinations
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from audit_masks import *
from stageC_lib import build, check_cover
from verify_lib import verify_optimality_certificate, verify_farkas_certificate, Q
from all_certs import farkas, optim
from lower_bounds import restricted_cert
from gen_certs import solve
from wheel_semantic import wheel_check
rot=lambda d:min(d[k:]+d[:k] for k in range(L))
random.seed(int(os.environ.get("SEED","5"))); NH=int(os.environ.get("NHALF","400")); TCAP=float(os.environ.get("TCAP","240")); PER=int(os.environ.get("PERCLASS","45"))
half=sorted({rot(tuple(random.choice(D) for _ in range(L//2))*2) for _ in range(NH)})
class TO(Exception): pass
def _h(s,f): raise TO()
signal.signal(signal.SIGALRM,_h)
out={}; t0=time.time(); skipped=[]
for n,d in enumerate(half):
    if time.time()-t0>TCAP: break
    w="".join(map(str,d)); signal.alarm(PER)
    try:
        v=build(d); ev=event_list(d); rec={}
        if any(not any(e in m for p,m,k in v) for e in ev): rec["status"]="locally_infeasible"
        else:
            full,_,_=solve(d,EXCEPTIONAL)
            if not full.success:
                c=farkas(d); assert c is not None; verify_farkas_certificate(d,c); rec["status"]="lp_infeasible"
            else:
                cert,s=optim(d); assert cert is not None
                r=verify_optimality_certificate(d,cert,max_support=len(EXCEPTIONAL)); q=Q(r["objective"]); k=len(r["support"])
                for S in (combinations(EXCEPTIONAL,k-1) if k>0 else []): assert restricted_cert(d,S,q) is not None,(w,S)
                A=[[1.0 if e in m else 0.0 for p,m,kk in v] for e in ev]; lo=[1.0]*len(ev); hi=[np.inf]*len(ev)
                for p in EXCEPTIONAL: A.append([1.0 if (pp==p and kk=='e') else 0.0 for pp,m,kk in v]); lo.append(0); hi.append(1)
                mr=milp(np.ones(len(v)),constraints=LinearConstraint(np.array(A),lo,hi),integrality=np.ones(len(v)),bounds=Bounds(0,1),options={"time_limit":25})
                qdp=round(mr.fun) if (mr.success and mr.status==0) else None; opt=bool(mr.success and mr.status==0)
                if qdp is not None:
                    cover=[j for j,x in enumerate(mr.x) if x>0.5]; assert check_cover(v,ev,cover,size=qdp); wheel_check(d,cover,v,ev)
                rec.update(status="lp_feasible",q_lp=str(q),s_min=k,q_dp=qdp,milp_optimal=opt,eps=None if qdp is None else qdp-math.ceil(q))
        signal.alarm(0); out[w]=rec
    except TO: skipped.append(w); out[w]={"status":"timeout"}
    except Exception as ex: signal.alarm(0); out[w]={"status":"error","msg":str(ex)[:60]}
    if n%20==0: print(n,w,out[w].get("status"),out[w].get("q_lp"),out[w].get("q_dp"),round(time.time()-t0),flush=True)
json.dump(out,open(f"census_L{L}_half.json","w"))
from collections import Counter
f=[r for r in out.values() if r["status"]=="lp_feasible"]
print(f"L={L}: sampled {len(half)} half-periodic classes; processed {len(out)}; statuses {dict(Counter(r['status'] for r in out.values()))}")
print("s_min",dict(sorted(Counter(r["s_min"] for r in f).items())),"| eps",dict(Counter(r["eps"] for r in f)),"| MILP not proven optimal:",sum(1 for r in f if not r["milp_optimal"]))
