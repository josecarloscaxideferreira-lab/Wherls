"""Bookkeeping check on top of the per-file verifiers (verify_cg_certs.py, verify_second_level.py, which must be run first and pass).
A cover with exactly M masks is excluded by the level-M certificate; a class with q_DP = d needs a certificate for EVERY level M in [ceil(q_LP), d-1]
(covers with fewer than ceil(q_LP) masks are excluded by the LP bound) plus a verified wheel with d primes."""
import json, math, os
from fractions import Fraction as F
sets={6:["cg_certs_L6.json","farkas_certs_L6.json","second_level_certs_L6.json"],10:["cg_certs2.json","farkas_certs_L10.json","second_level_certs_L10.json"],12:["cg_certs_L12.json","second_level_certs_L12.json"]}
total=0; bad=[]
for L,files in sets.items():
    census=json.load(open({6:"gap_census.json",10:"census_L10.json",12:"census_L12.json"}[L]))
    levels={}; wheels={}
    for f in files:
        for w,ct in json.load(open(f)).items():
            if "failed" in ct: continue
            levels.setdefault(w,set()).add(ct["N"])
            if "wheel" in ct: wheels[w]=len(ct["wheel"]["primes"])
    gap=[w for w,r in census.items() if (r.get("status","lp_feasible")=="lp_feasible") and r["q_dp"] is not None and r["q_dp"]>math.ceil(F(r["q_lp"]))]
    ok=0
    for w in gap:
        r=census[w]; need=set(range(math.ceil(F(r["q_lp"])),r["q_dp"]))
        if need<=levels.get(w,set()) and wheels.get(w)==r["q_dp"]: ok+=1
        else: bad.append((L,w,sorted(need),sorted(levels.get(w,[])),wheels.get(w)))
    print(f"L={L}: {len(gap)} gap classes; every required level certified and wheel size = q_DP for {ok}"); total+=ok
print("total classes with a complete certificate chain:",total,"| incomplete:",bad)
