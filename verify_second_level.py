"""Independent verifier (no SciPy/LP solver) for budget>=1 levels: case analysis on the masks of the binding primes + exact LP dual per branch.
 (1) stored duals exactly dual-feasible with objective q_LP; (2) gap identity => a cover with N masks uses only masks of slack <= N-q_LP in every stored dual,
 covers each event with w>N-q_LP (some stored dual) exactly once, uses <=1 mask per prime; (3) the branches are RE-ENUMERATED here (none / each mask of each listed prime;
 complete because at most one mask per prime can be used) and must equal the stored list; (4) in every branch the stored y is >=0, satisfies sum_i y_i G_ij <= 1 for all columns
 and sum_i y_i g_i > N  =>  every integral solution of the branch has more than N masks."""
import json, math, sys, itertools
from fractions import Fraction as F
from audit_masks import *
from stageC_lib import build, check_dual
pk=lambda s:tuple(map(int,s.split(":")))
f=sys.argv[1]; C=json.load(open(f)); ok=0
for w,ct in sorted(C.items()):
    d=tuple(map(int,w)); v=build(d); ev=event_list(d); nm=len(v); q=F(ct["q_lp"]); N=ct["N"]; b=N-q; primes=ct["primes"]
    Ds=[]
    for X in ct["duals"]:
        W={e:F(0) for e in ev}; LAM={p:F(0) for p in EXCEPTIONAL}
        for k,x in X["w"].items(): W[pk(k)]=F(x)
        for k,x in X["lam"].items(): LAM[int(k)]=F(x)
        assert check_dual(v,ev,q,W,LAM),(w,"dual"); Ds.append((W,LAM))
    slk=lambda j,D_:1+(D_[1][v[j][0]] if v[j][2]=='e' else 0)-sum(D_[0][e] for e in v[j][1])
    T=[j for j in range(nm) if all(slk(j,D_)<=b for D_ in Ds)]; Fo={e for e in ev if any(D_[0][e]>b for D_ in Ds)}; m=len(T)
    base=[];brhs=[];bn=[]
    for e in ev:
        a=[1 if e in v[j][1] else 0 for j in T]; k_=f"{e[0]}:{e[1]}"
        if e in Fo: base+=[a,[-t for t in a]]; brhs+=[1,-1]; bn+=[("eq+",k_),("eq-",k_)]
        else: base.append(a); brhs.append(1); bn.append(("cov",k_))
    for p in EXCEPTIONAL:
        a=[-1 if (v[j][0]==p and v[j][2]=='e') else 0 for j in T]
        if any(a): base.append(a); brhs.append(-1); bn.append(("cap",str(p)))
    for k in range(m): a=[0]*m; a[k]=-1; base.append(a); brhs.append(-1); bn.append(("ub",str(k)))
    groups={p:[k for k,j in enumerate(T) if v[j][0]==p and v[j][2]=='e'] for p in primes}
    expected={tuple(ch) for ch in itertools.product(*[[None]+groups[p] for p in primes])}
    stored={tuple(br["choice"]) for br in ct["branches"]}; assert stored==expected and len(ct["branches"])==len(expected),(w,"branch list incomplete")
    worst=None
    for br in ct["branches"]:
        rows=[r[:] for r in base]; rhs=list(brhs); names=list(bn)
        for p,chs in zip(primes,br["choice"]):
            for k in groups[p]:
                a=[0]*m
                if k==chs: a[k]=1; rows.append(a); rhs.append(1); names.append(("fix1",str(k)))
                else: a[k]=-1; rows.append(a); rhs.append(0); names.append(("fix0",str(k)))
        idx={n:i for i,n in enumerate(names)}
        y={idx[tuple(nm_)]:F(val) for nm_,val in br["y"]}
        assert all(t>=0 for t in y.values())
        far=br.get("farkas",False)
        assert all(sum(t*rows[i][j] for i,t in y.items())<=(0 if far else 1) for j in range(m)),(w,br["choice"],"dual infeasible")
        bound=sum(t*rhs[i] for i,t in y.items()); assert bound>(0 if far else N),(w,br["choice"],bound)
        if far: bound=F(10**9)   # infeasible branch: no integral point at all
        worst=bound if worst is None else min(worst,bound)
    print(f"VERIFIED {w}: q_LP={q}; no cover with <= {N} masks ({m} allowed masks, {len(Fo)} forced events, {len(ct['branches'])} branches on primes {primes}, smallest finite branch bound {('n/a (all infeasible)' if worst>=10**9 else f'{float(worst):.3f} > {N}')}, infeasible branches {sum(1 for b in ct['branches'] if b.get('farkas'))})"); ok+=1
print("all",ok,"second-level certificates verified")
