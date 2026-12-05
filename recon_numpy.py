import json, numpy as np, math, time
from zeros2 import make, labels
SIG=0.1; SPOKES=[7,11,13,17,19,23,29]; XS=[10**4,10**5,10**6,10**7]; N=2*10**7
names=[l[0] for l in labels]
# characters from Conrey construction
def chival(name,n):
    _,q,m=[l for l in labels if l[0]==name][0]
    return complex(make(q,m)[n%q])
CHI={nm:{a:chival(nm,a) for a in [1]+SPOKES} for nm in names}
# compare with script's hardcoded table
H={'chi3':{7:1,11:-1,13:1,17:-1,19:1,23:-1,29:-1},
'chi5_sq':{7:-1,11:1,13:-1,17:-1,19:1,23:-1,29:1},
'chi3_chi5_sq':{7:-1,11:-1,13:-1,17:1,19:1,23:1,29:-1},
'chi5':{7:1j,11:1,13:-1j,17:1j,19:-1,23:-1j,29:-1},
'chi5_conjugate':{7:-1j,11:1,13:1j,17:-1j,19:-1,23:1j,29:-1},
'chi3_chi5':{7:1j,11:-1,13:-1j,17:-1j,19:-1,23:1j,29:1},
'chi3_chi5_conjugate':{7:-1j,11:-1,13:1j,17:1j,19:1,23:-1j,29:1}}
bad=[(nm,a,CHI[nm][a],H[nm][a]) for nm in names for a in SPOKES if abs(CHI[nm][a]-H[nm][a])>1e-9]
print("hardcoded-table mismatches vs Conrey:",bad)
REAL={'chi3','chi5_sq','chi3_chi5_sq'}
PAIRS=[('chi5','chi5_conjugate'),('chi3_chi5','chi3_chi5_conjugate')]
STARP={'chi3':[2,5],'chi5_sq':[2,3],'chi3_chi5_sq':[2],'chi5':[2,3],'chi5_conjugate':[2,3],'chi3_chi5':[2],'chi3_chi5_conjugate':[2]}
Z={k:np.array([g for g in v if g<=100]) for k,v in json.load(open('zeros_refined.json')).items()}
# Mellin (Gauss-Legendre)
xg,wg=np.polynomial.legendre.leggauss(6000); t=0.5*(xg*2.0)-0.2; wt=wg*1.0   # [-1.2,0.8]
wu=np.exp(-((np.exp(t)-1)/SIG)**2)
def mellin(g): return (wu[None,:]*np.exp((0.5+1j*g[:,None])*t[None,:])*wt[None,:]).sum(1)
Mh={k:mellin(v) for k,v in Z.items()}
def Psi(x,k): return np.sum(np.exp((0.5+1j*Z[k])*math.log(x))*Mh[k])
# primes
t0=time.time(); s=np.ones(N+1,bool); s[:2]=False
for i in range(2,int(N**.5)+1):
    if s[i]: s[i*i::i]=False
P=np.nonzero(s)[0]; print("sieve",round(time.time()-t0),"s",len(P),"primes")
small=P[P<=4500]
def arith(x):
    lo,hi=int(x*0.2),min(N,int(x*1.8))
    n=P[(P>=lo)&(P<=hi)]; ns=[n]; ls=[np.log(n.astype(float))]
    for p in small:
        pk=int(p)**2
        while pk<=hi:
            if pk>=lo: ns.append(np.array([pk])); ls.append(np.array([math.log(p)]))
            pk*=int(p)
    n=np.concatenate(ns); l=np.concatenate(ls); w=np.exp(-((n/x-1)/SIG)**2)*l
    r=n%30; E1=w[r==1].sum()
    return {a:w[r==a].sum()-E1 for a in SPOKES}
def imprim(x,nm):
    tot=0j
    for p in STARP[nm]:
        v=chival(nm,p); k=1
        while p**k<=x*2:
            tot+=math.log(p)*v**k*math.exp(-(((p**k)/x-1)/SIG)**2); k+=1
    return tot
print(f"{'x':>9}"+"".join(f"{a:>9}" for a in SPOKES))
rows={}
for x in XS:
    Ea=arith(x); P_={k:Psi(x,k) for k in Z}; Es={}
    for a in SPOKES:
        tot=0.0
        for nm in REAL: tot+=-0.25*((CHI[nm][a]-1)*P_[nm]).real
        for n1,n2 in PAIRS:
            c=CHI[n1][a].conjugate()-1; cb=CHI[n2][a].conjugate()-1
            tot+=-0.25*((c*P_[n1]).real+(cb*P_[n2]).real)
        for nm in names:
            c=(CHI[nm][a]-1) if nm in REAL else CHI[nm][a].conjugate()-1
            tot+=-0.125*(c*imprim(x,nm)).real
        Es[a]=tot
    rows[x]=(Ea,Es)
for lab,f in (("RESIDUAL arith-spec",lambda Ea,Es,a:Ea[a]-Es[a]),("ARITH",lambda Ea,Es,a:Ea[a]),("SPEC",lambda Ea,Es,a:Es[a])):
    print(lab)
    for x in XS: print(f"{x:>9}"+"".join(f"{f(*rows[x],a):>+9.3f}" for a in SPOKES))
