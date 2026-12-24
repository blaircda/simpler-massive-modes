import sys,time
from st import *
# nu>0, q<=Q ; nu in range
Q=int(sys.argv[1]); t0=time.time()
ks=[k for k in range(1,9) if m2(k)<=2*Q-k*1]
S={k:run("strata",k,2*Q-k-m2(k)) for k in ks}; print("strata",ks,time.time()-t0,flush=True)
P={}
for k in range(1,2*Q+2):
    g=2*Q-2*(k-1+k//2)
    if g<0: break
    P[k]=run("pole",k,g,Q)
print("pole k",sorted(P),time.time()-t0,flush=True)
tot=nz=bad=0; irr_=0; used=defaultdict(int); L=set()
for q in range(0,Q+1):
    for nu2 in range(1,2*q+1):
        s=defaultdict(int); mx=0
        for k in ks:
            c=clean(chi(k,S[k],2*q,nu2))
            if c: mx=k
            for a,b in c.items(): s[a]+=b
        s=clean(s); a=clean(pole(P,2*q,nu2)); tot+=1; nz+=bool(a); used[mx]+=1; irr_+=len(a); L|=set(a)
        if s!=a: bad+=1; print("BAD q",q,"nu",nu2/2,len(s),len(a))
print(f"n<={Q+1} nu>0: cells {tot} nonzero {nz} bad {bad}; (cell,Lambda) nonzero {irr_}, distinct Lambda {len(L)}; highest stratum {dict(used)} min mult {min(min(clean(pole(P,2*q,n2)).values(),default=0) for q in range(Q+1) for n2 in range(1,2*q+1))} {time.time()-t0:.0f}s")
