import sys,time
from st import *
# nu<=0. usage: nu2lo nu2hi  E2max(relative cap for doubled D of stratum k above m_k) -> check all q with q2<=q2hi(nu)
lo,hi,qhi=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]); t0=time.time()   # q<=qhi
S={}
def need(k,nu2,q2): return q2-k*nu2-m2(k)
ks=[]
for k in range(1,60):
    G=max(need(k,n2,2*qhi) for n2 in range(lo,hi+1))
    if G<0:
        if k>-lo+4: break
        continue
    ks.append((k,G))
print("strata,G",ks,flush=True)
if max(G for k,G in ks)>31: print("too big"); sys.exit()
S={k:run("strata",k,G) for k,G in ks}; print("built",round(time.time()-t0),flush=True)
# lowest q with anything: q>=min_k (k nu+m_k)
Q0=min(k*lo+m2(k) for k in range(1,80))//2-1
qd=-3-Q0; P={}
for k in range(1,60):
    g=2*qd-2*(k-1+k//2)
    if g<0: break
    P[k]=run("pole",k,g,max(0,(-8-lo)//2+1))
tot=nz=bad=0; ir=0; used=defaultdict(int); multi=0; col=defaultdict(int)
for nu2 in range(lo,hi+1):
    for q in range(Q0,qhi+1):
        s=defaultdict(int); act=[]
        for k,_ in ks:
            c=clean(chi(k,S[k],2*q,nu2))
            if c: act.append(k)
            for a,b in c.items(): s[a]+=b
        s=clean(s); a=defaultdict(int)
        if nu2>=0:
            for x,y in pole(P,2*q,nu2).items(): a[x]+=y
            if nu2==0 and q==0: a=defaultdict(int,{(0,)*5:1})
        for x,y in pole(P,2*(-3-q),-8-nu2).items(): a[x[:4]+(-x[4],)]+=y
        a=clean(a); tot+=1; nz+=bool(act); ir+=len(a); used[tuple(act)]+=1
        if s!=a: bad+=1; print("BAD q",q,"nu",nu2/2,s if len(s)<4 else len(s),a if len(a)<4 else len(a),act)
print(f"nu in [{lo/2},{hi/2}], q in [{Q0},{qhi}]: cells {tot}, with some stratum {nz}, bad {bad}, rhs irreps {ir}; strata sets {dict(used)} {time.time()-t0:.0f}s")
