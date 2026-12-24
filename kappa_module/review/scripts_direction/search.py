"""Search gl3 x gl2 symmetric degrees for a degeneration whose invariants have the size of H.
degrees: x^i=0, x^B=p, x^-i=a, x^-B=b ; psi_iB=1.. as listed: (psi_iB,rho,psi_45,theta^i,theta^B,theta_h).  First test nu=5/2 at w=(1/2^4,-1/2) level 4 (H: 4) and 5 (H: 1), then nu=2 w=0 (H: 4,5,1).
Usage: search.py seconds seed"""
import sys,time
SEC,SEED=float(sys.argv[1]),int(sys.argv[2])
src=open('degen.py').read().rsplit('if __name__',1)[0]; exec(src)
import random as rr
R=rr.Random(SEED)
# w-coordinates: fifth weight flipped
def cls_x(i):
    mu=MU[i]; v=list(wtv(mu)); v[4]=-v[4]
    a=[k for k in range(5) if v[k]][0]; s=1 if v[a]>0 else -1
    return (0 if a<3 else 1)+(0 if s>0 else 2)            # 0:x^i 1:x^B 2:x^-i 3:x^-B
def cls_t(i):
    v=list(wts(TH[i])); v[4]=-v[4]; neg=[k for k in range(5) if v[k]<0]
    if len(neg)==0: return 5                                # theta_h
    if len(neg)==2:
        c=sum(1 for k in neg if k<3); return {2:1,1:0,0:2}[c]   # rho(psi_ij), psi_iB, psi_45
    pos=[k for k in range(5) if v[k]>0][0]; assert len(neg)==4
    return 3 if pos<3 else 4
CX=[cls_x(i) for i in range(10)]; CT=[cls_t(i) for i in range(16)]
from collections import Counter; print(Counter(CX),Counter(CT))
KA_all=KA; W1=(1,1,1,1,-1); t0=time.time(); best={}; n=0; seen=set()
targets=[(5,4,W1,4),(5,5,W1,1),(4,3,(0,)*5,5),(4,4,(0,)*5,1),(5,6,W1,0)]
def score(dx,dt):
    deg=([dx[c] for c in CX],[dt[c] for c in CT]); out=[]
    for nu2,l,w,h in targets:
        d,_=rund(nu2,l,w,deg); out.append(d-h)
        if len(out)>=2 and sum(out)>2: break
    return out
first=[((0,2,2,0),(1,1,1,1,1,1)),((0,2,4,2),(1,1,1,3,3,1)),((0,2,2,0),(1,1,3,1,1,1)),((0,2,0,-2),(1,1,1,-1,-1,1))]
hits=[]
while time.time()-t0<SEC:
    if first: dx,dt=first.pop(0)
    else:
        b=R.randint(-3,4); p=R.randint(-2,3); q=0
        dx=(0,p,p+b+q,b); dt=(1,)+tuple(R.randint(-2,4) for _ in range(5))
    if (dx,dt) in seen: continue
    seen.add((dx,dt)); s=score(dx,dt); n+=1; best[tuple(s)]=best.get(tuple(s),0)+1
    if len(s)==len(targets) and sum(s)<=1: hits.append((s,dx,dt)); print(s,"dx(x^i,x^B,x^-i,x^-B)",dx,"dtheta(psi_iB,rho,psi_45,th^i,th^B,th_h)",dt,flush=True)
print("gradings tried",n,"exact",sum(1 for h in hits if not any(h[0]))); print(sorted(best.items(),key=lambda z:(len(z[0])!=5,sum(z[0])))[:8])
