from st import *
Q=11; P={}
for k in range(1,40):
    g=2*Q+2*k-2*(k-1+k//2)     # allow N'>=-1: q=kN'+q_b, so q_b<=Q+k
    if g<0: break
    P[k]=run("pole",k,min(g,26),Q+2)
print({k:min(2*Q+2*k-2*(k-1+k//2),26) for k in P})
val=defaultdict(int)     # (N2,l,q2,nu2)->A, only q<=Q where complete
kmax=max(P)
for k,T in P.items():
    for qb,lst in T.items():
        for v,l,m in lst:
            for N2 in range(-2,2*Q+1):
                if (N2-l[0])%2: continue
                q2=qb+k*N2; nu2=N2+2*v
                if q2<=2*Q and nu2<=2*Q: val[(N2,l,q2,nu2)]+=m
tot=bad=0; ex=[]
for (N2,l,q2,nu2),a in list(val.items()):
    if N2<l[0]: continue
    N1=l[0]-2; l1=(N2+2,)+l[1:]
    # completeness: need q_b bounds: q2-k*N1<=cap
    b=val.get((N1,l1,q2,nu2),0)
    if l[0]==N2+0 and False: pass
    tot+=1
    if a!=-b: bad+=1; ex.append(((N2,l,q2,nu2),a,b))
print("refined swap A(l2-1;N+1,..)=-A(N;l2,..): cases",tot,"fail",bad,ex[:4])
