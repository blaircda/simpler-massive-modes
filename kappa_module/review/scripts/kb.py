"""dim of {f : D_w f=0, w in im x1slash} at a fixed null x1, pole order p=1, leading coefficient at phi=0.
sectors: 'none' (no modes), 'S1' (one S_1), 'L3' (one y_3 or one S_2), 'S1S1'. z-power fixed by weight: c = N+p+#S/2-f/2."""
import sys; sys.argv=['x','3']
import numpy as np, itertools, random
import ctypes
Q20=1048573
lib=ctypes.CDLL('./rk.so')
def rank(A):
    A=np.ascontiguousarray(A.astype(np.int64)); return lib.rk(A.shape[0],A.shape[1],A.ctypes.data_as(ctypes.c_void_p),ctypes.c_int64(P))
import flow
flow.P=1048573
from flow import G,sqrtp
P=1048573
inv=lambda a:pow(a%P,P-2,P)
random.seed(4)
while True:
    v=[random.randrange(P) for _ in range(7)];q=-sum(a*a for a in v)%P
    if pow(q,(P-1)//2,P)==1: v.append(sqrtp(q)); break
ws=[[sum(v[i]*G[i][a][d]*k[a] for i in range(8) for a in range(8))%P for d in range(8)] for k in [[random.randrange(P) for _ in range(8)] for _ in range(4)]]
c=1
def D(st,w,N2,p=1):
    """st=(Tmask, tuple modes) modes: ('y',m,i)/('S',l,a) ; T odd first, then S in order. returns dict"""
    Tm,md=st; f=bin(Tm).count('1'); nS=sum(x[0]=='S' for x in md); C2=N2+2*p+nS-f; assert C2%2==0; zp=C2//2
    o={}
    def acc(k,x): o[k]=(o.get(k,0)+x)%P
    def Tl(mask,d):   # T_d * mask
        if mask>>d&1: return None
        return mask|1<<d, (-1)**bin(mask&((1<<d)-1)).count('1')
    def put(mask,modes,x):   # modes list possibly unsorted S
        S=[m for m in modes if m[0]=='S']; y=sorted(m for m in modes if m[0]=='y'); s=1
        for i in range(len(S)):
            for j in range(i): 
                if S[j]==S[i]: return
        idx=sorted(range(len(S)),key=lambda i:S[i])
        for i in range(len(idx)):
            for j in range(i): s*=-1 if idx[j]>idx[i] else 1
        acc((mask,tuple(y)+tuple(S[i] for i in idx)),x*s)
    for d in range(8):                        # dT=w
        if Tm>>d&1: put(Tm&~(1<<d),md,(-1)**bin(Tm&((1<<d)-1)).count('1')*w[d])
    for d in range(8):                        # dz=-2c w.T
        r=Tl(Tm,d)
        if r: put(r[0],md,r[1]*(-2*c)*w[d]*zp)
    gw=lambda i,a:sum(G[i][a][d]*w[d] for d in range(8))
    sT=(-1)**f; ns=0
    for pos,x in enumerate(md):
        rest=md[:pos]+md[pos+1:]
        if x[0]=='y':
            _,m,i=x
            for a in range(8):                # -c (m-1) w g^i S_{m-1}: odd, sits after T
                put(Tm,(('S',m-1,a),)+rest,sT*(-c)*(m-1)*gw(i,a))
            for j in range(8):
                for d in range(8):
                    co=sum(gw(j,a)*G[i][a][d] for a in range(8))%P
                    if co:
                        r=Tl(Tm,d)
                        if r: put(r[0],(('y',m,j),)+rest,-c*r[1]*co)
        else:
            _,l,a=x; sg=sT*(-1)**ns; ns+=1; before=[m for m in rest]
            if l>=2:
                for j in range(8): put(Tm,tuple(rest)+(('y',l+1,j),),sg*gw(j,a))
            else:                             # dS_1 = (c/z) (w g^i S_1)(g^i T)_a ; order: S-replacement stays in place, T moved to front
                for i in range(8):
                    for d in range(8):
                        if G[i][a][d]:
                            for b in range(8):
                                if gw(i,b):
                                    # (S'_b T_d) at position pos: move T_d to front past pos S's before + S'_b, then past T's
                                    r=Tl(Tm,d)
                                    if r:
                                        nm=list(md); nm[pos]=('S',1,b)
                                        s2=sg*(-1)**(ns-1+1)*(1)   # past (ns-1) earlier S and S'_b
                                        # T_d now right after T-block: T-block * T_d = (-1)^f T_d*T-block
                                        put(r[0],tuple(nm),s2*(-1)**f*r[1]*c*gw(i,b)*G[i][a][d])
    return {k:x for k,x in o.items() if x}
def dimK(N2,sector):
    M={'none':[()],'S1':[(('S',1,a),) for a in range(8)],'L3':[(('y',3,i),) for i in range(8)]+[(('S',2,a),) for a in range(8)],
       'S1S1':[(('S',1,a),('S',1,b)) for a in range(8) for b in range(a+1,8)]}[sector]
    B=[(T,m) for m in M for T in range(256) if (N2-sum(x[0]=='S' for x in m)-bin(T).count('1'))%2==0]
    rows={}
    for w_i,w in enumerate(ws):
        for col,b in enumerate(B):
            for k,x in D(b,w,N2).items(): rows.setdefault((w_i,k),{})[col]=x
    A=np.zeros((len(rows),len(B)),dtype=np.int64)
    for r,d in enumerate(rows.values()):
        for col,x in d.items(): A[r,col]=x
    return len(B)-rank(A),len(B)

from collections import defaultdict
from math import comb
def xmono(b):   # basis of C[Q8]_b : monomials with exponent of x_7 <=1
    return [e for e in itertools.product(range(b+1),repeat=8) if sum(e)==b and e[7]<=1]
def xmul(e,i):  # x_i * monomial in C[Q8]
    e=list(e); e[i]+=1
    if e[7]<=1: return [(tuple(e),1)]
    e[7]-=2; o=[]
    for j in range(7): f=list(e); f[j]+=2; o.append((tuple(f),-1))
    return o
UW={}
def Dk(b,N2,p,k):   # D_{x1slash kappa_k} on state b: list over i of (dict)
    out=[]
    for i in range(8):
        d=next(d for d in range(8) if G[i][k][d]); g0=G[i][k][d]; key=(b,N2,p,d)
        if key not in UW: UW[key]=D(b,[int(q==d) for q in range(8)],N2,p)
        out.append((i,{a:g0*v for a,v in UW[key].items()}))
    return out
def dimKb(N2,sector,b,p=1):
    UW.clear()
    M={'none':[()],'S1':[(('S',1,a),) for a in range(8)],'L3':[(('y',3,i),) for i in range(8)]+[(('S',2,a),) for a in range(8)]}[sector]
    B=[(T,m) for m in M for T in range(256) if (N2-sum(x[0]=='S' for x in m)-bin(T).count('1'))%2==0]
    X=xmono(b); nc=len(B)*len(X); xi={e:j for j,e in enumerate(X)}; tot=[]
    rows=defaultdict(dict)
    for bi,st in enumerate(B):
        for k in range(8):
            for i,img in Dk(st,N2,p,k):
                for ky,v in img.items():
                    for e in X:
                        for e2,s in xmul(e,i):
                            r=rows[(k,ky,e2)]; c0=bi*len(X)+xi[e]; r[c0]=(r.get(c0,0)+s*v)%P
    nr=min(len(rows),nc+60); A=np.zeros((nr,nc),dtype=np.int64); rnd=random.Random(1)
    for d in rows.values():
        for h in ([rnd.randrange(nr) for _ in range(3)]):
            co=rnd.randrange(1,P)
            for col,v in d.items(): A[h,col]=(A[h,col]+co*v)%P
    return nc-rank(A)
V8=lambda b: 0 if b<0 else len(xmono(b))
R={'none':8,'S1':64,'L3':128}
import os
job=os.environ['JOB'].split(';')
for j in job:
    sec,b,Ns=j.split(':'); b=int(b)
    print(sec,'b=',b,'expected',R[sec]*V8(b-1),{f"N={n/2}":dimKb(n,sec,b) for n in map(int,Ns.split(','))},flush=True)
