"""own cohomology H^i(Q^8,W_E(nu))_Lambda.  ranks through so(8)-coinvariants (no extremal projector, no ratio); prime 998244353; operators from mod.py
usage: coh.py E2 nu2lo nu2hi part/parts [c] [lowdeg]     lowdeg: compute only ranks r_i with i>=lowdeg, cells with c_i!=0 for some i>lowdeg"""
import sys,time,json
from functools import lru_cache
from collections import defaultdict
import numpy as np, ctypes
from mod import *
import st
LA=ctypes.CDLL('./libla.so')
E2=int(sys.argv[1]); lo,hi=int(sys.argv[2]),int(sys.argv[3]); pa,pb=map(int,sys.argv[4].split('/')); C0=int(sys.argv[5]) if len(sys.argv)>5 else 7; LOW=int(sys.argv[6]) if len(sys.argv)>6 else 0
def vw(v): r=[0]*4; r[v[0]]=-2*v[1]; return tuple(r)       # weight of coordinate function x^v
def sw(i): return tuple(-x for x in SW[i])
@lru_cache(None)
def basis(p):      # weight -> list of monomials (xs,ss) of excess E2/2 with p variables
    gens=[('x',n,v,2*(n-1),vw(v)) for n in range(2,E2//2+2) for v in sorted(VV)]+[('S',l,i,2*l-1,sw(i)) for l in range(1,E2//2+2) for i in Sidx]
    gens=[g for g in gens if g[3]<=E2]; gens.sort(key=lambda g:-g[3]); mn=[0]*(len(gens)+1)
    out=defaultdict(list)
    def go(j,e,p,w,xs,ss):
        if p==0:
            if e==0: out[w].append((tuple(sorted(xs)),tuple(sorted(ss))))
            return
        if j==len(gens) or e<p*1: return
        if gens[j][3]*p<e: return       # gens sorted decreasing: cannot reach e
        g=gens[j]
        go(j+1,e,p,w,xs,ss)
        if g[3]<=e:
            w2=tuple(a+b for a,b in zip(w,g[4]))
            if g[0]=='x': go(j,e-g[3],p-1,w2,xs+((g[1],g[2]),),ss)
            else: go(j+1,e-g[3],p-1,w2,xs,ss+((g[1],g[2]),))
    go(0,E2,p,(0,0,0,0),(),())
    return {w:{m:i for i,m in enumerate(l)} for w,l in out.items()}
UP=[((0,1),(1,-1)),((1,1),(2,-1)),((2,1),(3,-1)),((2,1),(3,1))]        # simple roots as (u,v)
DN=[(mi(u),mi(v)) for u,v in UP]
def rw(uv): return tuple(2*((uv[0][0]==i)*uv[0][1]+(uv[1][0]==i)*uv[1][1]) for i in range(4))
@lru_cache(None)
def act_rot(u,v,m): return tuple((k[1:],c) for k,c in deriv({(0,)+m:1},lambda g:rot_on(u,v,g)).items())
@lru_cache(None)
def act_f(b,m): return tuple((k[1:],c) for k,c in deriv({(0,)+m:1},lambda g:f_on(b,g,2,C0)).items())
def app(act,a,pl):
    o={}
    for m,c in pl.items():
        for k,c2 in act(*a,m): o[k]=(o.get(k,0)+c*c2)%P
    return {k:v for k,v in o.items() if v}
def csr(rows):
    ptr=np.zeros(len(rows)+1,np.int64); idx=[];val=[]
    for i,r in enumerate(rows): idx+=r.keys(); val+=r.values(); ptr[i+1]=len(idx)
    return ptr,np.array(idx,np.int32),np.array(val,np.int64)
pt=lambda a:a.ctypes.data_as(ctypes.c_void_p)
def rank2(R1,R2,nc):
    rows=R1+R2
    if not rows: return 0,0
    a,b,c=csr(rows); o=(ctypes.c_int*2)(); LA.ranks(len(rows),len(R1),nc,pt(a),pt(b),pt(c),ctypes.c_int64(P),o); r1,r=o[0],o[1]
    if r==nc: # early exit possible inside the first block
        a,b,c=csr(R1); LA.ranks(len(R1),len(R1),nc,pt(a),pt(b),pt(c),ctypes.c_int64(P),o); r1=o[1] if R1 else 0
    return r1,r
@lru_cache(None)
def hwv(p,lam):
    if p<0: return ()
    B=basis(p).get(lam)
    if not B: return ()
    rows=[]
    for uv in UP:
        T=defaultdict(dict)
        for m,j in B.items():
            for k,c in act_rot(*uv,m): T[k][j]=c
        rows+=list(T.values())
    n=len(B); a,b,c=csr(rows) if rows else (np.zeros(1,np.int64),np.zeros(1,np.int32),np.zeros(1,np.int64))
    d=LA.nullsp(len(rows),n,pt(a),pt(b),pt(c),ctypes.c_int64(P),None)
    if d==0: return ()
    ns=np.zeros((d,n),np.int64); LA.nullsp(len(rows),n,pt(a),pt(b),pt(c),ctypes.c_int64(P),pt(ns)); L=list(B)
    return tuple({L[j]:int(v[j]) for j in np.nonzero(v)[0]} for v in ns)
@lru_cache(None)
def low(p,lam):       # rows spanning (n^- W)[lam]
    B=basis(p).get(lam,{}); rows=[]
    for uv,dv in zip(UP,DN):
        w=tuple(a+b for a,b in zip(lam,rw(uv)))
        for m in basis(p).get(w,{}):
            r={B[k]:c for k,c in act_rot(*dv,m)}
            if r: rows.append(r)
    return rows
def nodes(L):
    e=[x+r for x,r in zip(L,(8,6,4,2,0))]; T=[]
    def lam(o): return tuple(x-r for x,r in zip(o,(6,4,2,0)))
    for i in range(5): T.append((e[i]-8,lam([e[j] for j in range(5) if j!=i])))
    for i in range(4,-1,-1):
        o=[e[j] for j in range(5) if j!=i]; o[-1]=-o[-1]; T.append((-e[i]-8,lam(o)))
    return T
def images(s,t,T,nu2):
    (N,l),(N1,l1)=T[s],T[t]; d=(N-N1)//2; df=[a-b for a,b in zip(l1,l)]; k=[i for i in range(4) if df[i]]; assert len(k)==1 and abs(df[k[0]])==2*d>0
    b=(k[0],1 if df[k[0]]>0 else -1); out=[]
    for z in hwv((nu2-N)//2,l):
        for _ in range(d): z=app(act_f,(b,),z)
        out.append(z)
    return out
def coh(L,nu2):
    T=nodes(L); dim=[len(hwv((nu2-N)//2,l)) if (nu2-N)%2==0 and nu2>=N and LOW<=(i if i<5 else i-1) else 0 for i,(N,l) in enumerate(T)]
    c=dim[:4]+[dim[4]+dim[5]]+dim[6:]; r=[0]*9
    def quo(srcs,t):
        N1,l1=T[t]; p1=(nu2-N1)//2; B=basis(p1).get(l1,{}); R1=low(p1,l1); R2=[]
        for s in srcs:
            if dim[s]: R2+=[{B[k]:v for k,v in z.items()} for z in images(s,t,T,nu2)]
        a,b=rank2(R1,R2,len(B)); assert len(B)-a==dim[t],(L,nu2,t,len(B)-a,dim[t]); return b-a
    for i,(srcs,t) in {0:([0],1),1:([1],2),2:([2],3),4:([4,5],6),5:([6],7),6:([7],8),7:([8],9)}.items():
        if i>=LOW and any(dim[s] for s in srcs) and dim[t]: r[i]=quo(srcs,t)
    if LOW<=3 and dim[3] and (dim[4] or dim[5]):       # joint rank into the sum of the two middle quotients
        im=[]; R1=[]; off=0
        for t in (4,5):
            N1,l1=T[t]; p1=(nu2-N1)//2; B=basis(p1).get(l1,{}) 
            if not dim[t]: im.append([{} for _ in range(dim[3])]); continue
            R1+=[{k+off:v for k,v in q.items()} for q in low(p1,l1)]; im.append([{B[k]+off:v for k,v in z.items()} for z in images(3,t,T,nu2)]); off+=len(B)
        a,b=rank2(R1,[{**x,**y} for x,y in zip(*im)],off); r[3]=b-a
    H=[c[i]-r[i]-(r[i-1] if i else 0) for i in range(9)]
    return H,c
def cellsof():
    F=st.run("strata",1,E2)[E2]; out=defaultdict(lambda:[0]*9)
    for nu2 in range(lo,hi+1):
        for v,l,m in F:
            N2=nu2-2*v
            if (N2-l[0])%2: continue
            x=N2+8; f=[l[0]+6,l[1]+4,l[2]+2,l[3]]
            r=st.bott(N2,l)
            if not r: continue
            n=sum(abs(y)>abs(x) for y in f); i=n if x>0 or x==0 else 8-n
            out[(r[1],nu2)][i]+=m
    return out
if __name__=='__main__':
    t0=time.time(); C=cellsof(); K=sorted((k for k in C if any(C[k][max(1,LOW+1):])),key=lambda k:(sum(C[k]),k))[pa::pb]; cnt=[0]*9; bad=0; sk=0
    print("E2",E2,"c",C0,"cells",len(K),flush=True)
    for L,nu2 in K:
        if time.time()-t0>float(__import__('os').environ.get('TB','55')): sk+=1; continue
        H,c=coh(L,nu2); g=C[(L,nu2)]; bad+=c[LOW:]!=g[LOW:]
        for i in range(LOW+1 if LOW else 0,9): cnt[i]+=H[i]>0
        print(json.dumps([list(L),nu2,H,c]))
    print(f"E={E2/2} nu {lo/2}..{hi/2} c={C0}: cells {len(K)} skipped {sk} dims!=characters {bad}; cells with H^i!=0: {cnt} {time.time()-t0:.0f}s",flush=True)
