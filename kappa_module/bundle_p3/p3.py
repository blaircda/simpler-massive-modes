"""H^1_*(P^3,W_E): W_E restricted to an isotropic P^3 in Q^8, GL(4)-equivariant BGG complex.
For a gl(3)-highest weight type l=(l1>=l2>=l3) (first three so(8) weights; l4 spectator), p oscillators, m=l1-l2>=1, d=1..m:
   HW(l-d e1;p-d) --f1^d--> HW(l;p) --P f2^(m+1-d)--> ...     H^1 = defect of exactness in the middle.  All Lambda, all nu.
usage p3.py E2 seconds [c] [part/parts] [maxdim]"""
import sys,time
import numpy as np, scipy.sparse as sp
from functools import lru_cache
import kappa_module as km, bundle_direct as bd
from kappa_module import P,vec,apply,monos
from bundle_cells import fock
E2=int(sys.argv[1]); TB=float(sys.argv[2]); c=int(sys.argv[3]) if len(sys.argv)>3 else 1
a_,b_=map(int,sys.argv[4].split('/')) if len(sys.argv)>4 else (0,1); MX=int(sys.argv[5]) if len(sys.argv)>5 else 6000
bd.setc(c)
def low(op):   # transpose of a raising operator gives the lowering operator only up to norm; build e21 directly
    return op
FF={k:bd.FB[bd.IX[vec(k,1)]] for k in (0,1)}
RA={k:km.raise_ops(k) for k in (0,1)}
from bundle_bgg import OPS
E21=OPS[(1,-1,0,0)][1]; E12n=OPS[(1,-1,0,0)][0]
FC=fock(E2)[E2]; WT={}
for (p,b),f in FC.items():
    for w,m in f.items(): WT[(p,w)]=WT.get((p,w),0)+m
@lru_cache(None)
def basis(p,w):
    B=monos(E2+2*p,p,w) if p>=0 and (p,w) in WT else []
    return B,{m:i for i,m in enumerate(B)}
def add(w,k,x): w=list(w); w[k]+=x; return tuple(w)
@lru_cache(4000)
def mat(kind,p,w):
    """sparse matrix from basis(p,w): kind 'f0','f1' (p+1, w+2e_k), 'e12','e23' raising, 'e21' lowering"""
    B,_=basis(p,w)
    if kind[0]=='f': k=int(kind[1]); tgt=(p+1,add(w,k,2)); fn=lambda m:apply(m,*FF[k]).items()
    elif kind=='e12': tgt=(p,add(add(w,0,2),1,-2)); fn=E12n
    elif kind=='e23': tgt=(p,add(add(w,1,2),2,-2)); fn=lambda m:apply(m,*RA[1]).items()
    else: tgt=(p,add(add(w,0,-2),1,2)); fn=E21
    T,ix=basis(*tgt); r,cc,v=[],[],[]
    for j,m in enumerate(B):
        for q,x in fn(m):
            x%=P
            if x: r.append(ix[q]); cc.append(j); v.append(x)
    return sp.csr_matrix((np.array(v,dtype=np.int64),(r,cc)),shape=(len(T),len(B)))
def rref(A):
    A=A.copy()%P; piv=[]; r=0
    for j in range(A.shape[1]):
        if r==A.shape[0]: break
        nz=np.nonzero(A[r:,j])[0]
        if not len(nz): continue
        i=r+nz[0]
        if i!=r: A[[r,i]]=A[[i,r]]
        A[r]=A[r]*pow(int(A[r,j]),P-2,P)%P
        k=np.nonzero(A[:,j])[0]; k=k[k!=r]
        if len(k): A[k]=(A[k]-A[k,j][:,None]*A[r][None,:])%P
        piv.append(j); r+=1
    return A[:r],piv
def rank(A):
    if A.size==0: return 0
    if A.shape[0]>A.shape[1]: A=A.T
    A=A.copy()%P; r=0
    for j in range(A.shape[1]):
        if r==A.shape[0]: break
        nz=np.nonzero(A[r:,j])[0]
        if not len(nz): continue
        i=r+nz[0]
        if i!=r: A[[r,i]]=A[[i,r]]
        A[r]=A[r]*pow(int(A[r,j]),P-2,P)%P
        k=r+1+np.nonzero(A[r+1:,j])[0]
        if len(k): A[k]=(A[k]-A[k,j][:,None]*A[r][None,:])%P
        r+=1
    return r
@lru_cache(3000)
def hw(p,w):          # columns = gl(3) highest weight vectors
    n=len(basis(p,w)[0])
    if n==0: return np.zeros((0,0),dtype=np.int64)
    if n>MX: raise MemoryError
    M=sp.vstack([mat('e12',p,w),mat('e23',p,w)]).toarray()
    if M.shape[0]==0: return np.eye(n,dtype=np.int64)
    R,piv=rref(M); fr=[j for j in range(n) if j not in set(piv)]
    N=np.zeros((n,len(fr)),dtype=np.int64)
    for k,j in enumerate(fr): N[j,k]=1
    if piv: N[piv,:]=(-R[:,fr])%P
    return N
def fpow(k,d,p,w,X):
    for _ in range(d): X=(mat(f'f{k}',p,w)@X)%P; p+=1; w=add(w,k,2)
    return p,w,X
def Pf2(d,p,w,X):     # sl2(12) extremal projector applied to f2^d X
    p,w,Y=fpow(1,d,p,w,X); h=(w[0]-w[1])//2+1; out=Y.copy(); U=Y; cc=1; k=0; wu=w; ws=[w]
    while True:
        U=(mat('e12',p,wu)@U)%P; wu=add(add(wu,0,2),1,-2); k+=1
        if U.size==0 or not U.any(): break
        cc=-cc*pow(k*(h+k),P-2,P)%P; Z=U; wz=wu
        for _ in range(k): Z=(mat('e21',p,wz)@Z)%P; wz=add(add(wz,0,-2),1,2)
        out=(out+cc*Z)%P
    return p,w,out
t0=time.time(); keys=sorted([k for k in WT if k[1][0]>k[1][1]>=k[1][2]],key=lambda k:WT[k])[a_::b_]
tot=done=0; skip=[]; bad=[]; cells=0; sq=True; mx=0
for p,w in keys:
    if time.time()-t0>TB: skip.append((p,w)); continue
    try: Z=hw(p,w)
    except MemoryError: skip.append((p,w)); continue
    if Z.shape[1]==0: continue
    mx=max(mx,WT[(p,w)]); m=(w[0]-w[1])//2
    for d in range(1,m+1):
        cells+=1
        r1=0
        try:
            if p-d>=0:
                w0=add(w,0,-2*d)
                if w0[0]>=w0[1] and (p-d,w0) in WT:
                    X=hw(p-d,w0)
                    if X.shape[1]:
                        _,_,Y=fpow(0,d,p-d,w0,X); r1=rank(Y)
                        if p<=6 and cells%7==0: sq&=not Pf2(m+1-d,p,w,Y)[2].any()
            r2=rank(Pf2(m+1-d,p,w,Z)[2]) if r1<Z.shape[1] else 0
        except MemoryError: skip.append((p,w)); continue
        h1=Z.shape[1]-r1-r2
        if h1: bad.append((tuple(x/2 for x in w),p,"N",(w[0]/2-1-d),"nu",w[0]/2-1-d+p,"h1",h1))
print(f"E={E2/2} c={c} part {a_}/{b_}: weights {len(keys)}, skipped {len(skip)}, cells {cells}, largest weight space {mx}, d^2=0 {sq}; H^1 non-zero in {len(bad)} {bad[:4]}  {time.time()-t0:.0f}s",flush=True)
