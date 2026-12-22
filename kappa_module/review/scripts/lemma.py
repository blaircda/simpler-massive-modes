# independent test: slot functions written directly as 1, e_p, delta_j (NOT from t^m). ranks mod p with numpy.
import numpy as np, itertools, sys, time
P=2147483629
inv=lambda a:pow(int(a)%P,P-2,P)
def fn(l,typ,k):   # value of the level-l basis function at k ; None if level absent
    if l==1: return 1
    if typ=='x':
        if l==2: return None
        if l%2: p=(l-1)//2; return inv(2*k-2*p-1)*2%P
        return int(2*k==l)
    if l%2==0: p=l//2; return inv(2*k-2*p-1)*2%P
    return int(2*k==l+1)
def rank(M):
    M=M.copy()%P; r=0; n,m=M.shape
    for c in range(m):
        nz=np.nonzero(M[r:,c])[0]
        if len(nz)==0: continue
        q=r+nz[0]
        if q!=r: M[[r,q]]=M[[q,r]]
        M[r]=M[r]*inv(M[r,c])%P
        idx=r+1+np.nonzero(M[r+1:,c])[0]
        if len(idx): M[idx]=(M[idx]-(M[idx,c][:,None]*M[r][None,:])%P)%P
        r+=1
        if r==n: break
    return r
def comps(n,d):
    if d==1:
        if n>=2: yield (n,)
        return
    for a in range(2,n-2*(d-1)+1):
        for r in comps(n-a,d-1): yield (a,)+r
def test(types,K,R=None,plus=True,cap=1600,maxpts=5000):
    d=len(types); e=types.count('S')
    if R is None: R=(2*K-e)//4          # 2r+e/2<=K
    pts=np.array(list(comps(K,d)),dtype=np.int64)
    if len(pts)==0: return None
    tab={(l,t):np.array([fn(l,t,k) if fn(l,t,k) is not None else -1 for k in range(K+1)],dtype=np.int64) for t in 'xS' for l in range(1,R+1) if not(t=='x' and l==2)}
    lv=[[l for l in range(1,R+1) if not(t=='x' and l==2)] for t in types]
    fs=[g for g in itertools.product(*lv) if sum(g)<=R and 1 in g]
    if not fs: return None
    rows=[];ext=[]
    for g in fs:
        v=np.ones(len(pts),dtype=np.int64)
        for i,l in enumerate(g):
            if l>1: v=v*tab[(l,types[i])][pts[:,i]]%P
        rows.append(v); B=[i for i,l in enumerate(g) if l==1]
        if plus:
            for i in B[1:]: ext.append(v*((pts[:,i]-pts[:,B[0]])%P)%P)
    if len(rows)+len(ext)>cap: return ('skip',len(pts),len(rows)+len(ext))
    # sample points if too many
    if len(pts)>maxpts:
        sel=np.random.RandomState(1).choice(len(pts),maxpts,replace=False)
        rows=[v[sel] for v in rows]; ext=[v[sel] for v in ext]
    r0=rank(np.array(rows)); r1=rank(np.array(rows+ext)) if ext else r0
    # count of all-delta products (times one lead) whose kappa_* is an interior integer
    return (len(pts),len(rows),r0,len(rows)+len(ext),r1)
if __name__=="__main__":
    d=int(sys.argv[1]); K0,K1=int(sys.argv[2]),int(sys.argv[3]); t0=time.time(); nI=nP=bI=bP=sk=0
    for K in range(K0,K1+1):
        for e in range(d+1):
            r=test('x'*(d-e)+'S'*e,K)
            if r is None: continue
            if r[0]=='skip': sk+=1; continue
            R=(2*K-e)//4
            nI+=1; bI+=r[1]!=r[2]
            if r[1]!=r[2]: print("LEMMA I FAIL",d,e,K,r)
            hyp=K>=2*R+1
            if hyp:
                nP+=1; bP+=r[3]!=r[4]
                if r[3]!=r[4]: print("LEMMA I+ FAIL (hyp ok)",d,e,K,r)
            elif r[3]!=r[4]: print("  I+ dependent with K=2R (outside hyp)",d,e,K,r)
    print(f"d={d} K={K0}..{K1}: I {nI-bI}/{nI}; I+ (hyp) {nP-bP}/{nP}; skipped {sk} [{time.time()-t0:.0f}s]")
