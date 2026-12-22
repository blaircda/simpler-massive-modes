"""Theorem A vs module at new pairs. Own closed form (via q-binomial product). monos restricted by weight argument (only x^(1)), cross-checked against km.monos in small cases."""
import sys,time
import kappa_module as km
def parts(n,k,mn=2):
    if k==0:
        if n==0: yield ()
        return
    for a in range(mn,n//k+1):
        for r in parts(n-a,k-1,a): yield (a,)+r
orig=km.monos
def fast(D2,p0,wt):
    assert wt==(2*p0,0,0,0) and D2%2==0
    return [(tuple(('y',a,(2,0,0,0)) for a in x),()) for x in parts(D2//2,p0)]
def gb(n,k,top):
    s=[1]+[0]*top
    if k<0: return [0]*(top+1)
    for i in range(n-k+1,n+1):
        for d in range(top,i-1,-1): s[d]-=s[d-i]
    for i in range(1,k+1):
        for d in range(i,top+1): s[d]+=s[d-i]
    return s
if __name__=="__main__":
    p,N,c,TB=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4]); t=time.time()
    if p<=3 and N<=4:
        for D in range(2*p,3*p+6): assert sorted(orig(2*D,p,(2*p,0,0,0)))==sorted(fast(2*D,p,(2*p,0,0,0)))
    km.monos=fast
    top=p+p*N+3; a=gb(N+p,p,top); b=gb(N+p,p-1,top); w=[0]*p+[x-y for x,y in zip(a,b)]
    assert all(x==0 for x in w[:2*p])
    got=[]
    for D in range(2*p,p+p*N+3):
        if time.time()-t>TB: break
        got.append(km.block(((2*p,0,0,0),2*N,2*D,p,c))[3])
    print(f"p={p} N={N} c={c}: D=2p..{2*p+len(got)-1} (last nonzero {p+p*N}) module {got} equal {got==w[2*p:2*p+len(got)]} {time.time()-t:.0f}s",flush=True)
