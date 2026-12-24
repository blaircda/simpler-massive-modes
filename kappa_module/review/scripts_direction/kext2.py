"""Faster version of kext.py: normal forms in the arc ring by a Groebner basis (leading terms x[1]_m x[-1]_m of c_2m and x[2]_m x[-2]_(m+1) of c_(2m+1), pairwise coprime),
and a random sparse projection of the target.  Rank can only be too small, so kernels can only be too large.
Usage: kext2.py nu2 LMIN LMAX mode(K|H) secs w1..w5"""
import sys,time,random
src=open('kext.py').read().split('if __name__')[0]; exec(src)
random.seed(5)
E1,F1,E2,F2=XI[(0,1)],XI[(0,-1)],XI[(1,1)],XI[(1,-1)]
def bad(xs):
    S=set(xs)
    for (n,i) in xs:
        if i==E1 and (n,F1) in S: return ((n,E1),(n,F1),2*n,0)
        if i==E2 and (n+1,F2) in S: return ((n,E2),(n+1,F2),2*n+1,1)
    return None
@lru_cache(None)
def repl(n,ty):     # c_n = 0 solved for the leading term
    o=defaultdict(int)
    for a in range(1,n):
        for e in range(5): o[tuple(sorted(((a,XI[(e,1)]),(n-a,XI[(e,-1)]))))]+=1
    lt=tuple(sorted(((n//2,E1),(n//2,F1)))) if ty==0 else tuple(sorted(((n//2,E2),(n//2+1,F2))))
    assert o[lt]==1; del o[lt]; return [(k,-v) for k,v in o.items()]
@lru_cache(maxsize=2000000)
def nf(xs):
    b=bad(xs)
    if not b: return ((xs,1),)
    l=list(xs); l.remove(b[0]); l.remove(b[1]); o=defaultdict(int)
    for k,v in repl(b[2],b[3]):
        for m,c in nf(tuple(sorted(l+list(k)))): o[m]+=v*c
    return tuple((m,c) for m,c in o.items() if c)
def run(nu2,l,w,mode):
    B=[m for m in basis(nu2,l,w)[0] if not bad(m[0])]; n=len(B)
    if not n: return 0,0
    nc=n+150; proj={}
    js=(0,) if mode=='H' else (1,2); rows=[]
    for m in B:
        r=defaultdict(int)
        def put(tag,o):
            for (xs,ts),v in o.items():
                for (ys,c) in nf(xs):
                    key=(tag,ys,ts); q=proj.get(key)
                    if q is None: q=proj[key]=[(random.randrange(nc),random.randrange(1,P)) for _ in range(5)]
                    for i,z in q: r[i]+=v*c*z
        for j in js:
            if l>j or j==0:
                for t,kap in enumerate(KA): put((j,t),Q(m,j,kap))
        for j in (1,2):
            if l>j: put(('L',j),Lj(m,j))
        rows.append(r)
    return n-rank2([],rows,nc)[1],n
if __name__=="__main__":
    nu2,L0,L1,mode,secs=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),sys.argv[4],float(sys.argv[5])
    w=tuple(map(int,sys.argv[6:11])); ex=expected(nu2,mode).get(w,0); row={}; t=time.time(); mx=0
    for l in range(L0,L1+1):
        d,n=run(nu2,l,w,mode); mx=max(mx,n); row[l]=d
        if time.time()-t>secs: row['stopped']=l; break
    s=sum(v for k,v in row.items() if k!='stopped')
    print("nu",nu2/2,mode,"w",tuple(x/2 for x in w),"by level",row,"sum",s,"expected",ex,"OK" if s==ex else "DIFFERENT","dim",mx,f"{time.time()-t:.0f}s",flush=True)
