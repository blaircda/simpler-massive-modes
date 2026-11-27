"""Is E_n(N;lam) >= E_{n+1}(N+1;lam) (heads decreasing along trajectories)? From scan's own S_k cache."""
import explore_load as L, sk_region, sys
sys.path.insert(0,'../positivity_scan'); import scan
nmax,S=L.load(int(sys.argv[1]) if len(sys.argv)>1 else 40); M=sk_region.merged(S)
prev=None
viol=0; tot=0
for n in range(1,nmax+1):
    F,_=scan.level(M,n)
    cur={c:t for c,(t,_) in F.items()}
    if prev is not None:
        for c,t in prev.items():
            c2=(c[0]+2,)+c[1:]
            t2=cur.get(c2,0)
            tot+=1
            if t2>t:
                viol+=1
                if viol<=15: print("n",n-1,"class",c,"E",t,"-> next",t2)
    prev=cur
print("violations",viol,"of",tot)
