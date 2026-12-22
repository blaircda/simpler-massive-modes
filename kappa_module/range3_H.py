"""dim H_n(N;lam) mod p for all dominant (N;lam) with |lam|<=2D/2 at one fixed (D,N) (any N, no range condition).  Reads no data.
Usage: range3_H.py D2 N2 out.json procs [maxsize]"""
import sys,json,time
from multiprocessing import Pool
from kappa_module import block
if __name__=="__main__":
    D2,N2=int(sys.argv[1]),int(sys.argv[2]); t=time.time(); J=[]
    assert (D2+N2)%2==0
    L=[(a,b,c,d) for a in range(N2%2,N2+1,2) for b in range(N2%2,a+1,2) for c in range(N2%2,b+1,2) for d in range(-c,c+1,2)]
    J=[(l,N2,D2,p0,777) for l in L for p0 in range(1,D2//3+1)]
    J.sort(key=lambda j:-(j[1]-j[0][0])); res={}; mx=0
    with Pool(int(sys.argv[4])) as P:
        for (lam,_,_,p0,_),nb,z,k,_ in P.imap_unordered(block,J,chunksize=1):
            mx=max(mx,nb)
            if k: res[lam]=res.get(lam,0)+k
    json.dump([D2,N2,len(L),sorted([list(l),v] for l,v in res.items())],open(sys.argv[3],'w'))
    print(f"D={D2/2} N={N2/2} n={(D2+N2)//2+1}: {len(L)} classes, {len(res)} nonzero, largest block {mx} [{time.time()-t:.0f}s]",flush=True)
