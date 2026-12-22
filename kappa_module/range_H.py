"""dim H_n(N;lam) mod p for all dominant (N;lam) of fixed depth D=n-1-N with N+2<=D<=2N+2, i.e. n<=3N+3 and the k=2 term present. Reads no data.
Usage: range_H.py D2 out.json procs"""
import sys,json,time
from multiprocessing import Pool
from kappa_module import block
if __name__=="__main__":
    D2=int(sys.argv[1]); t=time.time(); J=[]
    for N2 in range(0,D2-3):
        if D2>2*N2+4 or (D2+N2)%2: continue
        for a in range(N2%2,N2+1,2):
            for b in range(N2%2,a+1,2):
                for c in range(N2%2,b+1,2):
                    for d in range(-c,c+1,2):
                        if a+b+c+abs(d)<=D2: J+=[((a,b,c,d),N2,D2,p0,777) for p0 in range(1,D2//3+1)]
    J.sort(key=lambda j:-(j[1]-j[0][0])); res={}
    with Pool(int(sys.argv[3])) as P:
        for (lam,N2,_,p0,_),nb,z,k,_ in P.imap_unordered(block,J,chunksize=4):
            if k: res[(N2,lam)]=res.get((N2,lam),0)+k
    json.dump([D2,sorted([N,list(l),v] for (N,l),v in res.items())],open(sys.argv[2],'w')); print(f"D2={D2}: {len(J)} blocks, {len(res)} nonzero classes [{time.time()-t:.0f}s]")
