"""Bigraded character of H: multiplicity of (N;lam) at q^(n-1) nu^(N+p0). Reads no data. Usage: refined_H.py n1 n2 out.json procs"""
import json,sys
from multiprocessing import Pool
from kappa_module import block,jobs_for
if __name__=="__main__":
    out=[];J=[]
    for n in range(int(sys.argv[1]),int(sys.argv[2])+1): J+=jobs_for("all",n,777)[1]; out.append([n,2*n-2,[0,0,0,0],0,1])
    with Pool(int(sys.argv[4])) as P:
        for (lam,N2,D2,p0,_),nb,z,k,t in P.imap_unordered(block,J,chunksize=16):
            if k: out.append([(D2+N2)//2+1,N2,list(lam),p0,k])
    json.dump(sorted(out),open(sys.argv[3],"w")); print("entries",len(out))
