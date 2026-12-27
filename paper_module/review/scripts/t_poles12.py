"""My pole sum for all dominant classes with n<=12 (in four rectangles covering e2+nu2<=22) against the stored refined pole sum
and the stored module multiplicities; list of the non-zero classes with excess >6; coverage table at n=10, 12.
usage: t_poles12.py A12.json (output file for the other scripts)"""
from excess import *
import json,time,sys
t=time.time(); A={}
for E2,nm in ((22,6),(16,11),(11,16),(6,22)):
    for k,c in pole_terms(E2,nm).items():
        if k[0]+k[1]<=22:
            assert A.get(k,c)==c; A[k]=c
    print("rectangle",E2,nm,len(A),"%.0fs"%(time.time()-t),flush=True)
B=defaultdict(int); H=defaultdict(int); R='../../../kappa_module/results/'
for n,N,l,p,v in json.load(open(R+'refined_poles_n12.json')):
    if l[0]<=N and v: B[(2*(n-1)-(N+2*p),N+2*p,(N,)+tuple(l))]+=v
for n,N,l,p,v in json.load(open(R+'refined_H_n12.json')):
    H[(2*(n-1)-(N+2*p),N+2*p,(N,)+tuple(l))]+=v
print("mine",len(A),"stored poles",len(B),"stored module",len(H),"mine==poles",A==dict(B),"mine==module",A==dict(H),"min",min(A.values()))
print("classes n<=12 with E>6:",[(tuple(x/2 for x in L),"nu",nu/2,"E",e/2,"n",(e+nu)//2+1,"A",c) for (e,nu,L),c in sorted(A.items()) if e>12])
def dim(L):
    r=(8,6,4,2,0); a=[x+y for x,y in zip(L,r)]; n=d=1
    for i in range(5):
        for j in range(i+1,5): n*=a[i]**2-a[j]**2; d*=r[i]**2-r[j]**2
    return n//d
for n0 in (5,6,7,10,12):
    s=[0,0,0,0]
    for (e,nu,L),c in A.items():
        n=(e+nu)//2+1
        if n!=n0: continue
        N=L[0]; ext=L[0]+L[1]+L[2]+L[3]-L[4]
        cov = 2*n<=3*N+6 or nu-N<=4 or (nu==ext and L[3]==L[4]) or (nu==ext and L[3]==L[4]+2)
        s[0]+=c; s[1]+=c*dim(L)
        if cov: s[2]+=c; s[3]+=c*dim(L)
    print("n",n0,"mult",s[0],"dim",s[1],"covered %.3f %.4f"%(s[2]/s[0],s[3]/s[1]))
json.dump([[*k[:2],list(k[2]),c] for k,c in sorted(A.items())],open(sys.argv[1],'w'))
