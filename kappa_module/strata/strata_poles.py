"""Comparison step: the strata sum against the refined pole sum.
usage: strata_poles.py poles.json pos NMAX seed     nu>0, n<=NMAX
       strata_poles.py poles.json dual QLOW NULOW   nu<0, QLOW<=q<=0: strata sum = pole sum at (-3-q,-4-nu), dual character
       strata_poles.py poles.json controls NMAX     one ingredient changed at a time"""
import sys,json,random,os
from collections import defaultdict
import strata as T
rows=json.load(open(sys.argv[1])); mode=sys.argv[2]
def target(M,s,nmax):
    A=defaultdict(int); c={}
    for n,N,l,p,v in rows:
        if l[0]<=N and v and n<=nmax:
            L=(N,)+tuple(l)
            if L not in c: c[L]=M['weylD5'](L,s)
            A[(n-1,N+2*p)]=(A[(n-1,N+2*p)]+v*c[L])%M['P']
    return A,len(c)
def positive(M,NM,seed):
    random.seed(seed); P=M['P']; s=[random.randrange(2,P) for _ in range(5)]; A,nl=target(M,s,NM); S=[]
    for k in range(1,NM+2):
        off=M['series'](k,s[:4],s[4],0)[0]
        if off<=2*NM: S.append(M['Strata'](s,k,2*NM+4))
    bad=[]; tot=nz=0; used=defaultdict(int)
    for q in range(NM):
        for nu2 in range(1,2*q+1):
            v=[x.val(2*q-x.k*nu2,nu2) for x in S]; tot+=1; a=A.get((q,nu2),0); nz+=a!=0
            used[max([x.k for x,y in zip(S,v) if y] or [0])]+=1
            if sum(v)%P!=a: bad.append((q+1,nu2/2))
    return tot,nz,bad,dict(sorted(used.items())),nl
if mode=='pos':
    tot,nz,bad,used,nl=positive(vars(T),int(sys.argv[3]),int(sys.argv[4]))
    print(f"nu>0, n<={sys.argv[3]}: cells (n,nu) {tot}, non-zero {nz} ({nl} irreps in all), mismatches {len(bad)} {bad[:3]}; cells by highest stratum that contributes {used}")
elif mode=='dual':
    QL,LO=int(sys.argv[3]),int(sys.argv[4]); P=T.P; random.seed(3); s=[random.randrange(2,P) for _ in range(5)]
    A,_=target(vars(T),[T.inv(x) for x in s],-2-QL); S=[]
    for k in range(1,60):
        if T.series(k,s[:4],s[4],0)[0]<=-2*k*LO: S.append(T.Strata(s,k,-2*k*LO))
        elif k>3: break
    tot=nz=0; bad=[]
    for q in range(QL,1):
        for nu2 in range(2*LO,0):
            v=sum(x.val(2*q-x.k*nu2,nu2) for x in S)%P; a=A.get((-3-q,-8-nu2),0); tot+=1; nz+=a!=0
            if v!=a: bad.append((q,nu2/2))
    print(f"nu<0: cells (q,nu) {tot}, dual entries non-zero {nz}, mismatches {len(bad)} {bad[:3]}, strata used 1..{S[-1].k}")
else:
    src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'strata.py')).read()
    V={"unchanged":[],"window chirality c->s":[("for v in C: num.append((P-v,k-2*m))","for v in S: num.append((P-v,k-2*m))")],
     "8v+8c at even k":[("(sum(V)+sum(S))","(sum(V)+sum(C))")],"no q^floor(k/2)":[("2*(k-1+k//2)","2*(k-1)")],
     "numerator without nu^2":[("a=n*n%P; e=2*m-4*k\n        ai=inv(a); c=c*(P-a)%P; off+=e; num.append((ai,-e))","num.append((1,2*m))")],
     "sign (-1)^(k-1) dropped":[("if k%2==0: c=P-c\n","")]}
    for name,ed in V.items():
        x=src
        for a,b in ed: assert x.count(a)==1; x=x.replace(a,b)
        M={}; exec(compile(x,name,'exec'),M); tot,nz,bad,_,_=positive(M,int(sys.argv[3]),4)
        print(f"control, {name}: {len(bad)} of {tot} cells fail; first {bad[:1]}",flush=True)
