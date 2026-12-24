import json,sys
from collections import defaultdict
from fractions import Fraction as F
rho=(8,6,4,2,0)
def dim(L):
    a=[l+r for l,r in zip(L,rho)]; num=den=1
    for i in range(5):
        for j in range(i+1,5):
            num*=(a[i]**2-a[j]**2); den*=(rho[i]**2-rho[j]**2)
    return num//den
data=json.load(open(sys.argv[1]))
T=defaultdict(lambda: defaultdict(lambda:[0,0,0]))
neg=0; edge=defaultdict(lambda: defaultdict(lambda:[0,0]))
gapd=defaultdict(lambda: defaultdict(int))
for n,N,l,p,v in data:
    if l[0]>N or (l[0]-N)%2: continue
    if v<0: neg+=1; print("NEG",n,N,l,p,v)
    L=(N,)+tuple(l); d=dim(L)*v
    nu2=N+2*p
    gap=nu2-(L[0]+L[1]+L[2]+L[3]-L[4])
    g=(L[3]-L[4])//2
    rng = 2*n<=3*N+6
    P2 = p<=2
    CD = gap==0 and g<=1
    sec = gap==0
    cov={'range':rng,'P2':P2,'C/D':CD,'any':rng or P2 or CD,'sector(any g)':sec,'any+sector':rng or P2 or sec,'all':True}
    for k,b in cov.items():
        if b:
            t=T[n][k]; t[0]+=1; t[1]+=v; t[2]+=d
    gapd[n][gap//2]+=v
    if N<=1:
        for k in ('any','any+sector','all'):
            if cov[k]: edge[(n,L)][k][0]+=v
print("negatives on dominant weights",neg)
keys=['range','P2','C/D','any','sector(any g)','any+sector']
print("fractions: multiplicity | dimension")
for n in sorted(T):
    a=T[n]['all']
    print(n,"mult",a[1],"dim",a[2],"  ".join(f"{k}: {T[n][k][1]/a[1]:.3f}|{T[n][k][2]/a[2]:.4f}" for k in keys))
print("edge classes: covered / any+sector / total")
for (n,L),e in sorted(edge.items(), key=lambda x:(x[0][1],x[0][0])):
    if n>=5: print(n,tuple(F(x,2).__str__() for x in L), e['any'][0],e['any+sector'][0],e['all'][0])
print("share of multiplicity by gap nu-<Lam,(1,1,1,1,-1)>")
for n in sorted(gapd):
    s=sum(gapd[n].values()); print(n,{k:round(v/s,3) for k,v in sorted(gapd[n].items())})
