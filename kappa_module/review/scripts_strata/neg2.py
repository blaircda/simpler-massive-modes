from h1b2 import pieces
from st import *
T=run("strata",2,14)
for nu2 in range(1,15):
    for D2 in range(12,27):
        q2=D2+2*nu2
        if q2%2: continue
        c=clean(chi(2,T,q2,nu2)); b={L:v for L,v in c.items() if v<0}
        if b:
            # pieces from the same table
            out=defaultdict(lambda:[0]*9)
            for v,l,m in T.get(D2,[]):
                N2=nu2-2*v
                if (N2-l[0])%2: continue
                r=bott(N2,l)
                if r and r[1] in b:
                    x=N2+8; f=[l[0]+6,l[1]+4,l[2]+2,l[3]]; n=sum(abs(y)>abs(x) for y in f); out[r[1]][n if x>=0 else 8-n]+=m
            for L in b: print("nu",nu2/2,"D",D2/2,"q",q2/2,"n",q2//2+1,"E",(q2-nu2)/2,"Lambda",tuple(x/2 for x in L),"chi2",b[L],"pieces by degree",out[L])
