from st import *
def pieces(k,q2,nu2):
    T=run("strata",k,q2-k*nu2-m2(k)); out=defaultdict(lambda:[0]*9)
    for v,l,m in T.get(q2-k*nu2,[]):
        N2=nu2-2*v
        if (N2-l[0])%2: continue
        r=bott(N2,l)
        if not r: continue
        x=N2+8; f=[l[0]+6,l[1]+4,l[2]+2,l[3]]; n=sum(abs(y)>abs(x) for y in f); i=n if x>=0 else 8-n
        assert m>0; out[r[1]][i]+=m
    return out
if __name__=="__main__":
  for E2,nu2 in ((9,-7),(11,-5),(10,-6)):
      p=pieces(2,E2+nu2,nu2); print(E2/2,nu2/2,[(tuple(x/2 for x in L),c) for L,c in p.items() if sum((-1)**i*y for i,y in enumerate(c))<0])
