"""controls for Theorem C against the pole sum, nu<=6: the author's mirror control compares with an empty entry; here the formula itself is changed. own code"""
import sys
from collections import defaultdict
sys.argv=['x','12','30']
import sym_match as sm
from myform import pmul,gbin,fmaj,conj,thmC
A=defaultdict(dict)
for (n2,L,m),v in sm.pole_side().items(): A[(n2,L)][m]=v
def var(l1,l2,l3,m,wc=2,tr=True,shuf=True,bmin=None):
    out=defaultdict(int)
    for b in range(m,l3+1,2):
        al=tuple((x-b)//2 for x in (l1,l2,l3)); a=sum(al); be=((b+m)//2,(b-m)//2); be=conj(be) if tr else tuple(x for x in be if x)
        t=pmul(fmaj(al),fmaj(be))
        t=pmul(t,gbin(a+b,b) if shuf else {0:sum(gbin(a+b,b).values())})
        if bmin is not None and b>bmin+m: continue
        for e,c in t.items(): out[e+a+wc*b]+=c
    return {k:v for k,v in out.items() if v}
fam=[(l1,l2,n-l1-l2,m,n) for n in range(1,13) for l1 in range(n+1) for l2 in range(min(l1,n-l1)+1) if n-l1-l2<=l2 and (l1-l2)%2==0 and (l1-n+l1+l2)%2==0 for m in range((n-l1-l2)%2,n-l1-l2+1,2)]
fer=[x for x in fam if x[2]>0]
print("irreps",len(fam),"with l3>0:",len(fer),"; mirror entries present in the pole sum:",sum((n,(l1,l2,l3,m,-m)) in A for l1,l2,l3,m,n in fam if m))
for name,kw in (("theorem",{}),("chi weight 1",{'wc':1}),("chi weight 3",{'wc':3}),("beta not transposed",{'tr':False}),("no q in shuffle",{'shuf':False}),("only smallest b",{'bmin':0})):
    bad=[x for x in fer if var(*x[:4],**kw)!=A.get((x[4],(x[0],x[1],x[2],x[3],x[3])),{})]
    print(f"{name}: wrong {len(bad)} of {len(fer)}")
