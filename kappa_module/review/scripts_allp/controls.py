"""controls for sym_match at nu<=NU2/2"""
import sys
NU2=int(sys.argv[1]); NM=sys.argv[2]; sys.argv=['x',str(NU2),NM]
import sym_match as sm
from collections import defaultdict
A=sm.pole_side()
S=defaultdict(lambda:defaultdict(int)); last=defaultdict(int); mn=0
for (a,L,d),v in A.items(): S[a][L]+=v; last[a]=max(last[a],d+1); mn=min(mn,v)
V,SP,SC,one=sm.VW,sm.SP,sm.SC,[(0,)*5]
def U(spec):
    U={0:{(0,)*5:1}}
    for n in range(1,NU2+1):
        o=defaultdict(int)
        for dg,W,c in spec:
            if n-dg in U:
                for L,m in sm.tens(U[n-dg],W).items(): o[L]+=c*m
        U[n]={L:m for L,m in o.items() if m}
    return U
base=[(2,V,1),(3,SP,1),(5,SC,-1),(6,V,-1),(8,one,1)]
C={'as claimed':base,
 'no 16 of relations':[x for x in base if x[0]!=5],
 'no 10 of relations':[x for x in base if x[0]!=6],
 'no identity':[x for x in base if x[0]!=8],
 'free on 10+16':base[:2],
 'generators flipped (chi=SC, rel SC)':[(2,V,1),(3,SC,1),(5,SC,-1),(6,V,-1),(8,one,1)],
 'relation chirality wrong (chi=SP, rel SP)':[(2,V,1),(3,SP,1),(5,SP,-1),(6,V,-1),(8,one,1)],
 'full mirror':[(2,V,1),(3,SC,1),(5,SP,-1),(6,V,-1),(8,one,1)],
 'pure YM (no chi)':[(2,V,1),(6,V,-1),(8,one,1)]}
print("last n",dict(last),"min",mn)
for k,s in C.items():
    u=U(s); res=[]
    tot=0
    for n in range(NU2+1):
        keys=set(S[n])|set(u[n]); tot+=len(keys); b=[L for L in keys if S[n].get(L,0)!=u[n].get(L,0)]
        if b: res.append((n/2,len(b)))
    print(k,": irreps",tot,"mismatches by nu:",res)
