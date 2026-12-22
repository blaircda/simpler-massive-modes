"""does the formula of Thm C count free words in nabla_1..3 (even), chi^4,5 (odd) with n-1 = #nabla + 2#chi + maj (graded: descent also at equal odd neighbours)?
brute force over words, then gl3 x gl2 highest-weight extraction, for several letter orders. own code. usage words.py NU2"""
import sys,itertools
from collections import defaultdict
from myform import thmC
N=int(sys.argv[1])
def words(cont):
    def go(c,pre):
        if not any(c): yield pre; return
        for i in range(5):
            if c[i]:
                d=list(c); d[i]-=1; yield from go(d,pre+(i,))
    return go(list(cont),())
from functools import lru_cache
def test(order):
    pos={a:i for i,a in enumerate(order)}
    @lru_cache(None)
    def W(w1,w2,w3,s):
        o=defaultdict(int)
        for b in range(abs(s),min(w1,w2,w3)+1,2):
            if (w1-b)%2 or (w2-b)%2 or (w3-b)%2: continue
            c=((w1-b)//2,(w2-b)//2,(w3-b)//2,(b+s)//2,(b-s)//2)
            for u in words(c):
                mj=sum(i+1 for i in range(len(u)-1) if pos[u[i]]>pos[u[i+1]] or (u[i]==u[i+1] and u[i]>2)); o[mj+sum(c)+b]+=1
        return dict(o)
    bad=n=0
    for nu2 in range(1,N+1):
        for l1 in range(nu2+1):
            for l2 in range(min(l1,nu2-l1)+1):
                l3=nu2-l1-l2
                if l3>l2 or (l1-l2)%2 or (l1-l3)%2: continue
                for m in range(l3%2,l3+1,2):
                    o=defaultdict(int)
                    for p in itertools.permutations(range(3)):
                        sg=1
                        for i in range(3):
                            for j in range(i): sg*=-1 if p[j]>p[i] else 1
                        r=(4,2,0); L=(l1,l2,l3); w=[L[i]+r[i]-r[p[i]] for i in range(3)]
                        if min(w)<0: continue
                        for s2,sz in ((m,1),(m+2,-1)):
                            for e,c in W(*w,s2).items(): o[e]+=sg*sz*c
                    o={k:v for k,v in o.items() if v}; n+=1; bad+=o!=thmC(l1,l2,l3,m)
    return n,bad
for order in ((0,1,2,3,4),(3,4,0,1,2),(2,3,0,4,1)): print("order",order,"irreps, wrong:",test(order))
