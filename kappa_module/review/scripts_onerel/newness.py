"""referee (7): for the g=1 irreps, last non-zero level n against the range theorem 3N+3 and the P2 case; also dim U_1 = total, i.e. Conjecture S count"""
from poles import *
setQ(60); n=new=0; none=[]
for NU in range(1,15):
    for w in irreps(NU,1):
        f=thmD(w); top=max(f)+1; N=w[0]/2; p=(sum(w)-w[0])/2; n+=1; nw=[(k+1,v) for k,v in f.items() if k+1>3*N+3]
        lab='P2' if p==2 else 'new' if nw else 'NOTHING NEW'
        new+=p>2
        if p>2 and not nw: none.append(w)
        print(tuple(x/2 for x in w),f"p={p:g} levels {min(f)+1}..{top} range thm to {3*N+3:g}: non-zero entries beyond {sum(v for _,v in nw)} of {sum(f.values())} {lab}")
print(n,"irreps,",new,"with p>2; of these without any non-zero level beyond 3N+3:",len(none))
