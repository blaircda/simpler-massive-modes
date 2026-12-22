"""Theorem B' with S_a x S_b character: invariants of every Young subgroup of S_a x S_b in C[t]/Delta_pi(...), own code.
expected graded dim = q-multinomial (q)_r/prod (q)_{parts}. usage: twB.py a b [maxparts-filter minimal largest orbit]"""
import sys,itertools,time
from la import rank
a,b=int(sys.argv[1]),int(sys.argv[2]); r=a+b; lim=int(sys.argv[3]) if len(sys.argv)>3 else 10**9; t0=time.time()
def parts(n,m=None):
    m=n if m is None else m
    if n==0: yield (); return
    for k in range(min(n,m),0,-1):
        for p in parts(n-k,k): yield (k,)+p
def qm(ps):
    # q-multinomial by polynomial division
    def fac(n):
        o=[1]
        for i in range(1,n+1):
            q=[0]*(len(o)+i-1)
            for x,c in enumerate(o):
                for y in range(i): q[x+y]+=c
            o=q
        return o
    n=fac(sum(ps))
    for p in ps:
        for i in range(1,p+1):
            q=n[:]; out=[0]*(len(n)-i+1); d=[1]*i
            for k in range(len(out)-1,-1,-1):
                out[k]=q[k+i-1]
                for y in range(i): q[k+y]-=out[k]
            assert not any(q); n=out
    return n
def inv_monos(blocks,d):
    def go(i,d):
        if i==len(blocks):
            if d==0: yield ()
            return
        for e in range(d+1):
            for s in dec(blocks[i],e,e):
                for t in go(i+1,d-e): yield s+t
    def dec(k,e,mx):
        if k==0:
            if e==0: yield ()
            return
        for x in range(min(e,mx),-1,-1):
            if x*k<e: break
            for s in dec(k-1,e-x,x): yield (x,)+s
    return go(0,d)
wrong=n=0; skipped=0
for la_ in parts(a):
    for mu in parts(b):
        bl=la_+mu; exp=qm(bl); cuts=[0]
        for x in bl: cuts.append(cuts[-1]+x)
        can=lambda m:tuple(y for i in range(len(bl)) for y in sorted(m[cuts[i]:cuts[i+1]],reverse=True))
        got=[]; ok=True
        for d in range(len(exp)+1):
            ms=list(inv_monos(bl,d))
            if len(ms)>lim: ok=False; break
            rows=[]
            for m in ms:
                row={}
                for l in range(r):
                    for j in range(1,min(m[l],r)+1):
                        g=can(m[:l]+(m[l]-j,)+m[l+1:]); k=(j,g); row[k]=row.get(k,0)+m[l]+1+(1 if l>=a else 0)
                rows.append(row)
            got.append(len(ms)-rank(rows))
        if not ok: skipped+=1; continue
        print("  ok" if got==exp+[0] else "  BAD",la_,mu,f"{time.time()-t0:.0f}s",flush=True); n+=1; bad=got!=exp+[0]; wrong+=bad
        if bad: print("BAD",la_,mu,got,exp)
print(f"a={a} b={b}: Young subgroups tested {n}, skipped {skipped}, wrong {wrong}  {time.time()-t0:.0f}s",flush=True)
