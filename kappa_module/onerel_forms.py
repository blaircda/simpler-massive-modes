"""PROOF_ONEREL.md sec. 2-3: basic one-forms on arcs of C^{3|2}, counted by linear algebra mod p, per content and level, against D(c) of onerel_formula.py.
Tangent fields P^i (odd, modes>=1), X^B (even, modes>=1); background x^i (even, n>=1), Y_B (odd, n>=2).  Conditions: Lie derivatives L_j (j>=1), contractions iota_j (j>=0): P^i_n -> n x^i_(n-j), X^B_n -> n Y_(B,n-j).
Control: iota_0 not imposed (for b4=b5=0 this adds exactly M(c), the differentials of the invariant functions).   Usage: onerel_forms.py seconds content [...]   (content n1n2n3b4b5 as five digits)"""
import sys,time
from collections import defaultdict
from onerel_formula import D,M
P=1048573
def rank(rows):
    piv={}
    for x in rows:
        x={k:v%P for k,v in x.items() if v%P}
        while x:
            k=min(x)
            if k in piv:
                c=x[k]
                for a,v in piv[k].items():
                    n=(x.get(a,0)-c*v)%P
                    if n: x[a]=n
                    else: x.pop(a,None)
            else: iv=pow(x[k],P-2,P); piv[k]={a:v*iv%P for a,v in x.items()}; break
    return len(piv)
def subsets(cnt,mn,distinct,lev):      # cnt modes >=mn total <=lev
    def rec(k,lo,left):
        if k==0: yield (); return
        for n in range(lo,left+1):
            if n*k>left: break
            for r in rec(k-1,n+1 if distinct else n,left-n): yield (n,)+r
    yield from rec(cnt,mn,lev)
def basis(c,lev):                       # c=(n1,n2,n3,b4,b5) total content, one field tangent
    out=[]
    for m in range(5):
        if c[m]==0: continue
        d=list(c); d[m]-=1
        def rec(i,left,acc):
            if i==5:
                if left>=1: out.append((tuple(acc),(m,left)))
                return
            for s in subsets(d[i],1 if i<3 else 2,i>=3,left-1): rec(i+1,left-sum(s),acc+[s])
        rec(0,lev,[])
    return out
def put(lst,n,odd):                     # insert mode n at front of odd list -> sorted, sign ; even: sorted
    if odd:
        if n in lst: return None
        p=sum(1 for z in lst if z<n); return tuple(sorted(lst+(n,))),(-1)**p
    return tuple(sorted(lst+(n,))),1
def L(mono,j):
    bg,(m,n)=mono; o=defaultdict(int); mn=lambda i:1 if i<3 else 2
    if n-j>=1: o[(bg,(m,n-j))]+=n
    for i in range(5):
        for a,z in enumerate(bg[i]):
            if a and i<3 and bg[i][a-1]==z: continue
            mult=bg[i].count(z) if i<3 else 1
            if z-j<mn(i): continue
            rest=bg[i][:a]+bg[i][a+1:]; r=put(rest,z-j,i>=3)
            if r is None: continue
            s=r[1]*((-1)**a if i>=3 else 1)
            o[(bg[:i]+(r[0],)+bg[i+1:],(m,n))]+=s*z*mult
    return o
def iota(mono,j):                       # tangent field written in front; replaced by background field in front, then sorted among Y4,Y5 (Y4 before Y5)
    bg,(m,n)=mono; z=n-j
    if z<(1 if m<3 else 2): return {}
    r=put(bg[m],z,m>=3)
    if r is None: return {}
    s=r[1]*((-1)**len(bg[3]) if m==4 else 1)
    return {bg[:m]+(r[0],)+bg[m+1:]:s*n}
def count(c,lev):               # (all conditions, without iota_0)
    B=basis(c,lev); rows=[]
    for b in B:
        r={}
        for j in range(1,lev):
            for k,v in L(b,j).items():
                if v: r[(0,j,k)]=v
        for j in range(0,lev):
            for k,v in iota(b,j).items(): r[(1,j,k)]=v
        rows.append(r)
    return len(B)-rank(rows),len(B)-rank([{k:v for k,v in r.items() if k[:2]!=(1,0)} for r in rows])
if __name__=="__main__":
    TB=float(sys.argv[1]); t0=time.time(); tot=bad=tot2=0; skip=[]; mis=0
    for c in [tuple(map(int,x)) for x in sys.argv[2:]]:
        f,m=D(c),M(c); ok=True; mx=max(list(f)+list(m))+1
        for l in range(1,mx+1):
            if time.time()-t0>TB: skip.append((c,l)); continue
            a,b=count(c,l); ok&=a==f.get(l,0); mis+=a!=b; tot2+=1
            if c[3]+c[4]==0: ok&=b==a+m.get(l,0)
        tot+=1; bad+=not ok
    print(f"contents {tot} ({' '.join(sys.argv[2:])}): wrong {bad}; control differs at {mis} of {tot2} levels; not computed (time) {skip}  {time.time()-t0:.0f}s")
