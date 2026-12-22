"""PROOF_ONEREL.md: the word counts.  c=(n1,n2,n3,b4,b5): content = number of letters nabla_1..3, chi^4, chi^5 (or of fields x^1..3, Y_4, Y_5).
 M(c)  = q^(N+b+b4(b4-1)/2+b5(b5-1)/2) [N]!/prod[c_s]!            number of g=0 invariants (PROOF_HOOK.md sec. 3), N=sum c, b=b4+b5
 D(c)  = ( q sum_s M(c-e_s) - M(c) )/(1-q)                          basic one-forms of content c (Prop. 3)
 T1(w) = sum of D(c) over all c of weight w,   weight(c) = S + sum n_i e_i + sum b_B (h - e_B), h=(1/2)^5, S=(-1/2,-1/2,-1/2,1/2,1/2)
 R1(w) = the same number written with the algebra: words with one g=1 letter, minus sum_r (q^3[r+2]-q^(2r+5)) M_r(w-h)
All weights doubled.  Usage: onerel_formula.py identity NMAX | poles NU2 Q"""
import sys,itertools
from collections import defaultdict
from functools import lru_cache
from hook_formula import pm,pd,fact
@lru_cache(None)
def multi(ms):
    t=fact(sum(ms))
    for m in ms: t=pd(t,fact(m))
    return tuple(t)
def M(c):
    if min(c)<0: return {}
    sh=sum(c)+sum(c[3:])+sum(x*(x-1)//2 for x in c[3:]); return {i+sh:v for i,v in enumerate(multi(tuple(sorted(x for x in c if x)))) if v}
E=[tuple(int(i==j) for i in range(5)) for j in range(5)]; sub=lambda c,*es:tuple(x-sum(e[i] for e in es) for i,x in enumerate(c))
def acc(o,p,shifts,sg=1):
    for k,v in p.items():
        for s in shifts: o[k+s]+=sg*v
def clean(o): return {k:v for k,v in sorted(o.items()) if v}
@lru_cache(None)
def D(c):
    o=defaultdict(int)
    for s in range(5): acc(o,M(sub(c,E[s])),[1])
    acc(o,M(c),[0],-1)
    r={}; run=0
    for k in range(min(o,default=0),max(o,default=-1)+1):         # division by 1-q must be exact
        run+=o.get(k,0)
        if run: r[k]=run
    assert run==0,('not divisible',c)
    return r
def contents(w,kind):              # kind 1: weight S+c ; kind 0: weight c (g=0)
    v=[w[0]+1,w[1]+1,w[2]+1,w[3]-1,w[4]-1] if kind else list(w)
    d=v[4]-v[3]                    # doubled: weight of Y_4 is (1,1,1,-1,1), of Y_5 (1,1,1,1,-1)
    if v[3]+v[4] or d%2: return []
    d//=2; o=[]                    # b4-b5=d
    for b in range(abs(d),max(v)+1):
        if (b-d)%2 or any((v[i]-b)%2 or v[i]-b<0 for i in range(3)): continue
        o.append(((v[0]-b)//2,(v[1]-b)//2,(v[2]-b)//2,(b+d)//2,(b-d)//2))
    return o
def T1(w):
    o=defaultdict(int)
    for c in contents(w,1): acc(o,D(c),[0])
    return clean(o)
def T0(w):
    o=defaultdict(int)
    for c in contents(w,0): acc(o,M(c),[0])
    return clean(o)
def R1(w):
    o=defaultdict(int); m=lambda a:tuple(x-y for x,y in zip(w,a))
    for B in (3,4):
        for c in contents(m([2*x for x in E[B]]),0): acc(o,M(c),range(1,sum(c)+2))
    for i in range(3):
        for c in contents(m([1-2*x for x in E[i]]),0): acc(o,M(c),range(2,sum(c)+3))
    for c in contents(m([1]*5),0): r=sum(c); acc(o,M(c),range(3,r+5),-1); acc(o,M(c),[2*r+5])
    return clean(o)
PERM=[]
for p in itertools.permutations(range(5)):
    s=1
    for i in range(5):
        for j in range(i): s*=-1 if p[j]>p[i] else 1
    PERM.append((s,p))
def hw(w,T1=T1):                   # multiplicity series of the gl_5 highest weight w with w4+w5=1 (doubled 2)
    o=defaultdict(int); RHO=(8,6,4,2,0)
    for s,p in PERM:
        v=tuple(w[i]+RHO[i]-RHO[p[i]] for i in range(5)); g=v[3]+v[4]
        if g==2: acc(o,T1(v),[0],s)
        elif g==0: acc(o,T0(v),[0],s)
    return clean(o)
if __name__=="__main__":
    if sys.argv[1]=='identity':
        X=int(sys.argv[2]); n=bad=neg=0; seen=set()
        for c in itertools.product(range(X+1),repeat=5):
            if sum(c)>X or sum(c)==0: continue
            w=(2*c[0]-1+c[3]+c[4],2*c[1]-1+c[3]+c[4],2*c[2]-1+c[3]+c[4],1-c[3]+c[4],1+c[3]-c[4])
            if w in seen: continue
            seen.add(w); a,b=T1(w),R1(w); n+=1; bad+=a!=b; neg+=any(v<0 for v in a.values())
        print(f"T1 = R1 (one-forms = algebra with one relation), all torus weights with N<={X}: {n}, wrong {bad}, with a negative coefficient {neg}")
    else:
        from onerel_pole import mults
        NU2,Q=int(sys.argv[2]),int(sys.argv[3]); R=mults(NU2,Q); n=bad=0; ctl=[0,0]
        def noiota(w):              # control 1: M(c) not subtracted at its lowest order (adds M(c))
            o=defaultdict(int,T1(w))
            for c in contents(w,1): acc(o,M(c),[0])
            return clean(o)
        def norel(w):               # control 2: relation counted by plain insertion q^3[r+1]
            o=defaultdict(int,R1(w))
            for c in contents(tuple(x-1 for x in w),0): r=sum(c); acc(o,M(c),[r+4]); acc(o,M(c),[2*r+5],-1)
            return clean(o)
        for w in R:
            if w[3]+w[4]!=2: continue
            n+=1; bad+=hw(w)!=R[w]; ctl[0]+=hw(w,noiota)!=R[w]; ctl[1]+=hw(w,norel)!=R[w]
        print(f"g=1 irreps nu<={NU2/2:g}, n-1<={Q}: {n}; pole sum differs from the count in {bad}; controls (M(c) added to D(c); relation inserted like a letter) wrong in {ctl}; largest n {max(max(R[w]) for w in R if w[3]+w[4]==2)+1}")
