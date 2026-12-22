# basic g-forms on arcs of C^{3|2}: polynomials in P^i_n (odd,n>=1), X_C,n (even,n>=1) over x^i_n (even,n>=1), Y_C,n (odd,n>=2); killed by L_j (j>=1), iota_j (j>=0). total per torus weight against T_g
import sys,itertools,time,ctypes
import numpy as np
from collections import defaultdict
w=tuple(map(int,sys.argv[1:6])); Q=int(sys.argv[6]); TB=float(sys.argv[7]); sys.argv=['x','2','30']
import onerel_allg as ag
from kappa_module import _lib
P=1048573; lib=_lib(); g=(w[3]+w[4])//2
T={i:int(c) for i,c in enumerate(ag.T(w)) if c}
# types 0-2: x/P ; 3,4: Y_4,Y_5 / X
def mono(b,t,lev):           # b: background numbers, t: tangent numbers
    sp=[('b',i,k) for i,k in enumerate(b)]+[('t',i,k) for i,k in enumerate(t)]; out=[]
    def rec(i,left,ev,od):
        if i==len(sp):
            if left==0: out.append((tuple(sorted(ev)),tuple(sorted(od))))
            return
        K,s,k=sp[i]; odd=(K=='b')==(s>2); mn=2 if K=='b' and s>2 else 1
        def ms(k,lo,l):
            if k==0: yield (); return
            for n in range(lo,l//k+1 if not odd else l+1):
                if n>l: break
                for r in ms(k-1,n+1 if odd else n,l-n): yield (n,)+r
        for m in ms(k,mn,left):
            f=[(K,s,n) for n in m]; rec(i+1,left-sum(m),ev if odd else ev+f,od+f if odd else od)
    rec(0,lev,[],[]); return out
def act(m,op,j):
    ev,od=m; o=defaultdict(int)
    def im(f):
        K,s,n=f; r=n-j
        if op=='L': return None if r<(2 if K=='b' and s>2 else 1) else ((K,s,r),n)
        return None if K=='b' or r<(2 if s>2 else 1) else (('b',s,r),n)
    isodd=lambda f:(f[0]=='b')==(f[1]>2)
    for i,f in enumerate(ev):
        if i and ev[i-1]==f: continue
        q=im(f)
        if not q: continue
        c=ev.count(f)*q[1]; rest=ev[:i]+ev[i+1:]
        if isodd(q[0]):
            if q[0] in od: continue
            o[(rest,tuple(sorted(od+(q[0],))))]+=c*(-1)**sum(1 for y in od if y<q[0])
        else: o[(tuple(sorted(rest+(q[0],))),od)]+=c
    for i,f in enumerate(od):
        q=im(f)
        if not q: continue
        rest=od[:i]+od[i+1:]; c=q[1]*(-1)**i
        if isodd(q[0]):
            if q[0] in rest: continue
            o[(ev,tuple(sorted(rest+(q[0],))))]+=c*(-1)**sum(1 for y in rest if y<q[0])
        else: o[(tuple(sorted(ev+(q[0],))),rest)]+=c
    return o
def count(c,lev):
    B=[]
    for t in itertools.product(*[range(min(g,x)+1) for x in c]):
        if sum(t)==g: B+=mono(tuple(a-b for a,b in zip(c,t)),t,lev)
    if not B: return 0
    rows={}
    for i,m in enumerate(B):
        for op,j0 in (('L',1),('I',0)):
            for j in range(j0,lev):
                for k,v in act(m,op,j).items():
                    if v%P: rows.setdefault((op,j,k),[]).append((i,v%P))
    R=sorted(rows.values(),key=len)
    if not R: return len(B)
    ptr=np.cumsum([0]+[len(r) for r in R]).astype(np.int64); idx=np.array([i for r in R for i,_ in r],dtype=np.int32); val=np.array([v for r in R for _,v in r],dtype=np.int64)
    o=(ctypes.c_int*2)(); q=lambda z:z.ctypes.data_as(ctypes.c_void_p); lib.rank2(len(R),len(R),len(B),q(ptr),q(idx),q(val),ctypes.c_int64(P),o); return len(B)-o[1]
v=[w[i]+g for i in range(3)]; d=w[4]-g; cs=[]
for b in range(abs(d),max(v)+1):
    if (b-d)%2 or any((x-b)%2 or x<b for x in v): continue
    cs.append(tuple((x-b)//2 for x in v)+((b+d)//2,(b-d)//2))
t0=time.time(); row=[]
for lev in range(max(1,min(T)-1),min(max(T)+2,Q+1)):
    if time.time()-t0>TB: break
    row.append((lev,sum(count(c,lev) for c in cs),T.get(lev,0)))
print("w",tuple(x/2 for x in w),"g",g,"contents",cs,"(level, basic g-forms, T_g)",row,"equal",all(a==b for _,a,b in row),"last level of T_g",max(T),f"{time.time()-t0:.0f}s",flush=True)
