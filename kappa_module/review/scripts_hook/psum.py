"""sec. 5 with own code, no use of the author's scripts.
 I. identity as Laurent polynomials in q^(1/2),u2,u3,z (exact, integers), j<=J.  y2=u2^2,y3=u3^2, Y=u2 u3, w=u2/u3
 E. extremal k-sum -> gl3 x gl2 highest weight multiplicities, summed over all k, against thmC for every Lam (incl. l3=m, m=0) with nu<=NU
usage: psum.py I J | E NU2"""
import sys,time
from collections import defaultdict
t0=time.time()
def mul(p,q,cap=None):
    o=defaultdict(int)
    for a,x in p.items():
        for b,y in q.items():
            k=tuple(u+v for u,v in zip(a,b))
            if cap and not cap(k): continue
            o[k]+=x*y
    return {k:v for k,v in o.items() if v}
def add(p,q,c=1):
    o=dict(p)
    for k,v in q.items():
        o[k]=o.get(k,0)+c*v
        if not o[k]: del o[k]
    return o
if sys.argv[1]=='I':
    # exponents (2*q, u2, u3, z)
    one={(0,0,0,0):1}
    def fac(c,k): return {(0,0,0,0):1,k:c} if k!=(0,0,0,0) else ({(0,0,0,0):1+c} if 1+c else {})
    def gb(n,k):
        r=[[{0:1}]]
        T={(0,0):{0:1}}
        for a in range(n+1):
            for b in range(a+1):
                if b==0 or b==a: T[a,b]={0:1}; continue
                o=defaultdict(int)
                for e,c in T[a-1,b-1].items(): o[e]+=c
                for e,c in T[a-1,b].items(): o[e+b]+=c
                T[a,b]=dict(o)
        return T[n,k]
    for j in range(int(sys.argv[2])+1):
        L={}
        for s in range(j+1):
            # (q^-j)_s/(q)_s = (-1)^s q^(s(s-1)/2 - js) [j,s]
            t={(2*(e+s*(s-1)//2-j*s+s)+j*(j+1),0,0,0):(-1)**s*c for e,c in gb(j,s).items()}
            for i in range(s): t=mul(mul(t,fac(-1,(2+2*i,2,0,0))),fac(-1,(2+2*i,0,2,0)))
            for i in range(s,j): t=mul(mul(t,fac(1,(3-j+2*i,1,1,1))),fac(1,(3-j+2*i,1,1,-1)))
            L=add(L,t)
        k=j+1; R={(2*j+2*(k//2),0,0,0):1}
        i=1
        while 2*i<k:
            x=k-2*i; R=mul(R,{(2*x,2,2,0):1})          # q^(2(k/2-i)) y2 y3
            for a in (1,-1):
                for b in (1,-1): R=mul(R,fac(1,(x,a,-a,b)))
            i+=1
        if k%2==0: R=mul(R,{(0,2,0,0):1,(0,0,2,0):1,(0,1,1,1):1,(0,1,1,-1):1})
        print(f"j={j} k={k}: identity {L==R}, terms {len(R)}  {time.time()-t0:.0f}s",flush=True)
else:
    from myform import thmC
    NU2=int(sys.argv[2])
    # F_k extremal as series in q (exact, to order QM) for coefficient of y2^(l2) y3^(l3) z^(2m): weights doubled in y, exponent z = b4-b5
    def run(l1,l2,l3,m,QM):
        # total: sum_k (-1)^j q^((j+1)l1 + j + [k/2]) /(q)_j * F_k ; level e=n-1 = l1/2.. ; all q exponents doubled
        tot=defaultdict(int)
        for k in range(1,(l2+l3)//2+2):
            j=k-1; base=(j+1)*l1+2*j+2*(k//2)          # doubled
            if base>2*QM: break
            cap=lambda x:x[0]<=2*QM-base and x[1]<=l2+2 and x[2]<=l3 and x[1]>=0 and x[2]>=0
            # polys keys (2q, 2*y2 weight, 2*y3 weight, z)
            W={(0,0,0,0):1}
            i=1
            while 2*i<k:
                x=k-2*i; W=mul(W,{(2*x,2,2,0):1})
                for a in (1,-1):
                    for b in (1,-1): W=mul(W,{(0,0,0,0):1,(x,a,-a,b):1})
                i+=1
            if k%2==0: W=mul(W,{(0,2,0,0):1,(0,0,2,0):1,(0,1,1,1):1,(0,1,1,-1):1})
            F={x:c for x,c in W.items() if cap(x)}
            for a in (1,-1):                             # fermions nu q^(k/2+i) weight Y z^+-1
                i=1
                while k+2*i<=2*QM-base:
                    F=mul(F,{(0,0,0,0):1,(k+2*i,1,1,a):1},cap); i+=1
            def geom(F,st):
                o=defaultdict(int)
                for x in sorted(F,key=lambda t:t):
                    o[x]+=F[x]
                # multiply by 1/(1-st)
                out={}
                for x in sorted(set(o),key=lambda t:(t[1]+t[2],t)):
                    pass
                cur=dict(o); res=dict(o)
                while cur:
                    nx={}
                    for x,c in cur.items():
                        y=tuple(u+v for u,v in zip(x,st))
                        if cap(y): nx[y]=c
                    for y,c in nx.items():
                        res[y]=res.get(y,0)+c
                    cur=nx
                return {a:b for a,b in res.items() if b}
            i=1
            while 2*i<=2*QM-base:
                if i!=k: F=geom(F,(2*i,2,0,0)); F=geom(F,(2*i,0,2,0))
                i+=1
            for i in range(1,j+1): F=geom(F,(2*i,0,0,0))
            # gl2(e2-e3) x gl2(e4+e5) highest weights: coefficient at (l2,l3;2m) - (l2+2,l3-2) and z^(2m)-z^(2m+2)
            for x,c in F.items():
                s=0
                if (x[1],x[2])==(l2,l3): s=1
                elif (x[1],x[2])==(l2+2,l3-2): s=-1
                if not s: continue
                if x[3]==m: pass                          # b4-b5=2m -> in doubled weights m
                elif x[3]==m+2: s=-s
                else: continue
                tot[x[0]+base]+=(-1)**j*s*c
        o={}
        for e,c in tot.items():
            if c: assert e%2==0,(e,c); o[e//2]=c
        return o
    n=bad=0; edge=0
    for nu2 in range(1,NU2+1):
        for l1 in range(nu2+1):
            for l2 in range(min(l1,nu2-l1)+1):
                l3=nu2-l1-l2
                if l3>l2 or (l1-l2)%2 or (l1-l3)%2: continue
                for m in range(l3%2,l3+1,2):
                    f=thmC(l1,l2,l3,m); g=run(l1,l2,l3,m,max(f)+3); n+=1; edge+=(l3==m or m==0)
                    if f!=g: bad+=1; print("BAD",(l1,l2,l3,m),f,g)
        print(f"nu={nu2/2:g} done: {n} irreps so far ({edge} with l3=m or m=0), wrong {bad}  {time.time()-t0:.0f}s",flush=True)
