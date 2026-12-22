"""twisted (*) on the special fibre: Nbar_m = C[t_m..t_r]/Delta_pi(span_{i>m} C[t] zeta_i) at s=t_1=..=t_{m-1}=0, and nabla-bar injective.  own code
usage starB.py r dmax"""
import sys,itertools,time
from la import rank
r,DM=int(sys.argv[1]),int(sys.argv[2]); t0=time.time()
def pmul(p,q):
    o={}
    for a,x in p.items():
        for b,y in q.items():
            k=tuple(u+v for u,v in zip(a,b)); o[k]=o.get(k,0)+x*y
    return {k:v for k,v in o.items() if v}
def monos(n,d):
    if n==1: yield (d,); return
    for i in range(d+1):
        for m in monos(n-1,d-i): yield (i,)+m
def ser(num,den1,D):   # num poly / (1-q)^den1
    o=num+[0]*(D+1)
    o=o[:D+1]
    for _ in range(den1):
        for i in range(1,D+1): o[i]+=o[i-1]
    return o
def pm(a,b):
    o=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): o[i+j]+=x*y
    return o
bad=n=0
for a in range(0,r+1):                       # pi = prod_{l>a} t_l
    for m in range(1,r+1):
        nv=r-m+1                              # variables t_m..t_r, index 0..nv-1
        def zeta(i):                          # list of polys w_l for l=m..r
            out=[]
            for l in range(m,r+1):
                if l<i: out.append({}); continue
                e=[0]*nv; e[l-m]=m+1; p={tuple(e):1}
                for c in range(m,i):
                    u=[0]*nv; u[l-m]=1; v=[0]*nv; v[c-m]=1; p=pmul(p,{tuple(u):1,tuple(v):-1})
                out.append(p)
            return out
        Z={i:zeta(i) for i in range(m,r+1)}
        def Delta(g,i):                       # sum_l (d_l + pi_l/t_l)(w_l g)
            o={}
            for l,w in enumerate(Z[i]):
                eps=1 if l+m>a else 0
                for k,c in w.items():
                    kk=tuple(x+y for x,y in zip(k,g)); cf=c*(kk[l]+eps)
                    q=kk[:l]+(kk[l]-1,)+kk[l+1:]; o[q]=o.get(q,0)+cf
            return o
        num=[1]
        for i in range(m+1,r+1): num=pm(num,[1]*i)
        H=ser(num,1,DM); Hc=ser(pm(num,[1]*m),0,DM)
        g1=[];g2=[]
        for d in range(DM+1):
            N=sum(1 for _ in monos(nv,d)); rows=[]
            for i in range(m+1,r+1):
                if d-i>=0:
                    for g in monos(nv,d-i): rows.append(Delta(g,i))
            r1=rank(rows)
            if d-m>=0:
                for g in monos(nv,d-m): rows.append(Delta(g,m))
            g1.append(N-r1); g2.append(N-rank(rows))
        n+=1
        if g1!=H or g2!=Hc: bad+=1; print("BAD a",a,"m",m,g1,H,g2,Hc)
print(f"r={r}, all a, all m, degree <= {DM}: cases {n}, wrong {bad}  {time.time()-t0:.0f}s")
