"""referee: reduced model A_1^kappa (own formulas, model.py), weights beyond the author's; Prop. 2 as a map.
per level: dim A1k (seven symmetries); same without lambda; Diff_+ applied to the kernel vectors; Prop.2: lowest part (degree x4,x5:2, rho,psi:1) killed by Q^-, polynomial in x,Y,P,X;
graded dimension for each b=b4+b5 (degree = b+1) against D(c) separately for each content c.
usage: reduced.py maxsec w1..w5 [w1..w5 ...]  (doubled, w4+w5=2)"""
import sys,time
import model
from model import *
def ker(w,lev,pars,bas=None):
    bas=bas if bas is not None else monomials(RED,w,sum(w),lev); rr=defaultdict(dict)
    for D_ in pars:
        for j in range(max(1,lev-1)):
            f=rvar(D_,j)
            for m in bas:
                for k,v in derive({m:1},f,True).items(): rr[(D_,j,k)][m]=v
    return bas,nullspace(list(rr.values()),bas)
dg=lambda m:sum(2 for t,_ in m[0] if t[1]>3)+len(m[1])
def qminus(par,j):
    f=rvar(par,j)
    def h(g):
        d=2 if g[0][0]=='X' and g[0][1]>3 else 0 if g[0][0]=='X' else 1
        return [(c,e,o) for c,e,o in f(g) if dg((e,o))<d]
    return h
def pmulp(p,q):
    o=defaultdict(int)
    for (e1,o1),x in p.items():
        for (e2_,o2),y in q.items():
            r=osort(o1+o2)
            if r: o[(tuple(sorted(e1+e2_)),r[0])]+=x*y*r[1]
    return {k:v%P for k,v in o.items() if v%P}
def Y(B,n): return {((('X',i),a),):None for i in ()} or {(((('X',i),a),),((('s',i,B),n-a),)):1 for i in (1,2,3) for a in range(1,n)}
def XB(B,n):               # x^B + 2 eps^{BC} d rho . psi_C
    C=9-B; o={((( ('X',B),n),),()):1}
    for k in (1,2,3):
        for m in range(1,n):
            r=osort(((('r',k),m),(('s',k,C),n-m))); o[((),r[0])]=o.get(((),r[0]),0)+2*e2[(B,C)]*m*r[1]
    return o
def span(c,lev):           # expressions linear in P^i_n (rho^i_n), X^B_n over C[x,Y], content c, level lev
    out=[]
    slots=[]
    for s in range(5):
        if not c[s]: continue
        d=list(c); d[s]-=1
        tang=(lambda n,s=s:{((),((('r',s+1),n),)):1}) if s<3 else (lambda n,s=s:XB({3:5,4:4}[s],n))    # tangent to Y_4 is X^5 and vice versa
        def go(i,k,mn,lv,p):
            if i==5:
                if lv>=1: out.append(pmulp(tang(lv),p))
                return
            if k==0: go(i+1,d[i+1] if i<4 else 0,(1 if i+1<3 else 2),lv,p); return
            for n in range(mn,lv+1):
                f={((( ('X',i+1),n),),()):1} if i<3 else Y(i+1,n)
                go(i,k-1,n if i<3 else n+1,lv-n,pmulp(p,f))
        go(0,d[0],1,lev,{((),()):1})
    return out
if __name__=="__main__":
    TB=float(sys.argv[1]); a=list(map(int,sys.argv[2:])); t0=time.time()
    for z in range(0,len(a),5):
        w=tuple(a[z:z+5]); F=T1(w); last=0; tot=[0]*6; row=[]; skipped=[]
        for lev in (range(max(1,min(F)-1),max(F)+3) if F else range(1,sum(w)+2)):
            if time.time()-t0+3.5*last>TB: skipped.append(lev); continue
            t1=time.time(); bas,K=ker(w,lev,RPAR); K2=ker(w,lev,RPAR[:-1],bas)[1]
            bd=sum(bool(derive(k,diff(j),False)) for k in K for j in range(1,lev))
            # echelon by degree
            piv={}; gr=defaultdict(list)
            for r in K:
                r=dict(r)
                while r:
                    k=min(r,key=lambda m:(dg(m),m))
                    if k in piv:
                        f=r[k]
                        for x,v in piv[k].items():
                            y=(r.get(x,0)-f*v)%P
                            if y: r[x]=y
                            else: r.pop(x,None)
                    else: iv=pow(r[k],P-2,P); piv[k]={x:v*iv%P for x,v in r.items()}; break
            for k,q in piv.items(): gr[dg(k)].append({m:v for m,v in q.items() if dg(m)==dg(k)})
            q=sum(bool(derive(x,qminus(D_,j),True)) for L in gr.values() for x in L for D_ in RPAR for j in range(lev)); pol=0
            exp={}
            for c in contents(w):
                v=D(c).get(lev,0)
                if v: exp[c[3]+c[4]+1]=exp.get(c[3]+c[4]+1,0)+v
            for d,L in gr.items():
                S=[s for c in contents(w) if c[3]+c[4]+1==d for s in span(c,lev)]; pol+=rank(S+L)!=rank(S)
            g={d:len(L) for d,L in sorted(gr.items())}; ok=len(K)==F.get(lev,0) and g==dict(sorted(exp.items())) and not q and not pol and not bd
            row.append((lev,len(bas),len(K),F.get(lev,0),g)); tot[0]+=1; tot[1]+=not ok; tot[2]+=len(K2)!=len(K); tot[3]+=bd; tot[4]+=q; tot[5]+=pol; last=time.time()-t1
        print("w",tuple(x/2 for x in w),"(level, dim, A1k, T1, gr by degree b+1)",row,f"levels {tot[0]} wrong {tot[1]}; kernel larger without lambda at {tot[2]} levels; Diff_+ fails {tot[3]}; Q^- fails {tot[4]}; not in C[x,Y,P,X] {tot[5]}; skipped {skipped} {time.time()-t0:.0f}s",flush=True)
