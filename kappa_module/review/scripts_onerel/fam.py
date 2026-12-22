"""referee (d): families I and II of PROOF_ONEREL.md sec. 4, own code: explicit iterated integrals over words, normal ordering in U(L_ext) by commuting D^{i5},D_k to the left end and D^{i4} to the right end.
Checks: f in (U_1/nabla_4 U_0)^*; Q^s-invariance of Phi_f and s x^4_1 Phi_h at every order s^M, M<=LMAX (all modes of kappa_4,kappa_5,lambda); joint linear independence; leading levels against T1; leading terms Q-invariant.
Controls: (i) f not vanishing on nabla_4 U_0; (ii) f not vanishing on the relation R.   usage: fam.py extra w1..w5 (doubled)    LMAX=max level of T1 + extra"""
import sys,time,itertools
from sp import *
from model import T1,T0,rvar,RPAR,e2,eps3
t0=time.time(); X=int(sys.argv[1]); w=tuple(map(int,sys.argv[2:7])); F=T1(w); LMAX=max(F)+X
E5={p:(-1)**sum(p[j]>p[i] for i in range(5) for j in range(i)) for p in itertools.permutations(range(1,6))}
odd=lambda a:a[0]!='n'
def Dact(d,a):                                  # d=(A,B); returns dict words
    A,B=d
    if a[0]=='n': return {(('c',B),):-1} if a[1]==A else {(('c',A),):1} if a[1]==B else {}
    o={}
    for p,e in E5.items():
        if p[:3]==(A,B,a[1]): o[(('n',p[3]),('n',p[4]))]=o.get((('n',p[3]),('n',p[4])),0)+e; o[(('n',p[4]),('n',p[3]))]=o.get((('n',p[4]),('n',p[3])),0)-e
    return o
def DD(d,b): return {(('n',p[4]),):-2*e for p,e in E5.items() if p[:4]==d+b}
right=lambda a:a[0]=='d' and a[2]==4 and a[1]<4
@lru_cache(None)
def nf(u):
    """normal form in U(L_ext)/(D^5 U + D_k U + nabla_4 U + U D^4): dict of words in nabla,chi"""
    if not u: return (((),1),)
    if u[0]==('n',4) or (u[0][0]=='d' and not right(u[0])) or right(u[-1]): return ()
    pos=[i for i,a in enumerate(u) if a[0]=='d' and not right(a)]; o=defaultdict(int)
    if pos:
        i=pos[0]; a,d=u[i-1],u[i]; s=-1 if odd(a) else 1
        for k,v in nf(u[:i-1]+(d,a)+u[i+1:]): o[k]+=s*v
        br=DD(a[1:],d[1:]) if a[0]=='d' else {k:(v if odd(a) else -v) for k,v in Dact(d[1:],a).items()}      # [a,D}
        for z,c in br.items():
            for k,v in nf(u[:i-1]+z+u[i+1:]): o[k]+=c*v
    else:
        pos=[i for i,a in enumerate(u) if right(a)]
        if not pos: return ((u,1),)
        i=pos[-1]; d,a=u[i],u[i+1]; s=-1 if odd(a) else 1
        for k,v in nf(u[:i]+(a,d)+u[i+2:]): o[k]+=s*v
        for z,c in Dact(d[1:],a).items():
            for k,v in nf(u[:i]+z+u[i+2:]): o[k]+=c*v
    return tuple((k,v) for k,v in o.items() if v)
# letters: field name -> (coef, algebra letter, deformed?, derivative?)
LET={('X',A):(1,('n',A)) for A in range(1,6)}; LET.update({('s',i,B):(1,('d',i,B)) for i in (1,2,3) for B in (4,5)}); LET.update({('r',1):(1,('d',2,3)),('r',2):(-1,('d',1,3)),('r',3):(1,('d',1,2))})
from model import RED,wx,wpsi
WT={t[0]:t[1] for t in RED}; isdef=lambda f:f==('X',4) or f[0]=='r' or (f[0]=='s' and f[2]==5); g1=lambda f:f in (('X',4),('X',5)) or f[0]=='r'
inv=[0]+[pow(i,P-2,P) for i in range(1,400)]
def contents_(w,g):                             # multisets of field types of weight w with g g=1 fields
    names=[t[0] for t in RED]; out=[]
    def rec(i,l,gg,cur):
        if i==len(names):
            if not any(l) and gg==0: out.append(tuple(cur))
            return
        f=names[i]; W=WT[f]; k=0; l2=l
        while sum(l2)>=0:
            rec(i+1,l2,gg-k*g1(f),cur+[f]*k); k+=1; l2=tuple(a-b for a,b in zip(l2,W))
            if g1(f) and k>gg: break
    rec(0,w,g,[]); return out
def uperms(c):
    if not c: yield (); return
    for x in sorted(set(c)):
        d=list(c); d.remove(x)
        for r in uperms(tuple(d)): yield (x,)+r
def comps(r,L):
    if r==1: yield (L,); return
    for a in range(1,L-r+2):
        for q in comps(r-1,L-a): yield (a,)+q
def series(w,g,lmax):
    """Phi_u at s=1 : {u: {monomial: coef}}, level = total mode number"""
    Phi=defaultdict(lambda:defaultdict(int)); nw=0
    for c in contents_(w,g):
        r=len(c)
        if r==0: Phi[()][((),())]+=1; continue
        for wd in uperms(c):
            u=tuple(LET[f][1] for f in wd); n=nf(u)
            if not n: continue
            nw+=1; c0=1
            for f in wd: c0*=LET[f][0]
            no=sum(f[0]!='X' for f in wd); c0*=(-1)**(no*(no-1)//2)
            for L in range(r,lmax+1):
                for ms in comps(r,L):
                    # sum over choices: running dict partial sum -> coefficient
                    st={0:c0}
                    for f,m in zip(wd,ms):
                        ns={}
                        for p,z in st.items():
                            for sh,co in (((0,m if f[0]!='X' else 1),(1,-((m-1) if f[0]!='X' else 1))) if isdef(f) else ((0,m if f[0]!='X' else 1),)):
                                q=p+m-sh
                                if co==0: continue
                                assert q>0,('log',wd,ms)
                                ns[q]=(ns.get(q,0)+z*co*inv[q])%P
                        st=ns
                    v=sum(st.values())%P
                    if not v: continue
                    r2=osort([(f,m) for f,m in zip(wd,ms) if f[0]!='X'])
                    if not r2: continue
                    mo=(tuple(sorted((f,m) for f,m in zip(wd,ms) if f[0]=='X')),r2[0])
                    for k,x in n: Phi[k][mo]=(Phi[k][mo]+v*x*r2[1])%P
    return {k:{m:v for m,v in d.items() if v} for k,d in Phi.items()},nw
lev=lambda m:sum(n for _,n in m[0]+m[1])
def words(w,g):
    AL=[('n',A) for A in range(1,6)]+[('c',A) for A in range(1,6)]; W={a:(wx(a[1]) if a[0]=='n' else tuple(1-2*(i==a[1]) for i in range(1,6))) for a in AL}; G={a:(a[1]>3)==(a[0]=='n') for a in AL}; o=[]
    def rec(cur,l,gg):
        if not any(l) and gg==0: o.append(cur)
        for a in AL:
            if G[a]>gg: continue
            l2=tuple(x-y for x,y in zip(l,W[a]))
            if sum(l2)>=0: rec(cur+(a,),l2,gg-G[a])
    rec((),w,g); return o
W1=words(w,1); idx=set(W1); rel=[]
wr=tuple(a-1 for a in w)
for uv in (words(wr,0) if sum(wr)>=0 else []):
    for i in range(len(uv)+1):
        r=defaultdict(int)
        for A in range(1,6): r[uv[:i]+(('n',A),('c',A))+uv[i:]]+=1; r[uv[:i]+(('c',A),('n',A))+uv[i:]]-=1
        assert set(r)<=idx; rel.append(dict(r))
start=[{u:1} for u in W1 if u[0]==('n',4)]
w0=tuple(a-2*(i==3) for i,a in enumerate(w))
Phi,nw=series(w,1,LMAX); Ph0,_=series(w0,0,LMAX-1) if sum(w0)>=0 else ({},0)
def comb(f):
    o=defaultdict(int)
    for u,c in f.items():
        for m,v in Phi.get(u,{}).items(): o[m]=(o[m]+c*v)%P
    return {m:v for m,v in o.items() if v}
FI=nullspace(rel+start,W1); fam1=[comb(f) for f in FI]
fam2=[]
for u,d in Ph0.items():                         # coefficients of h on g=0 words: free algebra, so every word is a functional
    r={(tuple(sorted(m[0]+((('X',4),1),))),m[1]):v for m,v in d.items()}
    if r: fam2.append(r)
# deformed symmetries at s=1; the order in s is recovered from the mode number
def svar(par,j):
    base=rvar(par,j,0)
    @lru_cache(None)
    def f(g):
        t,n=g
        if t[0]!='X': return base(g)
        o=[]
        def U(l): return l+[(-c,e-1) for c,e in l]                        # multiply by u: list of (coef, shift)
        def prod(c,dth,defo,x,ush):   # c * d(u^defo dth) * (u^ush x) t^j  at mode n
            for co,sh in (U([(1,0)]) if ush else [(1,0)]):
                for m in range(1,n+3):
                    for c2,m2 in (((m,m),(-(m-1),m-1)) if defo else ((m,m),)):
                        q=n-j-sh-m2
                        if q>=1 and c2: o.append((c*co*c2,((x,q),),((dth,m),)))
        def cr(C,i):  # (x cross kappa_C)_i
            return [(e,('X',a)) for (ii,a,kk),e in eps3.items() if par!='lam' and par[0]==C and kk==par[1] and ii==i]
        def qr(k): return [(1,('X',k))] if par=='lam' else [(-1,('X',par[0]))] if par[1]==k else []
        l=t[1]
        if l<=3:
            for (i,jj,ll),e in eps3.items():
                if ll==l:
                    for (B,C),z in e2.items():
                        for c,x in cr(C,jj): prod(2*e*z*c,('s',i,B),B==5,x,C==5)
        elif l==4:
            for k in (1,2,3):
                for c,x in qr(k): prod(2*c,('s',k,5),True,x,False)
                for c,x in cr(5,k): prod(2*c,('r',k),True,x,False)
        else:
            for k in (1,2,3):
                for c,x in qr(k): prod(-2*c,('s',k,4),False,x,True)
                for c,x in cr(4,k): prod(-2*c,('r',k),True,x,False)
        return o
    return f
# Qrho contains x^4 kappa_4: with x^4 -> the undeformed field; the common factor u is taken out (note, sec. 4)
def noninv(S,f,j):
    o=derive(S,f,True); return any(lev(m)+j<=LMAX for m in o)        # order in s = output modes + j
SV={(D,j):svar(D,j) for D in RPAR for j in range(LMAX)}
def inv_all(S): return sum(noninv(S,f,j) for (D,j),f in SV.items())
A=fam1+fam2; bad=sum(inv_all(S)>0 for S in A)
# leading levels
piv={}
for r in A:
    r=dict(r)
    while r:
        k=min(r,key=lambda m:(lev(m),m))
        if k in piv:
            f=r[k]
            for x,v in piv[k].items():
                y=(r.get(x,0)-f*v)%P
                if y: r[x]=y
                else: r.pop(x,None)
        else: iv=pow(r[k],P-2,P); piv[k]={x:v*iv%P for x,v in r.items()}; break
L=defaultdict(int); lb=0
for k,q in piv.items():
    L[lev(k)]+=1; low={m:v for m,v in q.items() if lev(m)==lev(k)}
    lb+=any(derive(low,rvar(D,j),True) for D in RPAR for j in range(lev(k)))
u1=len(W1)-(rank(rel) if rel else 0)
print(f"w {tuple(a/2 for a in w)} LMAX {LMAX}: words {len(W1)}, dim U_1 {u1}, T1(1) {sum(F.values())}; I {len(fam1)}, II {len(fam2)}; rank of both {len(piv)}; not Q^s-invariant {bad}; leading terms not Q-invariant {lb}; per level {dict(sorted(L.items()))} T1 {F} {'OK' if dict(sorted(L.items()))==F and not bad and not lb and u1==sum(F.values())==len(piv) else 'DIFFERENT'} {time.time()-t0:.0f}s",flush=True)
c2=[comb(f) for f in nullspace(start,W1)] if rel else []; r2=sum(inv_all(S)>0 for S in c2)
print(f"  control, relation not imposed on f: {r2} of {len(c2)} not invariant (extra functionals {len(c2)-len(fam1)}) {time.time()-t0:.0f}s")
