"""Exact checks behind PROOF_P2.md (the part of H with nu-degree N+2, all levels).  Exact rationals, reads no data.
Notation: h = D-2N, R = D-N-1 (largest polar level), slot variable k (x slot) or k' = k+1 (S slot).
 1. closed forms of the slot functions, their span U_x(M), U_S(M), and the residue-at-infinity rule used for the xx-SS mixing
 2. the kappa-flow coefficients f1/f0, f2/f0, g1/g0: for k<=33, and for all k as identities of rational functions (sympy)
 3. number of relations among the rows in all 8 sectors, against the prediction
 4. the two identities:  8c: Z-Pi=(K+1)/4 at h=7/2 ;  singlet: g_x+g_S=(D-1)(D-2)/8
 5. exact singlet multiplicity with the full mixing
 6. counts dim E_1, #rows, #relations against the k=1,2,3 pole terms at nu^(N+2)
 7. control: with the f2 term dropped or doubled the singlet at h=3,4 must disappear
Usage: p2_theorem.py [parts, e.g. 124 or 3 or 57 or 6; default all]"""
from fractions import Fraction as Q
from math import comb
TM=46
def rank(rows):
    A=[r[:] for r in rows]; r=0
    for c in range(len(A[0]) if A else 0):
        p=next((i for i in range(r,len(A)) if A[i][c]),None)
        if p is None: continue
        A[r],A[p]=A[p],A[r]
        for i in range(r+1,len(A)):
            if A[i][c]: f=A[i][c]/A[r][c]; A[i]=[x-f*y for x,y in zip(A[i],A[r])]
        r+=1
    return r
# --- power series in t; phi=1, z=2, so s=t+t^2, tau=-1/2, h=1/(1+2t)
def mul(a,b):
    c=[Q(0)]*(TM+1)
    for i,x in enumerate(a):
        if x:
            for j in range(TM+1-i):
                if b[j]: c[i+j]+=x*b[j]
    return c
def mono(m,c=1): return [Q(c) if i==m else Q(0) for i in range(TM+1)]
add=lambda *L:[sum(x) for x in zip(*L)]
sc=lambda a,c:[x*c for x in a]
dd=lambda a:[x*i for i,x in enumerate(a)]
sh=lambda a:[Q(0)]+a[:TM]
geo=[Q((-1)**i) for i in range(TM+1)]; hh=[Q((-2)**i) for i in range(TM+1)]; one2t=add(mono(0),mono(1,2)); tau=Q(-1,2)
binv=[mono(0)]
for k in range(TM): binv.append(mul(binv[-1],geo))
X=lambda s,k: sum(s[i]*binv[k][k-i] for i in range(k+1))                       # x slot: [t^k] s(t)(1+t)^-k
def W(s,k): q=mul(s,one2t); return sum(q[i]*binv[k+1][k-i] for i in range(k+1)) # S slot: [t^k] s(t)(1+2t)(1+t)^(-k-1)
def flow():
    """x(sig)=sum f_n P^n v, S(sig)=sum g_n (P^n v)slash T_1, P^ij=T_1 g^ij T_1, c=1:
       g_n'=-h f_n ,  f_{n+1}'= t dd(g_n) - t(1-sig) h f_n .  Returns f_n,g_n at sig=1."""
    f={0:{0:mono(1)}}; g={}
    for n in range(2):
        g[n]={p+1:sc(mul(hh,s),Q(-1,p+1)) for p,s in f[n].items()}; rhs={}
        for p,s in g[n].items(): rhs[p]=add(rhs.get(p,mono(0,0)),sh(dd(s)))
        for p,s in f[n].items():
            q=sh(mul(hh,s)); rhs[p]=add(rhs.get(p,mono(0,0)),sc(q,-1)); rhs[p+1]=add(rhs.get(p+1,mono(0,0)),q)
        f[n+1]={p+1:sc(s,Q(1,p+1)) for p,s in rhs.items()}
    ev=lambda D:add(*D.values())
    return {n:ev(f[n]) for n in f},{n:ev(g[n]) for n in g}
f,g=flow(); KS=range(1,TM-3)
F0={k:X(f[0],k) for k in KS}; G0={k:W(g[0],k) for k in KS}
ym=lambda m: add(mono(m),mono(1,-tau**(m-1)))                                   # coefficient of y_m in x_perp, coordinates (v,y)
# --- spans
e=lambda p,k: 1/(Q(k)-p-Q(1,2))
def Ux(M,k): return [e(p,k) for p in range(1,M+1) if 2*p+1<=M]+[Q(k==j) for j in range(2,M+1) if 2*j<=M]
def US(M,k): return [e(p,k) for p in range(1,M+1) if 2*p<=M]+[Q(k==j) for j in range(2,M+1) if 2*j-1<=M]
def same(A,B): r=rank(A); return r==len(A)==len(B)==rank(B)==rank(A+B)
SECT={'xx 1':0,'xx 28':0,'xx 35v':0,'xS 8c':1,'xS 56':1,'SS 1':2,'SS 28':2,'SS 35s':2}
def rows(sec,N2,D2):
    es=SECT[sec]; K=(D2+es)//2; R=(D2-N2-2)//2; pts=range(2,K-1); cols=[]
    for k in pts:
        kk=K-k
        if es==1: c=Ux(R-1,k)+US(R-1,kk)+([Q(1)] if sec=='xS 56' else [Q(-3*(k-1)+(kk-2))])
        else:
            U=Ux if es==0 else US; s=-1 if sec in('xx 28','SS 1','SS 35s') else 1
            c=[x+s*y for x,y in zip(U(R-1,k),U(R-1,kk))]
            if sec in('xx 35v','SS 28'): c.append(Q(1))
            if sec=='SS 1': c.append(Q(k-kk))
        cols.append(c)
    n=len(pts); dim=n if es==1 else ((n+1)//2 if sec in('xx 1','xx 35v','SS 28') else n//2)
    return [list(r) for r in zip(*cols)],dim
def predicted(sec,h2):
    if sec=='xS 8c': return 1 if h2==7 else max(0,(h2-7)//2)
    if sec=='xS 56': return max(0,(h2-7)//2)
    a={'xx 1':5,'xx 28':4,'xx 35v':3,'SS 1':1,'SS 28':2,'SS 35s':3}[sec]; return max(0,(h2//2-a)//2)
def singlet(N2,h2,f2scale=1):
    """exact rows with mixing; returns multiplicity.  f2scale != 1 only for the control in part 7"""
    D=(2*N2+h2)//2; R=D-N2//2-1
    px=[(a,D-a) for a in range(2,D//2+1)]; ps=[(a,D-1-a) for a in range(1,(D-2)//2+1)]
    A=[];B=[]
    for m in range(3,R): q={k:X(ym(m),k) for k in range(1,D)}; A.append([F0[a]*q[b]+q[a]*F0[b] for a,b in px]+[Q(0)]*len(ps))
    for l in range(1,R-1):
        s={k:W(mono(l),k) for k in range(1,D)}; q={k:X(mono(l+1,l),k) for k in range(1,D)}
        B.append([F0[a]*q[b]+q[a]*F0[b] for a,b in px]+[G0[a]*s[b]-s[a]*G0[b] for a,b in ps])
    f1,f2=({k:X(f[i],k) for k in range(1,D)} for i in (1,2)); g1={k:W(g[1],k) for k in range(1,D)}
    if R>=2: B.append([f1[a]*f1[b]-f2scale*(F0[a]*f2[b]+f2[a]*F0[b]) for a,b in px]+[-G0[a]*g1[b]+g1[a]*G0[b] for a,b in ps])
    M=A+B; return len(px)+len(ps)-(rank(M) if M else 0)
if __name__=="__main__":
    import sys; PART=sys.argv[1] if len(sys.argv)>1 else "1234567"
    ks=range(2,34)
    if "1" in PART:
        def Rx(m,k):                                   # (m/2)(-1)^m prod_{i=2}^{m-1}(k-i) / prod_{i=3}^{m}(2k-i), 0 when the denominator vanishes
            n=Q(m,2)*(-1)**m; d=Q(1)
            for i in range(2,m): n*=k-i
            for i in range(3,m+1): d*=2*k-i
            return Q(0) if d==0 else n/d
        def RS(l,k):                                   # l (-1)^l prod_{i=2}^{l}(k'-i) / prod_{i=3}^{l+2}(2k'-i)
            n=Q(l)*(-1)**l; d=Q(1)
            for i in range(2,l+1): n*=k-i
            for i in range(3,l+3): d*=2*k-i
            return Q(0) if d==0 else n/d
        print("1. x slot closed form:",all(X(mono(m),k)/F0[k]==-Rx(m,k)/m for m in range(3,13) for k in ks),
              "| S slot closed form:",all(W(mono(l),k-1)/G0[k-1]==RS(l,k) for l in range(1,12) for k in ks))
        print("   span{y_3..y_M}=U_x(M), no constant:",all(same([[X(ym(m),k)/F0[k] for k in ks] for m in range(3,M+1)],[list(r) for r in zip(*[Ux(M,k) for k in ks])]) for M in range(3,13)),
              "| span{S_1..S_(M-1)}=U_S(M):",all(same([[W(mono(l),k-1)/G0[k-1] for k in ks] for l in range(1,M)],[list(r) for r in zip(*[US(M,k) for k in ks])]) for M in range(2,13)))
        print("   mixing T S_l in x slot = l tau^l + U_x(l+1):",all(rank([list(r) for r in zip(*[Ux(l+1,k) for k in ks])]+[[X(mono(l+1,l),k)/F0[k]-l*tau**l for k in ks]])==len(Ux(l+1,2)) for l in range(1,11)),
              "| lim k w_l = l tau^l (from the closed form):",all(Q(l)*(-1)**l/2**l==l*tau**l for l in range(1,12)))
    if "2" in PART:
        print("2. f1/f0=(k-1)/2:",all(X(f[1],k)/F0[k]==Q(k-1,2) for k in ks),"| f2/f0=(k-1)(k-2)/24:",all(X(f[2],k)/F0[k]==Q((k-1)*(k-2),24) for k in ks),
              "| g1/g0=(k'-2)/6:",all(W(g[1],k)/G0[k]==Q(k-1,6) for k in ks),"(k<=33)")
        import sympy as sp
        t_,sg=sp.symbols('t sigma'); s_=t_+t_**2; eta=1/(1+2*t_); D_=lambda q:t_*sp.diff(q,t_); th=lambda q:s_*sp.diff(q,t_)/(1+2*t_)
        def integ(q): return sum(sp.together(c)*sg**(m[0]+1)/(m[0]+1) for m,c in sp.Poly(sp.expand(q),sg).terms())
        a0=t_; b0=integ(-eta*a0); a1=integ(t_*D_(b0)-t_*(1-sg)*eta*a0); b1=integ(-eta*a1); a2=integ(t_*D_(b1)-t_*(1-sg)*eta*a1)
        x0,x1,x2=(sp.sympify(q).subs(sg,1)*(1+t_)/(1+2*t_) for q in (a0,a1,a2)); g0_,g1_=(q.subs(sg,1) for q in (b0,b1)); z=lambda q:sp.simplify(q)==0
        print("   all k: X1=(th-1)X0/2:",z(x1-(th(x0)-x0)/2),"| X2=(th-1)(th-2)X0/24:",z(x2-(lambda u:th(u)-u)(th(x0)-2*x0)/24),"| g1=(th-1)g0/6:",z(g1_-(th(g0_)-g0_)/6),
              "| f1,f2,g1 =",*[sp.factor(sp.sympify(q).subs(sg,1)) for q in (a1,a2,b1)])
    if "3" in PART:
        tot=bad=0
        for sec,es in SECT.items():
            for N2 in range(es%2,22,2):
                for h2 in range(2-es%2,26,2):
                    D2=2*N2+h2; R=(D2-N2-2)//2
                    if R<3 or (D2+es)//2<4: continue
                    M,dim=rows(sec,N2,D2); tot+=1; bad+=(len(M)-rank(M)!=predicted(sec,h2))
        print("3. relation counts: cases",tot,"wrong",bad)
    if "4" in PART:
        ok1=ok2=True
        for R in range(3,60):
            K=2*R-1; Jx,JS,Px,PS=(R-1)//2,R//2,(R-2)//2,(R-1)//2
            ok1&=(sum(range(Jx+1,K-JS))-sum(p+Q(1,2) for p in range(1,Px+1))-sum(K-q-Q(1,2) for q in range(1,PS+1))==Q(K+1,4))
            for h in (3,4):
                D=2*R+2-h; K=D+1; half=lambda n:(n+1)//2
                gx=sum((Q(D,2)-i)**2 for i in range(Jx+1,half(D)))-sum((Q(D,2)-p-Q(1,2))**2 for p in range(1,Px+1))
                gS=sum((Q(K,2)-p-Q(1,2))**2 for p in range(1,PS+1))-sum((Q(K,2)-i)**2 for i in range(JS+1,half(K)))
                ok2&=(gx+gS==Q((D-1)*(D-2),8))
        print("4. Z-Pi=(K+1)/4 (h=7/2):",ok1,"| g_x+g_S=(D-1)(D-2)/8 (h=3,4):",ok2," for R=3..59")
    if "5" in PART:
        for h in range(1,8): print(f"5. singlet with mixing, h={h}, N=3..11:",[singlet(2*N,2*h) for N in range(3,12)])
    if "6" in PART:
        import sys,io,contextlib
        sys.argv=[sys.argv[0],'2','/dev/null']
        with contextlib.redirect_stdout(io.StringIO()): import refined_poles as rp
        GM=40; T={k:rp.term(k,GM) for k in (1,2,3)}
        LAM={'1':(0,0,0,0),'28':(2,2,0,0),'35v':(4,0,0,0),'8c':(1,1,1,-1),'56':(3,1,1,1),'35s':(2,2,2,2)}
        def pole(k,lam,N2,D2):
            d=D2-(k-1)*(N2+2)-2*(k//2)
            if d<0: return 0
            x=T[k][d].get(2-(k-1)); return rp.irreps(x).get(lam,0) if x else 0
        tot=bad=0; other=set()
        for N2 in range(6,13):
            for D2 in range(2*N2+2-N2%2*1,min(GM,2*N2+18)+1,2):
                for k in (1,2,3):
                    d=D2-(k-1)*(N2+2)-2*(k//2)
                    if d>=0 and T[k][d].get(2-(k-1)): other|={l for l,v in rp.irreps(T[k][d][2-(k-1)]).items() if v}
                for nm,lam in LAM.items():
                    S=[s for s in SECT if s.split()[1]==nm and (SECT[s]+N2)%2==0]
                    if not S: continue
                    L=[rows(s,N2,D2) for s in S]; c=(sum(d for M,d in L),sum(len(M) for M,d in L),sum(predicted(s,D2-2*N2) for s in S))
                    tot+=1; bad+=(c!=tuple(pole(k,lam,N2,D2) for k in (1,2,3)))
        print("6. (dim E_1, #rows, #relations) = (k=1,k=2,k=3) pole terms at nu^(N+2): cases",tot,"wrong",bad,"| only these lambda occur:",other==set(LAM.values()))
    if "7" in PART:
        for h in (3,4): print(f"7. control h={h}, N=3,4,5: f2 correct",[singlet(2*N,2*h) for N in (3,4,5)],"| dropped",[singlet(2*N,2*h,0) for N in (3,4,5)],"| doubled",[singlet(2*N,2*h,2) for N in (3,4,5)])
