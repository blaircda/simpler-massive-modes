"""PROOF_HOOK.md sec. 4, own code.  Phi_f is computed from the gauge-transformed connection
   A' = e^{ad a4} e^{ad a5}(x nabla) + e^{ad a4} sum_{n>=0} (ad a5)^n/(n+1)! [a5, d a4],   a_B = psi^s_{iB} D^{iB},  which lies in L (words in nabla_i, chi^4, chi^5).
Checks: (1) FULL invariance: delta^s Phi_f = 0 to every order s^k, k<=K, for every word f and every mode of kappa (delta^s = the s-deformed transformation);
 (2) leading coefficients in s: number per level against the words of the formula, each killed by delta_kappa (s=0 transformation); (3) linear independence of all Phi_f;
 (4) lowest psi-degree part of Phi_f is a word functional in x, Y^s only.
usage holo.py w1 w2 w3 s c K-extra   (doubled weights)"""
import sys,time,itertools
from collections import defaultdict
from la import rank,P
w=tuple(map(int,sys.argv[1:4])); S0=int(sys.argv[4]); c=int(sys.argv[5]); KX=int(sys.argv[6]); t0=time.time(); NU2=sum(w)
eps3={(0,1,2):1,(1,2,0):1,(2,0,1):1,(0,2,1):-1,(2,1,0):-1,(1,0,2):-1}; e2={(0,1):1,(1,0):-1}
inv=lambda a:pow(a%P,P-2,P)
def torus(w,s):
    def fac(n):
        o=[1]
        for i in range(1,n+1):
            q=[0]*(len(o)+i-1)
            for x,cc in enumerate(o):
                for y in range(i): q[x+y]+=cc
            o=q
        return o
    out=defaultdict(int)
    for b in range(abs(s),min(w)+1,2):
        if (w[0]-b)%2: continue
        n=[(x-b)//2 for x in w]; b4,b5=(b+s)//2,(b-s)//2; t=fac(sum(n)+b)
        for k in n+[b4,b5]:
            for i in range(1,k+1):
                q=t[:]; o=[0]*(len(t)-i+1)
                for z in range(len(o)-1,-1,-1):
                    o[z]=q[z+i-1]
                    for y in range(i): q[z+y]-=o[z]
                t=o
        for i,cc in enumerate(t):
            if cc: out[i+sum(n)+2*b+b4*(b4-1)//2+b5*(b5-1)//2]+=cc
    return dict(out)
F=torus(w,S0); K=max(F)+KX
# elements of A[[s,t]] (x) U(L): key (tp,sp,ev,od,word); letters 0..2 nabla, 3,4 chi^4 chi^5
nuw=lambda u:sum(2 if a<3 else 3 for a in u)
def cnt(u):
    H=sum(1 for a in u if a>2); return tuple(2*sum(1 for a in u if a==i)+H for i in range(3)),sum(1 for a in u if a==3)-sum(1 for a in u if a==4)
def okw(u):                                       # letter content must fit inside the target weight
    W,s=cnt(u); H=sum(1 for a in u if a>2); return nuw(u)<=NU2 and all(W[i]<=w[i] for i in range(3))
def gmul(o1,o2):
    if set(o1)&set(o2): return None
    L=list(o1+o2); sg=1
    for i in range(len(L)):
        for j in range(i):
            if L[j]>L[i]: sg=-sg
    return tuple(sorted(L)),sg
def Dw(i,B,u):                                    # odd derivation D^{iB} on a word
    o=defaultdict(int); sg=1
    for p,a in enumerate(u):
        if a==i: o[u[:p]+(3+B,)+u[p+1:]]-=sg
        elif a>2:
            e=e2.get((B,a-3),0)
            if e:
                for (x,j,l),q in eps3.items():
                    if x==i: o[u[:p]+(j,l)+u[p+1:]]+=2*sg*e*q      # eps^{ijl}[n_j,n_l]=2 eps^{ijl} n_j n_l
        if a>2: sg=-sg
    return {k:v for k,v in o.items() if v}
def psi(B):                                       # psi^s_B as list (i,mode,tp,sp,coef)
    L=[]
    for i in range(3):
        for n in range(1,K+1):
            L.append((i,n,n,0,1))
            if B==1: L.append((i,n,n-1,1,-1))
    return L
PS=[psi(0),psi(1)]
def adA(B,X):                                     # [psi^s_{iB}D^{iB}, X], X even
    o=defaultdict(int)
    for (tp,sp,ev,od,u),v in X.items():
        for i in range(3):
            d=Dw(i,B,u)
            if not d: continue
            for (i2,n,t2,s2,cf) in PS[B]:
                if i2!=i or tp+sp+t2+s2>K: continue
                g=gmul((('p',i,B,n),),od)
                if not g: continue
                sg=(-1)**len(od)*g[1]*cf*v
                for u2,q in d.items():
                    if okw(u2) or True: o[(tp+t2,sp+s2,ev,g[0],u2)]+=sg*q
    return {k:v%P for k,v in o.items() if v%P}
def nuf(ev,od): return 2*len(ev)+len(od)
def addto(o,X,cf=1):
    for k,v in X.items():
        z=(o.get(k,0)+cf*v)%P
        if z: o[k]=z
        else: o.pop(k,None)
def expad(B,X,shift=0):                           # sum (ad)^n/(n+shift)! X
    o={}; f=1
    for q in range(1,shift+1): f*=q
    addto(o,X,inv(f)); n=0; Y=X
    while Y:
        n+=1; Y={k:v for k,v in adA(B,Y).items() if nuf(k[2],k[3])<=NU2}; f*=(n+shift); addto(o,Y,inv(f))
    return o
X0={(n,0,(('x',i,n),),(),(i,)):1 for i in range(3) for n in range(1,K+1)}
A=expad(0,expad(1,X0))
# [a5, d a4] = - psi5_i dpsi4_j {D^{i5},D^{j4}} = - psi5_i dpsi4_j 2 eps^{54} eps^{ijl} nabla_l = +2 eps^{ijl} psi5_i dpsi4_j nabla_l
C1=defaultdict(int)
for (i,n,tp,sp,cf) in PS[1]:
    for j in range(3):
        for l in range(3):
            q=eps3.get((i,j,l))
            if q:
                for m in range(1,K+1):
                    if tp+sp+m>K: continue
                    g=gmul((('p',i,1,n),),(('p',j,0,m),))
                    C1[(tp+m,sp,(),g[0],(l,))]+=2*q*cf*m*g[1]
addto(A,expad(0,expad(1,{k:v%P for k,v in C1.items()},1)))
A={k:v for k,v in A.items() if nuf(k[2],k[3])<=NU2}
assert all(k[0]>=1 for k in A), "connection does not vanish at t=0"
assert all(nuw(k[4])==nuf(k[2],k[3]) for k in A)
# (4) structure of A': #chi <= #psi, equality only for x nabla and  -Y^s chi
hi=defaultdict(int); bad4=0
for (tp,sp,ev,od,u),v in A.items():
    ch=sum(1 for a in u if a>2)
    if ch>len(od): bad4+=1
    if ch==len(od) and len(od)>1: bad4+=1
    if len(od)==1 and not (len(u)==1 and u[0]>2 and len(ev)==1 and ev[0][1]==od[0][1] and od[0][2]==u[0]-3): bad4+=1
# path-ordered exponential dW=W A' (d=t d/dt); prune by letter content
byt=defaultdict(list)
for k,v in A.items():
    if okw(k[4]): byt[k[0]].append((k,v))
W=[defaultdict(int) for _ in range(K+1)]; W[0][(0,(),(),())]=1
for p in range(1,K+1):
    ip=inv(p)
    for m in range(1,p+1):
        for (tp,sp,ev,od,u),v in byt[m]:
            for (s1,e1,o1,u1),z in W[p-m].items():
                if p+s1+sp>K or nuf(e1,o1)+nuf(ev,od)>NU2: continue
                nu=u1+u
                if not okw(nu): continue
                g=gmul(o1,od)
                if not g: continue
                # W=(g1 u1), A=(g2 u2): g1 u1 g2 u2 = (-1)^{|u1||g2|} g1 g2 u1 u2
                sg=(-1)**(sum(1 for a in u1 if a>2)*len(od))*g[1]
                k=(s1+sp,tuple(sorted(e1+ev)),g[0],nu); W[p][k]=(W[p][k]+z*v*sg*ip)%P
Phi=defaultdict(lambda:defaultdict(int))
for p in range(K+1):
    for (sp,e,o,u),z in W[p].items():
        if z and nuw(u)==NU2 and cnt(u)==(w,S0): Phi[u][(p+sp,e,o)]=(Phi[u][(p+sp,e,o)]+z)%P
Phi={u:{k:v for k,v in r.items() if v} for u,r in Phi.items()}
# transformations: Q with commuting kappa^k_B t^j.  deformed=True: delta^s
def psis(B): return [(0,1)]+([(-1,-1)] if B==1 else [])     # psi^s = sum c * t^shift s^{-shift} psi
def Qg(g,k,B,j,deformed):
    o=[]                                          # (coef, spow, evens, odds)
    if g[0]=='p':
        _,i,C,n=g
        if C==B:
            for a in range(3):                     # (x cross kappa)_i = eps_{i a k} x^a kappa^k
                q=eps3.get((i,a,k))
                if q and n-j>=1: o.append((q,0,(('x',a,n-j),),()))
    else:
        _,l,n=g; D=1-B; eDB=e2[(D,B)]              # c eps^{ijl} eps^{DB} d psi^s_{iD} (delta psi^s_{jB})
        sh1=psis(D) if deformed else [(0,1)]; sh2=psis(B) if deformed else [(0,1)]
        for i in range(3):
            for jj in range(3):
                q=eps3.get((i,jj,l))
                if not q: continue
                for a in range(3):
                    q2=eps3.get((jj,a,k))
                    if not q2: continue
                    for d1,c1 in sh1:
                        for d2,c2 in sh2:
                            # d psi: mode m at t^{m+d1} factor (m+d1); x mode r at t^{r+j+d2}; total n
                            for m in range(1,n+3):
                                r=n-m-d1-d2-j
                                if r>=1 and (m+d1): o.append((c*eDB*q*q2*c1*c2*(m+d1),-d1-d2,(('x',a,r),),(('p',i,D,m),)))
    return o
def act(poly,k,B,j,deformed):                     # poly {(lev,ev,od):v} -> {(spow,ev,od):v}
    out=defaultdict(int)
    for (lv,ev,od),v in poly.items():
        for a in range(len(ev)):
            for q,sp,e2_,o2 in Qg(ev[a],k,B,j,deformed):
                if lv+sp>K: continue
                g=gmul(o2,od)
                if g: out[(lv+sp,tuple(sorted(ev[:a]+ev[a+1:]+e2_)),g[0])]+=v*q*g[1]
        for a in range(len(od)):
            for q,sp,e2_,_ in Qg(od[a],k,B,j,deformed): out[(lv+sp,tuple(sorted(ev+e2_)),od[:a]+od[a+1:])]+=v*q*(-1)**a
    return {k:v%P for k,v in out.items() if v%P}
badinv=sum(1 for u,r in Phi.items() for k in range(3) for B in (0,1) for j in range(K) if act(r,k,B,j,True))
rk=rank(list(Phi.values()))
piv={}
for r in Phi.values():
    r=dict(r)
    while r:
        k=min(r)
        if k in piv:
            f=r[k]
            for a,b in piv[k].items():
                x=(r.get(a,0)-f*b)%P
                if x: r[a]=x
                else: r.pop(a,None)
        else: iv=inv(r[k]); piv[k]={a:b*iv%P for a,b in r.items()}; break
lead=defaultdict(int); badl=0
for k0,q in piv.items():
    lead[k0[0]]+=1; Lp={k:v for k,v in q.items() if k[0]==k0[0]}
    badl+=any(act(Lp,k,B,j,False) for k in range(3) for B in (0,1) for j in range(k0[0]))
print(f"weight ({w[0]/2:g},{w[1]/2:g},{w[2]/2:g};{S0}) c={c}, orders s^k, k<={K}: words {len(Phi)} (formula {sum(F.values())}), rank of Phi {rk}; (f, kappa mode) pairs with delta^s Phi_f != 0: {badinv}; leading terms per level {dict(sorted(lead.items()))} formula {dict(sorted(F.items()))}, not invariant: {badl}; structure of A' violated: {bad4}  {time.time()-t0:.0f}s",flush=True)
