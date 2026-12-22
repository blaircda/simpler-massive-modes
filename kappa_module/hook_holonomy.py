"""PROOF_HOOK.md sec. 4: the lower bound, tested directly.
W = path-ordered exponential of x^i nabla_i + d psi_{iB} D^{iB} from t=0 to t=s, with psi_4 -> psi_4(t) (zero at 0) and psi_5 -> (1-s/t) psi_5(t) (zero at s),
projected to U_ext/(D^5 U_ext + U_ext D^4) = U(L) = words in nabla_1..3, chi^4, chi^5.
For a torus weight: Phi_f(s), f = coefficient of a word, is a power series in s with coefficients polynomial in the modes. Checks:
 (a) number of independent leading coefficients per level = word count of the formula;  (b) every leading coefficient is kappa-invariant (operators of reduced_model.py).
Control: the naive endpoint (psi_5 not deformed).      Arithmetic mod p.  Usage: hook_holonomy.py naive(0/1) w1 w2 w3 s   (doubled weights)"""
import sys,time
from collections import defaultdict
NAIVE=int(sys.argv[1]); w=tuple(map(int,sys.argv[2:5])); s0=int(sys.argv[5]); C=sys.argv[6] if len(sys.argv)>6 else '2'
sys.argv=['x',C,'0']
import reduced_model as rm
P=rm.P; EPS=rm.EPS; t0=time.time(); f=rm.words(w,s0); LMAX=max(f); NU2=sum(w)
# states: (word in U(L), I) with I sorted tuple of D^{i4} on the right; letters 0..2 nabla, 3,4 chi^4,chi^5
def par(u): return sum(1 for a in u if a>2)&1
def derD5(i,u):                 # D^{i5} acting on a word as an odd derivation
    o=defaultdict(int); sg=1
    for t,a in enumerate(u):
        if a==i: o[u[:t]+(4,)+u[t+1:]]-=sg
        elif a==3:              # eps^{54}=-1
            for (x,j,l),e in EPS.items():
                if x==i:
                    o[u[:t]+(j,l)+u[t+1:]]-=2*sg*e
        if a>2: sg=-sg
    return o                    # [nabla_j,nabla_l] summed with eps gives 2 eps^{ijl} nabla_j nabla_l
from functools import lru_cache
@lru_cache(maxsize=None)
def R(u,I,y):                   # (u D^4_I) * y,  y = ('n',i) | ('c',B) | ('4',i) | ('5',i);  result dict as tuple of items
    o=defaultdict(int)
    if y[0]=='4':
        if y[1] in I: return ()
        k=sum(1 for a in I if a>y[1]); return (((u,tuple(sorted(I+(y[1],)))),(-1)**k),)
    if not I:
        if y[0]=='n': return (((u+(y[1],),()),1),)
        if y[0]=='c': return (((u+(3+y[1],),()),1),)
        for v,c in derD5(y[1],u).items(): o[(v,())]+=-(-1)**par(u)*c     # u D = -(-1)^|u| D(u) modulo D^5 U_ext
        return tuple(o.items())
    d=I[-1]; J=I[:-1]; odd=y[0]!='n'
    for (v,K),c in R(u,J,y):                                             # d y = (-1)^|y| y d + [d,y}
        for st,c2 in R(v,K,('4',d)): o[st]+=(-1 if odd else 1)*c*c2
    if y[0]=='n':
        if y[1]==d:
            for st,c in R(u,J,('c',0)): o[st]-=c
    elif y[0]=='c':
        if y[1]==1:                                                      # eps^{45}=+1
            for (x,j,l),e in EPS.items():
                if x==d:
                    for (v,K),c in R(u,J,('n',j)):
                        for st,c2 in R(v,K,('n',l)): o[st]+=2*e*c*c2
    else:
        for (x,j,l),e in EPS.items():
            if x==d and j==y[1]:
                for st,c in R(u,J,('n',l)): o[st]+=2*e*c
    return tuple((a,b) for a,b in o.items() if b)
# connection: list (t-power m, s-power, generator, letter, coefficient, nu2)
A=[]
for n in range(1,LMAX+1):
    for i in range(3):
        A.append((n,0,('x',i,n),('n',i),1,2))
        A.append((n,0,('p',i,0,n),('4',i),n,1)); A.append((n,0,('p',i,1,n),('5',i),n,1))
        if not NAIVE and n>1: A.append((n-1,1,('p',i,1,n),('5',i),-(n-1),1))
A=[a for a in A if a[4]]
# W by powers of t: W[p][(sp,evens,odds,state)] ; prune by nu and by total mode weight
W=[defaultdict(int) for _ in range(LMAX+1)]; W[0][(0,(),(),((),()))]=1
def nu(e,o): return 2*len(e)+len(o)
for p in range(1,LMAX+1):
    ip=pow(p,P-2,P)
    for m,sp,g,y,c,v in A:
        if m>p: continue
        for (s1,e,o,(u,I)),k in W[p-m].items():
            if nu(e,o)+v>NU2 or p+s1+sp>LMAX: continue
            if g[0]=='p':
                if g in o: continue
                sg=(-1)**(par(u)+len(I)); pos=sum(1 for z in o if z>g); sg*=(-1)**pos; e2,o2=e,tuple(sorted(o+(g,)))
            else: sg=1; e2,o2=tuple(sorted(e+(g,))),o
            for st,c2 in R(u,I,y):
                key=(s1+sp,e2,o2,st); W[p][key]=(W[p][key]+k*c*c2*sg*ip)%P
def wt(e,o):
    H=len(o); a=[0]*3; h=[0]*3; b=0
    for z in e: a[z[1]]+=1
    for z in o: h[z[1]]+=1; b+=1 if z[2]==0 else -1
    return tuple(2*a[i]+H-2*h[i] for i in range(3)),b
Phi=defaultdict(lambda:defaultdict(int))        # word -> {(level,mono):coef}
for p in range(LMAX+1):
    for (sp,e,o,(u,I)),k in W[p].items():
        if I or nu(e,o)!=NU2 or not k: continue
        if wt(e,o)!=(w,s0): continue
        Phi[u][(p+sp,(e,o))]=(Phi[u][(p+sp,(e,o))]+k)%P
# leading terms: eliminate with the smallest level first
piv={}
for u,row in Phi.items():
    r={k:v for k,v in row.items() if v}
    while r:
        k=min(r)
        if k in piv:
            q=piv[k]; c=r[k]
            for a,b in q.items():
                v=(r.get(a,0)-c*b)%P
                if v: r[a]=v
                else: r.pop(a,None)
        else:
            iv=pow(r[k],P-2,P); piv[k]={a:b*iv%P for a,b in r.items()}; break
lead=defaultdict(int); bad=0
for (lev,_),q in piv.items():
    lead[lev]+=1; F={m:v for (l,m),v in q.items() if l==lev}
    for k in range(3):
        for B in (0,1):
            for j in range(lev):
                out=defaultdict(int)
                for m,v in F.items():
                    for key,z in rm.act(m,k,B,j).items(): out[key]=(out[key]+v*z)%P
                if any(out.values()): bad+=1
print(f"{'naive' if NAIVE else 'split'} endpoint, weight ({w[0]/2:g},{w[1]/2:g},{w[2]/2:g}; {s0}), c={C}: words {len(Phi)} (formula {sum(f.values())}); leading terms per level {dict(sorted(lead.items()))}, formula {dict(sorted(f.items()))}; non-invariant (leading term, kappa mode) pairs {bad}  {time.time()-t0:.0f}s")
