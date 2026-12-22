"""find the dictionary theta_S <-> psi_AB (signs), x scale, kappa scale, such that the full kappa action with negative-degree fields and psi_45 dropped IS the seven displayed symmetries.  Writes signs.py.
Also: constraint preserved; which of the 16 kappa's act how on the quotient."""
import itertools
import full as fm
from sp import *
from model import RED,rvar,RPAR
inv=lambda a:pow(a%P,P-2,P)
S_of=lambda A,B:tuple(-1 if i+1 in (A,B) else 1 for i in range(5)); T_of=lambda D,E:tuple(1 if i+1 in (D,E) else -1 for i in range(5))
names={('s',i,B):(i,B) for i in (1,2,3) for B in (4,5)}; names.update({('r',1):(2,3),('r',2):(1,3),('r',3):(1,2)})
inv_names={v:k for k,v in names.items()}
par_of={}                       # kappa_4 ~ kappa^{k5}, kappa_5 ~ kappa^{k4}, lambda ~ kappa^{45} by weight
for k in (1,2,3): par_of[(k,5)]=(4,k); par_of[(k,4)]=(5,k)
par_of[(4,5)]='lam'
deg=lambda t:(sum(t[1])-1) if t[0]=='t' else (0 if t[2]>0 else -4)      # 2*(sum w - nu)
def fullred(g,T,j):            # variation of a kept field in full model, dropping negative-degree fields and psi_45; error if theta_h appears
    t,n=g; nm=('x',t[1]-1,1) if t[0]=='X' else ('t',S_of(*names[t])); out={}
    for c,ev,od in fm.var(T,j)((nm,n)):
        if any(x[2]<0 for x,_ in ev): continue
        bad=False; o2=[]
        for x,m in od:
            mi=tuple(i+1 for i in range(5) if x[1][i]<0)
            assert len(mi)>0,'theta_h appears'
            if len(mi)==4 or mi==(4,5): bad=True
            else: o2.append((inv_names[mi],m))
        if bad: continue
        k=(tuple((('X',x[1]+1),m) for x,m in ev),tuple(o2)); out[k]=out.get(k,0)+c
    return {k:v%P for k,v in out.items() if v%P}
gens=[t[0] for t in RED]; J,N=1,5
FR={(g,DE):fullred((g,N),T_of(*DE),J) for g in gens for DE in par_of}; RR={(g,DE):derive({((((g,N),),()) if g[0]=='X' else ((),((g,N),))):1},rvar(par_of[DE],J),True) for g in gens for DE in par_of}
sol=[]
for sig in (1,-1):
    c=sig*fm.C0*inv(2)%P
    for s in itertools.product((1,-1),repeat=9):
        sg=dict(zip(gens[5:],s)); tau={}; ok=True
        for DE in par_of:
            for g in gens[5:]:
                a,bb=FR[(g,DE)],RR[(g,DE)]                    # theta=sg*psi, x=c X, kappa=tau kappa': Q psi = sg*c*tau*a = b
                if set(a)!=set(bb): ok=False;break
                for k in a:
                    t=bb[k]*inv(a[k]*sg[g]*c)%P
                    if tau.setdefault(DE,t)!=t: ok=False
            if not ok: break
        if not ok: continue
        for DE in par_of:
            for g in gens[:5]:
                a,bb=FR[(g,DE)],RR[(g,DE)]
                a2={k:v*inv(c)*c*tau[DE]*sg[k[1][0][0]]%P for k,v in a.items()}
                if a2!=bb: ok=False;break
            if not ok: break
        if ok: sol.append((c,sg,tau))
print("dictionaries found",len(sol))
c,sg,tau=sol[0]; print("x scale",c,"kappa scale",tau)
# full monomial translation: theta_S -> sg*psi, x -> c X
open('signs.py','w').write("SG="+repr({**{names[g]:(g,sg[g]) for g in gens[5:]},'x':c})+"\n")
# all 16 kappas on the quotient
kinds={}
for T in fm.KA:
    p=tuple(i+1 for i in range(5) if T[i]>0); r=[]
    for A in range(5): r.append(('x',A,1))
    for S in fm.TH:
        if S.count(-1)==2: r.append(('t',S))
    act=0; into45=0
    for nm in r:
        for co,ev,od in fm.var(T,J)((nm,N)):
            if any(x[2]<0 for x,_ in ev) or any(x[1].count(-1)==4 for x,_ in od): continue
            act+=1
    neg=0
    for nm in [('x',A,-1) for A in range(5)]+[('t',S) for S in fm.TH if S.count(-1)==4]:
        for co,ev,od in fm.var(T,J)((nm,N)):
            if all(x[2]>0 for x,_ in ev) and all(x[1].count(-1)<4 for x,_ in od): neg+=1
    th0=sum(all(x[2]>0 for x,_ in ev) for co,ev,od in fm.var(T,J)((('t',(1,)*5),N)))
    kinds[p]=(act,neg,th0)
print("kappa with + at positions p: (terms on degree-0 fields that survive, terms sending a negative coordinate to non-negative ones, surviving terms on theta_h):"); print(kinds)
# constraint: Q(x^2) in (x^2)
bad=0
for T in fm.KA:
    d=derive(fm.constraint(5),fm.var(T,1),True)
    # theta-linear: compare with ideal at the weight
    by=defaultdict(dict)
    for (ev,od),v in d.items():
        w=tuple(sum(z) for z in zip(*[tuple(2*x[2]*(x[1]==i) for i in range(5)) for x,_ in ev]+[x[1] for x,_ in od])); by[w][(ev,od)]=v
    for w,r in by.items(): bad+=bool(fm.Ech(fm.ideal(w,5,4)).red(r))
print("Q(x^2) not in (x^2):",bad,"of 16 kappas")
