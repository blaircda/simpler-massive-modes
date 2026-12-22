"""Audit of the bookkeeping in the proofs of Lemma I / I+ (d>=3): counts at every stage, compared with the text's claims."""
import itertools
from fractions import Fraction as F
lv=lambda t,R:[l for l in range(1,R+1) if not(t=='x' and l==2)]
isd=lambda t,l:(l>1) and ((t=='x' and l%2==0) or (t=='S' and l%2==1))
pos=lambda t,l:F(l+(t=='S'),2)          # location of pole/delta of a non-1 function
viol={'IH range':0,'I margin<1':0,'I+ margin<2 (not last case)':0,'leadless e_p kappa_* usable & unresolved':0,'pole coincidence':0}
allSmin={}; exmax={}; Cmin={}; textS=0; cnt=0; minmarg=99
for d in (3,4,5):
  for types in itertools.combinations_with_replacement('Sx',d):
    e=types.count('S')
    for K in range(2*d,{3:36,4:27,5:22}[d]+1):
        R=(2*K-e)//4
        if R<d: continue
        for t in set(types):
            rest=list(types); rest.remove(t); e2=rest.count('S')
            H=[h for h in itertools.product(*[lv(u,R) for u in rest]) if sum(h)<=R-1]
            lead=[h for h in H if 1 in h]; none=[h for h in H if 1 not in h]
            oms=sorted({sum(h) for h in lead})
            for om in oms:
                V=R-om; pts=set(range(2,2*V+1)); cnt+=1
                if not all(F(2*om)+F(e2,2)<=K-k for k in pts): viol['IH range']+=1
                ex=set()
                for g in none:
                    ks=K-sum(pos(u,l) for u,l in zip(rest,g))
                    if all(isd(u,l) for u,l in zip(rest,g)):
                        if ks in pts: ex.add(ks)
                    elif ks in pts:
                        red=[sum(g)-l+1 for u,l in zip(rest,g) if not isd(u,l)]
                        if max(red)<=om: viol['leadless e_p kappa_* usable & unresolved']+=1
                exmax[(V)]=max(exmax.get(V,0),len(ex))
                nu=len([l for l in lv(t,V) if l>1]); 
                slotpoles={pos(t,l) for l in lv(t,V) if l>1}
                for nB in (1,2):
                    hs=[h for h in lead if sum(h)==om and (h.count(1)==1)==(nB==1)]
                    if not hs: continue
                    worst=99
                    for h in hs:
                        rp=set()
                        if nB==1:
                            i=h.index(1); u=rest[i]
                            for l in lv(u,V):
                                if l>1 and not isd(u,l):
                                    g=list(h); g[i]=l; rp.add(K-sum(pos(a,b) for a,b in zip(rest,g)))
                            if rp&slotpoles: viol['pole coincidence']+=1
                        m=len(pts)-len(ex)-nu-len(rp); worst=min(worst,m)
                        if m<1: viol['I margin<1']+=1
                        if V>=2 and K>=2*R+1 and m<2 and not (e==d and nB==1 and V==2): viol['I+ margin<2 (not last case)']+=1
                        if e==d and nB==1 and V==2:
                            C=K-sum(pos(a,b) for a,b in zip(rest,h) if b>1); Cmin[d]=min(Cmin.get(d,99),C)
                    if e==d and nB==2 and K>=2*R+1:
                        allSmin.setdefault(V,99); allSmin[V]=min(allSmin[V],worst)
print("stages",cnt,viol)
print("max # of all-delta exclusions by V:",{V:n for V,n in sorted(exmax.items()) if n}," bound V/2-5/2")
print("all-S, |B(h)|>=2: actual margin by V",dict(sorted(allSmin.items())),"; text claims >= V+1")
print("last case: min C by d",{k:float(v) for k,v in Cmin.items()})
# d=2 analogue of last case: SS, R=3,K=7 -> C
print("d=2, SS: smallest K with V=2 stage (R=3): K>=2R+e/2=7, so C=7 (zeros 2,3,4 and 5,4,3)")
