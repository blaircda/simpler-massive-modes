"""Test for candidate (b): could gr U(L)* (levels from the pole sum A) be a graded subspace of the free words with level #nabla+2#chi+maj?
Necessary: A_{Lam,nu}(q) <= Free_{Lam,nu}(q) coefficient by coefficient. Reuses maj_rule.py code (exec), keeps irr of free words."""
import sys,re
import os; K=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','')
src=open(K+'maj_rule.py').read()
src=src.replace("    c=[0,0,0]; fail=[]\n","    c=[0,0,0]; fail=[]; FREE[nu2]={l:dict(o) for l,o in irr.items()}\n").replace("print(","NOP(")
FREE={}; NOP=lambda *a,**k:None
NU2=int(sys.argv[1]); NM=int(sys.argv[2]); sys.argv=['x',str(NU2),str(NM)]
exec(compile(src,'maj','exec'))
xi=lambda L:(L[0]+L[1]+L[2]+L[3]-L[4])
from collections import defaultdict
R=defaultdict(lambda:[0,0,0]); ex_=[]
for nu2 in range(2,NU2+1):
    Ls=set(FREE[nu2])|{l for (m,l) in A if m==nu2}
    for L in Ls:
        a=A.get((nu2,L),{}); f=FREE[nu2].get(L,{})
        gap=(nu2-xi(L))//2
        if not a: R[gap][2]+=1; continue
        viol=sum(max(0,a[k]-f.get(k,0)) for k in a); 
        R[gap][0]+=1; R[gap][1]+=viol>0
        if viol and nu2<=8: ex_.append((nu2/2,tuple(x/2 for x in L),'gap',gap,'free',dict(sorted(f.items())),'A',dict(sorted(a.items()))))
for g in sorted(R): print("gap",g,"irreps with A!=0:",R[g][0]," A not <= Free:",R[g][1]," A=0 but free words present:",R[g][2])
for e in sorted(ex_): print(*e)
