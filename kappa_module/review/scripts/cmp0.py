import json,sys,contextlib,io
sys.argv=['x','2','/dev/null']
with contextlib.redirect_stdout(io.StringIO()):
    import refined_poles as r
from pole_sum_core import V,S8,C8,mul,irreps
T={}
for D2,N,l,v in json.load(open('out/t.json')): T.setdefault(D2,{})[(N,tuple(l))]=v
# predicted excess of c=0: families 8c(level2),1(level2),8v(level3) times Sym(y_m>=3) Lambda(S_l), poles a>=N+1.  levels in units of 1.
g=14
F=[{} for _ in range(g+1)]; F[0]={0:{(0,0,0,0):1}}
def tens(F,lev,kind,ferm):
    from pole_sum_core import E
    rng=range(g,lev-1,-1) if ferm else range(lev,g+1)
    for d in rng:
        for i,chi in E[kind].items():
            if lev*i>d: break
            r.padd(F[d],r.pmul(F[d-lev*i],chi),1 if (ferm or i%2) else -1,0)
for m in range(3,g+1): tens(F,m,'v',False)
for l in range(1,g): tens(F,l+1,'s',True)
fam=[(2,{w:1 for w in C8}),(2,{(0,0,0,0):1}),(3,{w:1 for w in V})]
X=[{} for _ in range(g+1)]
for lev,chi in fam:
    for d in range(lev,g+1): r.padd(X[d],r.pmul(F[d-lev],chi))
I=[irreps(x.get(0,{})) for x in X]
for D2 in (15,16):
    H={(N,tuple(l)):v for N,l,v in json.load(open(f'out/c0_{D2}.json'))[1]}; t=T[D2]
    diff={k:H.get(k,0)-t.get(k,0) for k in set(H)|set(t) if H.get(k,0)!=t.get(k,0)}
    keys=set(H)|set(t); pred={}
    for N2 in {k[0] for k in keys}|set(range(0,D2-3)):
        if D2>2*N2+4 or (D2+N2)%2: continue
        for rr in range(0,(D2-N2)//2): # r<=D-N-1
            for l,v in I[rr].items():
                if l[0]<=N2 and (N2-l[0])%2==0: pred[(N2,l)]=pred.get((N2,l),0)+v
    pred={k:v for k,v in pred.items() if v}
    print(f"D={D2/2}: classes where c=0 differs {len(diff)}, excess values {sorted(set(diff.values()))}; predicted excess from the 3 missing families matches: {pred==diff}")
print([ (k,v,'H_c0',json.load is not None) for k,v in diff.items() if v==2])
A={(N,tuple(l)):v for N,l,v in json.load(open('results/A_target_n12.json'))['12']}
bad=0;c=0
for D2,x in T.items():
    for (N,l),v in x.items():
        if (D2+N)//2+1==12: c+=1; bad+=A.get((N,l),0)!=v
print("range_target vs A_n definition at n=12: classes",c,"mismatch",bad)
