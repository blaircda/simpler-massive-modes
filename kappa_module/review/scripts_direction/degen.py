"""Upper bounds for H by degeneration.  Give degrees to the 10 x's and 16 theta's.  The part of lowest degree of an element of H is invariant under the lowest part Q^- of every
kappa component (all modes j>=0) and under Diff_+, in P/(initial forms of x(t)^2).  So dim(invariants of Q^-) >= dim H, level by level and weight by weight.
Model 'U': x in a maximal isotropic U: degree 0, theta: 1, x in U*: 2.   typ=0: U=(+++++) up to even sign flips, typ=1: (++++-).   'split': x 0, theta 1 (Q x dropped).  'full': H itself.
Usage: degen.py model nu2 L0 L1 w1..w5 [flips e.g. 45]"""
import sys,time
src=open('kext2.py').read().rsplit('if __name__',1)[0]; exec(src)
def setup(model,sgn):
    if model=='full': return None
    if model=='split': return ([0]*10,[1]*16)
    dx=[0]*10
    for mu,i in XI.items(): dx[i]=0 if mu[1]==sgn[mu[0]] else 2
    return (dx,[1]*16)
def terms(kap,deg):
    T=[]; X=[]
    for i,s in enumerate(TH):
        for mu in MU:
            r=gam(mu,kap)
            if r and r[0]==s: T.append((i,r[1],XI[mu]))
    for i,L in BIV[kap].items():
        for f,nu,ti in L: X.append((i,f,nu,ti))
    if deg:
        dx,dt=deg
        m=min([dx[x]-dt[i] for i,f,x in T]+[dx[nu]+dt[ti]-dx[i] for i,f,nu,ti in X])
        T=[z for z in T if dx[z[2]]-dt[z[0]]==m]; X=[z for z in X if dx[z[2]]+dt[z[3]]-dx[z[0]]==m]
    a=defaultdict(list); b=defaultdict(list)
    for i,f,x in T: a[i].append((f,x))
    for i,f,nu,ti in X: b[i].append((f,nu,ti))
    return a,b
def Qd(mon,j,ab):
    a_,b_=ab; xs,ts=mon; o=defaultdict(int)
    for k,(n,i) in enumerate(ts):
        if n-j>=1:
            for f,x in a_.get(i,()): o[(insx(xs,(n-j,x)),ts[:k]+ts[k+1:])]+=f*(-1)**k
    for g in set(xs):
        n,i=g
        if i not in b_: continue
        m=xs.count(g); l=list(xs); l.remove(g); rest=tuple(l)
        for f,nu,ti in b_[i]:
            for a in range(1,n-j):
                b=n-j-a; r=inst(ts,(b,ti))
                if r: o[(insx(rest,(a,nu)),r[0])]+=m*f*b*r[1]
    return o
def rund(nu2,l,w,deg,jmax=None):
    B=[m for m in basis(nu2,l,w)[0] if not bad(m[0])]; n=len(B)
    if not n: return 0,0
    TT=[terms(k,deg) for k in KA]; nc=n+150; proj={}; rows=[]
    for m in B:
        r=defaultdict(int)
        def put(tag,o):
            for (xs,ts),v in o.items():
                for (ys,c) in nf(xs):
                    key=(tag,ys,ts); q=proj.get(key)
                    if q is None: q=proj[key]=[(random.randrange(nc),random.randrange(1,P)) for _ in range(5)]
                    for i,z in q: r[i]+=v*c*z
        for j in range(0,l if jmax is None else min(l,jmax+1)):
            for t,ab in enumerate(TT): put((j,t),Qd(m,j,ab))
        for j in (1,2):
            if l>j: put(('L',j),Lj(m,j))
        rows.append(r)
    return n-rank2([],rows,nc)[1],n
if __name__=="__main__":
    model=sys.argv[1]; nu2,L0,L1=map(int,sys.argv[2:5]); w=tuple(map(int,sys.argv[5:10])); fl=sys.argv[10] if len(sys.argv)>10 else ''
    sg=[1]*5
    for c in fl: sg[int(c)-1]=-1
    t=time.time(); deg=setup(model,sg); row={}
    for l in range(L0,L1+1): row[l],n=rund(nu2,l,w,deg)
    print(model,'flips',fl or '-',"nu",nu2/2,"w",tuple(x/2 for x in w),"by level",row,"sum",sum(row.values()),"U(L)",expected(nu2,'H').get(w,0),"dim",n,f"{time.time()-t:.0f}s",flush=True)
