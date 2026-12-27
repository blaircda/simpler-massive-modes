"""Lemmas 3.7 and 3.8 by exact ranks mod 2^31-1 (own code).  Products over d slots (e of type S) on Delta_K.
Also reports whether independence fails just outside the hypotheses, so that the test is not empty.   usage: t_slots.py dmax Kmax"""
import itertools, sys, time
P=(1<<31)-1
def comps(K,d):
    if d==1:
        if K>=2: yield (K,)
        return
    for k in range(2,K-2*(d-1)+1):
        for r in comps(K-k,d-1): yield (k,)+r
def funcs(typ,L):                 # list of (level, tag, index)
    o=[(1,'1',0)]
    for p in range(1,L+1):
        l=2*p+1 if typ=='x' else 2*p
        if l<=L: o.append((l,'e',p))
    for j in range(2,L+2):
        l=2*j if typ=='x' else 2*j-1
        if l<=L: o.append((l,'d',j))
    return o
def val(f,k):
    if f[1]=='1': return 1
    if f[1]=='d': return int(k==f[2])
    return 2*pow((2*k-2*f[2]-1)%P,P-2,P)%P
def rank(rows):
    piv={}
    for r in rows:
        r=list(r); 
        for c,pr in piv.items():
            if r[c]:
                x=r[c]; r=[(a-x*b)%P for a,b in zip(r,pr)]
        c=next((i for i,a in enumerate(r) if a),None)
        if c is None: continue
        iv=pow(r[c],P-2,P); piv[c]=[a*iv%P for a in r]
    return len(piv)
def run(d,e,K,Rmax,plus,strict=True):
    """products with B nonempty and r<=Rmax; if plus add (k_i-k_i0)g"""
    typ=['S']*e+['x']*(d-e); pts=list(comps(K,d)); rows=[]; n=0
    fs=[funcs(t,Rmax) for t in typ]; V=[{(f,k):val(f,k) for f in fl for k in range(2,K+1)} for fl in fs]
    def go(i,r,g):
        if i==d:
            B=[j for j in range(d) if g[j][1]=='1']
            if not B: return
            base=[]
            for k in pts:
                x=1
                for j in range(d): x=x*V[j][(g[j],k[j])]%P
                base.append(x)
            rows.append(base)
            if plus:
                for j in B[1:]: rows.append([x*(k[j]-k[B[0]])%P for x,k in zip(base,pts)])
            return
        for f in fs[i]:
            if r+f[0]+(d-i-1)<=Rmax: go(i+1,r+f[0],g+[f])
    go(0,0,[])
    if len(rows)>900 or len(pts)>6000: return None
    return len(rows),rank(rows),len(pts)
dmax,Kmax=int(sys.argv[1]),int(sys.argv[2]); t=time.time(); bad=[[],[]]; cnt=[0,0]; out=[0,0]; skipped=0
for d in range(1,dmax+1):
    for e in range(0,d+1):
        for K in range(2*d,Kmax+1):
            R=(2*K-e)//4                                 # 2r+e/2<=K
            if R<d: continue
            r=run(d,e,K,R,False)
            if r is None: skipped+=1
            else:
                cnt[0]+=1
                if r[0]!=r[1]: bad[0].append((d,e,K,r))
            R2=min(R,(K-1)//2)                           # and 2r+1<=K
            if R2>=d:
                r=run(d,e,K,R2,True)
                if r is None: skipped+=1
                else:
                    cnt[1]+=1
                    if r[0]!=r[1]: bad[1].append((d,e,K,r))
            r=run(d,e,K,R+2,False)
            if r and r[0]!=r[1]: out[0]+=1
            if e==0 and K%2==0:
                r=run(d,e,K,R,True)
                if r and r[0]!=r[1]: out[1]+=1
    print("d",d,"cases so far",cnt,"failures",bad,"skipped",skipped,"| failures outside the hypotheses (expected >0):",out,"%.0fs"%(time.time()-t),flush=True)
