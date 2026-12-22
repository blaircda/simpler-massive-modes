"""Closed formula of PROOF_HOOK.md for Lam=(l1,l2,l3,m,m) at nu=l1+l2+l3 (all weights DOUBLED on input):
   sum over b (b=2m, 2m+2, ..., 2 l3) of  q^(a+2b) [a+b,b]_q f^alpha(q) f^beta(q),   exponent of q = n-1,
   alpha=(l1-b/2,l2-b/2,l3-b/2), a=|alpha|, beta = transpose of (b/2+m, b/2-m), f^mu = fake degree (standard tableaux by major index)."""
def pm(a,b):
    o=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): o[i+j]+=x*y
    return o
def pd(a,b):
    a=a[:]; q=[0]*(len(a)-len(b)+1)
    for i in range(len(q)-1,-1,-1):
        q[i]=a[i+len(b)-1]
        if q[i]:
            for j,y in enumerate(b): a[i+j]-=q[i]*y
    assert not any(a); return q
def fact(r):
    o=[1]
    for i in range(1,r+1): o=pm(o,[1]*i)
    return o
def fake(l):
    l=[a for a in l if a]; num=fact(sum(l))
    for i,a in enumerate(l):
        for j in range(a): num=pd(num,[1]*(a-j-1+sum(1 for b in l[i+1:] if b>j)+1))
    return [0]*sum(i*a for i,a in enumerate(l))+num
def hook(L,chi=2,transpose=True,qshuffle=True,all_b=True):          # keyword arguments only for the negative controls of hook_poles.py
    l1,l2,l3,m,m5=L; assert m==m5>=0 and l1>=l2>=l3>=m and len({x%2 for x in L})==1
    out={}
    for b in range(m,l3+1,2):
        al=((l1-b)//2,(l2-b)//2,(l3-b)//2); a=sum(al); bp=((b+m)//2,(b-m)//2); be=[(1 if bp[0]>i else 0)+(1 if bp[1]>i else 0) for i in range(bp[0])] if transpose else bp
        sh=pd(fact(a+b),pm(fact(a),fact(b))); t=pm(pm(sh if qshuffle else [sum(sh)],fake(al)),fake(be))
        if b>m and not all_b: continue
        for i,c in enumerate(t):
            if c: out[i+a+chi*b]=out.get(i+a+chi*b,0)+c
    return out
def family(nu2):
    for l1 in range(nu2,-1,-1):
        for l2 in range(min(l1,nu2-l1),-1,-1):
            l3=nu2-l1-l2
            if l3<=l2 and (l1-l2)%2==0 and (l1-l3)%2==0:
                for m in range(l3%2,l3+1,2): yield (l1,l2,l3,m,m)
