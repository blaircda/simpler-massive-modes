"""Referee's own rows for the p=2 (and p=1) blocks, from closed forms only (no import of the author's scripts).
xhat_k=[t^k]x(t)(1+t)^-k, Shat_k=[s^k]S, s=t+t^2, phi=1,z=2,tau=-1/2,c=1.  Multiplicity = dim E_1 - rank(rows at levels r<=R), R=D-N-1."""
from fractions import Fraction as Q
from functools import lru_cache
def gb(n,k):
    if k<0: return Q(0)
    r=Q(1)
    for i in range(k): r=r*(n-i)/(i+1)
    return r
@lru_cache(None)
def mx(m,k): return gb(-k,k-m)/gb(-k,k-1)                 # t^m in an x slot over the lead t
tau=Q(-1,2)
def ux(m,k): return mx(m,k)-tau**(m-1)                    # y_m, free null coordinate
@lru_cache(None)
def wS(l,kp):                                             # S_l in an S slot over the lead g0=-t/(1+2t); kp=k+1
    k=kp-1; return Q(l,k)*gb(-k,k-l)/(gb(Q(-1,2),k)*4**k/2)
f1=lambda k:Q(k-1,2); f2=lambda k:Q((k-1)*(k-2),24); g1=lambda kp:Q(kp-2,6)
def rank(rows):
    A=[r[:] for r in rows if any(r)]; r=0
    if not A: return 0
    for c in range(len(A[0])):
        p=next((i for i in range(r,len(A)) if A[i][c]),None)
        if p is None: continue
        A[r],A[p]=A[p],A[r]
        for i in range(r+1,len(A)):
            if A[i][c]: f=A[i][c]/A[r][c]; A[i]=[x-f*y for x,y in zip(A[i],A[r])]
        r+=1
    return r
def system(ty,N2,D2,F2=f2,mu=Q(1)):
    """returns (dim, rows). D2,N2 doubled"""
    R2=D2-N2-2                                            # doubled R
    lev=lambda r: 2*r<=R2
    if ty in('8c','56'):
        K=(D2+1)//2; pts=[(k,K-k) for k in range(2,K-1)]; rows=[]
        m=3
        while lev(m+1): rows.append([ux(m,a) for a,b in pts]); m+=1
        l=1
        while lev(l+2): rows.append([wS(l,b) for a,b in pts]); l+=1
        if lev(2): rows.append([Q(1) if ty=='56' else g1(b)-f1(a) for a,b in pts])
        return len(pts),rows
    D=D2//2; K=D+1; sx={'1':1,'35v':1,'28':-1}.get(ty); ss={'1':-1,'35s':-1,'28':1}.get(ty)
    px=[(a,D-a) for a in range(2,D//2+1) if D-a>=2 and (sx==1 or 2*a!=D)] if sx else []
    ps=[(a,K-a) for a in range(2,K//2+1) if K-a>=2 and (ss==1 or 2*a!=K)] if ss else []
    # weight of an unordered pair: a!=b counted twice (both orders), a==b once
    wx=[2-(a==b) for a,b in px]; wS_=[2-(a==b) for a,b in ps]
    rx=lambda h:[w*h(a,b) for (a,b),w in zip(px,wx)]; rs=lambda h:[w*h(a,b) for (a,b),w in zip(ps,wS_)]
    zx=[Q(0)]*len(px); zs=[Q(0)]*len(ps); rows=[]
    m=3
    while lev(m+1):
        if sx: rows.append(rx(lambda a,b:ux(m,b)+sx*ux(m,a))+zs)
        m+=1
    l=1
    while lev(l+2):
        if ss:
            mix=rx(lambda a,b:l*(mx(l+1,a)+mx(l+1,b))) if ty=='1' else zx
            rows.append(mix+rs(lambda a,b:wS(l,b)+ss*wS(l,a)))
        l+=1
    if lev(2):
        if ty=='35v': rows.append(rx(lambda a,b:Q(1)))
        if ty=='28': rows.append(rx(lambda a,b:mu*(f1(a)-f1(b)))+rs(lambda a,b:Q(1)))
        if ty=='1': rows.append(rx(lambda a,b:f1(a)*f1(b)-F2(a)-F2(b))+rs(lambda a,b:g1(a)-g1(b)))
    return len(px)+len(ps),rows
def mult(ty,N2,D2,**kw):
    d,r=system(ty,N2,D2,**kw); return d-rank(r)
LAM={'1':(0,0,0,0),'28':(2,2,0,0),'35v':(4,0,0,0),'8c':(1,1,1,-1),'56':(3,1,1,1),'35s':(2,2,2,2)}
fl=lambda a,b:a//b
def formula(ty,N2,D2):
    """own closed count [k=1]-[k=2]+[k=3] at nu^(N+2), from the characters (direct enumeration)"""
    LV={'1':(1,1),'28':(1,1),'35v':(1,0),'35s':(0,1),'8c':(1,1),'56':(1,1)}
    if ty in('8c','56'):
        if D2%2==0: e1=0
        else: e1=max(0,(D2+1)//2-3)
    else:
        if D2%2: e1=0
        else:
            D=D2//2; nx=max(0,D-3); ns=max(0,D-2)
            e1={'1':(nx+1)//2+ns//2,'28':nx//2+(ns+1)//2,'35v':(nx+1)//2,'35s':ns//2}[ty]
    # k=2: q^(2N+2)/(1-q) (8v+8s)(8v(q+q^3+..)+8s(q^2+q^3+..)) at q^(N+D): exponent D-N-2 (doubled)
    x2=D2-N2-4; e2=0
    if x2>=0 and x2%2==0:
        for j in range(1,x2//2+1):
            if ty=='35v': e2+= (j==1 or j>=3)
            elif ty=='35s': e2+= j>=2
            else: e2+= (j==1 or j>=3)+(j>=2)
    LF={'1':(0,8),'8c':(1,7),'28':(2,6),'56':(3,5),'35v':(4,),'35s':(4,)}[ty]; e3=0
    for f in LF:
        j=D2-2*N2-6-f
        if j>=0 and j%2==0: e3+=j//4+1
    return e1-e2+e3,e1,e2,e3
if __name__=="__main__":
    # all N, D: rows against formula
    bad=tot=0
    for ty in LAM:
        for N2 in range(0,21):
            if (LAM[ty][0]+N2)%2 or LAM[ty][0]>N2: continue
            for D2 in range(N2%2,2*N2+31,2):
                w=mult(ty,N2,D2); f=formula(ty,N2,D2)[0]; tot+=1
                if w!=f: bad+=1; print("diff",ty,N2/2,D2/2,w,f)
    print("rows vs formula: cases",tot,"bad",bad)
