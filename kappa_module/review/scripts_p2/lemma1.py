"""Lemma 1 test on the function side: the T^0 polar rows with NO lead (y y', y S, S S'), which Lemma 1 says are implied, must lie in the span of the listed rows."""
from fractions import Fraction as Q
from myrows import ux,wS,system,rank,LAM
tot=bad=extra=0; ex=[]
for ty in LAM:
    for N2 in range(0,17):
        if (LAM[ty][0]+N2)%2 or LAM[ty][0]>N2: continue
        for D2 in range(N2%2+4,2*N2+21,2):
            d,rows=system(ty,N2,D2); R2=D2-N2-2; lev=lambda r:2*r<=R2; add=[]
            if d==0: continue
            if ty in('8c','56'):
                K=(D2+1)//2; pts=[(k,K-k) for k in range(2,K-1)]
                add=[[ux(m,a)*wS(l,b) for a,b in pts] for m in range(3,40) for l in range(1,40) if lev(m+l+1)]
            else:
                D=D2//2;K=D+1; sx={'1':1,'35v':1,'28':-1}.get(ty); ss={'1':-1,'35s':-1,'28':1}.get(ty)
                px=[(a,D-a) for a in range(2,D//2+1) if D-a>=2 and (sx==1 or 2*a!=D)] if sx else []
                ps=[(a,K-a) for a in range(2,K//2+1) if K-a>=2 and (ss==1 or 2*a!=K)] if ss else []
                if sx: add+=[[(2-(a==b))*(ux(m,a)*ux(n,b)+sx*ux(n,a)*ux(m,b)) for a,b in px]+[Q(0)]*len(ps) for m in range(3,40) for n in range(m+(sx==-1),40) if lev(m+n)]
                if ss: add+=[[Q(0)]*len(px)+[(2-(a==b))*(wS(m,a)*wS(n,b)+ss*wS(n,a)*wS(m,b)) for a,b in ps] for m in range(1,40) for n in range(m+(ss==-1),40) if lev(m+n+2)]
            if not add: continue
            r0=rank(rows); r1=rank(rows+add); tot+=1; extra+=len(add)
            if r1!=r0: bad+=1; ex.append((ty,N2/2,D2/2,r0,r1))
print("blocks",tot,"leadless T^0 rows",extra,"blocks where they are NOT implied",bad,ex[:10])
