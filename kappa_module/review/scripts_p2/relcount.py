"""Prop 4 with my own rows (closed-form slot functions, not U_x/U_S): relations vs table, per sector; R>=3 and also R<3; N>=0; h any (also h<1)"""
from fractions import Fraction as Q
from myrows import ux,wS,rank,g1,f1
from math import floor
def sec(s,N2,D2):
    es={'xx':0,'xS':1,'SS':2}[s[:2]]; K=(D2+es)//2; R2=D2-N2-2; lev=lambda r:2*r<=R2; ty=s[2:]
    pts=[(k,K-k) for k in range(2,K-1)]
    us=[(lambda m:lambda k:ux(m,k))(m) for m in range(3,60) if lev(m+1)]; ws=[(lambda l:lambda k:wS(l,k))(l) for l in range(1,60) if lev(l+2)]
    two=lev(2)
    if es==1:
        rows=[[u(a) for a,b in pts] for u in us]+[[w(b) for a,b in pts] for w in ws]
        if two: rows.append([Q(1) if ty=='56' else g1(b)-f1(a) for a,b in pts])
    else:
        fs=us if es==0 else ws; sg={'xx1':1,'xx28':-1,'xx35v':1,'SS1':-1,'SS28':1,'SS35s':-1}[s]
        rows=[[u(a)+sg*u(b) for a,b in pts] for u in fs]
        if two and s in('xx35v','SS28'): rows.append([Q(1)]*len(pts))
        if two and s=='SS1': rows.append([g1(a)-g1(b) for a,b in pts])
    return pts,rows
def pred(s,h2):
    h=Q(h2,2)
    if s in('xS56','xS8c'): v=max(0,h-Q(7,2)); return 1 if (s=='xS8c' and h2==7) else int(v)
    a={'xx1':5,'xx28':4,'xx35v':3,'SS1':1,'SS28':2,'SS35s':3}[s]; return max(0,floor((h-a)/2))
res={}
for s in('xx1','xx28','xx35v','SS1','SS28','SS35s','xS56','xS8c'):
    odd=s[:2]=='xS'
    for N2 in range(odd,20,2):
        for D2 in range(4+odd,2*N2+30,2):
            R=Q(D2-N2-2,2)
            pts,rows=sec(s,N2,D2)
            if not rows: continue
            if not pts: rel=len(rows)
            else: rel=len(rows)-rank(rows)
            key=("R>=3" if R>=3 else "R<3")+(" N>=3" if N2>=6 else " N<3"); t=res.setdefault(key,[0,0,[]]); t[0]+=1
            if rel!=pred(s,D2-2*N2): t[1]+=1; t[2].append((s,N2/2,D2/2,rel,pred(s,D2-2*N2)))
for k,t in res.items(): print(k,"cases",t[0],"differences",t[1],t[2][:12])
