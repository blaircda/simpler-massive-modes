"""Stratum k=2, phi=0: the kappa_2 zero mode acts as D_w (w in 8c), a derivation of C[z^+-1,T,y_m,S_l]:
 D T = w,  D z = -2c w.T,  D y_m^i = -c[(m-1) w g^i S_{m-1} + (g_j w y_m^j) g^i T / z],  D S_{m-1} = yslash_m w / z   (m>=3).
Check {D_a,D_b} = 2 delta_ab Z on generators, and read off Z at T=0.  Exact integers, c=1, z set to 1 after differentiation."""
import itertools, sys
from collections import defaultdict
# real 8x8 gamma^i_{a adot} from octonions: g^i (g^j)^T + g^j (g^i)^T = 2 delta
tri=[(1,2,3),(1,4,5),(1,7,6),(2,4,6),(2,5,7),(3,4,7),(3,6,5)]
mul=[[None]*8 for _ in range(8)]
for i in range(8): mul[0][i]=(i,1); mul[i][0]=(i,1)
for i in range(1,8): mul[i][i]=(0,-1)
for a,b,c in tri:
    for x,y,w in ((a,b,c),(b,c,a),(c,a,b)): mul[x][y]=(w,1); mul[y][x]=(w,-1)
g=[[[0]*8 for _ in range(8)] for _ in range(8)]
for i in range(8):
    for b in range(8): a,s=mul[i][b]; g[i][a][b]=s
for i in range(8):
    for j in range(8):
        for a in range(8):
            for b in range(8):
                assert sum(g[i][a][c]*g[j][b][c]+g[j][a][c]*g[i][b][c] for c in range(8))==(2 if i==j and a==b else 0)
# superpolynomials: key=(zpow, even tuple, odd tuple sorted)
def norm(od):
    od=list(od); s=1
    for i in range(1,len(od)):
        j=i
        while j and od[j-1]>od[j]: od[j-1],od[j]=od[j],od[j-1]; s=-s; j-=1
    return (tuple(od),s) if all(od[i]!=od[i+1] for i in range(len(od)-1)) else (None,0)
def add(A,k,v):
    A[k]=A.get(k,0)+v
    if A[k]==0: del A[k]
def gen_D(b,m):
    """images of generators under D_b"""
    def D(x):
        o={}
        if x[0]=='T': 
            if x[1]==b: o[(0,(),())]=1
        elif x[0]=='z': o[(0,(),(('T',b),))]=-2
        elif x[0]=='y':
            i=x[1]
            for a in range(8):
                if g[i][a][b]: add(o,(0,(),(('S',a),)),-(m-1)*g[i][a][b])
            for j in range(8):
                for a in range(8):
                    if g[j][a][b]:
                        for d in range(8):
                            if g[i][a][d]: add(o,(-1,(('y',j),),(('T',d),)),-g[j][a][b]*g[i][a][d])
        else:
            a=x[1]
            for j in range(8):
                if g[j][a][b]: add(o,(-1,(('y',j),),()),g[j][a][b])
        return o
    return D
def apply(D,A):
    out={}
    for (z,ev,od),v in A.items():
        def put(img,z0,e0,o1,o2,sg):
            for (dz,e,o),c in img.items():
                n,s=norm(o1+o+o2)
                if s: add(out,(z0+dz,tuple(sorted(e0+e)),n),v*c*s*sg)
        if z: put({k:z*c for k,c in D(('z',)).items()},z-1,ev,(),od,1)
        for i,x in enumerate(ev): put(D(x),z,ev[:i]+ev[i+1:],(),od,1)
        for i,x in enumerate(od): put(D(x),z,ev,od[:i],od[i+1:],(-1)**i)
    return out
ok=True
for m in (3,4,7):
    Ds=[gen_D(b,m) for b in range(8)]; gens=[(1,(),())]+[(0,(('y',i),),()) for i in range(8)]+[(0,(),(('S',a),)) for a in range(8)]+[(0,(),(('T',a),)) for a in range(8)]
    for G in gens:
        Zs=[]
        for a in range(8):
            for b in range(a,8):
                r=apply(Ds[a],apply(Ds[b],{G:1})); q=apply(Ds[b],apply(Ds[a],{G:1})); s=dict(r)
                for k,v in q.items(): add(s,k,v)
                if a!=b: ok&=(s=={})
                else: Zs.append(s)
        ok&=all(x==Zs[0] for x in Zs)
        T0={k:v for k,v in Zs[0].items() if not any(o[0]=='T' for o in k[2])}
        if G in (gens[0],gens[1],gens[9]): print(f"m={m}: 2Z on {G} at T=0:",T0)
# S_1: restoring x_perp2=0 needs an n+ translation, which shifts S by aslash T:  D_w S_1 = c (w g^i S_1) g^i T / z
def gen_D1(b):
    D0=gen_D(b,3)
    def D(x):
        if x[0]!='S': return D0(x)
        o={}
        for j in range(8):
            for d in range(8):
                if g[j][x[1]][d]:
                    for a2 in range(8):
                        if g[j][a2][b]: n,s=norm((('S',a2),('T',d))); add(o,(-1,(),n),s*g[j][x[1]][d]*g[j][a2][b])
        return o
    return D
D1=[gen_D1(b) for b in range(8)]; ok1=True; vals=set()
for a0 in range(8):
    Zs=[]
    for a in range(8):
        for b in range(a,8):
            G={(0,(),(('S',a0),)):1}; s=dict(apply(D1[a],apply(D1[b],G)))
            for k,v in apply(D1[b],apply(D1[a],G)).items(): add(s,k,v)
            if a!=b: ok1&=(s=={})
            else: Zs.append(s)
    ok1&=all(x==Zs[0] for x in Zs); t0={k:v for k,v in Zs[0].items() if all(o[0]=='S' for o in k[2])}
    ok1&=(t0=={(-1,(),(('S',a0),)):-2})
print("S_1: same algebra, 2Z S_1 = -2 S_1/z at T=0:",ok1)
print("{D_a,D_b} = 2 delta_ab Z on all generators:",ok)
