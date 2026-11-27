import mpmath as mp, numpy as np, itertools, residue, so6ser as S
mp.mp.dps=30
qv=mp.mpf('0.03')
tv=mp.sqrt(qv)
th=[0.7,1.9,-2.3]   # torus angles; doubled weight w -> exp(i w.th/2)
def ew(w): return mp.exp(1j*sum(a*b for a,b in zip(w,th))/2)
Y=[ew(w) for w in S.W4]
a6=[ew(w) for w in S.W6]
J=120
def det6(x): return mp.fprod([1-x*a for a in a6])
def Z8x(v,skip=None):
    x=v*v; r=qv
    for j in range(2,J):
        f=(1-qv**j*x)*(1-qv**j/x)*det6(qv**j)
        if j==skip: f=(1-qv**j/x)*det6(qv**j)
        r/=f
    for i in range(1,J):
        r*=mp.fprod([1+qv**(i+0.5)*v*y for y in Y]+[1+qv**(i+0.5)/v/y for y in Y])
    return r
def W(k,v):
    x=v*v
    r=(1-qv**k)/(1-qv)*det6(qv**k)*mp.fprod([1-qv**(1-k)/x*a for a in a6])/det6(qv)
    r*=(1-qv**(k-1)*x)*(1-qv**(2*k-1)*x)/((1-x)*(1-qv*x))
    Gk=mp.fprod([1+qv**(i+0.5)*v/y for i in range(0,k-1) for y in Y])
    Hk=mp.fprod([1+qv**(i+0.5)*v*y for i in range(1,k) for y in Y])
    return r*Gk/Hk
G=40
Rz=residue.Residues(G)
def evalser(F):
    tot=mp.mpf(0)
    nz=np.nonzero(F)
    for d,a,b,c in zip(*nz):
        tot+=int(F[d,a,b,c])*tv**int(d)*ew((a-Rz.ring.R,b-Rz.ring.R,c-Rz.ring.R))
    return tot
for (m,k) in [(2,1),(3,1),(4,1),(4,2),(5,2),(6,2),(7,3)]:
    v=qv**(-mp.mpf(m)/2)
    ex=Z8x(v,skip=m)*W(k,v)
    print(m,k, mp.nstr(ex,12), mp.nstr(evalser(Rz.b(m,k)),12))
