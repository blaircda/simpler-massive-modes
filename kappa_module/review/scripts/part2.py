import sys, random
sys.argv=['x','11']
from flow import *
from flow import G,P,inv,gm,add,sc,num,maps,sqrtp
# ---- (1) Lemma A on S_1 (phi=0): D_w S_1^a = (a_i g^i T)_a, a_i = (c/z)(w g^i S_1); D T=w; Dz=-2c w.T
def D(poly,w,zp):   # poly: dict mask->coef, in gens T(bits1-8), S1(bits 9-16); overall z^zp ; returns dict (zp-1 power implied)
    out={}
    def acc(k,v): out[k]=(out.get(k,0)+v)%P
    for m,v in poly.items():
        # z part : zp * z^(zp-1) * (-2c w.T) * m
        for k,x in gm({1<<(1+d):-2*c*w[d]%P for d in range(8) if w[d]},{m:v*zp%P} if zp else {},9).items(): acc(k,x)
        for b in range(1,17):
            if m>>b&1:
                s=(-1)**bin(m&((1<<b)-1)).count('1'); lo=m&((1<<b)-1); hi=m&~((1<<(b+1))-1)
                if b<=8:
                    pass  # T part handled separately (different z power)
                else:
                    a=b-9
                    img=add(*[sc(gm(sc(GS[i](w),c),{1<<(1+d):G[i][a][d]%P}),1) for i in range(8) for d in range(8) if G[i][a][d]])
                    for k,x in gm(gm({lo:v*s%P},img,9),{hi:1},9).items(): acc(k,x)
    return out
def DT(poly,w):     # T-derivative part, keeps z power
    out={}
    for m,v in poly.items():
        for d in range(8):
            if m>>(1+d)&1:
                s=(-1)**bin(m&((1<<(1+d))-1)).count('1'); k=m&~(1<<(1+d)); out[k]=(out.get(k,0)+v*s*w[d])%P
    return {k:v for k,v in out.items() if v}
GS=[None]*8
for i in range(8):
    GS[i]=(lambda i:lambda w:{1<<(9+a):sum(w[d]*G[i][a][d] for d in range(8))%P for a in range(8) if sum(w[d]*G[i][a][d] for d in range(8))%P})(i)
e=lambda a:[int(a==b) for b in range(8)]
def full(state,w):  # state: dict zpow->poly
    o={}
    for zp,pl in state.items():
        o[zp]=add(o.get(zp,{}),DT(pl,w)); o[zp-1]=add(o.get(zp-1,{}),D(pl,w,zp))
    return {k:v for k,v in o.items() if v}
ok=True; vals=set()
for s in range(8):
    for a in range(8):
        for b in range(a,8):
            st={0:{1<<(9+s):1}}; A=full(full(st,e(b)),e(a)); B=full(full(st,e(a)),e(b))
            Q={z:add(A.get(z,{}),B.get(z,{})) for z in set(A)|set(B)}; Q={z:q for z,q in Q.items() if q}
            if a!=b: ok&=(Q=={})
            else:
                t0={z:{k:v for k,v in q.items() if not k&0x1fe} for z,q in Q.items()}; vals.add(str({z:{k:(v*inv(c))%P-P if (v*inv(c))%P>P//2 else (v*inv(c))%P for k,v in q.items() if k==1<<(9+s)} for z,q in t0.items() if q}).replace(str(1<<(9+s)),'S1'))
print("(1) S_1: {D_a,D_b}=2 delta Z:",ok," 2Z S_1 at T=0 (units c):",vals," expected -2*l/2*2 = -2 with l=1")
# ---- (2) corrected leads from the explicit map, x_perp=x1 t null, S=0
while True:
    v=[random.randrange(P) for _ in range(7)];q=-sum(a*a for a in v)%P
    if pow(q,(P-1)//2,P)==1: v.append(sqrtp(q)); break
zz=2*phi%P
x=[[{} for _ in range(KM+1)] for _ in range(8)]
for i in range(8): x[i][1]=num(v[i])
S0=[[{} for _ in range(KM+1)] for _ in range(8)]
xh,Sh=maps(phi,num(zz),x,S0,T,range(1,KM))
Y=[add(*[sc(T[d],sum(v[i]*G[i][a][d] for i in range(8))) for d in range(8)]) for a in range(8)]
gT=[[add(*[sc(T[d],G[i][a][d]) for d in range(8) if G[i][a][d]]) for a in range(8)] for i in range(8)]
TT=[add(*[gm(gT[i][a],Y[a]) for a in range(8)]) for i in range(8)]
IS=[add(*[gm(gT[i][a],TT[i]) for i in range(8)]) for a in range(8)]
good=True; c0=c*inv(phi)%P
for k in range(2,KM):
    lx=next(xh[k][i].get(0,0)*inv(v[i])%P for i in range(8) if v[i])
    for i in range(8): good&= add(xh[k][i],sc(add(num(v[i]),sc(TT[i],c0*inv(2)*(k-1))),-lx))=={}
    kp=k; kk=kp-1  # S mode kk = k'-1
    key=next(iter(Y[0])); ls=Sh[kk][0].get(key,0)*inv(Y[0][key])%P if kk>=1 and kk in Sh else None
    if ls is not None:
        for a in range(8): good&= add(Sh[kk][a],sc(add(Y[a],sc(IS[a],c0*inv(6)*(kp-2))),-ls))=={}
        good&=(ls!=0 and lx!=0)
print("(2) leads x1+(c/2)(k-1)T g x1T and Y+(c/6)(k'-2) g T(T g x1 T) reproduced, normalisations nonzero:",good)
# ---- (3) missing families, own gammas
h2=inv(2); s6=inv(6); Ix=[sc(t,h2) for t in TT]; Is=[sc(t,s6) for t in IS]; Xn=[num(a) for a in v]
c8=lambda V,Sp:[add(*[sc(gm(V[i],Sp[a],9),G[i][a][d]) for i in range(8) for a in range(8) if G[i][a][d]]) for d in range(8)]
dot=lambda A,B:add(*[gm(A[a],B[a],9) for a in range(8)])
M2={(i,j):[(a,b,int((g[i]@g[j].T)[a][b])) for a in range(8) for b in range(8) if (g[i]@g[j].T)[a][b]] for i in range(8) for j in range(8) if i!=j}
v8=lambda V,A,B:[add(*[sc(gm(V[i],gm(A[a],B[b],9),9),k) for i in range(8) if i!=j for a,b,k in M2[(i,j)]]) for j in range(8)]
def ratio(A,B):
    k0=next((i,k) for i in range(len(A)) for k in B[i] if B[i][k]); r=A[k0[0]].get(k0[1],0)*inv(B[k0[0]][k0[1]])%P
    ex=all(add(A[i],sc(B[i],-r))=={} for i in range(len(A))); return (r-P if r>P//2 else r, "proportional" if ex else "NOT proportional")
A,B=c8(Ix,Y),c8(Xn,Is); print("(3) 8c : I1/I2",ratio(A,B)," leads vanish",all(not t for t in c8(Xn,Y)))
print("    1  : I1/I2",ratio([dot(Is,Y)],[dot(Y,Is)]))
A,B,C=v8(Ix,Y,Y),v8(Xn,Is,Y),v8(Xn,Y,Is); print("    8v : I1/I2",ratio(A,B),"I3/I2",ratio(C,B)," leads vanish",all(not t for t in v8(Xn,Y,Y)))
