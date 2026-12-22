"""Lemma 2 for ALL k: integrate the kappa-flow as rational functions of t (phi=1,z=2, eta=1/(1+2t), s=t+t^2) and prove the k-dependence as
operator identities in theta=s d/ds. x slot: xhat(s)=x(t)(1+t)/(1+2t) (weight one), S slot: Shat(s)=S(t) (weight zero). Own derivation."""
from sympy import *
t,g=symbols('t sigma'); u=1+2*t; eta=1/u; s=t*(1+t)
dt=lambda F:t*diff(F,t); th=lambda F:s/u*diff(F,t)       # t d/dt ; s d/ds
I=lambda F:integrate(expand(F),(g,0,g))
f=[t+0*g]; G=[]
for n in range(2):
    G.append(I(-eta*f[n])); f.append(I(t*dt(G[n])-t*(1-g)*eta*f[n]))
ev=lambda F:factor(simplify(F.subs(g,1)))
f0,f1,f2=[ev(x) for x in f]; g0,g1=[ev(x) for x in G]
print("f1 =",f1,"| f2 =",f2,"| g0 =",g0,"| g1 =",g1)
w=(1+t)/u; X0,X1,X2=[x*w for x in (f0,f1,f2)]
print("f1/f0=(k-1)/2   for all k:",simplify(X1-(th(X0)-X0)/2)==0)
A=th(X0)-2*X0
print("f2/f0=(k-1)(k-2)/24 for all k:",simplify(X2-(th(A)-A)/24)==0)
r=simplify(g1-(th(g0)-g0)/6); print("g1/g0=(k'-2)/6=(k-1)/6 for all k>=1 (difference is a constant in s):",r, simplify(diff(r,t))==0)
