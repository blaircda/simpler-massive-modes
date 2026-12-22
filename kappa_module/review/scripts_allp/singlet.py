import kappa_module as km
P=km.P
def app(poly,dy,de):
    o={}
    for m,v in poly.items():
        for k,c in km.apply(m,dy,de).items(): o[k]=(o.get(k,0)+v*c)%P
    return {k:v for k,v in o.items() if v}
xx={}
for a in range(4):
    r=km.canon((('y',2,km.vec(a,1)),('y',2,km.vec(a,-1))),()); xx[r[0]]=xx.get(r[0],0)+r[1]
ss={}
for s in km.KETS:
    r=km.canon((),(('e',1,s),('e',2,km.neg(s)))); ss[r[0]]=(ss.get(r[0],0)+r[1]*km.B[s])%P
for k in range(4):
    o=km.raise_ops(k); assert app(xx,*o)=={} and app(ss,*o)=={}
for c in (777,0):
    dy,de=km.F_ops(c,False); u=app(xx,dy,de); v=app(ss,dy,de)
    print("c",c,"f(x2^2) nonzero:",bool(u),"f(S1S2) nonzero:",bool(v), end=" ")
    if u and v:
        k=next(iter(v)); al=-u.get(k,0)*pow(v[k],P-2,P)%P
        print("combination killed:",all((u.get(q,0)+al*v.get(q,0))%P==0 for q in set(u)|set(v)),"alpha/c",al*pow(c,P-2,P)%P)
    else: print()
