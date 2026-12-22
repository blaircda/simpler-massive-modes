"""GRADED.md sec. 5 at sample torus points (supercharacters: spinor classes with a minus sign):
 lim_{q->1} sum_n q^n r_n(x) = lim (F(q,x)-1)/(8v-8s)   against   x(1-x^2)/N(x) at y5=1/x.  Numerical, 6 digits.  Usage: python3 abel_check.py"""
import cmath,itertools,math
EV=lambda k:[E for E in itertools.product((1,-1),repeat=k) if E.count(-1)%2==0]
def run(th,x):
    W=[cmath.exp(1j*a*t) for t in th for a in (1,-1)]; Sp=[cmath.exp(1j*sum(e*t/2 for e,t in zip(E,th))) for E in EV(4)]
    d=(sum(W)-sum(Sp)).real; cond=sum(((sum(w**k for w in W)-sum(w**k for w in Sp)).real)*x**k/k**2 for k in range(1,200))
    def F(q):
        r=1; m=1
        while q**m>1e-16:
            for w in W: r/=1-x*q**m*w
            for w in Sp: r*=1-x*q**m*w
            m+=1
        return r
    h=[cmath.exp(1j*t/2) for t in th]+[x**-.5]; V=sum(a*a+1/(a*a) for a in h); sp=[0,0]
    for E in itertools.product((1,-1),repeat=5):
        m=1
        for a,e in zip(h,E): m*=a**e
        sp[E.count(-1)%2]+=m
    N=1-V*x+sp[0]*x**1.5-sp[1]*x**2.5+V*x**3-x**4
    print(f"x={x}: exponent sum_k psi^k/k^2 = {cond:.3f} (must be <0); Abel sums at q=0.9,0.97,0.99: {[round(((F(q)-1)/d).real,6) for q in (0.9,0.97,0.99)]}; x(1-x^2)/N = {(x*(1-x*x)/N).real:.6f}")
run((1.5,1.6,1.4,1.7),0.4); run((2.0,1.2,1.9,1.1),0.3); run((1.3,1.9,1.5,1.2),0.6)
