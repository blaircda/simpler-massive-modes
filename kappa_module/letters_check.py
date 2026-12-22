"""Exact check (rational torus points, full characters of SO(4) x SO(6) in SO(10)):
  1 - 10 y - 16' y^(3/2) + 16 y^(5/2) + 10 y^3 - y^4  =  prod_{4 directions}(1 - y v) * (1 - f(y)),
f = one-letter partition function of free N=4 SYM, by bare dimension, fermions counted positively.   Usage: python3 letters_check.py"""
from fractions import Fraction as F
from itertools import product
import random
random.seed(3)
def test(wrong=False):
    r=[F(random.randint(2,9),random.randint(2,9)) for _ in range(5)]; s=F(random.randint(2,9),random.randint(11,19)); y=s*s
    if 1 in r: return test(wrong)               # the two spinor characters coincide there: chirality would not be tested
    v=[a*a for a in r]; vec=lambda I: sum(v[i]+1/v[i] for i in I)
    def spin(par):
        t=F(0)
        for e in product((1,-1),repeat=5):
            if e.count(-1)%2==par:
                m=F(1)
                for a,x in zip(r,e): m*=a**x
                t+=m
        return t
    a,b=(0,1),(2,3,4); p,q=(1,0) if wrong else (0,1)
    N=1-vec(range(5))*y-spin(0)*s**3+spin(1)*s**5+vec(range(5))*y**3-y**4
    P=F(1)
    for i in a: P*=(1-y*v[i])*(1-y/v[i])
    if P==0: return test(wrong)                 # the random point hit a pole: draw again
    l2=(vec(a)**2-sum(v[i]**2+v[i]**-2 for i in a))/2
    f=(vec(b)*(y-y**3)+spin(p)*s**3-spin(q)*s**5+l2*y**2-2*vec(a)*y**3+2*y**4)/P
    return N==P*(1-f)
print("factorisation exact at 10 points:",all(test() for _ in range(10)),"; control (chiralities exchanged): exact at",sum(test(True) for _ in range(10)),"of 10 points")
