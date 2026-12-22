"""(1) per-point lead factors: true leads (weight-one Jacobian, flow.py conventions) vs the factors used in first_level_8c.py;
(2) author's S-slot functions fS vs true S'_l coefficient / true S lead (should be constant per l);
(3) author's x-slot functions fx vs true y_m coefficient / true x lead, with and without the tau-shift."""
import sys
sys.path.insert(0,'/home/chris/Programming/Projects/simpler-massive-modes/kappa_module')
from two_slot_check import fx,fS,pw,lS
from rows8c import Lx,LS,Sl,cx,Ym
from fractions import Fraction as Q
print("Lx(k)/pw[2][k]       :",[str(Lx(k)/pw[2][k]) for k in range(2,10)])
print("LS(kS)/lS[kS]        :",[str(LS(k)/lS[k]) for k in range(1,9)])
for l in range(1,5):
    r=[Sl(l,kS)/LS(kS)/fS(l+1,kS+1) for kS in range(1,10) if fS(l+1,kS+1)]
    print(f"S'_{l}: true/author ratio constant: {len(set(r))==1} ({r[0]})")
for m in range(3,7):
    r=[(cx(m,k)/Lx(k))/fx(m,k) for k in range(2,14) if fx(m,k)]
    r2=[(Ym(m,k)/Lx(k))/fx(m,k) for k in range(2,14) if fx(m,k)]
    print(f"y_{m}: unshifted true/author ratio constant: {len(set(r))==1} ({r[0]}); shifted (v coords) constant: {len(set(r2))==1}; shift = {str(Ym(m,5)/Lx(5)-cx(m,5)/Lx(5))}")
