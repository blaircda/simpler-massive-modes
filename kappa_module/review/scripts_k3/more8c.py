import sys
sys.path.insert(0,'/home/chris/Programming/Projects/simpler-massive-modes/kappa_module')
from kappa_module import block
from corrected_model import xs8c
from two_slot_check import sector
for N2 in (11,13):
    for dd in (5,7,9):
        D2=2*N2+dd; m=block(((1,1,1,-1),N2,D2,2,777))[3]
        a=sector('xS 8c',(D2+1)//2,(D2-N2-2)//2); a=a[1]-(a[0]-a[2])
        print(f"8c N={N2/2} D-2N={dd/2}: module {m}, author model {a}, corrected {xs8c(N2,D2,'v')}",flush=True)
