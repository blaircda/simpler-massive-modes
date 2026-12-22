import os,sys,time
os.environ["KAPPA_PRIME"]="1048571"
import kappa_module as km
from myrows import LAM,mult,formula
ty=sys.argv[1]; N2=int(sys.argv[2]); hs=[int(x) for x in sys.argv[3].split(',')]
for h2 in hs:
    D2=2*N2+h2; t=time.time(); r=km.block((LAM[ty],N2,D2,2,777)); print(f"prime {km.P} {ty} N={N2/2} h={h2/2} n={(D2+N2)/2+1}: module {r[3]} my rows {mult(ty,N2,D2)} formula {formula(ty,N2,D2)}  [{time.time()-t:.0f}s, nb {r[1]}]",flush=True)
