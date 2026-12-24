"""Direct cohomology H^i(Q^8,W_E(nu)) from the module, at every Lambda with c_6, c_7 or c_8 non-zero.  Reads no data.
usage: h7_direct.py E2 nu2 seconds part/parts [c]      (doubled E, nu; c=0 is the control)   one JSON line per cell: Lambda, nu2, H, c, d^2=0"""
import sys,time,json,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
import bundle_direct as bd
E2,nu2,TB=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]); a,b=map(int,sys.argv[4].split('/'))
c=int(sys.argv[5]) if len(sys.argv)>5 else 1
bd.setc(c)
import bundle_bgg as bg
bg.FO=[bg.cached(f) for f in bd.FB]
from bundle_cells import all_cells
C=all_cells(E2,nu2)            # an all-zero entry means: only c_8 is non-zero there
K=sorted((k for k in C if k[1]==nu2 and (any(C[k][6:]) or not any(C[k]))),key=lambda k:(sum(C[k]),k))
t0=time.time(); print("E2",E2,"c",c,"cells with c6..c8 != 0:",len(K),flush=True)
for L,n in K[a::b]:
    if time.time()-t0>TB: print("time; skipped",L); continue
    try: r=bg.coh(L,E2,n)
    except MemoryError: print("memory",L); continue
    if r is None: print("too big",L); continue
    print(json.dumps([list(L),n,r[0],r[1],r[2]]),"%.0fs"%(time.time()-t0),flush=True)
