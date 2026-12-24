"""All H^i(Q^8,W_E(nu)) that Bott's theorem does not already kill, for one excess E, every Lambda.  Reads no data.
usage: bundle_check.py E2 numin2 seconds out.json [c] [part/parts]      (doubled E and nu; c=0 is the split-model control)
mode: every (Lambda,nu>=numin) where some c_i, i>=1, is non-zero.  In all other cells H^i=0 for i>=1 and H^0=c_0."""
import sys,time,json
import bundle_direct as bd
E2,lo,TB,out=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),sys.argv[4]; c=int(sys.argv[5]) if len(sys.argv)>5 else 1
bd.setc(c)
import bundle_bgg as bg
bg.FO=[bg.cached(f) for f in bd.FB]
from bundle_cells import all_cells,cells,fock
C=all_cells(E2,lo); true=cells(E2,fock(E2)); a,b=map(int,sys.argv[6].split('/')) if len(sys.argv)>6 else (0,1); K=sorted(C,key=lambda k:(sum(C[k]),k))[a::b]; t0=time.time(); skip=[]; res=[]; cnt=[0]*9; d2=True; dim=0; low=[]
for L,nu2 in K:
    r=None
    if time.time()-t0<TB:
        try: r=bg.coh(L,E2,nu2)
        except MemoryError: pass
    if r is None: skip.append((L,nu2)); continue
    H,cc,sq=r; d2&=sq; dim+=(L,nu2) in true and cc!=true[(L,nu2)]; res.append([list(L),nu2,H,cc])
    for i in range(9): cnt[i]+=H[i]!=0
    if any(H[1:6]): low.append((tuple(x/2 for x in L),nu2/2,H))
json.dump({"E2":E2,"c":c,"numin2":lo,"skipped":skip,"cells":res},open(out,"w"))
print(f"E={E2/2} c={c} nu>={lo/2} part {a}/{b}: cells {len(K)}, skipped {len(skip)}, d^2=0 {d2}, dims != characters {dim}; cells with H^i!=0, i=0..8: {cnt}; H^1..H^5 non-zero in {len(low)} {low[:2]}  {time.time()-t0:.0f}s",flush=True)
