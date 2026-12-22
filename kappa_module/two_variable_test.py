"""Two-variable block (nu-offset 2) of H: module vs refined pole formula vs the two-slot leading-order model.
Module: kappa_module.block with p0=2 (mod p).  Formula: refined_poles.term, all k.  Model: two_slot_check.sector.
Reads no data.  Usage: two_variable_test.py procs"""
import sys,io,contextlib
from multiprocessing import Pool
from kappa_module import block
sys.argv=[sys.argv[0],'2','/dev/null']+sys.argv[1:]
with contextlib.redirect_stdout(io.StringIO()):
    import refined_poles as r
from two_slot_check import sector
G=36; F={k:r.term(k,G) for k in range(1,5)}
def formula(lam,N2,D2):
    tot=0; parts=[]
    for k in range(1,5):
        d=D2-(k-1)*(N2+2)-2*(k//2); v=0
        if d>=0:
            h=F[k][d].get(2-(k-1))
            if h: v=r.irreps(h).get(lam,0)
        parts.append(v); tot+=(-1)**(k-1)*v
    return tot,parts
def model(name,N2,D2):
    e=2 if name.startswith('SS') else (1 if name.startswith('xS') else 0)
    K=(D2+e)//2; R=(D2-N2-2)//2
    nt,dim,cork=sector(name,K,R)
    return dim-(nt-cork)                     # E_1 dim minus leading-order rank
CASES=[('8c',(1,1,1,-1),['xS 8c']),('singlet',(0,0,0,0),['xx singlet','SS singlet']),('28',(2,2,0,0),['xx 28','SS 28'])]
def job(a):
    lab,lam,secs,N2,D2=a; m=block((lam,N2,D2,2,777))[3]
    return a,m
if __name__=="__main__":
    J=[]
    for lab,lam,secs in CASES:
        for N2 in ((7,9) if lab=='8c' else (6,8)):
            for D2 in range(2*N2+2+N2%2,2*N2+15,2): J.append((lab,lam,secs,N2,D2))   # D = n-1-N: integer for integer N, half-integer otherwise
    with Pool(int(sys.argv[3]) if len(sys.argv)>3 else 2) as P: res=sorted(P.map(job,J),key=lambda x:(x[0][0],x[0][3],x[0][4]))
    print("class | N | D-2N | module | formula (k1,k2,k3,k4) | model | levels beyond D/2")
    for (lab,lam,secs,N2,D2),m in res:
        f,parts=formula(lam,N2,D2); mo=sum(model(s,N2,D2) for s in secs)
        R=(D2-N2-2)//2; beyond=R-(D2//4)                       # levels above the bound r <= D/2 of PROOF_RANGE.md
        flag="" if m==f==mo else ("  <- model wrong" if m==f else "  <- formula wrong")
        print(f"{lab:7s} | {N2/2:g} | {(D2-2*N2)/2:g} | {m} | {f} {tuple(parts)} | {mo} | {beyond}{flag}",flush=True)
