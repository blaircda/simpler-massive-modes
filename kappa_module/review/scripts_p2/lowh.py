import os; os.environ["KAPPA_PRIME"]="1048571"
import kappa_module as km, time
from myrows import LAM,mult,formula
bad=tot=nz=0; t=time.time()
for N2 in (6,7,8,9,10,11):
    for ty,lam in LAM.items():
        if (lam[0]+N2)%2: continue
        for D2 in range(N2%2,2*N2+(3 if N2<10 else -3),2):
            r=km.block((lam,N2,D2,2,777))[3]; m=mult(ty,N2,D2); f=formula(ty,N2,D2)[0]; tot+=1; nz+=r>0
            if not(r==m==f): bad+=1; print("DIFF",ty,N2/2,D2/2,r,m,f)
    for lam,q0 in (((2,0,0,0),4),((1,1,1,1),3)):
        if (lam[0]+N2)%2: continue
        for D2 in range(N2%2,2*N2-1,2):
            r=km.block((lam,N2,D2,1,777))[3]; f=int(D2>=q0 and D2<=N2+2); tot+=1; nz+=r>0
            if r!=f: bad+=1; print("DIFF p=1",lam,N2/2,D2/2,r,f)
    print("N",N2/2,"done",round(time.time()-t),flush=True)
print("N=3..5.5, mostly h<1 (p=2) and p=1: classes",tot,"nonzero",nz,"diffs",bad)
