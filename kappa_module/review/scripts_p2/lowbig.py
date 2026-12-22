import os; os.environ["KAPPA_PRIME"]="1048571"
import kappa_module as km, time
from myrows import LAM,mult,formula
bad=tot=nz=0; t=time.time()
for ty,lam in LAM.items():
    for N2 in range(0,6):
        if (lam[0]+N2)%2 or lam[0]>N2: continue
        for D2 in range(N2%2,(33 if N2<4 else 27)+1,2):
            r=km.block((lam,N2,D2,2,777))[3]; m=mult(ty,N2,D2); f=formula(ty,N2,D2)[0]; tot+=1; nz+=r>0
            if not(r==m==f): bad+=1; print("DIFF",ty,N2/2,D2/2,r,m,f)
    print(ty,"done",round(time.time()-t),flush=True)
print("N<=5/2, D up to 16.5 (13.5): classes",tot,"nonzero",nz,"diffs module/rows/formula",bad)
