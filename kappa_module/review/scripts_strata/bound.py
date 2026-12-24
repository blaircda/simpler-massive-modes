from st import *
Q=16; P={}
for k in range(1,2*Q+2):
    g=2*Q-2*(k-1+k//2)
    if g<0: break
    P[k]=run("pole",k,g,Q)
best={}; 
for k,T in P.items():
    m=-99; me=99
    for qb,lst in T.items():
        for v,l,c in lst:
            for N2 in range(l[0],2*Q+1,2):
                q2=qb+k*N2; nu2=N2+2*v
                if q2>2*Q: break
                E2=q2-nu2
                m=max(m,nu2-2*E2); me=min(me,E2-(2*(k//2)+(k-1)*N2))
    best[k]=(m/2,me/2)
print("k: (max of nu-2E over dominant (N;lam), min of E-[(k-1)N+floor(k/2)])",best)
