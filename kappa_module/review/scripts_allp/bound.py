from math import floor
for nu2 in range(2,16):
    best=0
    for N2 in range(0,nu2+1):
        if (nu2-N2)%2: continue
        N=N2/2; p=(nu2-N2)//2
        if p==0: continue
        dl=-1
        for k in range(1,p+2):
            W=sum(8*(k/2-m) for m in range(1,k) if m<k/2)
            for u in range(0,(p-k+1)//2+1):
                if u>k-1: break
                pp=p-k+1-2*u; U=sum(sorted(range(2,k+1),reverse=True)[:u])
                dl=max(dl,(k-1)*(N+1)+k//2+W+U+k*pp-k*(k-1)/2)
        need=N+1+floor(dl)+1+p*(p+1)/2
        best=max(best,need)
    print("nu",nu2/2,"n needed",best)
