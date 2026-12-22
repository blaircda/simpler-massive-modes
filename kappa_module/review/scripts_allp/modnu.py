"""module at nu<=4 beyond n=12: classes with p>=3 (p<=2 is Theorem P2). usage: N2 p nmin nmax TB"""
import sys,time
import kappa_module as km, itertools
N2,p,n0,n1,TB=map(int,sys.argv[1:6]); t=time.time()
for n in range(n0,n1+1):
    D2=2*n-2-N2; row=[]
    for l in itertools.product(range(N2%2,N2+1,2),repeat=3):
        if not l[0]>=l[1]>=l[2]: continue
        for l5 in range(-l[2],l[2]+1,2):
            if time.time()-t>TB: row.append('skip'); continue
            r=km.block((l+(l5,),N2,D2,p,777)); row.append((l+(l5,),r[1],r[3]))
    print("N2",N2,"p",p,"n",n,[(x[0],x[2]) if x!='skip' else x for x in row],f"basis {max([x[1] for x in row if x!='skip'],default=0)} {time.time()-t:.0f}s",flush=True)
