"""My module code against my pole sum (file from t_poles12.py or t_poles16.py).
mode 'n': every dominant (N;lam) and every nu at level n.   mode 'E': only classes with excess E>6 at level n (the ones Theorem 8.4 does not cover).
usage: t_module.py A12.json n|E  n  part/parts [c']"""
import sys,json,time,itertools
import mymodule as mm
A={(e,nu,tuple(L)):c for e,nu,L,c in json.load(open(sys.argv[1]))}
mode=sys.argv[2]; n=int(sys.argv[3]); a,b=map(int,sys.argv[4].split('/')); 
if len(sys.argv)>5: mm.CC[0]=int(sys.argv[5])%mm.P
t=time.time(); J=[]
for N2 in range(0,2*n-1):
    D2=2*(n-1)-N2
    for l in itertools.product(range(N2%2,N2+1,2),repeat=3):
        if not l[0]>=l[1]>=l[2]: continue
        for s in range(-l[2],l[2]+1,2):
            for p in range(0,D2//3+1 if D2 else 1):
                nu2=N2+2*p; e=2*(n-1)-nu2
                if e<0: continue
                if mode=='E' and e<=12: continue
                if p and max(l)>2*p: continue
                J.append((D2*10+p*7,N2,l+(s,),D2,p,nu2,e))
J.sort(reverse=True); J=J[a::b]; bad=[]; nz=0; tot=0; big=0
for _,N2,lam,D2,p,nu2,e in J:
    m,c=mm.mult(N2,lam,D2,p); tot+=1; want=A.get((e,nu2,(N2,)+lam),0); nz+=m!=0; big=max(big,c)
    if m!=want: bad.append((N2,lam,"nu2",nu2,"module",m,"pole sum",want))
print(f"mode {mode} n={n} part {a}/{b} c'={mm.CC[0]}: classes {tot} non-zero {nz} largest candidate space {big} mismatches {len(bad)} {bad[:4]} {time.time()-t:.0f}s",flush=True)
