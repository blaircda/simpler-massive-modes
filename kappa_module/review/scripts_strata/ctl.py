import os,sys,subprocess
import st
from st import *
def runv(mode,k,G,vcap,X):
    e=dict(os.environ,VAR=str(X)); r=subprocess.run(["./engv",mode,str(k),str(G),str(vcap)],capture_output=True,text=True,check=True,env=e).stdout
    T=defaultdict(list); 
    for l in r.split('\n'):
        if l and l[0]!='#':
            g,v,a,b,c,d,m=map(int,l.split()); T[g].append((v,(a,b,c,d),m))
    return T
Q=14
def cnt(Xs,Xp):
    # generous: G relative to the variant offset; ask for doubled D up to 2Q-k for nu>=1/2
    S={}
    for k in range(1,6):
        # offset of variant
        r=subprocess.run(["./engv","strata",str(k),"0","1000"],capture_output=True,text=True,env=dict(os.environ,VAR=str(Xs))).stdout.split('\n')[0].split(); off=int(r[6])
        if 2*Q-k-off>=0: S[k]=runv("strata",k,2*Q-k-off,1000,Xs)
    P={}
    for k in range(1,2*Q+2):
        g=2*Q-2*(k-1+k//2)
        if Xp==3: g=2*Q-2*(k-1)
        if g<0: break
        P[k]=runv("pole",k,g,Q,Xp)
    bad=[];tot=0;stb=0
    for q in range(0,Q+1):
        for nu2 in range(1,2*q+1):
            s=defaultdict(int)
            for k in S:
                for a,b in chi(k,S[k],2*q,nu2).items(): s[a]+=b
            tot+=1
            if clean(s)!=clean(pole(P,2*q,nu2)): bad.append((q+1,nu2/2))
    return tot,len(bad),bad[:2],sorted(S)
for X in [int(x) for x in sys.argv[1:]]:
    print("variant",X,"strata changed only:",cnt(X,0),"  both sides changed:",cnt(X,X),flush=True)
