"""Table 1 (share of A_n covered by Theorems 1.3-1.6) from my own pole data.   usage: t_cover.py A.json n1,n2,..."""
import json,sys
def dim(L):
    r=(8,6,4,2,0); a=[x+y for x,y in zip(L,r)]; n=d=1
    for i in range(5):
        for j in range(i+1,5): n*=a[i]**2-a[j]**2; d*=r[i]**2-r[j]**2
    return n//d
D=json.load(open(sys.argv[1]))
for n0 in map(int,sys.argv[2].split(',')):
    s=[0]*6
    for e,nu,L,c in D:
        n=(e+nu)//2+1
        if n!=n0: continue
        ext=L[0]+L[1]+L[2]+L[3]-L[4]; edge=tuple(L) in ((0,)*5,(1,)*5,(1,1,1,1,-1))
        cov=2*n<=3*L[0]+6 or nu-L[0]<=4 or (nu==ext and 0<=L[4] and L[3]==L[4]) or (nu==ext and L[4]>=-1 and L[3]==L[4]+2)
        s[0]+=c; s[1]+=c*dim(L); s[4]+=c*edge
        if cov: s[2]+=c; s[3]+=c*dim(L); s[5]+=c*edge
    print("n",n0,"by multiplicity %.1f%%"%(100*s[2]/s[0]),"by dimension %.1f%%"%(100*s[3]/s[1]),"edge classes covered",s[5],"of",s[4])
