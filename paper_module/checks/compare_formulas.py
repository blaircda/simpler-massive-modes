"""Comparison step: output of formulas.py against the stored nu-graded pole sum (n<=12).   usage: compare_formulas.py out poles.json"""
import sys, json
d=json.load(open(sys.argv[1])); P={}; nmax=0
for n,N2,l,p,c in json.load(open(sys.argv[2])): P[(n,N2,tuple(l),N2+2*p)]=c; nmax=max(nmax,n)
for k,v in d.items():
    bad=cells=nz=0
    for L,nu2,s in v:
        for n in range(1,nmax+1):
            a=P.get((n,L[0],tuple(L[1:]),nu2),0); cells+=1; nz+=a!=0; bad+=a!=s[n-1]
    print(k,"irreps",len(v),"cells",cells,"non-zero",nz,"mismatches",bad)
print("formulas C and D against T_g at all computed q-powers:",sum(s!=t for k in 'CD' for L,nu2,s in d[k] for M,_,t in d['T'] if M==L),"different")
