import json,collections
import os; R=os.path.join(os.path.dirname(os.path.abspath(__file__)),"../../results/")
H=json.load(open(R+"refined_H_n12.json")); A=json.load(open(R+"refined_poles_n12.json"))
print(len(H),len(A),H==A, H[:3])
import sys; sys.argv=['x','8','14']
import sym_match as sm
U=sm.sym_side()
S=collections.defaultdict(lambda:collections.defaultdict(int)); top={}
for n,N,l,p,v in H:
    nu2=N+2*p; S[nu2][(N,)+tuple(l)]+=v; top[nu2]=max(top.get(nu2,0),n)
# add phi^(n-1)
for nu2 in range(9):
    print(nu2/2,"diff H(n<=12)-U:",{L:S[nu2].get(L,0)-U[nu2].get(L,0) for L in set(S[nu2])|set(U[nu2]) if S[nu2].get(L,0)!=U[nu2].get(L,0)},"top n in data",top.get(nu2))
