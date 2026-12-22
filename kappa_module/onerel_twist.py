"""PROOF_ONEREL.md sec. 3, Theorem B'': graded dimension of Q = Pi C[t_1..t_r] / sum_{j>=1} div(Pi g sum_l t_l^(j+1) d_l), Pi = prod t_l^{e_l} prod_{a<b}(t_b-t_a)^{e_ab}; claim [r]_q! for non-negative exponents.
Tested: every Pi that occurs in the proof for N=r+1 slots (i, J, eps_p), and, as a control, negative exponents, for which nothing is claimed.   Usage: onerel_twist.py r [bad]"""
import sys,itertools
from hook_formula import fact
P=1048573; r=int(sys.argv[1])
def mon(d,n=r):
    if n==0:
        if d==0: yield ()
        return
    if n==1: yield (d,); return
    for i in range(d+1):
        for m in mon(d-i,n-1): yield (i,)+m
def rank(rows):
    piv={}
    for x in rows:
        x={k:v%P for k,v in x.items() if v%P}
        while x:
            k=min(x)
            if k in piv:
                c=x[k]
                for a,v in piv[k].items():
                    n=(x.get(a,0)-c*v)%P
                    if n: x[a]=n
                    else: x.pop(a,None)
            else: iv=pow(x[k],P-2,P); piv[k]={a:v*iv%P for a,v in x.items()}; break
    return len(piv)
def dims(e,ee):                 # Delta_Pi(g v_j) = sum_l (m_l+j+1+e_l) t_l^j g + sum e_ab g (t_b^{j+1}-t_a^{j+1})/(t_b-t_a)
    out=[]
    for d in range(r*(r-1)//2+3):
        rows=[]
        for j in range(1,d+1):
            for m in mon(d-j):
                o={}
                def ad(k,c): o[k]=o.get(k,0)+c
                for l in range(r): ad(tuple(m[i]+(j if i==l else 0) for i in range(r)),m[l]+j+1+e[l])
                for (a,b),x in ee.items():
                    for s in range(j+1): k=list(m); k[a]+=s; k[b]+=j-s; ad(tuple(k),x)
                rows.append(o)
        out.append(sum(1 for _ in mon(d))-rank(rows))
    return out
f=fact(r); n=bad=0; pad=lambda x:x+[0]*(r*(r-1)//2+3-len(x))
if len(sys.argv)<3:
    seen=set()
    for i in range(r+1):        # variable index i-1 of the merged slot (i=0: hyperplane t_p=0); factors (t_i-t_a), a<i
        for J in itertools.product((0,1),repeat=r):
            for ep in ((0,1) if i else (1,)):
                e=list(J)
                if i: e[i-1]+=1+ep
                key=(tuple(e),i)
                if key in seen or (r==4 and sum(J)%2): continue
                seen.add(key); n+=1; bad+=dims(e,{(a,i-1):1 for a in range(i-1)} if i else {})!=pad(f)
    print(f"r={r}: twists of the proof {n}, not [r]! = {f}: {bad}",flush=True)
else:
    for x in range(1,-r-4,-1): d=dims([0]*r,{(r-2,r-1):x}); print(f"r={r}, exponent {x} on one pair (others 0): {d} equal {d==pad(f)}",flush=True)
