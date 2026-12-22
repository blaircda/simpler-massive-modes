"""PROOF_HOOK.md, exact checks.
 S: sec. 5, term k=j+1 of the pole sum.  Finite identity (q-Pfaff-Saalschuetz), Q=q^(1/2), Y=(y2 y3)^(1/2), w=(y2/y3)^(1/2):
    q^(j(j+1)/2) prod_tau (-q^((3-j)/2) Y z^tau;q)_j sum_s (q^-j,q y2,q y3;q)_s q^s/((q)_s (d)_s (e)_s)
      = q^(j+[k/2]+2 sum_i (k/2-i)) Y^(2M) prod_{1<=i<k/2} prod_{sig,tau}(1+q^(k/2-i) w^sig z^tau) * [ y2+y3+Y(z+1/z) if k even ],  d,e=-q^((3-j)/2) Y z^(+-1), M=ceil(k/2)-1
    at random rational points.   Control: argument q^2 instead of q in the sum.
 B: sec. 3, twisted Theorem B: graded dimension of C[t]/sum_j Delta_pi(sum_l t_l^(j+1) g d_l), pi = product of the last b variables, is [r]_q!; and the S_a x S_b-invariant
    (S_a-invariant, S_b-invariant) part is [r,b]_q.   Control: exponent e instead of 1 for the last b variables; the last step of the proof degenerates exactly for integers e<=-(a+2), a=r-b, and there the count must fail.
    Usage: hook_identities.py S jmax | B r b [e]"""
import sys,random,itertools
from fractions import Fraction as F
from collections import defaultdict
from hook_formula import pm,pd,fact
mode=sys.argv[1]
if mode=='S':
    random.seed(5); bad=ctl=t=0
    def poch(a,q,n):
        r=F(1)
        for i in range(n): r*=1-a*q**i
        return r
    for j in range(0,int(sys.argv[2])+1):
        for _ in range(4):
            Q,u2,u3,z=[F(random.randint(2,40),random.randint(41,83)) for _ in range(4)]; q=Q*Q; y2,y3=u2*u2,u3*u3; Y=u2*u3; w=u2/u3; k=j+1
            d=-Q**(3-j)*Y*z; e=-Q**(3-j)*Y/z
            def lhs(arg): return q**(j*(j+1)//2)*poch(d,q,j)*poch(e,q,j)*sum(poch(q**-j,q,s)*poch(q*y2,q,s)*poch(q*y3,q,s)*arg**s/(poch(q,q,s)*poch(d,q,s)*poch(e,q,s)) for s in range(j+1))
            es=[k-2*i for i in range(1,k) if 2*i<k]; M=len(es)
            r=Q**(2*j+2*(k//2)+2*sum(es))*Y**(2*M)
            for x in es:
                for sg in (1,-1):
                    for ta in (1,-1): r*=1+Q**x*w**sg*z**ta
            if k%2==0: r*=y2+y3+Y*(z+1/z)
            t+=1; bad+=lhs(q)!=r; ctl+=lhs(q*q)!=r
    print(f"S: j<= {sys.argv[2]}: {t} points, wrong {bad}; control (argument q^2) fails at {ctl}")
else:
    r,b=int(sys.argv[2]),int(sys.argv[3]); EX=int(sys.argv[4]) if len(sys.argv)>4 else 1; P=1048573; pi=lambda l:EX if l>=r-b else 0
    def mon(d,n=r):
        if n==1: yield (d,); return
        for i in range(d+1):
            for m in mon(d-i,n-1): yield (i,)+m
    def orb(m,G): return {tuple(m[g[i]] for i in range(r)) for g in G}
    G=[p+tuple(r-b+x for x in q) for p in itertools.permutations(range(r-b)) for q in itertools.permutations(range(b))]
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
    full=[]; inv=[]
    for d in range(0,r*(r-1)//2+2):
        rows=[]; rin=[]
        for j in range(1,d+1):
            for m in mon(d-j):          # Delta_pi(g sum t^(j+1) d_l) = sum_l (m_l+j+1+pi_l) t_l^j g
                rows.append({tuple(m[i]+(j if i==l else 0) for i in range(r)):m[l]+j+1+pi(l) for l in range(r)})
            seen=set()
            for m in mon(d-j):
                o=min(orb(m,G))
                if o in seen: continue
                seen.add(o); x=defaultdict(int)
                for mm in orb(m,G):
                    for l in range(r):
                        key=tuple(mm[i]+(j if i==l else 0) for i in range(r)); key2=min(orb(key,G)); x[key2]+=F(mm[l]+j+1+pi(l),len(orb(key,G)))
                rin.append({k:v.numerator*pow(v.denominator,P-2,P) for k,v in x.items()})
        ms=list(mon(d)); full.append(len(ms)-rank(rows)); inv.append(len({min(orb(m,G)) for m in ms})-rank(rin))
    f1=fact(r); f2=pd(fact(r),pm(fact(b),fact(r-b))); pad=lambda a:a+[0]*(len(full)-len(a))
    print(f"B: r={r} b={b} exponent {EX}: graded dimension {full} = [r]! {full==pad(f1)}; S_a x S_b invariants {inv} = [r,b] {inv==pad(f2)}")
