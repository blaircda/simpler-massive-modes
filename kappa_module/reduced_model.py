"""Reduced model of PROOF_HOOK.md sec. 1: free modes x^i_n (i=1..3, n>=1, even), psi_{iB,n} (B=4,5, n>=1, odd);
  delta psi_{iB} = eps_{ijk} x^j kappa^k_B,   delta x^i = c eps^{ijk} eps^{BC} (delta psi_{jB}) d psi_{kC},   d = t d/dt, kappa(t) regular.
Dimension of the kappa-invariants in each torus weight and level (kernel mod p of all modes of kappa), against the word count
  sum_b q^(a+2b+b4(b4-1)/2+b5(b5-1)/2) [a+b; n1,n2,n3,b4,b5]_q,   n_i = w_i - b/2.      Own code, reads no data.
Usage: reduced_model.py c seconds  w1 w2 w3 s [ ... ]   (doubled weights; s = b4-b5)"""
import sys,time
from collections import defaultdict
from hook_formula import pm,pd,fact
P=1048573
EPS={(0,1,2):1,(1,2,0):1,(2,0,1):1,(0,2,1):-1,(2,1,0):-1,(1,0,2):-1}
c,TB=int(sys.argv[1]),float(sys.argv[2]); arg=list(map(int,sys.argv[3:])); t0=time.time()
# generators: ('x',i,n), ('p',i,B,n)
def monos(cnt,lev):            # cnt: dict type->number, total level lev;  even types multisets, odd types sets of modes
    types=sorted(cnt); out=[]
    def rec(i,lev,ev,od):
        if i==len(types):
            if lev==0: out.append((tuple(sorted(ev)),tuple(sorted(od))))
            return
        T=types[i]; k=cnt[T]; rest=sum(cnt[u] for u in types[i+1:])
        def modes(k,mn,lv,cur):
            if k==0: yield tuple(cur),lv; return
            for n in range(mn,lv+1):
                yield from modes(k-1,n if T[0]=='x' else n+1,lv-n,cur+[n])
        for ms,lv in modes(k,1,lev,[]):
            if lv<rest: continue
            if T[0]=='x': rec(i+1,lv,ev+[T+(n,) for n in ms],od)
            else: rec(i+1,lv,ev,od+[T+(n,) for n in ms])
    rec(0,lev,[],[]); return out
def basis(w,s,lev):
    out=[]                      # numbers: a_i of x^i, h_{iB} of psi; weight_i = a_i + H/2 - (h_i4+h_i5), H=total psi; nu = sum a + H/2 = sum w
    # nu: A + H/2 = W/2*... with doubled w:  2a_i = w_i - H + 2 h_i
    import itertools
    HM=sum(w); assert HM<=10,'more than ten psi: enumeration not written for this size'
    def hs(H):
        for h in itertools.product(range(0,H+1),repeat=6):
            if sum(h)==H and sum(h[0::2])-sum(h[1::2])==s: yield h
    for H in range(0,HM+1):
        if (w[0]-H)%2: continue
        for h in hs(H):
            a=[(w[i]-H+2*(h[2*i]+h[2*i+1])) for i in range(3)]
            if min(a)<0: continue
            if 2*sum(a)//2+H!=sum(w): continue
            if sum(a)//2+H>lev: continue
            cnt={('x',i):a[i]//2 for i in range(3) if a[i]}
            cnt.update({('p',i,B):h[2*i+B] for i in range(3) for B in (0,1) if h[2*i+B]})
            out+=monos(cnt,lev)
    return out
def Q(gen,k,B,j):               # odd derivation for kappa^k_B t^j, value on a generator: list (coef, evens, odds)
    o=[]
    if gen[0]=='p':
        _,i,C,n=gen
        if C==B:
            for jj in range(3):
                e=EPS.get((i,jj,k))
                if e and n-j>=1: o.append((e,(('x',jj,n-j),),()))
    else:
        _,i,n=gen
        for jj in range(3):
            for kk in range(3):
                e=EPS.get((i,jj,kk))
                if not e: continue
                C=1-B; eb=1 if B==0 else -1
                for l in range(3):          # delta psi_{jj,B} = eps_{jj,l,k} x^l
                    e2=EPS.get((jj,l,k))
                    if e2:
                        for m in range(1,n):            # psi mode m, x mode n-j-m
                            r=n-j-m
                            if r>=1: o.append((c*e*eb*e2*m,(('x',l,r),),(('p',kk,C,m),)))
    return o
def act(mono,k,B,j):
    ev,od=mono; out=defaultdict(int)
    for i,g in enumerate(ev):
        rest=ev[:i]+ev[i+1:]
        for cf,e2,o2 in Q(g,k,B,j):          # odd factor o2 put in front of od
            if o2[0] in od: continue
            pos=sum(1 for y in od if y<o2[0]); out[(tuple(sorted(rest+e2)),tuple(sorted(od+o2)))]+=cf*(-1)**pos
    for i,g in enumerate(od):
        rest=od[:i]+od[i+1:]
        for cf,e2,_ in Q(g,k,B,j): out[(tuple(sorted(ev+e2)),rest)]+=cf*(-1)**i
    return out
def rank(rows):
    piv={}; rk=0
    for r in rows:
        r={k:v%P for k,v in r.items() if v%P}
        while r:
            k=min(r)
            if k in piv:
                f=r[k]; q=piv[k]
                for a,b in q.items():
                    v=(r.get(a,0)-f*b)%P
                    if v: r[a]=v
                    else: r.pop(a,None)
            else:
                iv=pow(r[k],P-2,P); piv[k]={a:b*iv%P for a,b in r.items()}; rk+=1; break
    return rk
def words(w,s):
    out=defaultdict(int)
    for b in range(abs(s),min(w)+1):
        if (b-s)%2 or (w[0]-b)%2: continue
        n=[(x-b)//2 for x in w]; b4,b5=(b+s)//2,(b-s)//2; a=sum(n); t=fact(a+b)
        for m in n+[b4,b5]: t=pd(t,fact(m))
        for i,cf in enumerate(t):
            if cf: out[i+a+2*b+b4*(b4-1)//2+b5*(b5-1)//2]+=cf
    return dict(out)
for i in range(0,len(arg),4):
    w=arg[i:i+3]; s=arg[i+3]; f=words(w,s); row=[]; mx=0; skip=[]
    for lev in range(max(1,min(f)-1),max(f)+3):
        if time.time()-t0>TB: skip.append(lev); continue
        B0=basis(w,s,lev); mx=max(mx,len(B0)); rows=[]
        for m in B0:
            r={}
            for k in range(3):
                for B in (0,1):
                    for j in range(0,lev):
                        for key,v in act(m,k,B,j).items():
                            if v: r[((k,B,j),key)]=v
            rows.append(r)
        row.append((lev,len(B0)-rank(rows),f.get(lev,0)))
    print(f"c={c} weight ({w[0]/2:g},{w[1]/2:g},{w[2]/2:g}; {s}): (n-1, invariants, words) {row} equal {all(x[1]==x[2] for x in row)} skipped {skip} largest basis {mx}  {time.time()-t0:.0f}s",flush=True)
