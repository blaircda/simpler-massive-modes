"""Theorem 5.1 with random non-negative exponents: graded dimension of Pi C[t]/sum_j L_{v_j}(Pi C[t]) by linear algebra mod p, all degrees up to
two past the top degree of q^deg(Pi) prod [i]_q.   usage: t_thmB.py r trials seed"""
import itertools,random,sys,time
P=(1<<31)-1
def mul(a,b):
    o={}
    for x,c in a.items():
        for y,e in b.items():
            k=tuple(i+j for i,j in zip(x,y)); o[k]=(o.get(k,0)+c*e)%P
    return {k:v for k,v in o.items() if v}
def mons(r,d):
    if r==1: yield (d,); return
    for i in range(d+1):
        for m in mons(r-1,d-i): yield (i,)+m
def rank(rows):
    piv={}
    for r in rows:
        r=dict(r)
        while r:
            k=min(r)
            if k in piv:
                c=r[k]
                for q,x in piv[k].items():
                    y=(r.get(q,0)-c*x)%P
                    if y: r[q]=y
                    else: r.pop(q,None)
            else:
                iv=pow(r[k],P-2,P); piv[k]={q:x*iv%P for q,x in r.items()}; break
    return len(piv)
def test(r,el,ea):
    Pi={(0,)*r:1}
    for l in range(r):
        for _ in range(el[l]): Pi=mul(Pi,{tuple(int(i==l) for i in range(r)):1})
        for a in range(l):
            for _ in range(ea[(a,l)]): Pi=mul(Pi,{tuple(int(i==l) for i in range(r)):1,tuple(int(i==a) for i in range(r)):P-1})
    top=r*(r-1)//2+2; got=[]; want=[0]*(top+1); want[0]=1
    for i in range(1,r+1): want=[sum(want[d-j] for j in range(i) if d>=j) for d in range(top+1)]
    base=sum(el)+sum(ea.values())
    for d in range(top+1):
        N=sum(1 for _ in mons(r,d)); rows=[]
        for j in range(1,d+1):
            for m in mons(r,d-j):
                f=mul(Pi,{m:1}); o={}                 # sum_l d_l(t_l^{j+1} f)
                for k,c in f.items():
                    for l in range(r):
                        q=k[:l]+(k[l]+j,)+k[l+1:]; o[q]=(o.get(q,0)+c*(k[l]+j+1))%P
                rows.append({k:v for k,v in o.items() if v})
        got.append(N-rank(rows))
    return got,want
r,tr,seed=map(int,sys.argv[1:4]); rnd=random.Random(seed); bad=0; t=time.time(); done=0
for _ in range(tr):
    el=[rnd.randint(0,3) for _ in range(r)]; ea={(a,l):rnd.choice((0,0,1,2,3)) for l in range(r) for a in range(l)}
    g,w=test(r,el,ea); done+=1; bad+=g!=w
    if g!=w: print("MISMATCH",el,ea,g,w)
    if time.time()-t>90: break
print(f"r={r}: {done} random Pi, mismatches {bad}, {time.time()-t:.0f}s")
