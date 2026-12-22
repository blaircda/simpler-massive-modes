import ctypes,os,subprocess,numpy as np
_H=os.path.dirname(os.path.abspath(__file__)); _S=os.path.join(_H,'_build','librk.so')
if not os.path.exists(_S): os.makedirs(os.path.dirname(_S),exist_ok=True); subprocess.check_call(['g++','-O3','-shared','-fPIC',os.path.join(_H,'la.cpp'),'-o',_S])
_L=ctypes.CDLL(_S)
P=1000003
def rank(rows,P=P):
    """rows: list of dict col->val (hashable cols)"""
    ix={}; pt=[0]; I=[]; V=[]
    for r in rows:
        for k,v in r.items():
            v%=P
            if v: I.append(ix.setdefault(k,len(ix))); V.append(v)
        if len(I)>pt[-1]: pt.append(len(I))
    if len(pt)==1: return 0
    p=np.array(pt,np.int64); i=np.array(I,np.int32); v=np.array(V,np.int64); vp=lambda a:a.ctypes.data_as(ctypes.c_void_p)
    return _L.rankp(len(pt)-1,len(ix),vp(p),vp(i),vp(v),ctypes.c_int64(P))
def nullspace(rows,cols,P=P):
    """kernel of the linear map given by rows (dict col->val), cols = list of all columns. Returns list of dicts. small sizes"""
    piv={}
    for r in rows:
        r={k:v%P for k,v in r.items() if v%P}
        for k in list(r):
            if k in piv and k in r:
                f=r[k]
                for a,b in piv[k].items():
                    x=(r.get(a,0)-f*b)%P
                    if x: r[a]=x
                    else: r.pop(a,None)
        if not r: continue
        k=next(iter(r)); iv=pow(r[k],P-2,P); r={a:b*iv%P for a,b in r.items()}
        for k2,q in piv.items():
            if k in q:
                f=q[k]
                for a,b in r.items():
                    x=(q.get(a,0)-f*b)%P
                    if x: q[a]=x
                    else: q.pop(a,None)
        piv[k]=r
    out=[]
    free=[c for c in cols if c not in piv]
    byfree={c:{c:1} for c in free}
    for k,q in piv.items():
        for a,b in q.items():
            if a!=k: byfree[a][k]=(-b)%P
    return list(byfree.values())
