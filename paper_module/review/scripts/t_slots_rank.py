"""rank mod 2^31-1 (same routine as in t_slots.py; used by t_relations.py)"""
P=(1<<31)-1
def rank(rows):
    piv={}
    for r in rows:
        r=list(r); 
        for c,pr in piv.items():
            if r[c]:
                x=r[c]; r=[(a-x*b)%P for a,b in zip(r,pr)]
        c=next((i for i,a in enumerate(r) if a),None)
        if c is None: continue
        iv=pow(r[c],P-2,P); piv[c]=[a*iv%P for a in r]
    return len(piv)
