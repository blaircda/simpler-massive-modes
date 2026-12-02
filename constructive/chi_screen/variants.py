"""
Levi-graded contents for the chi-screen (builder side: reads no data).

Generic rule  content(X, TH, KAPPA, TWIST, dmax)  ->  [(d, c2, stat, irrep, mult)]   (c2 doubled)

  x_m (m >= 1), boson, 8v at depth m+1 (Theorem-Z depth), twisted by O(tx(m)):
     X='T' : y-perp / y      = 8v(0)                at fibre degree m+1+tx
     X='P' : y-perp          = 8v(0) + 1(+1)        at fibre degree m+1+tx
  th_m (m >= 1), fermion, twisted by O(tt(m)):
     TH='S'    : ker(y-slash)  = 8s(+1/2)                       at degree m+1+tt  (8s depth m+1/2)
     TH='16'   : 16            = 8s(+1/2) + 8c(-1/2)            at degree m+1+tt  (8s depth m+1/2)
     TH='16A'  : 16 + arc kappa 8c(+1/2) at degree m+2+tt, entered as a CI relation (the y0-slash th_m
                 term of (Y-slash Theta)_m; cancels the 8c in the Regge limit)
     TH='Q'    : 16 / ker = 8c(-1/2)  (kappa-gauge quotient)   at degree m+tt    (8c depth m+1/2)
     TH='16Q'  : 16            = 8s(+1/2) + 8c(-1/2)            at degree m+tt    (8c depth m+1/2)
  KAPPA (transverse, one relation per pair (i,j), i,j >= 1, CI convention, degree d(x_i)+d(th_j)):
     'none' ; 'c' : 8c part of x_i-slash th_j, Levi charge c(8v)+c(8s) ;
              's' : 8s part (x_i-slash th_j^{8c}), Levi charge c(8v)+c(8c)  (the P-equivariant piece)
  TWIST: 'none' (tx = tt = 0) ; 'C1' (tx = 2(m-1), tt = m-1: the charges of constructive/ C1)
"""


def content(X, TH, KAPPA, TWIST, dmax):
    out = []
    xs, ths = [], []         # (d, c2) of the 8v / 8s / 8c pieces
    for m in range(1, 4 * dmax + 4):
        tx, tt = (0, 0) if TWIST == "none" else (2 * (m - 1), m - 1)
        dx = m + 1 + tx
        if dx <= dmax:
            out.append((dx, 2 * tx, "B", "8v", 1))
            xs.append((dx, 2 * tx))
            if X == "P":
                out.append((dx, 2 * tx + 2, "B", "1", 1))
        if TH in ("S", "16", "16A"):
            dt = m + 1 + tt
            if dt <= dmax:
                out.append((dt, 2 * tt + 1, "F", "8s", 1))
                ths.append(("8s", dt, 2 * tt + 1))
                if TH != "S":
                    out.append((dt, 2 * tt - 1, "F", "8c", 1))
                    ths.append(("8c", dt, 2 * tt - 1))
            if TH == "16A" and dt + 1 <= dmax:
                out.append((dt + 1, 2 * tt + 1, "F", "8c", -1))
        elif TH in ("Q", "16Q"):
            dt = m + tt
            if dt <= dmax:
                out.append((dt, 2 * tt - 1, "F", "8c", 1))
                ths.append(("8c", dt, 2 * tt - 1))
                if TH == "16Q":
                    out.append((dt, 2 * tt + 1, "F", "8s", 1))
                    ths.append(("8s", dt, 2 * tt + 1))
        else:
            raise ValueError(TH)
    if KAPPA != "none":
        src = "8s" if KAPPA == "c" else "8c"
        tgt = "8c" if KAPPA == "c" else "8s"
        for (dx, cx) in xs:
            for (ir, dt, ct) in ths:
                if ir == src and dx + dt <= dmax:
                    out.append((dx + dt, cx + ct, "F", tgt, -1))
    return out
