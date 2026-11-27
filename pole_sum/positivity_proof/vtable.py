"""
Memory-light table of the residue terms: for every (m, k) with s = m - 2k >= 0, the SO(6) multiplicities
[chi_nu] pi b(m,k) (doubled grades 0..G) for every dominant nu with nu_1 <= cmax - 8 (doubled), in the
projection matching the parity of nu.  Built from residue.py (Lemma 7.0 closed form).  Reads no data.
"""
import itertools
import numpy as np
import residue, so6ser as S


def doms(cmax):
    r = cmax - 8
    return [nu for nu in itertools.product(range(0, r + 1), range(0, r + 1), range(-r, r + 1))
            if nu[0] >= nu[1] >= abs(nu[2]) and nu[0] % 2 == nu[1] % 2 == nu[2] % 2]


def build(G, cmax=14, cache_dir=None):
    """cache_dir: optional folder for a pickle of the table (it is a deterministic function of G, cmax)."""
    import os, pickle
    path = os.path.join(cache_dir, f"vtab_G{G}_c{cmax}.pkl") if cache_dir else None
    if path and os.path.exists(path):
        return pickle.load(open(path, "rb"))
    Rz = residue.Residues(G, cmax=cmax)
    D = doms(cmax)
    tab = {}
    for m in range(2, G + 1):
        for k in range(1, m // 2 + 1):
            F = Rz.b(m, k, cache=False)
            if not F.any():
                continue
            for proj, P in (("spinor", S.spinor_part(Rz.ring, F)), ("tensor", S.tensor_part(Rz.ring, F))):
                for nu in D:
                    if (nu[0] % 2 == 1) != (proj == "spinor"):
                        continue
                    tab[(m, k, nu)] = np.array([int(x) for x in S.irr_mult(Rz.ring, P, nu)], dtype=object)
    if path:
        os.makedirs(cache_dir, exist_ok=True)
        pickle.dump((tab, D), open(path, "wb"))
    return tab, D


def tshift(c, d, G):
    out = np.zeros(G + 1, dtype=object)
    if d <= G:
        out[d:] = c[:G + 1 - d]
    return out


def V(tab, m, nu, G):
    """V_m(nu) of Cor. 4: sum_{k<=m/2} q^(k-1) (1-q^(s+1)) |b(m,k)|, doubled grades (no q^(ml) shift)."""
    tot = np.zeros(G + 1, dtype=object)
    for k in range(1, m // 2 + 1):
        c = tab.get((m, k, nu))
        if c is None:
            continue
        s = m - 2 * k
        c = c * (-1) ** s
        tot = tot + tshift(c, 2 * (k - 1), G) - tshift(c, 2 * (k - 1) + 2 * (s + 1), G)
    return tot
