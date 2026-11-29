"""
Separate verification step for the corrected Prop. 5 sign (PROOF_POS.md §7.1): eps(w) = det(w) = (-1)^j.

Two independent routes are compared at non-dominant SO(6) weights nu (nu_1 > l):
  (a) residue route: Psi_l(nu) = sum_m (-1)^m q^(ml) V_m(nu), computed by ../data_run/tight.py --which custom
      (Cor. 4 / Lemma 7.0 terms; no S_k involved), saved as results/psi_*.npz (run_psi_sign.sh);
  (b) pole route: G_l(lam') from the S_k builds, read from the cases files of ../data_run/s_rule.py
      (W60: n <= 60, window Delta = 16; and F46 when present).

For each (2l, nu) the script constructs the D4 Weyl element w explicitly as a signed permutation matrix with
w(lam' + rho) = (l, nu) + rho, computes eps(w) = det(w), checks det(w) = (-1)^j where j is the position of the
x-coordinate in lam' + rho, and compares Psi_l(nu) with det(w) G_l(lam') at every level where the pole route
has the case.  Reads: the npz files and cases files named below.  Writes: stdout.
Usage: check_bgg_sign.py
"""
import gzip
import itertools
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RHO = (6, 4, 2, 0)  # doubled rho_8

# (npz path, doubled l, doubled nu)
RUNS = [
    ("results/psi_l2_nu10_2_0.npz", 2, (10, 2, 0)),
    ("results/psi_l3_nu9_1_1.npz", 3, (9, 1, 1)),
    ("../data_run/results/psi_l1_nu9_9_1.npz", 1, (9, 9, 1)),
    ("../data_run/results/psi_l1_nu9_9_-1.npz", 1, (9, 9, -1)),
    ("results/psi_l2_nu10_10_2.npz", 2, (10, 10, 2)),
    ("results/psi_l3_nu11_11_1.npz", 3, (11, 11, 1)),
    ("results/psi_j3_l1_nu11_11_11.npz", 1, (11, 11, 11)),
    ("results/psi_l2_nu12_12_12.npz", 2, (12, 12, 12)),
    ("results/psi_l2_nu12_12_-12.npz", 2, (12, 12, -12)),
    ("results/psi_l3_nu13_13_13.npz", 3, (13, 13, 13)),
    ("results/psi_l3_nu13_13_-13.npz", 3, (13, 13, -13)),
]
CASES = ["../data_run/results/W60_cases.tsv.gz", "results/F46_cases.tsv.gz"]


def weyl_element(v):
    """Signed permutation matrix M in W(D4) (even number of sign changes) with M y = v, y strictly D4-dominant.
    Returns (y, M) or None if v is singular."""
    for perm in itertools.permutations(range(4)):
        for signs in itertools.product((1, -1), repeat=4):
            if signs.count(-1) % 2:
                continue
            # y_i = signs[i] * v[perm[i]]
            y = tuple(signs[i] * v[perm[i]] for i in range(4))
            if y[0] > y[1] > y[2] > abs(y[3]):
                M = np.zeros((4, 4), dtype=int)
                for i in range(4):
                    M[perm[i], i] = signs[i]  # (M y)_{perm[i]} = signs[i] y_i = v_{perm[i]}
                assert tuple(M @ np.array(y)) == tuple(v)
                return y, M
    return None


def load_psi(path):
    z = np.load(os.path.join(HERE, path))
    E, P = z["E"], [int(p) for p in z["primes"]]
    out = {}
    for d in range(E.shape[0]):
        v = []
        for i, p in enumerate(P):
            a = int(E[d, i]) % p
            v.append(a if a < p // 2 else a - p)
        assert len(set(v)) == 1, f"primes disagree at {path} d={d}: {v}"
        if (d + int(z["l2"])) % 2 == 0:
            out[(d + int(z["l2"])) // 2] = v[0]     # doubled grade d = 2n - 2l
        else:
            assert v[0] == 0
    return out, int(z["nmax"])


def main():
    want = {}
    plan = []
    for path, l2, nu in RUNS:
        if not os.path.exists(os.path.join(HERE, path)):
            print(f"missing {path}: skipped")
            continue
        v = (l2 + RHO[0], nu[0] + RHO[1], nu[1] + RHO[2], nu[2] + RHO[3])
        r = weyl_element(v)
        assert r is not None, "singular"
        y, M = r
        eps = int(round(np.linalg.det(M)))
        j = [i for i in range(4) if abs(y[i]) == l2 + 6]
        assert len(j) == 1
        j = j[0]
        lam = tuple(y[i] - RHO[i] for i in range(4))
        plan.append((path, l2, nu, lam, j, eps))
        want[(l2, lam)] = {}
    for cf in CASES:
        p = os.path.join(HERE, cf)
        if not os.path.exists(p):
            continue
        with gzip.open(p, "rt") as f:
            for line in f:
                a = line.split()
                key = (int(a[1]), (int(a[2]), int(a[3]), int(a[4]), int(a[5])))
                if key in want:
                    n, G = int(a[0]), int(a[6])
                    old = want[key].get(n)
                    assert old is None or old == G, f"cases files disagree at {key} n={n}"
                    want[key][n] = G
    allok = True
    for path, l2, nu, lam, j, eps in plan:
        psi, nmax = load_psi(path)
        G = want[(l2, lam)]
        common = sorted(n for n in G if n <= nmax)
        ok = all(psi.get(n, 0) == eps * G[n] for n in common)
        # levels where Psi != 0 but the pole route has no case (not exact there, or absent)
        extra = sorted(n for n, x in psi.items() if x and n not in G)
        allok &= ok and (eps == (-1) ** j)
        nz = [(n, psi.get(n, 0), G[n]) for n in common if G[n] or psi.get(n, 0)]
        print(f"2l={l2} nu={nu} -> lam'={lam} j={j} det(w)={eps:+d} (-1)^j={(-1) ** j:+d}: "
              f"{len(common)} levels compared, {'Psi = det(w) G at all' if ok else 'DISAGREE'}; "
              f"nonzero (n, Psi, G): {nz[:6]}" + (f"; Psi nonzero without pole case at n={extra}" if extra else ""))
    print("RESULT: " + ("PASS: det(w) = (-1)^j and Psi_l(nu) = det(w) G_l(lam') in every compared case"
                        if allok else "FAIL"))


if __name__ == "__main__":
    main()
