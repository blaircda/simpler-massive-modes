"""
Separate verification + analysis of the tight series (tight.py outputs, CRT-combined here).
(1) equality with ../positivity_proof/results/tight_series_n70.json for every common n (the scan's own
    S_k cache; independent of the residue route);
(2) sign: every value >= 0?  (a negative value is a failure of Conjecture C);
(3) trends: growth ratio E_n/E_(n-1), local exponent of the residue margin E / max_m |term_m| (term_m =
    the m-th residue term (-1)^m q^(ml) V_m at that level), and the spinor/singlet ratio.
Usage: tight_analyze.py OUT.json spinor.npz[,more.npz] singlet.npz[,more.npz]
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REF = os.path.join(os.path.dirname(HERE), "positivity_proof", "results", "tight_series_n70.json")


def crt_vec(res, mods):
    x, M = 0, 1
    for r, m in zip(res, mods):
        t = ((int(r) - x) * pow(M, -1, m)) % m
        x += M * t
        M *= m
    return x - M if x > M // 2 else x


def load(spec):
    Es, EMs, Ps, meta = [], [], [], None
    for f in spec.split(","):
        z = np.load(f)
        m = (str(z["which"]), int(z["nmax"]), int(z["Gt"]), int(z["l2"]))
        assert meta is None or meta == m
        meta = m
        Es.append(z["E"])
        EMs.append(z["EM"] if "EM" in z.files else None)
        Ps += [int(p) for p in z["primes"]]
        ms = z["ms"] if "ms" in z.files else None
    which, nmax, Gt, l2 = meta
    E = np.concatenate(Es, axis=1)
    ser, terms = {}, {}
    for d in range(Gt + 1):
        if (d + l2) % 2:
            continue
        n = (d + l2) // 2
        ser[n] = crt_vec(E[d], Ps)
        if all(x is not None for x in EMs):
            EM = np.concatenate(EMs, axis=2)
            terms[n] = [crt_vec(EM[i, d], Ps) for i in range(EM.shape[0])]
    bits = sum(math.log2(p) for p in Ps)
    return which, ser, terms, bits


def main():
    out = sys.argv[1]
    ref = json.load(open(REF))
    res = {}
    lines = []
    for spec in sys.argv[2:]:
        which, ser, terms, bits = load(spec)
        r = ref[which]
        common = [n for n in ser if n < len(r)]
        diff = [(n, ser[n], r[n]) for n in common if ser[n] != r[n]]
        neg = [(n, v) for n, v in ser.items() if v < 0]
        top = max(ser)
        maxbits = max(abs(v).bit_length() for v in ser.values())
        lines.append(f"{which}: n = 1..{top}; vs tight_series_n70.json at {len(common)} common levels: "
                     f"{len(diff)} differences {diff[:3]}; negative values: {neg[:5]}; "
                     f"largest |E| has {maxbits} bits (modulus {bits:.0f} bits)")
        margins = {}
        for n, t in terms.items():
            mx = max((abs(x) for x in t), default=0)
            if mx and ser[n] > 0:
                margins[n] = ser[n] / mx
        res[which] = {"series": {n: str(v) for n, v in sorted(ser.items())},
                      "residue_margin": {n: margins[n] for n in sorted(margins)}}
        for n in [n for n in (40, 50, 60, 70, 80, 90, 100, 110, 120, 130, 140, 150) if n in ser and n - 1 in ser]:
            g = ser[n] / ser[n - 1] if ser[n - 1] else float("nan")
            mg = margins.get(n)
            ex = (math.log(margins[n] / margins[n - 10]) / math.log(n / (n - 10))
                  if n in margins and n - 10 in margins else float("nan"))
            lines.append(f"  n={n}: E = {ser[n]:.6e}, E_n/E_(n-1) = {g:.4f}, residue margin = "
                         f"{mg if mg is None else f'{mg:.3e}'}, local exponent over [n-10, n] = {ex:.2f}")
    if "spinor" in res and "singlet" in res:
        a, b = res["spinor"]["series"], res["singlet"]["series"]
        for n in (30, 50, 70, 90, 100, 120, 140):
            if str(n) in a and str(n) in b or (n in a and n in b):
                lines.append(f"  spinor/singlet at n={n}: {int(a[n]) / int(b[n]):.3f}")
    json.dump(res, open(out, "w"), indent=0)
    print("\n".join(lines))


if __name__ == "__main__":
    main()
