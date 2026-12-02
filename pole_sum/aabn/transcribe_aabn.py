r"""
Transcribe AABN (arXiv:0806.0584, Aisaka-Arroyo-Berkovits-Nekrasov) App. B.2 "Spin partition functions":
numerators P_h(t), h = 0..5, of Z_h(t, sigma) = P_h(t, sigma) / (1-t)^16, as SO(10) Dynkin labels.

Source: the arXiv LaTeX source (draft.ship.tex, 3 Jun 2008), lines of eq. (eq:app:Z0spin) to the end of
"Level 5".  Each term is  [sign][mult]\dynkin(abcde)_{dim}  and lies inside a  (...)t^{p}  block, or is
a bare term followed by t^{p} (or no t, meaning t^0).

Usage: python -I transcribe_aabn.py <path to draft.tex> > aabn_tables.json
Output: {"source": ..., "conventions": ..., "P": {h: [[tpow, coeff, [a1..a5], dim_subscript], ...]}}
"""
import json
import re
import sys

tex = open(sys.argv[1]).read()
start = tex.index(r"\subsection{Spin partition functions}")
end = tex.index(r"\section{Reducibility conditions for pure spinor constraint}")
body = tex[start:end]

blocks = re.split(r"\\paragraph\{Level \$(\d)\$:\}", body)
# blocks = [preamble, '0', text0, '1', text1, ...]
P = {}
term_re = re.compile(r"([+-]?)\s*(\d*)\s*\\dynkin\((\d)(\d)(\d)(\d)(\d)\)_\{(\d+)\}")
for i in range(1, len(blocks), 2):
    h = int(blocks[i])
    txt = blocks[i + 1]
    txt = txt.split(r"\end{align}")[0]
    txt = re.sub(r"\\nonumber|\\\\|&|\\qquad|\\begin\{align\}|\\label\{[^}]*\}", " ", txt)
    txt = re.sub(r"P_\{\d\}\(t,\\vec\{\\sigma\}\)", " ", txt)
    txt = txt.replace("=", " ")
    # tokenise into groups:  \bigl( ... \bigr)t^{p}  or single term [t^{p}]
    out = []
    pos = 0
    grp = re.compile(r"\\bigl\((.*?)\\bigr\)\s*(t\^\{(-?\d+)\}|t\^(\d)|t(?![\^\w]))?", re.S)
    single = re.compile(r"([+-]?\s*\d*\s*\\dynkin\(\d{5}\)_\{\d+\})\s*(t\^\{(-?\d+)\}|t\^(\d)|t(?![\^\w]))?")
    while pos < len(txt):
        m_lead = re.match(r"\s*([+-])?\s*", txt[pos:])
        lead = m_lead.group(1) or "+"
        p2 = pos + m_lead.end()
        if p2 >= len(txt):
            break
        m = grp.match(txt, p2)
        if m:
            inner, tp = m.group(1), m.group(2)
            pw = 0 if tp is None else (int(m.group(3)) if m.group(3) is not None else
                                        (int(m.group(4)) if m.group(4) is not None else 1))
            gsign = -1 if lead == "-" else 1
            for tm in term_re.finditer(inner):
                s = -1 if tm.group(1) == "-" else 1
                c = int(tm.group(2)) if tm.group(2) else 1
                out.append([pw, gsign * s * c, [int(tm.group(k)) for k in range(3, 8)], int(tm.group(8))])
            pos = m.end()
            continue
        m = single.match(txt, p2)
        if m:
            tm = term_re.search(m.group(1))
            s = -1 if lead == "-" else 1
            c = int(tm.group(2)) if tm.group(2) else 1
            tp = m.group(2)
            pw = 0 if tp is None else (int(m.group(3)) if m.group(3) is not None else
                                        (int(m.group(4)) if m.group(4) is not None else 1))
            out.append([pw, s * c, [int(tm.group(k)) for k in range(3, 8)], int(tm.group(8))])
            pos = m.end()
            continue
        rest = txt[p2:].strip()
        if rest:
            raise SystemExit(f"level {h}: unparsed text near: {rest[:80]!r}")
        break
    P[h] = out

print(json.dumps({
    "source": "AABN arXiv:0806.0584 (INSPIRE 787223), App. B.2 'Spin partition functions', "
              "eqs. for P_0..P_5 (arXiv source draft.ship.tex, 2008-06-03)",
    "conventions": {
        "Z_h": "Z_h(t,sigma) = P_h(t,sigma)/prod_{mu in 16}(1 - t e^{mu.sigma}); pure-spinor (lambda,omega) sector "
               "only, level h = L0 eigenvalue, t = charge of J = -omega lambda - p theta, (-1)^F included, "
               "third-cohomology (b-ghost) states included (negative t powers, h >= 2)",
        "dynkin": "(a1..a5): (10000)=10, (01000)=45, (00100)=120, (00010)=16bar antichiral, "
                  "(00001)=16 chiral (weights 1/2(+-1,...) with even number of minus signs)",
        "orthogonal": "mu1=a1+a2+a3+(a4+a5)/2, mu2=a2+a3+(a4+a5)/2, mu3=a3+(a4+a5)/2, mu4=(a4+a5)/2, mu5=(a5-a4)/2",
    },
    "P": P,
}, indent=1))
