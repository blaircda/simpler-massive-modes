"""Print P_l (xfree.py) for chosen nu.  Reads no data.  Usage: xfree_show.py G cmax l0 nu0 nu1 nu2 (doubled)."""
import sys
sys.argv, args = sys.argv[:3], sys.argv[3:]
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    exec(open('xfree.py').read().split("for l0 in")[0])
l0 = int(args[0]); nu = tuple(int(x) for x in args[1:4])
L = [l0 + 2 * i for i in range(0, G // 2 + 1) if l0 + 2 * i <= G]
Ps = {l2: psi(l2, nu) for l2 in L}
for i, l2 in enumerate(L):
    P = np.zeros(G + 1, dtype=object)
    for j in range(0, i + 1):
        e = sh(qpoch_inv(j), 2 * (j * (j - 1) // 2 + 2 * j)) * (-1) ** j
        P = P + mul(Ps[L[i - j]], e)
    print(f"l={l2/2}: Psi={[int(x) for x in Ps[l2]]}\n      P  ={[int(x) for x in P]}")
