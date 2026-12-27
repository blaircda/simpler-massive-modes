"""The six classes with A_{12,nu} != 0 and excess n-1-nu > 6: all H^i of the bundle, with the BGG code of kappa_module/bundle_bgg.py.
Reads no data; the comparison with the pole sum is by eye (values in kappa_module/results/refined_poles_n12.json).
usage: level12_cells.py j      (j=0..5, one cell each)   prints doubled Lambda, doubled nu, doubled E, dims H^i, dims C^i, d^2=0"""
import sys, os, json, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'kappa_module'))
import bundle_direct as bd
bd.setc(1)
import bundle_bgg as bg
bg.FO = [bg.cached(f) for f in bd.FB]
CELLS = [((3,3,3,1,1), 9, 13), ((3,3,1,1,-1), 9, 13), ((5,1,1,1,-1), 9, 13), ((3,1,1,1,1), 9, 13), ((1,1,1,1,-1), 9, 13), ((2,2,0,0,0), 8, 14)]
L, nu2, E2 = CELLS[int(sys.argv[1])]
t = time.time(); r = bg.coh(L, E2, nu2)
print(json.dumps([list(L), nu2, E2, r and r[0], r and r[1], r and r[2]]), "%.0fs" % (time.time()-t), flush=True)
