"""Load scan's own S_k cache (merged classes). Reads no data."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "positivity_scan"))
import sk_region  # noqa

def load(nmax=70):
    path = os.path.join(os.path.dirname(HERE), "positivity_scan", "cache", f"S{nmax}.json")
    raw = json.load(open(path))
    S = {int(k): {int(d): {tuple(json.loads(c)): v for c, v in cl.items()} for d, cl in g.items()}
         for k, g in raw["S"].items()}
    return raw["nmax"], S
