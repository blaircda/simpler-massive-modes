"""Cost profile of sk_stream for given nmax/delta, first few k only.  Usage: profile.py NMAX DELTA|full KMAX [TWONMIN]"""
import sys, time
import sk_stream
nmax = int(sys.argv[1]); delta = None if sys.argv[2] == "full" else int(sys.argv[2]); kmax = int(sys.argv[3])
twoNmin = int(sys.argv[4]) if len(sys.argv) > 4 else 0
t0 = time.time()
S = sk_stream.build_all(nmax, twoNmin, delta, log=lambda s: print(s, flush=True), dicts=False, kmax=kmax)
print(f"total {time.time()-t0:.0f}s peak {sk_stream.rss_mb():.0f} MB", flush=True)
