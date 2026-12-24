# Referee's scripts for `../REVIEW_STRATA.md`

Written by the reviewing agent, independent of `../../strata/` and `../../bundle_*.py`, except `trop/`, which uses `../../bundle_p3/p3lib.py`. I changed only the cache path in `st.py`. Build and run in this folder:

```
g++ -O2 -std=c++17 -o eng eng.cpp; g++ -O2 -std=c++17 -o engv engv.cpp; g++ -O2 -std=c++17 -shared -fPIC -o libla.so la.cpp
python3 run1.py 16                      # (ST), nu>0, irrep by irrep
python3 run2.py -7 0 10                 # (ST), nu<=0: doubled nu range, highest q
python3 count.py 16                     # counting test for the module, n<=17
for v in 1 2 3 4 5; do python3 ctl.py $v; done     # controls with both sides changed
python3 neg2.py                         # negative entries of the second stratum at nu>0
python3 anti.py; python3 bound.py; python3 glue.py
python3 coh.py 13 1 1 0/3 > o13.txt     # own cohomology code: doubled E, doubled nu range, part/parts; cmp.py compares
(cd trop && PYTHONPATH=../../..:../../../bundle_p3 python3 t4.py 7 50 1)      # the O_1 degeneration
```
