"""
Write manifest_entries.json (input of make_manifest.py).  Lists the existing data files of the repository (not
moved) and the new datasets of this session; entries whose file does not exist are skipped, so the script can be
re-run as runs finish.  Usage: gen_manifest_entries.py manifest_entries.json
"""
import glob
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
U = "uncommitted (`pole_sum/data_run/`)"
D = "2026-11-28"
E = []


def add(section, path, contents, fmt, producer, commit, date, notes=None):
    if os.path.exists(os.path.join(ROOT, path)):
        E.append(dict(section=section, path=path, contents=contents, format=fmt, producer=producer,
                      commit=commit, date=date, notes=notes))


S = "Existing data (not moved)"
add(S, "bbms_lift/data/bbms_graded.json", "BBMS graded data (bbms_lift line)", "JSON", "bbms_lift/ scripts", "2100a25", "2026-10-05")
add(S, "bbms_lift/data/bbms_unitarity_g8.json", "BBMS unitarity data, g = 8", "JSON", "bbms_lift/ scripts", "2100a25", "2026-10-05")
add(S, "bbms_lift/data/bbms_unitarity_min_g8.json", "BBMS unitarity data, minimal, g = 8", "JSON", "bbms_lift/ scripts", "2b78f74", "2026-10-11")
add(S, "so10_uplift/data/R10.json", "SO(10) uplift R10", "JSON", "so10_uplift/ scripts", "851d61b", "2026-09-30")
add(S, "so10_uplift/data/R10_all_uplifts.json", "all SO(10) uplifts", "JSON", "so10_uplift/ scripts", "851d61b", "2026-09-30")
add(S, "so10_uplift/data/r9.json", "light-cone r^9_n (early range)", "JSON", "so10_uplift/ scripts", "851d61b", "2026-09-30")
add(S, "uplift_structure/data/q_spin_D22.json", "q-spin data to depth 22", "JSON", "uplift_structure/ scripts", "4b71ffa", "2026-10-13")
add(S, "uplift_structure/data/r9_to32.json", "r^9_n, all SO(9) irreps, n <= 32", "JSON", "uplift_structure/ scripts", "deea9dd", "2026-10-11")
add(S, "uplift_structure/data/r9_to40.json", "r^9_n, all SO(9) irreps, n <= 40 (the baseline for all r9 cross-checks)", "JSON", "uplift_structure/ scripts", "e3cd8fd", "2026-10-12")
add(S, "uplift_structure/data/regge_limit_D60.json", "Regge-limit (S15) model to depth 60", "JSON", "uplift_structure/ scripts", "f88b3f6", "2026-10-12")
for p in sorted(glob.glob(os.path.join(ROOT, "pole_sum/positivity_scan/cache/S*.json"))):
    r = os.path.relpath(p, ROOT)
    add(S, r, "S_k class tables of the positivity scan (region-restricted, delta 0)", "JSON",
        "pole_sum/positivity_scan/scan.py + sk_region.py", "git-ignored (cache/), scripts 582dbea", "2026-11-27")
add(S, "pole_sum/positivity_scan/results/scan_n70.jsonl", "(P) records n <= 70 (baseline of compare_scan.py)", "JSONL, one level per line", "pole_sum/positivity_scan/scan.py", "582dbea", "2026-11-27")
add(S, "pole_sum/positivity_proof/results/tight_series_n70.json", "tight series (spinor head, N = 1/2) n <= 70", "JSON", "pole_sum/positivity_proof/", "6b6d479", "2026-11-27")

S = "New small datasets (this session, in data/)"
add(S, "data/tight_series_n100.json", "tight series via the residue form: spinor head (N = 1/2, chirality-merged) and singlet line, exact integers, n <= 100; residue margins, growth ratios", "JSON", "pole_sum/data_run/tight.py + tight_analyze.py (3 primes, CRT)", U, D)
add(S, "data/tight_series_n160.json", "tight series via the residue form: spinor head n <= 160, singlet line n <= 130, exact integers; residue margins (null for n >= 137, CRT range exceeded)", "JSON", "pole_sum/data_run/tight.py + tight_analyze.py (3 primes, CRT); margins >= 137 nulled", U, D)
for p in sorted(glob.glob(os.path.join(ROOT, "data/sk_tables/*"))):
    add(S, os.path.relpath(p, ROOT), "S_k class tables (chirality classes, exact integers) of the (S)/(P) builds; S60_d16 = Tier W (n <= 60, window 16), S30_full = Tier F (full ball, n <= 30); written by s_rule.py to data/large/sk_tables/ and moved here (< 20 MB)", "gzip JSON (s_rule.py cache format)", "pole_sum/data_run/s_rule.py + sk_stream.py", U, D)
for p in sorted(glob.glob(os.path.join(ROOT, "pole_sum/data_run/results/[A-Z]*_cases.tsv.gz"))):
    add(S, os.path.relpath(p, ROOT), "every exact case with l2 > N of the (S) build: n, 2N, c0..c3 (doubled), G, in-window flag", "gzip TSV", "pole_sum/data_run/s_rule.py", U, D)

S = "New large datasets (this session, data/large/, git-ignored)"
for p in sorted(glob.glob(os.path.join(ROOT, "data/large/sk_tables/*"))):
    add(S, os.path.relpath(p, ROOT), "S_k class tables (chirality classes, exact integers) of the (S)/(P) builds", "gzip JSON", "pole_sum/data_run/s_rule.py + sk_stream.py", U, D)
for p in sorted(glob.glob(os.path.join(ROOT, "data/large/r9/*"))):
    add(S, os.path.relpath(p, ROOT), "r^9_n at every SO(9) irrep from the closed form (Corollary A1, ckrk_crt), Dynkin labels", "gzip JSON {nmax, r9_dynkin: {n: {'a,b,c,d': mult}}}", "pole_sum/data_run/r9_closed.py", U, D,
        "verified by verify_r9.py against r9_to40.json (n <= 40) and the partition function (all n)")

S = "GMSZ (Zenodo 21628613, CC-BY-4.0) — raw and converted (data/large/gmsz/)"
add(S, "data/large/gmsz/raw/small_zip/so9-partition-functions.zip", "original download (untrusted; never executed)", "zip of Mathematica .m files", "download from Zenodo", "-", D, "md5 8e7a476b6d3996bd076d0d03aab0bad7")
add(S, "data/large/gmsz/raw/bigdata_zip/DELETED.txt", "record of the deleted BigDataFiles.zip (md5, entry list, verification)", "text", "pole_sum/data_run/gmsz/", U, D)
add(S, "data/large/gmsz/converted_small/index.json", "index of the 23 converted small-zip files (source/output sha256, type, length)", "JSON", "pole_sum/data_run/gmsz/convert_small.py", U, D)
for p in sorted(glob.glob(os.path.join(ROOT, "data/large/gmsz/converted_small/*/*.json.gz"))):
    add(S, os.path.relpath(p, ROOT), "converted small-zip file (per-rep series, coefficient lists, graphing data)", "gzip JSON (lists; associations as [[key...], value] pairs)", "pole_sum/data_run/gmsz/convert_small.py", U, D)
add(S, "data/large/gmsz/converted_big/super_level_225.tsv.gz", "GMSZ super tables to their level 225 (our n <= 226), every SO(9) irrep; level_200 is a verified prefix", "gzip TSV: L a b c d mult (Dynkin)", "pole_sum/data_run/gmsz/gmsz_big.py (streaming)", U, D)
add(S, "data/large/gmsz/converted_big/ordinary_level_201.tsv.gz", "GMSZ ordinary tables to level 201 (= r9_n x (44+84+128))", "gzip TSV: L a b c d mult", "pole_sum/data_run/gmsz/gmsz_big.py", U, D)
for p in sorted(glob.glob(os.path.join(ROOT, "data/large/gmsz/converted_big/*.summary.json"))):
    add(S, os.path.relpath(p, ROOT), "per-level entries / multiplicity sum / dimension sum, sha256 of the uncompressed TSV", "JSON", "pole_sum/data_run/gmsz/gmsz_big.py", U, D)

json.dump(E, open(sys.argv[1], "w"), indent=1)
print(f"{len(E)} entries")
