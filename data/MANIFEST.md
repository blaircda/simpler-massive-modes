# data/ — dataset manifest

Created 2026-11-28 by the `pole_sum/data_run/` session. Every dataset of the project is listed here: the file, its contents and format, the producing script and git commit, the date, the sha256 and the size. sha256 and sizes are computed by `pole_sum/data_run/make_manifest.py` from `pole_sum/data_run/manifest_entries.json`; re-run it after changing any listed file.

- Small datasets (under about 20 MB each) live in `data/`. Large ones live in `data/large/`, which is git-ignored (`data/.gitignore`).
- Existing data files elsewhere in the repository were **not moved**; this manifest just points to them.
- Commit labels: "script X" is the commit that contains the producing script (none of the `pole_sum/data_run/` producers changed between their first commit `2890f73` and 2026-12-04); "file Y" is the commit that added the data file itself, or "git-ignored" for `data/large/`. "(run predates commit)" means the file was produced from the working tree on 2026-11-28 before `2890f73` (21:12 that day), so the exact script state of that run is not recorded; the committed script is what reproduces it.
- 2026-12-04 (audit hygiene, `audit_followup/hygiene/STATUS.md`): the 40 labels that read "commit: uncommitted (`pole_sum/data_run/`)" (meaning: script in the working tree at HEAD `88f47d5`, 2026-11-28) were replaced by the commits above; dates were set to the file modification date (three files produced after midnight now read 2026-11-29); `S46_full.json.gz` and `F46_cases.tsv.gz` were added; all sizes and sha256 were recomputed and the 57 existing ones were unchanged.

## Provenance of external data (GMSZ)

- Source: Zenodo record 21628613, doi:10.5281/zenodo.21628613, <https://zenodo.org/records/21628613>. Files `so9-partition-functions.zip` (18 657 249 bytes, md5 `8e7a476b6d3996bd076d0d03aab0bad7`) and `BigDataFiles.zip` (1 620 676 097 bytes, md5 `6885b14760484771665f4a4602403643`); md5 checked against the record's API listing after download.
- Authors: A. Georgoudis, J. A. Minahan, G. Ström, A. Zoumis. "The growth of SO(9) super-representations in Type II string theory", arXiv:2609.04107 (cf. `uplift_structure/` S9). Data: "Mathematica notebooks and scripts, python codes, and data files to accompany …".
- License: Creative Commons Attribution 4.0 International (CC-BY-4.0). Cite the paper and the Zenodo DOI when using these conversions.
- Conversions were done by our own decoder (`pole_sum/data_run/gmsz/mdecode.py`, `gmsz_big.py`), with `python3 -I`; no code from the download was run.
- Level convention: their super level key $L$ is our $n=L+1$ (their first massive level is $N=0$); their ordinary level key is our $n$. Both were established by exact agreement with `uplift_structure/data/r9_to40.json`.

## Existing data (not moved)

### `bbms_lift/data/bbms_graded.json`
- **Contents:** BBMS graded data (bbms_lift line)
- **Format:** JSON
- **Produced by:** bbms_lift/ scripts (commit: 2100a25), 2026-10-05
- **Size:** 29.6 KB (30295 bytes)
- **sha256:** `c1b7c2468d3af5e36e7cdd15d4292f58f25cf244e8818bdd15bb856d9f8ac317`

### `bbms_lift/data/bbms_unitarity_g8.json`
- **Contents:** BBMS unitarity data, g = 8
- **Format:** JSON
- **Produced by:** bbms_lift/ scripts (commit: 2100a25), 2026-10-05
- **Size:** 6.0 MB (6295088 bytes)
- **sha256:** `d31d5034e215ce1bbc7b445fca4738ae370fbf547da0fd924093aa3c0d84d05d`

### `bbms_lift/data/bbms_unitarity_min_g8.json`
- **Contents:** BBMS unitarity data, minimal, g = 8
- **Format:** JSON
- **Produced by:** bbms_lift/ scripts (commit: 2b78f74), 2026-10-11
- **Size:** 540.6 KB (553542 bytes)
- **sha256:** `4078aaae6cb24b7df828a0bfb35e06fcdf2516837cbe0f3fe1f7ba51dbedf851`

### `so10_uplift/data/R10.json`
- **Contents:** SO(10) uplift R10
- **Format:** JSON
- **Produced by:** so10_uplift/ scripts (commit: 851d61b), 2026-09-30
- **Size:** 4.5 MB (4736075 bytes)
- **sha256:** `262b48fdce583ae87c671dd644e43db83d1d43dd2f90879782aa4b120a6d4045`

### `so10_uplift/data/R10_all_uplifts.json`
- **Contents:** all SO(10) uplifts
- **Format:** JSON
- **Produced by:** so10_uplift/ scripts (commit: 851d61b), 2026-09-30
- **Size:** 1.1 MB (1157506 bytes)
- **sha256:** `f87a5114f61b13b51d6eee78043c522e9d3fdf4eee9540eebd7f2eedbac2a6a5`

### `so10_uplift/data/r9.json`
- **Contents:** light-cone r^9_n (early range)
- **Format:** JSON
- **Produced by:** so10_uplift/ scripts (commit: 851d61b), 2026-09-30
- **Size:** 1.8 MB (1936267 bytes)
- **sha256:** `370092e61316ca52f3313ac13b50134bc45f9de7999ec6c591d6172c0e55128a`

### `uplift_structure/data/q_spin_D22.json`
- **Contents:** q-spin data to depth 22
- **Format:** JSON
- **Produced by:** uplift_structure/ scripts (commit: 4b71ffa), 2026-10-13
- **Size:** 74.7 KB (76443 bytes)
- **sha256:** `4d435b8eff2e059e31802207f1068034e76379502f981f302631de0f5b075998`

### `uplift_structure/data/r9_to32.json`
- **Contents:** r^9_n, all SO(9) irreps, n <= 32
- **Format:** JSON
- **Produced by:** uplift_structure/ scripts (commit: deea9dd), 2026-10-11
- **Size:** 5.8 MB (6125528 bytes)
- **sha256:** `0f910338dd8dfafb3ec0d95247e7ddc18e277e7c28c49b59f871494179b95d9e`

### `uplift_structure/data/r9_to40.json`
- **Contents:** r^9_n, all SO(9) irreps, n <= 40 (the baseline for all r9 cross-checks)
- **Format:** JSON
- **Produced by:** uplift_structure/ scripts (commit: e3cd8fd), 2026-10-12
- **Size:** 14.7 MB (15441738 bytes)
- **sha256:** `8eb7e463464ae000d1bbd1065067a63aeac1e8ed42611a99f9d8cc31b1de56f5`

### `uplift_structure/data/regge_limit_D60.json`
- **Contents:** Regge-limit (S15) model to depth 60
- **Format:** JSON
- **Produced by:** uplift_structure/ scripts (commit: f88b3f6), 2026-10-12
- **Size:** 293.5 KB (300499 bytes)
- **sha256:** `bebd1d7a8770cf544ed7d2e53b1b7207291d22ddab0b104d106f86dc81b93dce`

### `pole_sum/positivity_scan/cache/S40.json`
- **Contents:** S_k class tables of the positivity scan (region-restricted, delta 0)
- **Format:** JSON
- **Produced by:** pole_sum/positivity_scan/scan.py + sk_region.py (commit: git-ignored (cache/), scripts 582dbea), 2026-11-27
- **Size:** 663.8 KB (679781 bytes)
- **sha256:** `970768b8ccb64ffd0e9645a1b81ab8adf9e65e2f71b41072edd38ee63df4a25f`

### `pole_sum/positivity_scan/cache/S50.json`
- **Contents:** S_k class tables of the positivity scan (region-restricted, delta 0)
- **Format:** JSON
- **Produced by:** pole_sum/positivity_scan/scan.py + sk_region.py (commit: git-ignored (cache/), scripts 582dbea), 2026-11-27
- **Size:** 1.6 MB (1644673 bytes)
- **sha256:** `6fb22ffe236dcaebcf0db7c9353d3a6bc0ee5c388afc22f34e316607dd5b5feb`

### `pole_sum/positivity_scan/cache/S60.json`
- **Contents:** S_k class tables of the positivity scan (region-restricted, delta 0)
- **Format:** JSON
- **Produced by:** pole_sum/positivity_scan/scan.py + sk_region.py (commit: git-ignored (cache/), scripts 582dbea), 2026-11-27
- **Size:** 3.3 MB (3475398 bytes)
- **sha256:** `fe2e60afdd2d119dbbd95220d45908dc99516d16e04a8d22911ef7b42b82e9e3`

### `pole_sum/positivity_scan/cache/S70.json`
- **Contents:** S_k class tables of the positivity scan (region-restricted, delta 0)
- **Format:** JSON
- **Produced by:** pole_sum/positivity_scan/scan.py + sk_region.py (commit: git-ignored (cache/), scripts 582dbea), 2026-11-27
- **Size:** 6.3 MB (6655421 bytes)
- **sha256:** `9b09895271ef54c4e6562ed6cd9256e04fd84bc8f368d178570c4088ce579e27`

### `pole_sum/positivity_scan/results/scan_n70.jsonl`
- **Contents:** (P) records n <= 70 (baseline of compare_scan.py)
- **Format:** JSONL, one level per line
- **Produced by:** pole_sum/positivity_scan/scan.py (commit: 582dbea), 2026-11-27
- **Size:** 14.6 KB (14945 bytes)
- **sha256:** `f6b41fdb60daef697b92ae30eb350d5b1e230e85f06b55836783e09a5639b7e6`

### `pole_sum/positivity_proof/results/tight_series_n70.json`
- **Contents:** tight series (spinor head, N = 1/2) n <= 70
- **Format:** JSON
- **Produced by:** pole_sum/positivity_proof/ (commit: 6b6d479), 2026-11-27
- **Size:** 987 B (987 bytes)
- **sha256:** `194aaf92ce795d8002cb433f436c3c0db7b77884607cf6881d9f0ae736a12e2e`

## New small datasets (this session, in data/)

### `data/tight_series_n100.json`
- **Contents:** tight series via the residue form: spinor head (N = 1/2, chirality-merged) and singlet line, exact integers, n <= 100; residue margins, growth ratios
- **Format:** JSON
- **Produced by:** pole_sum/data_run/tight.py + tight_analyze.py (3 primes, CRT) (commit: script 2890f73 (run predates commit); file 2890f73), 2026-11-28
- **Size:** 6.0 KB (6154 bytes)
- **sha256:** `d52173619024843d9ff359e951556134e9545f491a503f333acaf7eaeb3e8e3e`

### `data/tight_series_n160.json`
- **Contents:** tight series via the residue form: spinor head n <= 160, singlet line n <= 130, exact integers; residue margins (null for n >= 137, CRT range exceeded)
- **Format:** JSON
- **Produced by:** pole_sum/data_run/tight.py + tight_analyze.py (3 primes, CRT); margins >= 137 nulled (commit: script 2890f73 (run predates commit); file 2890f73), 2026-11-28
- **Size:** 13.8 KB (14166 bytes)
- **sha256:** `e3de8323ed9c8ee0da062b55f4fd1a3915ecc400ff2ec4e29daf3bedacf12023`

### `data/sk_tables/S30_full.json.gz`
- **Contents:** S_k class tables (chirality classes, exact integers) of the (S)/(P) builds; S60_d16 = Tier W (n <= 60, window 16), S30_full = Tier F (full ball, n <= 30); written by s_rule.py to data/large/sk_tables/ and moved here (< 20 MB)
- **Format:** gzip JSON (s_rule.py cache format)
- **Produced by:** pole_sum/data_run/s_rule.py + sk_stream.py (commit: script 2890f73 (run predates commit); file 2890f73), 2026-11-28
- **Size:** 1.3 MB (1335578 bytes)
- **sha256:** `4f5e7e130ae19d0bb853a379b524b098052c27277816d63ddb71f40ca7a3c578`

### `data/sk_tables/S60_d16.json.gz`
- **Contents:** S_k class tables (chirality classes, exact integers) of the (S)/(P) builds; S60_d16 = Tier W (n <= 60, window 16), S30_full = Tier F (full ball, n <= 30); written by s_rule.py to data/large/sk_tables/ and moved here (< 20 MB)
- **Format:** gzip JSON (s_rule.py cache format)
- **Produced by:** pole_sum/data_run/s_rule.py + sk_stream.py (commit: script 2890f73 (run predates commit); file 2890f73), 2026-11-28
- **Size:** 15.0 MB (15687303 bytes)
- **sha256:** `02b550939f2d49342ee7b348d766db2fcaa16ab5204fb4cb8bbfb4e7d9cfb877`

### `data/sk_tables/S80_d0.json.gz`
- **Contents:** S_k class tables (chirality classes, exact integers) of the (S)/(P) builds; S60_d16 = Tier W (n <= 60, window 16), S30_full = Tier F (full ball, n <= 30); written by s_rule.py to data/large/sk_tables/ and moved here (< 20 MB)
- **Format:** gzip JSON (s_rule.py cache format)
- **Produced by:** pole_sum/data_run/s_rule.py + sk_stream.py (commit: script 2890f73; file 9fee67e), 2026-11-29
- **Size:** 2.7 MB (2784050 bytes)
- **sha256:** `9a1b7db1109af6d492ed47daf41b0802f95c276e779ea06f65a1faa2816fb52a`

### `pole_sum/data_run/results/F30_cases.tsv.gz`
- **Contents:** every exact case with l2 > N of the (S) build: n, 2N, c0..c3 (doubled), G, in-window flag
- **Format:** gzip TSV
- **Produced by:** pole_sum/data_run/s_rule.py (commit: script 2890f73 (run predates commit); file 2890f73), 2026-11-28
- **Size:** 185.9 KB (190318 bytes)
- **sha256:** `1c6d12811606b4fdaa257335b224be888b906db73f636478318b4297ead2f57b`

### `pole_sum/data_run/results/P80_cases.tsv.gz`
- **Contents:** every exact case with l2 > N of the (S) build: n, 2N, c0..c3 (doubled), G, in-window flag
- **Format:** gzip TSV
- **Produced by:** pole_sum/data_run/s_rule.py (commit: script 2890f73; file 9fee67e), 2026-11-29
- **Size:** 1.3 MB (1329005 bytes)
- **sha256:** `5af6eb4fd28ac8345be570d19dec35888ae3c509147c38f4d3247078998ec093`

### `pole_sum/data_run/results/W60_cases.tsv.gz`
- **Contents:** every exact case with l2 > N of the (S) build: n, 2N, c0..c3 (doubled), G, in-window flag
- **Format:** gzip TSV
- **Produced by:** pole_sum/data_run/s_rule.py (commit: script 2890f73 (run predates commit); file 2890f73), 2026-11-28
- **Size:** 2.8 MB (2926826 bytes)
- **sha256:** `132c9f18b518b39385f0b8b51795459a261db2bff73d51c3526cf2ff4a94f0b3`

## New large datasets (this session, data/large/, git-ignored)

### `data/large/r9/r9_closed_n60.json.gz`
- **Contents:** r^9_n at every SO(9) irrep from the closed form (Corollary A1, ckrk_crt), Dynkin labels
- **Format:** gzip JSON {nmax, r9_dynkin: {n: {'a,b,c,d': mult}}}
- **Produced by:** pole_sum/data_run/r9_closed.py (commit: script 2890f73 (run predates commit); file git-ignored), 2026-11-28
- **Size:** 992.2 KB (1016018 bytes)
- **sha256:** `cbe200010fa529acb3b8e8285032e927a18a7d3df916ba88d09c9b605f2b259e`
- **Notes:** verified by verify_r9.py against r9_to40.json (n <= 40) and the partition function (all n)

### `data/large/r9/r9_closed_n70.json.gz`
- **Contents:** r^9_n at every SO(9) irrep from the closed form (Corollary A1, ckrk_crt), Dynkin labels
- **Format:** gzip JSON {nmax, r9_dynkin: {n: {'a,b,c,d': mult}}}
- **Produced by:** pole_sum/data_run/r9_closed.py (commit: script 2890f73; file git-ignored), 2026-11-29
- **Size:** 2.0 MB (2126448 bytes)
- **sha256:** `b319c9663d709177fea5c613c47c2acae5bbd401b7ca9651c49e8780e58d0493`
- **Notes:** verified by verify_r9.py against r9_to40.json (n <= 40) and the partition function (all n)

## GMSZ (Zenodo 21628613, CC-BY-4.0) — raw and converted (data/large/gmsz/)

### `data/large/gmsz/raw/small_zip/so9-partition-functions.zip`
- **Contents:** original download (untrusted; never executed)
- **Format:** zip of Mathematica .m files
- **Produced by:** download from Zenodo (commit: -), 2026-11-28
- **Size:** 17.8 MB (18657249 bytes)
- **sha256:** `2efce691b7abd81471805d7e6c86a34197c27f4796e677b697e802f400cace9e`
- **Notes:** md5 8e7a476b6d3996bd076d0d03aab0bad7

### `data/large/gmsz/raw/bigdata_zip/DELETED.txt`
- **Contents:** record of the deleted BigDataFiles.zip (md5, entry list, verification)
- **Format:** text
- **Produced by:** pole_sum/data_run/gmsz/ (commit: script 2890f73 (run predates commit); file git-ignored), 2026-11-28
- **Size:** 602 B (602 bytes)
- **sha256:** `00262a771c0bbb8bc7545636a51cf5df52401087196919d1d4d22d4ebc5a1c2d`

### `data/large/gmsz/converted_small/index.json`
- **Contents:** index of the 23 converted small-zip files (source/output sha256, type, length)
- **Format:** JSON
- **Produced by:** pole_sum/data_run/gmsz/convert_small.py (commit: script 2890f73 (run predates commit); file git-ignored), 2026-11-28
- **Size:** 7.5 KB (7696 bytes)
- **sha256:** `eb41e0950d607be31a8933b66ac25a68be45d236d80c6268db58901d0ec48437`

### `data/large/gmsz/converted_small/Ordinary/coeff2list200.json.gz`
- **Contents:** converted small-zip file (per-rep series, coefficient lists, graphing data)
- **Format:** gzip JSON (lists; associations as [[key...], value] pairs)
- **Produced by:** pole_sum/data_run/gmsz/convert_small.py (commit: script 2890f73 (run predates commit); file git-ignored), 2026-11-28
- **Size:** 1.6 MB (1708743 bytes)
- **sha256:** `046e6710be09a1627e46ecd9c2b9d31ec1024d8cd468a26434e65b5b7f5f1a2c`

### `data/large/gmsz/converted_small/Ordinary/coeff3list150.json.gz`
- **Contents:** converted small-zip file (per-rep series, coefficient lists, graphing data)
- **Format:** gzip JSON (lists; associations as [[key...], value] pairs)
- **Produced by:** pole_sum/data_run/gmsz/convert_small.py (commit: script 2890f73 (run predates commit); file git-ignored), 2026-11-28
- **Size:** 885.3 KB (906526 bytes)
- **sha256:** `db55f3123eb4ff698a086aade5f3d9671d82ae248f901c0ab93ec3aaabd71fe7`

### `data/large/gmsz/converted_small/Ordinary/coeff4list150.json.gz`
- **Contents:** converted small-zip file (per-rep series, coefficient lists, graphing data)
- **Format:** gzip JSON (lists; associations as [[key...], value] pairs)
- **Produced by:** pole_sum/data_run/gmsz/convert_small.py (commit: script 2890f73 (run predates commit); file git-ignored), 2026-11-28
- **Size:** 1.1 MB (1141817 bytes)
- **sha256:** `42069b8b79541f913b1a2af641740e20d97dc53e1e6f0338a0b21760c0f11a9a`

### `data/large/gmsz/converted_small/Ordinary/coeff5list50.json.gz`
- **Contents:** converted small-zip file (per-rep series, coefficient lists, graphing data)
- **Format:** gzip JSON (lists; associations as [[key...], value] pairs)
- **Produced by:** pole_sum/data_run/gmsz/convert_small.py (commit: script 2890f73 (run predates commit); file git-ignored), 2026-11-28
- **Size:** 488.8 KB (500515 bytes)
- **sha256:** `2fa314902c6d442f050ea76d09998c030ccefcac5f1c7b6627ab3719e39018b1`

### `data/large/gmsz/converted_small/Ordinary/coefflist150.json.gz`
- **Contents:** converted small-zip file (per-rep series, coefficient lists, graphing data)
- **Format:** gzip JSON (lists; associations as [[key...], value] pairs)
- **Produced by:** pole_sum/data_run/gmsz/convert_small.py (commit: script 2890f73 (run predates commit); file git-ignored), 2026-11-28
- **Size:** 2.8 MB (2895183 bytes)
- **sha256:** `d3612afba9ab8a7318fed798d73db0361132e7f1e40c8c7241bb70bc28902344`

### `data/large/gmsz/converted_small/Ordinary/level_1000_50low.json.gz`
- **Contents:** converted small-zip file (per-rep series, coefficient lists, graphing data)
- **Format:** gzip JSON (lists; associations as [[key...], value] pairs)
- **Produced by:** pole_sum/data_run/gmsz/convert_small.py (commit: script 2890f73 (run predates commit); file git-ignored), 2026-11-28
- **Size:** 1.4 MB (1424706 bytes)
- **sha256:** `3d3c67b01e74a4538a744736c07c577d79eb5feec37946b0de1b45a3bd24aa7f`

### `data/large/gmsz/converted_small/Ordinary/t2functions.json.gz`
- **Contents:** converted small-zip file (per-rep series, coefficient lists, graphing data)
- **Format:** gzip JSON (lists; associations as [[key...], value] pairs)
- **Produced by:** pole_sum/data_run/gmsz/convert_small.py (commit: script 2890f73 (run predates commit); file git-ignored), 2026-11-28
- **Size:** 54.2 KB (55469 bytes)
- **sha256:** `8dd28e606447d1ad57de8a29f63357a896413ac72be64f400f53f65b610e7d8f`

### `data/large/gmsz/converted_small/Ordinary/t3functions.json.gz`
- **Contents:** converted small-zip file (per-rep series, coefficient lists, graphing data)
- **Format:** gzip JSON (lists; associations as [[key...], value] pairs)
- **Produced by:** pole_sum/data_run/gmsz/convert_small.py (commit: script 2890f73 (run predates commit); file git-ignored), 2026-11-28
- **Size:** 101.1 KB (103550 bytes)
- **sha256:** `fc875880b4b00903801530fb7ef864df58d75f038fb0e00e1d2263833a29bc6b`

### `data/large/gmsz/converted_small/Ordinary/t4functions.json.gz`
- **Contents:** converted small-zip file (per-rep series, coefficient lists, graphing data)
- **Format:** gzip JSON (lists; associations as [[key...], value] pairs)
- **Produced by:** pole_sum/data_run/gmsz/convert_small.py (commit: script 2890f73 (run predates commit); file git-ignored), 2026-11-28
- **Size:** 76.7 KB (78569 bytes)
- **sha256:** `acce8ad206bc5219edde72b617d4ea04012e92dd7f073cba12272abaf3b84c45`

### `data/large/gmsz/converted_small/Ordinary/t5functions.json.gz`
- **Contents:** converted small-zip file (per-rep series, coefficient lists, graphing data)
- **Format:** gzip JSON (lists; associations as [[key...], value] pairs)
- **Produced by:** pole_sum/data_run/gmsz/convert_small.py (commit: script 2890f73 (run predates commit); file git-ignored), 2026-11-28
- **Size:** 746.1 KB (763967 bytes)
- **sha256:** `b1f71b6750e322acf5328d487860b32713acf6022342f262a9cf83c0907ab9a6`

### `data/large/gmsz/converted_small/Ordinary/tfunctions.json.gz`
- **Contents:** converted small-zip file (per-rep series, coefficient lists, graphing data)
- **Format:** gzip JSON (lists; associations as [[key...], value] pairs)
- **Produced by:** pole_sum/data_run/gmsz/convert_small.py (commit: script 2890f73 (run predates commit); file git-ignored), 2026-11-28
- **Size:** 5.9 KB (6054 bytes)
- **sha256:** `a6aa25fc1aabbce3baf54f5245f592119380c72ae38d2eeb8c21e0683ebfa4c5`

### `data/large/gmsz/converted_small/Super/coeff1list.json.gz`
- **Contents:** converted small-zip file (per-rep series, coefficient lists, graphing data)
- **Format:** gzip JSON (lists; associations as [[key...], value] pairs)
- **Produced by:** pole_sum/data_run/gmsz/convert_small.py (commit: script 2890f73 (run predates commit); file git-ignored), 2026-11-28
- **Size:** 212.5 KB (217551 bytes)
- **sha256:** `f0b03bded6d45fc05b34bce4d1cb7a9aedf843dd38fd9525aa274a44257c7482`

### `data/large/gmsz/converted_small/Super/coeff1list110.json.gz`
- **Contents:** converted small-zip file (per-rep series, coefficient lists, graphing data)
- **Format:** gzip JSON (lists; associations as [[key...], value] pairs)
- **Produced by:** pole_sum/data_run/gmsz/convert_small.py (commit: script 2890f73 (run predates commit); file git-ignored), 2026-11-28
- **Size:** 146.5 KB (150028 bytes)
- **sha256:** `5a857cbcf45d490b4517b073243641ccec2635a4052dc564942a80cb4dbfe389`

### `data/large/gmsz/converted_small/Super/coeff2list.json.gz`
- **Contents:** converted small-zip file (per-rep series, coefficient lists, graphing data)
- **Format:** gzip JSON (lists; associations as [[key...], value] pairs)
- **Produced by:** pole_sum/data_run/gmsz/convert_small.py (commit: script 2890f73 (run predates commit); file git-ignored), 2026-11-28
- **Size:** 39.1 KB (40055 bytes)
- **sha256:** `72f826351e16711a902765c15bf992c8956352423ad43e414db493a75e8772a2`

### `data/large/gmsz/converted_small/Super/coeff3list.json.gz`
- **Contents:** converted small-zip file (per-rep series, coefficient lists, graphing data)
- **Format:** gzip JSON (lists; associations as [[key...], value] pairs)
- **Produced by:** pole_sum/data_run/gmsz/convert_small.py (commit: script 2890f73 (run predates commit); file git-ignored), 2026-11-28
- **Size:** 33.3 KB (34134 bytes)
- **sha256:** `96482b7430c9df75c2d990736b51cbce6e2e007bd803baf076105b04aa37aeb1`

### `data/large/gmsz/converted_small/Super/coeff4list.json.gz`
- **Contents:** converted small-zip file (per-rep series, coefficient lists, graphing data)
- **Format:** gzip JSON (lists; associations as [[key...], value] pairs)
- **Produced by:** pole_sum/data_run/gmsz/convert_small.py (commit: script 2890f73 (run predates commit); file git-ignored), 2026-11-28
- **Size:** 7.9 KB (8086 bytes)
- **sha256:** `0026f3a185b588e135dbb9e05d12f7a867d734750b4abfe17fe17668e4e82e30`

### `data/large/gmsz/converted_small/Super/coeff5list.json.gz`
- **Contents:** converted small-zip file (per-rep series, coefficient lists, graphing data)
- **Format:** gzip JSON (lists; associations as [[key...], value] pairs)
- **Produced by:** pole_sum/data_run/gmsz/convert_small.py (commit: script 2890f73 (run predates commit); file git-ignored), 2026-11-28
- **Size:** 54.5 KB (55804 bytes)
- **sha256:** `b91fa69ac17fbceffe66adec28d3af7de76c7a52acd229881b1cb3883ab263a8`

### `data/large/gmsz/converted_small/Super/graphing200.json.gz`
- **Contents:** converted small-zip file (per-rep series, coefficient lists, graphing data)
- **Format:** gzip JSON (lists; associations as [[key...], value] pairs)
- **Produced by:** pole_sum/data_run/gmsz/convert_small.py (commit: script 2890f73 (run predates commit); file git-ignored), 2026-11-28
- **Size:** 2.6 MB (2768768 bytes)
- **sha256:** `9d9eeebfa67bba410c5183478a76b5784d0fac8626f59bd5bf1bc228f949173e`

### `data/large/gmsz/converted_small/Super/graphing225.json.gz`
- **Contents:** converted small-zip file (per-rep series, coefficient lists, graphing data)
- **Format:** gzip JSON (lists; associations as [[key...], value] pairs)
- **Produced by:** pole_sum/data_run/gmsz/convert_small.py (commit: script 2890f73 (run predates commit); file git-ignored), 2026-11-28
- **Size:** 4.1 MB (4335908 bytes)
- **sha256:** `9842fb8058a7f53d6e934d77ce213924744ee6c4d10e727971ffe264982f2233`

### `data/large/gmsz/converted_small/Super/rep_0_0_0_0_level_1000.json.gz`
- **Contents:** converted small-zip file (per-rep series, coefficient lists, graphing data)
- **Format:** gzip JSON (lists; associations as [[key...], value] pairs)
- **Produced by:** pole_sum/data_run/gmsz/convert_small.py (commit: script 2890f73 (run predates commit); file git-ignored), 2026-11-28
- **Size:** 27.8 KB (28419 bytes)
- **sha256:** `3bf27824a53ff15e34eb2f103ca154988d8413559b3c8465fde50c0c62ec4624`

### `data/large/gmsz/converted_small/Super/rep_2_0_0_0_level_1000.json.gz`
- **Contents:** converted small-zip file (per-rep series, coefficient lists, graphing data)
- **Format:** gzip JSON (lists; associations as [[key...], value] pairs)
- **Produced by:** pole_sum/data_run/gmsz/convert_small.py (commit: script 2890f73 (run predates commit); file git-ignored), 2026-11-28
- **Size:** 28.4 KB (29074 bytes)
- **sha256:** `896e7508b0341fe9140b4939d5672eb4df97e5dc30742f31a5bb1ba819338f94`

### `data/large/gmsz/converted_small/Super/rep_50lowest_level_500.json.gz`
- **Contents:** converted small-zip file (per-rep series, coefficient lists, graphing data)
- **Format:** gzip JSON (lists; associations as [[key...], value] pairs)
- **Produced by:** pole_sum/data_run/gmsz/convert_small.py (commit: script 2890f73 (run predates commit); file git-ignored), 2026-11-28
- **Size:** 444.8 KB (455458 bytes)
- **sha256:** `27de5c5e379bede7e3badd7108d7a233ee8ec68053d8d20a6a80d7e57446b8f9`

### `data/large/gmsz/converted_small/Super/rep_fundamentals_1000.json.gz`
- **Contents:** converted small-zip file (per-rep series, coefficient lists, graphing data)
- **Format:** gzip JSON (lists; associations as [[key...], value] pairs)
- **Produced by:** pole_sum/data_run/gmsz/convert_small.py (commit: script 2890f73 (run predates commit); file git-ignored), 2026-11-28
- **Size:** 103.5 KB (105974 bytes)
- **sha256:** `4e83d777acaa4b11b82ebb717a06f4bb90ea8e08b6c95ea648869c5fe2319d3d`

### `data/large/gmsz/converted_big/super_level_225.tsv.gz`
- **Contents:** GMSZ super tables to their level 225 (our n <= 226), every SO(9) irrep; level_200 is a verified prefix
- **Format:** gzip TSV: L a b c d mult (Dynkin)
- **Produced by:** pole_sum/data_run/gmsz/gmsz_big.py (streaming) (commit: script 2890f73 (run predates commit); file git-ignored), 2026-11-28
- **Size:** 674.8 MB (707565749 bytes)
- **sha256:** `ba1ea4c0e77a8ab86731b98f6785b108f7eaf0e55435d7807faff66677e4b2cd`

### `data/large/gmsz/converted_big/ordinary_level_201.tsv.gz`
- **Contents:** GMSZ ordinary tables to level 201 (= r9_n x (44+84+128))
- **Format:** gzip TSV: L a b c d mult
- **Produced by:** pole_sum/data_run/gmsz/gmsz_big.py (commit: script 2890f73 (run predates commit); file git-ignored), 2026-11-28
- **Size:** 470.1 MB (492982136 bytes)
- **sha256:** `bc5ac7b491b24e59c14d49752ab558814dd84557d361537b19ddaa50f1ed6191`

### `data/large/gmsz/converted_big/ordinary_level_201.summary.json`
- **Contents:** per-level entries / multiplicity sum / dimension sum, sha256 of the uncompressed TSV
- **Format:** JSON
- **Produced by:** pole_sum/data_run/gmsz/gmsz_big.py (commit: script 2890f73 (run predates commit); file git-ignored), 2026-11-28
- **Size:** 22.6 KB (23102 bytes)
- **sha256:** `eef318a83a692f47e5be131debfcd2e6b842d8ae22dcc15ebb5276e202cb6526`

### `data/large/gmsz/converted_big/super_level_200.summary.json`
- **Contents:** per-level entries / multiplicity sum / dimension sum, sha256 of the uncompressed TSV
- **Format:** JSON
- **Produced by:** pole_sum/data_run/gmsz/gmsz_big.py (commit: script 2890f73 (run predates commit); file git-ignored), 2026-11-28
- **Size:** 21.6 KB (22092 bytes)
- **sha256:** `a6ae1975b6aec20ad26fd77a2641e26812b67323616654410be15a6f9852f80d`

### `data/large/gmsz/converted_big/super_level_225.summary.json`
- **Contents:** per-level entries / multiplicity sum / dimension sum, sha256 of the uncompressed TSV
- **Format:** JSON
- **Produced by:** pole_sum/data_run/gmsz/gmsz_big.py (commit: script 2890f73 (run predates commit); file git-ignored), 2026-11-28
- **Size:** 25.1 KB (25719 bytes)
- **sha256:** `ebb19f0747482973bfcbec6b80376f038c34885a173b9c6ee3be140d043825b1`

## Added 2026-12-04 (audit hygiene)

### `data/large/sk_tables/S46_full.json.gz`
- **Contents:** S_k class tables (chirality classes, exact integers) of the pre-registered (S') Tier F build, full ball, n <= 46
- **Format:** gzip JSON (s_rule.py cache format)
- **Produced by:** pole_sum/positivity_proof/run_F46.sh -> pole_sum/data_run/s_rule.py --nmax 46 --delta full (commit: script 9082172; file git-ignored), 2026-11-29
- **Size:** 12.9 MB (13511920 bytes)
- **sha256:** `6cd8d66405c7a13f3946475d5b2656afdf6e12e2a772ab0a37bb3202b2e7848b`
- **Notes:** cache of the F46 run; its outputs are pole_sum/positivity_proof/results/F46_*

### `pole_sum/positivity_proof/results/F46_cases.tsv.gz`
- **Contents:** every exact case with l2 > N of the (S') Tier F build to n = 46: n, 2N, c0..c3 (doubled), G, in-window flag
- **Format:** gzip TSV
- **Produced by:** pole_sum/positivity_proof/run_F46.sh -> pole_sum/data_run/s_rule.py (commit: script 9082172; file 9082172), 2026-11-29
- **Size:** 1.7 MB (1781230 bytes)
- **sha256:** `0befeff639e7a46290b61d0c1e67076746239d0e3b2b129bebcb0d00d613cb8b`
