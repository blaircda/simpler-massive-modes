# data/ — dataset manifest

Created 2026-11-28 by the `pole_sum/data_run/` session. Every dataset of the project is listed here: the file, its contents and format, the producing script and git commit, the date, the sha256 and the size. sha256 and sizes are computed by `pole_sum/data_run/make_manifest.py` from `pole_sum/data_run/manifest_entries.json`; re-run it after changing any listed file.

- Small datasets (under about 20 MB each) live in `data/`. Large ones live in `data/large/`, which is git-ignored (`data/.gitignore`).
- Existing data files elsewhere in the repository were **not moved**; this manifest just points to them.
- "commit: uncommitted" means the producing script was in the working tree at the time (2026-11-28, HEAD `88f47d5`) and had not yet been committed by the orchestrator.

## Provenance of external data (GMSZ)

- Source: Zenodo record 21628613, doi:10.5281/zenodo.21628613, <https://zenodo.org/records/21628613>. Files `so9-partition-functions.zip` (18 657 249 bytes, md5 `8e7a476b6d3996bd076d0d03aab0bad7`) and `BigDataFiles.zip` (1 620 676 097 bytes, md5 `6885b14760484771665f4a4602403643`); md5 checked against the record's API listing after download.
- Authors: A. Georgoudis, J. A. Minahan, G. Ström, A. Zoumis. "The growth of SO(9) super-representations in Type II string theory", arXiv:2609.04107 (cf. `uplift_structure/` S9). Data: "Mathematica notebooks and scripts, python codes, and data files to accompany …".
- License: Creative Commons Attribution 4.0 International (CC-BY-4.0). Cite the paper and the Zenodo DOI when using these conversions.
- Conversions were done by our own decoder (`pole_sum/data_run/gmsz/mdecode.py`, `gmsz_big.py`), with `python3 -I`; no code from the download was run.
- Level convention: their super level key $L$ is our $n=L+1$ (their first massive level is $N=0$); their ordinary level key is our $n$. Both were established by exact agreement with `uplift_structure/data/r9_to40.json`.
