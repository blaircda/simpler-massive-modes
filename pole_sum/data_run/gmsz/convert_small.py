"""
Convert every .m file of the GMSZ small zip (so9-partition-functions.zip, Zenodo 21628613) to gzipped
compact JSON with mdecode.py.  No code from the download is run.  Run with python3 -I.
Usage: convert_small.py SRC_DATAFILES_DIR OUT_DIR
Output: OUT_DIR/{Super,Ordinary}/<name>.json.gz, plus OUT_DIR/index.json (file, top-level type, size,
sha256 of the source .m and of the output).
Conventions: Association with list keys -> JSON object with keys "a,b,c,d" (Dynkin labels as in the
source); integers exact; symbolic expressions as nested [head, args...] lists.
"""
import gzip
import hashlib
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mdecode  # noqa: E402


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    src, out = sys.argv[1], sys.argv[2]
    index = []
    for sub in ("Super", "Ordinary"):
        os.makedirs(os.path.join(out, sub), exist_ok=True)
        for name in sorted(os.listdir(os.path.join(src, sub))):
            if not name.endswith(".m"):
                continue
            p = os.path.join(src, sub, name)
            obj = mdecode.decode(p)
            js = mdecode.to_jsonable(obj)
            q = os.path.join(out, sub, name[:-2] + ".json.gz")
            with gzip.open(q, "wt", compresslevel=9) as f:
                json.dump(js, f, separators=(",", ":"))
            # round trip
            with gzip.open(q, "rt") as f:
                assert json.load(f) == js
            rec = {"source": f"{sub}/{name}", "output": f"{sub}/{name[:-2]}.json.gz",
                   "type": type(obj).__name__, "len": len(obj) if hasattr(obj, "__len__") else None,
                   "src_sha256": sha(p), "src_bytes": os.path.getsize(p),
                   "out_sha256": sha(q), "out_bytes": os.path.getsize(q)}
            index.append(rec)
            print(rec, flush=True)
    with open(os.path.join(out, "index.json"), "w") as f:
        json.dump(index, f, indent=1)


if __name__ == "__main__":
    main()
