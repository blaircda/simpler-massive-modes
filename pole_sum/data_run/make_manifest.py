"""
Write data/MANIFEST.md from manifest_entries.json (list of {path, contents, format, producer, commit, date,
notes}); sha256 and size are computed here.  Paths are relative to the repository root.
Usage: make_manifest.py manifest_entries.json ../../data/MANIFEST.md
"""
import hashlib
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 22), b""):
            h.update(c)
    return h.hexdigest()


def human(n):
    for u in ("B", "KB", "MB", "GB"):
        if n < 1024 or u == "GB":
            return f"{n:.1f} {u}" if u != "B" else f"{n} B"
        n /= 1024


entries = json.load(open(sys.argv[1]))
out = [open(os.path.join(HERE, "manifest_header.md")).read().rstrip() + "\n"]
section = None
for e in entries:
    if e.get("section") != section:
        section = e.get("section")
        out.append(f"\n## {section}\n")
    p = os.path.join(ROOT, e["path"])
    if os.path.exists(p):
        size, digest = os.path.getsize(p), sha(p)
    else:
        size, digest = None, None
    out.append(f"\n### `{e['path']}`\n")
    out.append(f"- **Contents:** {e['contents']}\n")
    out.append(f"- **Format:** {e['format']}\n")
    out.append(f"- **Produced by:** {e['producer']} (commit: {e['commit']}), {e['date']}\n")
    out.append(f"- **Size:** {human(size) if size is not None else 'MISSING'}"
               + (f" ({size} bytes)" if size is not None else "") + "\n")
    out.append(f"- **sha256:** `{digest}`\n")
    if e.get("notes"):
        out.append(f"- **Notes:** {e['notes']}\n")
open(sys.argv[2], "w").write("".join(out))
print(f"wrote {sys.argv[2]} with {len(entries)} entries")
