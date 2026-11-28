"""
Stream-convert one .m entry of GMSZ BigDataFiles.zip (Zenodo 21628613) to a gzip TSV table, without
unpacking the zip and without holding the decoded payload in memory.  Run with python3 -I.

Pipeline (all incremental, constant memory):
  zip entry bytes -> strip wrapper/backslashes/newlines -> base64 (in multiples of 4 chars)
  -> zlib.decompressobj -> b"!boR" + b"S" + int32 length + InputForm text
  -> tokenizer over  <| L -> <| {a,b,c,d} -> m, ... |>, ... |>
Output lines: "L<TAB>a<TAB>b<TAB>c<TAB>d<TAB>m" (L = their level key, Dynkin labels a,b,c,d as in
the source, m = exact multiplicity), in source order.  Also a JSON summary: per-level entry count,
sum of m, sum of m * dim(a,b,c,d), declared and observed text length, sha256 of the output.

Integrity checks: the declared string length equals the number of text bytes; every '{' in the text
is an entry that was parsed (count per chunk); every level key is the previous key + 1; the zlib
stream ends exactly at the end of the base64 payload.

Usage: gmsz_big.py ZIP ENTRY OUT.tsv.gz SUMMARY.json
"""
import base64
import gzip
import hashlib
import json
import re
import struct
import sys
import time
import zipfile

ENTRY = re.compile(rb"\{(\d+),(\d+),(\d+),(\d+)\}->(\d+)")
LEVEL = re.compile(rb"(\d+)-><\|")


def dim_b4(a, b, c, d):
    """Weyl dimension of the SO(9) irrep with Dynkin labels (a,b,c,d) (d = spinor node)."""
    from fractions import Fraction
    # orthogonal highest weight, doubled: l = (2a+2b+2c+d, 2b+2c+d, 2c+d, d)
    lam = (2 * a + 2 * b + 2 * c + d, 2 * b + 2 * c + d, 2 * c + d, d)
    rho = (7, 5, 3, 1)
    l = [lam[i] + rho[i] for i in range(4)]
    num = Fraction(1)
    for i in range(4):
        for j in range(i + 1, 4):
            num *= Fraction((l[i] - l[j]) * (l[i] + l[j]), (rho[i] - rho[j]) * (rho[i] + rho[j]))
        num *= Fraction(l[i], rho[i])
    return int(num)


def b64_chunks(zf, entry, chunk=1 << 22):
    """Yield decoded zlib-compressed bytes of the payload."""
    with zf.open(entry) as f:
        head = b""
        while b'"1:' not in head:
            more = f.read(4096)
            if not more:
                raise ValueError("no payload")
            head += more
        rest = head[head.index(b'"1:') + 3:]
        carry = b""
        done = False
        while True:
            if rest:
                buf, rest = rest, b""
            else:
                buf = f.read(chunk)
                if not buf:
                    break
            q = buf.find(b'"')
            if q >= 0:
                buf = buf[:q]
                done = True
            buf = buf.replace(b"\\", b"").replace(b"\n", b"").replace(b"\r", b"")
            buf = carry + buf
            cut = len(buf) // 4 * 4
            carry = buf[cut:]
            if cut:
                yield base64.b64decode(buf[:cut], validate=True)
            if done:
                break
        if carry:
            yield base64.b64decode(carry + b"=" * (-len(carry) % 4))
        if not done:
            raise ValueError("unterminated payload")


def text_chunks(zf, entry, stats):
    d = zlib_obj()
    header = b""
    declared = None
    for comp in b64_chunks(zf, entry):
        out = d.decompress(comp)
        if declared is None:
            header += out
            if len(header) < 9:
                continue
            assert header[:4] == b"!boR" and header[4:5] == b"S", header[:10]
            declared, = struct.unpack("<I", header[5:9])
            out = header[9:]
        stats["text_bytes"] += len(out)
        if out:
            yield out
    out = d.flush()
    assert d.eof, "zlib stream not finished"
    assert not d.unused_data, "data after zlib stream"
    stats["text_bytes"] += len(out)
    if out:
        yield out
    stats["declared"] = declared


def zlib_obj():
    import zlib
    return zlib.decompressobj()


def main():
    zpath, entry, outp, sump = sys.argv[1:5]
    t0 = time.time()
    zf = zipfile.ZipFile(zpath)
    stats = {"text_bytes": 0}
    levels = {}
    cur = None
    carry = b""
    h = hashlib.sha256()
    nent = 0
    dims = {}
    first = True
    with gzip.open(outp, "wb", compresslevel=6) as g:
        def process(buf):
            nonlocal cur, nent
            # tokens in order: level openers and entries; walk both by position
            pos = 0
            lines = []
            nbrace = buf.count(b"{")
            got = 0
            for m in re.finditer(rb"(\d+)-><\||\{(\d+),(\d+),(\d+),(\d+)\}->(\d+)", buf):
                if m.group(1) is not None:
                    L = int(m.group(1))
                    if cur is not None:
                        assert L == cur + 1, (cur, L)
                    cur = L
                    levels[L] = [0, 0, 0]
                else:
                    a, b, c, dd, mult = (int(x) for x in m.groups()[1:])
                    rec = levels[cur]
                    rec[0] += 1
                    rec[1] += mult
                    key = (a, b, c, dd)
                    dm = dims.get(key)
                    if dm is None:
                        dm = dims[key] = dim_b4(a, b, c, dd)
                    rec[2] += mult * dm
                    lines.append(b"%d\t%d\t%d\t%d\t%d\t%d\n" % (cur, a, b, c, dd, mult))
                    got += 1
            assert got == nbrace, ("unparsed entries", got, nbrace)
            data = b"".join(lines)
            h.update(data)
            g.write(data)
            nent += got

        for txt in text_chunks(zf, entry, stats):
            if first:
                assert txt.startswith(b"<|"), txt[:20]
                txt = txt[2:]
                first = False
            buf = carry + txt
            c1 = buf.rfind(b",{")                 # separator between two entries
            c2 = buf.rfind(b"|>,")                # separator between two levels
            cut = max(c1, c2 + 2 if c2 >= 0 else -1)
            if cut < 0:
                carry = buf
                continue
            process(buf[:cut + 1])
            carry = buf[cut + 1:]
        assert carry.endswith(b"|>|>"), carry[-20:]
        process(carry)
    assert stats["declared"] == stats["text_bytes"], stats
    summary = {"zip": zpath, "entry": entry, "entries": nent, "levels": len(levels),
               "level_min": min(levels), "level_max": max(levels),
               "declared_text_bytes": stats["declared"], "text_bytes": stats["text_bytes"],
               "tsv_sha256_uncompressed": h.hexdigest(),
               "per_level": {L: {"entries": v[0], "sum_mult": str(v[1]), "sum_dim": str(v[2])}
                             for L, v in levels.items()},
               "seconds": round(time.time() - t0, 1)}
    with open(sump, "w") as f:
        json.dump(summary, f, indent=0)
    print(json.dumps({k: v for k, v in summary.items() if k != "per_level"}), flush=True)


if __name__ == "__main__":
    main()
