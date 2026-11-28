"""
Decoder for the Mathematica .m files of the GMSZ Zenodo record 21628613 (no Mathematica, no eval).

File wrappers seen:
  ToExpression[Uncompress["1:<base64>"]]          (payload decompresses to an expression)
  (* comment *) "1:<base64 with backslash-newline continuations>"
Payload: "1:" + base64(zlib(data)), data = b"!boR" + one tagged expression:
  f <int32 n> <head> <arg_1> .. <arg_n>     function application
  s <int32 len> <bytes>                      symbol
  S <int32 len> <bytes>                      string
  i <int32>                                  machine integer (signed, little endian)
  I <int32 len> <decimal digits>             big integer
  R <float64>                                machine real
For the ToExpression wrapper the payload is usually a String (tag S) holding InputForm text, which is
then parsed by `parse_text` (associations <|..|>, lists {..}, rules ->, integers).

Two modes:
  * whole-file: decode(path) -> python object (dict for Association, list for List, int, ...)
  * streaming:  stream_rules(chunks, depth) for very large payloads (see gmsz_big.py): an
    incremental zlib + base64 + tokenizer pipeline that yields the leaf rules without ever holding
    the whole text.

Conversion to python: Association[Rule[k, v], ...] -> dict (list keys become tuples); List -> list;
Integers -> int; other heads -> [head, args...] (symbols as plain strings, strings as {"str": s}).
Reads only the given file.  Never executes anything from it.
"""
import base64
import re
import struct
import zlib

MAGIC = b"!boR"


class Sym(str):
    pass


def _payload_b64(text):
    m = re.search(r'"1:([^"]*)"', text, re.S)
    if not m:
        raise ValueError("no compressed payload")
    return m.group(1).replace("\\\n", "").replace("\\\r\n", "").replace("\n", "").replace("\r", "")


def raw_payload(path):
    with open(path, encoding="ascii") as f:
        text = f.read()
    b = zlib.decompress(base64.b64decode(_payload_b64(text)))
    if not b.startswith(MAGIC):
        raise ValueError("bad magic")
    return b, text.lstrip().startswith("ToExpression")


# ---------------------------------------------------------------- binary expression format
def parse_binary(b, pos=4):
    """Parse one tagged expression starting at b[pos]; returns (obj, newpos)."""
    stack = []          # frames: [head or None, nargs, args]
    while True:
        t = b[pos:pos + 1]
        pos += 1
        if t == b"f":
            n, = struct.unpack_from("<i", b, pos)
            pos += 4
            stack.append([None, n, [], True])   # True: awaiting head
            continue
        if t == b"s":
            n, = struct.unpack_from("<i", b, pos)
            pos += 4
            val = Sym(b[pos:pos + n].decode("ascii"))
            pos += n
        elif t == b"S":
            n, = struct.unpack_from("<i", b, pos)
            pos += 4
            val = {"str": b[pos:pos + n].decode("utf-8")}
            pos += n
        elif t == b"i":
            val, = struct.unpack_from("<i", b, pos)
            pos += 4
        elif t == b"I":
            n, = struct.unpack_from("<i", b, pos)
            pos += 4
            val = int(b[pos:pos + n].decode("ascii"))
            pos += n
        elif t == b"R":
            val, = struct.unpack_from("<d", b, pos)
            pos += 8
        else:
            raise ValueError(f"unknown tag {t!r} at {pos - 1}")
        # attach val
        while True:
            if not stack:
                return val, pos
            fr = stack[-1]
            if fr[3]:
                fr[0] = val
                fr[3] = False
                if fr[1] == 0:
                    stack.pop()
                    val = build(fr[0], fr[2])
                    continue
                break
            fr[2].append(val)
            if len(fr[2]) == fr[1]:
                stack.pop()
                val = build(fr[0], fr[2])
                continue
            break


def _key(k):
    return tuple(k) if isinstance(k, list) else k


def build(head, args):
    if head == "List":
        return args
    if head == "Rule":
        return ("->", args[0], args[1])
    if head == "Association":
        d = {}
        for a in args:
            assert isinstance(a, tuple) and a[0] == "->", "Association of non-rules"
            d[_key(a[1])] = a[2]
        return d
    return [str(head) if isinstance(head, Sym) else head] + args


# ---------------------------------------------------------------- InputForm text
TOK = re.compile(r"\s*(<\||\|>|->|[{},]|-?\d+)")


def parse_text(s):
    """Parse InputForm text made of <|..|>, {..}, ->, ',' and integers."""
    pos = 0
    stack = [[]]
    kinds = ["top"]
    n = len(s)
    while pos < n:
        m = TOK.match(s, pos)
        if not m:
            if s[pos:].strip() == "":
                break
            raise ValueError(f"unexpected text at {pos}: {s[pos:pos + 40]!r}")
        tok = m.group(1)
        pos = m.end()
        if tok == "<|":
            stack.append([])
            kinds.append("assoc")
        elif tok == "{":
            stack.append([])
            kinds.append("list")
        elif tok in ("|>", "}"):
            items = stack.pop()
            kind = kinds.pop()
            if kind == "assoc":
                val = {}
                for it in items:
                    assert isinstance(it, tuple) and it[0] == "->"
                    val[_key(it[1])] = it[2]
            else:
                val = items
            _push(stack, val)
        elif tok == ",":
            continue
        elif tok == "->":
            stack[-1].append("->")
        else:
            _push(stack, int(tok))
    assert len(stack) == 1 and len(stack[0]) == 1, "unbalanced"
    return stack[0][0]


def _push(stack, val):
    top = stack[-1]
    if len(top) >= 2 and top[-1] == "->":
        top.pop()
        k = top.pop()
        top.append(("->", k, val))
    else:
        top.append(val)


def decode(path):
    b, toexpr = raw_payload(path)
    obj, pos = parse_binary(b, 4)
    assert pos == len(b), f"trailing bytes {len(b) - pos}"
    if isinstance(obj, dict) and set(obj) == {"str"} and toexpr:
        obj = parse_text(obj["str"])
    return obj


# ---------------------------------------------------------------- JSON conversion
def to_jsonable(obj):
    """dict keys -> strings ("1,0,0,0" for tuple keys); keeps ints exact."""
    if isinstance(obj, dict):
        if set(obj) == {"str"}:
            return obj
        return {(",".join(map(str, k)) if isinstance(k, tuple) else str(k)): to_jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [to_jsonable(x) for x in obj]
    return obj
