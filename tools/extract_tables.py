"""Extract the val / noms / longnames tables from Plouffe's Maple source
and write them to a JSON file used by the Python port.

usage: python extract_tables.py plouffeinverter.txt plouffe_tables.json
"""
import json
import re
import sys


def grab(src, start_pat, end_marker):
    i = re.search(start_pat, src, re.M).end()
    j = src.index(end_marker, i)
    return src[i:j]


def split_top(s, sep=","):
    """Split s on sep at bracket depth 0."""
    out, depth, cur = [], 0, []
    for ch in s:
        if ch in "([":
            depth += 1
        elif ch in ")]":
            depth -= 1
        if ch == sep and depth == 0:
            out.append("".join(cur).strip())
            cur = []
        else:
            cur.append(ch)
    if "".join(cur).strip():
        out.append("".join(cur).strip())
    return out


def parse_list_of_lists(body):
    body = body.strip().rstrip(":").strip()
    assert body[0] == "[" and body[-1] == "]", body[:50]
    inner = body[1:-1]
    tables = []
    for t in split_top(inner):
        t = t.strip()
        assert t[0] == "[" and t[-1] == "]", t[:60]
        tables.append(split_top(t[1:-1]))
    return tables


def main(src_path, out_path):
    src = open(src_path, encoding="latin-1").read().replace("\r", "")
    # Maple line continuation: backslash at end of line joins the next line
    src = src.replace("\\\n", "")

    val_body = grab(src, r"^val\s*:=", "\n#####")
    noms_body = grab(src, r"^noms\s*:=", "\n#####")
    ln_body = grab(src, r"^longnames\s*:=", "\n#####")

    vals = parse_list_of_lists(val_body)
    noms = parse_list_of_lists(re.sub(r"\s+", "", noms_body))
    ln_body = ln_body.strip().rstrip(":").strip()
    longnames = re.findall(r'"([^"]*)"', ln_body)

    vals = [[re.sub(r"\s+", "", v) for v in t] for t in vals]
    tables = []
    for k, (v, n) in enumerate(zip(vals, noms)):
        if len(v) != len(n):
            print(f"warning: table {k+1}: {len(v)} values / {len(n)} names", file=sys.stderr)
        tables.append({
            "title": longnames[k] if k < len(longnames) else f"table {k+1}",
            "values": v,
            "names": n,
        })
    print(f"{len(vals)} val tables, {len(noms)} noms tables, {len(longnames)} longnames",
          file=sys.stderr)
    with open(out_path, "w") as f:
        json.dump(tables, f, indent=0)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
