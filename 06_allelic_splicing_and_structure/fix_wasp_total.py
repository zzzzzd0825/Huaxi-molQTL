"""Rewrite WASP2 v1.4.0 Rust phased read-name copy counts before filter-remapped."""
import sys
from collections import Counter

def records(path):
    with open(path) as f:
        while True:
            h = f.readline()
            if not h:
                return
            yield [h, f.readline(), f.readline(), f.readline()]

def split_name(h):
    name, mate = h[1:].rstrip("\n"), ""
    if name.endswith(("/1", "/2")):
        name, mate = name[:-2], name[-2:]
    base, suffix = name.split("_WASP_", 1)
    return base, suffix.split("_"), mate

r1, r2, o1, o2 = sys.argv[1:5]
copies = Counter(split_name(rec[0])[0] for rec in records(r1))
n = 0
for src, dst in ((r1, o1), (r2, o2)):
    with open(dst, "w") as out:
        for rec in records(src):
            base, parts, mate = split_name(rec[0])
            parts[3] = str(copies[base])
            rec[0] = "@%s_WASP_%s%s\n" % (base, "_".join(parts), mate)
            out.writelines(rec)
            n += 1
print("pairs %d, records rewritten %d, copies per pair %s" % (len(copies), n, dict(Counter(copies.values()))))
