#!/usr/bin/env python3
"""
Concatenate a directory of header-sharing tables into one, keeping a single header.

The vendored module_4_concordance.py and module_4_control_diagnostics.py each take ONE
file per predictor, while the arm can produce several shards (one per samplesheet chunk).
`cat` would interleave a header into the body, which pandas then reads as a data row, so
this drops every header but the first.

Nothing is reordered, deduplicated or type-coerced: the shards' own column order is taken
from the first non-empty file, and a shard whose header differs is an error rather than a
silently misaligned append.

  m4_cat_shards.py <dir> <out.tsv> [<dir2> <out2.tsv> ...]
"""
from __future__ import annotations
import glob
import os
import sys


def cat_dir(d, out):
    files = sorted(glob.glob(os.path.join(d, "*")))
    head, body = None, []
    for f in files:
        if not os.path.isfile(f):
            continue
        with open(f) as fh:
            lines = fh.read().splitlines()
        if not lines:
            continue
        if head is None:
            head = lines[0]
        elif lines[0] != head:
            raise SystemExit(
                "[m4_cat_shards] %s has a different header from the first shard:\n"
                "  first: %s\n  here : %s" % (f, head, lines[0]))
        body += lines[1:]
    with open(out, "w") as fh:
        fh.write("\n".join([head or ""] + body) + "\n")
    print("[m4_cat_shards] %s -> %s (%d shard(s), %d row(s))"
          % (d, out, len(files), len(body)))


def main():
    args = sys.argv[1:]
    if not args or len(args) % 2:
        raise SystemExit("usage: m4_cat_shards.py <dir> <out> [<dir> <out> ...]")
    for d, out in zip(args[0::2], args[1::2]):
        cat_dir(d, out)


if __name__ == "__main__":
    main()
