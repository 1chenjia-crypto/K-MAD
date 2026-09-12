#!/usr/bin/env python3
"""Check that every path cited in FIGURE_TABLE_MAP.tsv exists.

The map is the reviewer-facing index from each figure and table to the script
and source statistics behind it.  A row that points at a file which is not in
the repository is worse than no row at all, so this is checked in CI.
"""

import csv
import glob
import io
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
MAP = os.path.join(HERE, "FIGURE_TABLE_MAP.tsv")

# A token is treated as a path only if it contains a separator and looks like a
# repository path; prose such as "GO/KEGG/Hallmark" is skipped explicitly.
PATH = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_./*-]*/[A-Za-z0-9_./*-]+")
PROSE = {"GO/KEGG/Hallmark", "and/or"}


def main():
    with io.open(MAP, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))

    missing = []
    checked = 0
    for row in rows:
        for field in ("script", "source_statistics"):
            for token in PATH.findall(row.get(field) or ""):
                token = token.rstrip(".,;")
                if token in PROSE:
                    continue
                checked += 1
                if not glob.glob(os.path.join(HERE, token)):
                    missing.append((row["output"], field, token))

    for output, field, token in missing:
        print("MISSING  %-34s [%s]  %s" % (output, field, token))

    print("%d rows, %d cited paths, %d missing" % (len(rows), checked, len(missing)))
    return 1 if missing else 0


if __name__ == "__main__":
    sys.exit(main())
