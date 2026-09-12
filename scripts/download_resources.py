#!/usr/bin/env python3
"""Fetch and verify the third-party resources K-MAD needs.

None of them are redistributed with this repository: the gene-set libraries, the
STRING network and the BioBERT checkpoint each carry their own terms. This script
fetches them into --dest and verifies every file against
resources/resource_manifest.tsv, so a mismatch is reported rather than silently
used.

    python scripts/download_resources.py --enrichment --dest resources
    python scripts/download_resources.py --verify-only --dest resources
"""
import argparse, csv, hashlib, os, sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MANIFEST = os.path.join(HERE, "resources", "resource_manifest.tsv")

ENRICHR = "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=%s"
LIBS = {
    "GO_Biological_Process_2023.gmt": "GO_Biological_Process_2023",
    "KEGG_2021_Human.gmt": "KEGG_2021_Human",
    "MSigDB_Hallmark_2020.gmt": "MSigDB_Hallmark_2020",
}
STRING_URL = ("https://stringdb-downloads.org/download/"
              "protein.links.detailed.v12.0/9606.protein.links.detailed.v12.0.txt.gz")


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def manifest():
    if not os.path.exists(MANIFEST):
        sys.exit("manifest not found: %s" % MANIFEST)
    with open(MANIFEST) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def verify(dest, rows):
    bad = missing = ok = 0
    for r in rows:
        rel = r["resource"]
        if rel.endswith("/"):
            continue
        p = os.path.join(dest, rel)
        if not os.path.exists(p):
            print("  MISSING  %s" % rel); missing += 1; continue
        want = r["sha256"]
        if not want or want.startswith("("):
            print("  (no checksum recorded) %s" % rel); continue
        got = sha256(p)
        if got == want:
            print("  ok       %s" % rel); ok += 1
        else:
            print("  MISMATCH %s\n             expected %s\n             got      %s"
                  % (rel, want, got)); bad += 1
    print("\n%d ok, %d missing, %d mismatched" % (ok, missing, bad))
    return 1 if (bad or missing) else 0


def fetch_enrichment(dest):
    import urllib.request
    d = os.path.join(dest, "enrichment_db")
    os.makedirs(d, exist_ok=True)
    for fn, lib in LIBS.items():
        out = os.path.join(d, fn)
        if os.path.exists(out):
            print("  exists   %s" % fn); continue
        print("  fetching %s ..." % fn)
        urllib.request.urlretrieve(ENRICHR % lib, out)
    print("\nNote: Enrichr serves the current build of each library. If a checksum "
          "no longer matches the manifest, the library was updated upstream; record "
          "the new checksum rather than assuming the files are interchangeable.")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dest", default="resources")
    ap.add_argument("--enrichment", action="store_true", help="gene-set libraries")
    ap.add_argument("--string", action="store_true", help="print STRING instructions")
    ap.add_argument("--biobert", action="store_true", help="print BioBERT instructions")
    ap.add_argument("--verify-only", action="store_true")
    a = ap.parse_args()
    rows = manifest()

    if a.verify_only:
        return verify(a.dest, rows)
    if a.enrichment:
        fetch_enrichment(a.dest)
    if a.string:
        print("STRING v12.0 is large and licence-bound. Download:\n  %s\n"
              "then gunzip into %s/string/." % (STRING_URL, a.dest))
    if a.biobert:
        print("BioBERT is not redistributed here. Place a checkpoint providing "
              "config.json, vocab.txt and pytorch_model.bin in %s/biobert/.\n"
              "Expected checksums are in resources/resource_manifest.tsv; a "
              "different checkpoint will change the generated theme labels."
              % a.dest)
    if not any([a.enrichment, a.string, a.biobert]):
        ap.print_help(); return 0
    print("\nverifying:")
    return verify(a.dest, rows)


if __name__ == "__main__":
    raise SystemExit(main())
