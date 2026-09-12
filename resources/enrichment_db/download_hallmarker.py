#!/usr/bin/env python
# -*- coding: utf-8 -*-

import os
import urllib.request

outdir = os.environ.get("KMAD_ENRICHMENT_DIR",

    os.path.join(os.environ.get("KMAD_RESOURCE_DIR", "resources"), "enrichment_db"))
os.makedirs(outdir, exist_ok=True)

library_name = "MSigDB_Hallmark_2020"
out_gmt = os.path.join(outdir, "MSigDB_Hallmark_2020.gmt")

url = (
    "https://maayanlab.cloud/Enrichr/geneSetLibrary"
    f"?mode=text&libraryName={library_name}"
)

print(f"Downloading {library_name} from Enrichr...")
print(url)

try:
    with urllib.request.urlopen(url, timeout=120) as response:
        content = response.read()

    # 兼容 bytes -> str
    text = content.decode("utf-8", errors="ignore")

    if not text.strip():
        raise RuntimeError("Downloaded content is empty.")

    with open(out_gmt, "w", encoding="utf-8") as f:
        f.write(text)

    print(f"Saved GMT to: {out_gmt}")

    # 简单检查
    with open(out_gmt, "r", encoding="utf-8") as f:
        lines = f.readlines()

    print(f"Number of gene sets: {len(lines)}")
    print("First line preview:")
    print(lines[0][:300])

except Exception as e:
    print("[ERROR] Failed to download Hallmark GMT.")
    print(e)
    raise