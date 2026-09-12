# -*- coding: utf-8 -*-

import os
import gseapy as gp

OUTDIR = os.environ.get("KMAD_ENRICHMENT_DIR",

    os.path.join(os.environ.get("KMAD_RESOURCE_DIR", "resources"), "enrichment_db"))

LIBRARIES = [
    "GO_Biological_Process_2023",
    "KEGG_2021_Human",
    "Reactome_2022",
]

os.makedirs(OUTDIR, exist_ok=True)


def write_gmt(gene_sets: dict, out_path: str):
    """
    gene_sets: {term: [gene1, gene2, ...]}
    GMT format:
      term \t description \t gene1 \t gene2 ...
    """
    with open(out_path, "w", encoding="utf-8") as f:
        for term, genes in gene_sets.items():
            if not genes:
                continue
            genes = [str(g).strip().upper() for g in genes if str(g).strip()]
            genes = sorted(set(genes))
            if not genes:
                continue
            # description 这里先写 "NA"
            row = [term, "NA"] + genes
            f.write("\t".join(row) + "\n")


def main():
    print("=" * 60)
    print("开始下载 Enrichr libraries 并写入 GMT")
    print("=" * 60)

    for lib in LIBRARIES:
        print(f"\n[Downloading] {lib}")
        gene_sets = gp.get_library(name=lib, organism="Human")
        out_path = os.path.join(OUTDIR, f"{lib}.gmt")
        write_gmt(gene_sets, out_path)
        print(f"  ✓ saved: {out_path}")
        print(f"  ✓ terms : {len(gene_sets)}")

    print("\n" + "=" * 60)
    print("全部完成")
    print("=" * 60)


if __name__ == "__main__":
    main()