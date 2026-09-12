# tools/k_tools/ppi_tools.py
import os
from tools.shared.text_utils import normalize_gene


def load_gene_set(gene_list_file):
    genes = set()
    with open(gene_list_file, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            gene = normalize_gene(line.strip())
            if gene:
                genes.add(gene)
    return genes


def extract_ppi_subnetwork(
    gene_list_file: str,
    full_db_file: str,
    output_file: str,
):
    if not os.path.exists(gene_list_file):
        raise FileNotFoundError(f"gene list file 不存在: {gene_list_file}")
    if not os.path.exists(full_db_file):
        raise FileNotFoundError(f"STRING 全库不存在: {full_db_file}")

    genes = load_gene_set(gene_list_file)

    total_lines = 0
    kept_lines = 0

    with open(full_db_file, "r", encoding="utf-8", errors="ignore") as fin, \
         open(output_file, "w", encoding="utf-8") as fout:

        header = next(fin)
        fout.write(header)

        for line in fin:
            total_lines += 1
            parts = line.strip().split("\t")
            if len(parts) < 3:
                continue

            g1 = normalize_gene(parts[0])
            g2 = normalize_gene(parts[1])

            if g1 in genes and g2 in genes:
                fout.write(line)
                kept_lines += 1

    return {
        "n_input_genes": len(genes),
        "total_edges_scanned": total_lines,
        "kept_edges": kept_lines,
        "output_file": output_file,
    }