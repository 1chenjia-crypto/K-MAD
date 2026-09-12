# -*- coding: utf-8 -*-

# --- K-MAD release: project-root resolution (added during packaging) -----------
# The original script used an absolute personal path.  Set KMAD_PROJECT_ROOT to the
# directory that holds runs/, gene_list/, resources/ ...; it defaults to the package
# root two levels above this file.  No other line of the original code was changed.
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------
import os
import json
import glob
import warnings
warnings.filterwarnings("ignore")

import pandas as pd
import igraph as ig
import leidenalg


# =========================================================
# 配置区
# =========================================================
INPUT_EDGE_FILE = PROJECT_ROOT + "/runs/GSE63898/DEWR_result_main/dewr_main_reconstructed_edges.csv"

OUTPUT_DIR = PROJECT_ROOT + "/runs/GSE63898/DEWR_result_main/leiden"

RESOLUTION_LIST = [0.6, 0.8, 1.0, 1.2, 1.5, 1.8, 2.0, 2.2, 2.5]
MIN_MODULE_SIZE = 3
LEIDEN_SEED = 42


# =========================================================
# 工具函数
# =========================================================
def ensure_dir(path):
    os.makedirs(path, exist_ok=True)


def normalize_gene(g):
    if pd.isna(g):
        return ""
    return str(g).replace("\ufeff", "").strip().upper()


def compute_density(n_nodes, n_edges):
    if n_nodes <= 1:
        return 0.0
    return 2.0 * n_edges / (n_nodes * (n_nodes - 1))


def save_json(obj, path):
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=2, ensure_ascii=False)


def save_gene_list(genes, path):
    with open(path, "w", encoding="utf-8") as f:
        for g in sorted(set(genes)):
            f.write(g + "\n")


def save_subgraph_edges(graph, vertex_ids, out_file):
    subg = graph.subgraph(vertex_ids)
    rows = []
    names = subg.vs["name"]
    for e in subg.es:
        s, t = e.tuple
        rows.append({
            "gene1": names[s],
            "gene2": names[t],
            "weight": float(e["weight"])
        })
    pd.DataFrame(rows).to_csv(out_file, index=False, encoding="utf-8-sig")


# =========================================================
# 主流程
# =========================================================
def main():
    ensure_dir(OUTPUT_DIR)

    print("=" * 80)
    print("Leiden on DEWR filtered network (W_final thresholded)")
    print("=" * 80)
    print(f"INPUT_EDGE_FILE : {INPUT_EDGE_FILE}")
    print(f"OUTPUT_DIR      : {OUTPUT_DIR}")
    print(f"RESOLUTIONS     : {RESOLUTION_LIST}")

    if not os.path.exists(INPUT_EDGE_FILE):
        raise FileNotFoundError(f"输入文件不存在: {INPUT_EDGE_FILE}")

    df = pd.read_csv(INPUT_EDGE_FILE)
    df.columns = [str(c).strip() for c in df.columns]

    required_cols = {"gene1", "gene2", "W_final"}
    if not required_cols.issubset(set(df.columns)):
        raise ValueError(f"输入文件至少需要列: {required_cols}，实际为: {list(df.columns)}")

    df["gene1"] = df["gene1"].map(normalize_gene)
    df["gene2"] = df["gene2"].map(normalize_gene)
    df["W_final"] = pd.to_numeric(df["W_final"], errors="coerce")
    df = df.dropna(subset=["gene1", "gene2", "W_final"]).copy()
    df = df[df["gene1"] != df["gene2"]].copy()

    # -----------------------------------------------------
    # 修正部分：无向边去重
    # 把 (A,B) 和 (B,A) 视为同一条边
    # 若同一对基因重复出现多次，保留最大 W_final
    # -----------------------------------------------------
    before_dedup = len(df)

    df["g1"] = df[["gene1", "gene2"]].min(axis=1)
    df["g2"] = df[["gene1", "gene2"]].max(axis=1)

    df = (
        df.groupby(["g1", "g2"], as_index=False)["W_final"]
          .max()
          .rename(columns={"g1": "gene1", "g2": "gene2"})
    )

    after_dedup = len(df)

    print(f"[INFO] edges before dedup = {before_dedup}")
    print(f"[INFO] edges after dedup  = {after_dedup}")

    # 构图
    edge_tuples = list(df[["gene1", "gene2", "W_final"]].itertuples(index=False, name=None))
    g = ig.Graph.TupleList(edge_tuples, directed=False, weights=True)
    g.es["weight"] = [float(w) for w in g.es["weight"]]

    # 再做一次保险：如果还有多重边，合并
    if g.is_multiple():
        print("[WARN] graph still contains multiple edges, simplifying...")
        g.simplify(combine_edges=max)

    n_nodes = g.vcount()
    n_edges = g.ecount()
    density = compute_density(n_nodes, n_edges)

    print(f"[Graph] nodes={n_nodes}, edges={n_edges}, density={density:.6f}")

    prep_summary = {
        "input_edge_file": INPUT_EDGE_FILE,
        "num_nodes": n_nodes,
        "num_edges": n_edges,
        "density": density,
        "resolutions": RESOLUTION_LIST,
        "min_module_size": MIN_MODULE_SIZE,
        "leiden_seed": LEIDEN_SEED,
        "edges_before_dedup": before_dedup,
        "edges_after_dedup": after_dedup,
    }
    save_json(prep_summary, os.path.join(OUTPUT_DIR, "prep_summary.json"))

    all_rows = []

    for res in RESOLUTION_LIST:
        res_tag = str(res).replace(".", "_")
        res_dir = os.path.join(OUTPUT_DIR, f"resolution_{res_tag}")
        ensure_dir(res_dir)

        print("-" * 80)
        print(f"[Resolution {res}]")

        partition = leidenalg.find_partition(
            g,
            leidenalg.RBConfigurationVertexPartition,
            weights=g.es["weight"],
            resolution_parameter=res,
            seed=LEIDEN_SEED
        )

        clusters = {}
        for vid, cid in enumerate(partition.membership):
            gene = g.vs[vid]["name"]
            clusters.setdefault(cid, []).append(gene)

        kept = [(cid, genes) for cid, genes in clusters.items() if len(genes) >= MIN_MODULE_SIZE]
        kept = sorted(kept, key=lambda x: (-len(x[1]), x[0]))

        print(f"  raw_clusters  = {len(clusters)}")
        print(f"  kept_clusters = {len(kept)}")

        res_rows = []

        for idx, (cid, genes) in enumerate(kept, start=1):
            module_name = f"Leiden_r{res_tag}_Module_{idx}"
            vertex_ids = [g.vs.find(name=gene).index for gene in genes]

            subg = g.subgraph(vertex_ids)
            sub_nodes = subg.vcount()
            sub_edges = subg.ecount()
            sub_density = compute_density(sub_nodes, sub_edges)
            mean_w = float(sum(subg.es["weight"]) / sub_edges) if sub_edges > 0 else 0.0

            txt_file = os.path.join(res_dir, f"{module_name}.txt")
            edge_file = os.path.join(res_dir, f"{module_name}_edges.csv")

            save_gene_list(genes, txt_file)
            save_subgraph_edges(g, vertex_ids, edge_file)

            row = {
                "Resolution": res,
                "Module": module_name,
                "Num_Genes": sub_nodes,
                "Num_Edges": sub_edges,
                "Internal_Density": sub_density,
                "Mean_Edge_Weight": mean_w,
                "Genes": ";".join(sorted(genes)),
            }
            res_rows.append(row)
            all_rows.append(row)

            print(f"    {module_name}: n={sub_nodes}, e={sub_edges}, density={sub_density:.4f}, mean_w={mean_w:.4f}")

        res_df = pd.DataFrame(res_rows)
        res_df.to_csv(
            os.path.join(res_dir, f"leiden_resolution_{res_tag}_summary.csv"),
            index=False,
            encoding="utf-8-sig"
        )

    all_df = pd.DataFrame(all_rows)
    all_df.to_csv(
        os.path.join(OUTPUT_DIR, "multi_resolution_summary.csv"),
        index=False,
        encoding="utf-8-sig"
    )

    print("=" * 80)
    print("Done.")
    print(f"[SAVE] {os.path.join(OUTPUT_DIR, 'multi_resolution_summary.csv')}")
    print("=" * 80)


if __name__ == "__main__":
    main()