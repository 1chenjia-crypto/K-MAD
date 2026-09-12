# agents/dewr_agent.py
# -*- coding: utf-8 -*-

import os
import json
import numpy as np
import pandas as pd
import torch
from pathlib import Path
from datetime import datetime

from agents.base_agent import BaseAgent
from protocol.messages import AgentMessage
from schemas.dewr_schema import DEWRInput

from tools.shared.text_utils import normalize_gene
from tools.dewr_tools.bundle_loader import load_kagent_bundle
from tools.dewr_tools.ppi_tools import (
    load_ppi,
    align_ppi_to_genes,
    build_adjacency,
    deduplicate_undirected_edges,
)
from tools.dewr_tools.topology_tools import compute_topology_features_main
from tools.dewr_tools.gat_tools import HAS_TORCH_GEOMETRIC, train_semantic_gat, build_semantic_from_gat
from tools.dewr_tools.fusion_tools import (
    compute_gene_intent_and_node_semantic,
    compute_shared_neighbor_bonus,
    add_main_semantic_features,
    compute_smooth_wfinal,
)


def _now():
    return datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def _save_json(obj, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=2, ensure_ascii=False)


def _compute_density(n_nodes, n_edges):
    if n_nodes <= 1:
        return 0.0
    return 2.0 * n_edges / (n_nodes * (n_nodes - 1))


class DEWRAgent(BaseAgent):
    name = "DEWR-Agent"

    def run(self, message: AgentMessage, run_state=None) -> AgentMessage:
        """
        Main-result DEWR-Agent.

        This version matches the current manuscript/main-result logic:
          1. no new semantic-only edges
          2. no adaptive lambda
          3. no semantic gate
          4. smooth additive fusion
          5. TOM + edge betweenness topology
          6. prior semantic + trained GAT semantic graph
          7. low-evidence penalty
          8. percentile clipping + normalization
        """

        inputs = DEWRInput(**message.inputs)
        out = inputs.output_dir
        os.makedirs(out, exist_ok=True)

        self.output_dir = out

        # --------------------------------------------------
        # Main-result parameters
        # --------------------------------------------------
        topk = 15
        threshold = 0.60
        gat_seed = 42
        gat_epochs = inputs.gat_epochs
        gat_hidden = inputs.gat_hidden
        gat_out = inputs.gat_out
        gat_heads = inputs.gat_heads
        gat_dropout = inputs.gat_dropout
        gat_neg_ratio = inputs.gat_neg_ratio

        edge_betweenness_weight = 0.40

        eta_prior_semantic = 0.60
        eta_gat_semantic = 0.40

        lambda_topo = 0.45
        lambda_sem = 0.30
        lambda_intent = 0.08
        lambda_node_sem = 0.10
        lambda_shared = 0.07

        low_topo_threshold = 0.25
        low_evidence_penalty = 0.05

        wfinal_thresholds = [0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70]

        self.log("=" * 60)
        self.log("启动 DEWR-Agent：main-result topology-semantic PPI reconstruction")
        self.log("=" * 60)

        self.log(f"KAgent output dir = {inputs.kagent_output_dir}")
        self.log(f"PPI file          = {inputs.ppi_file}")
        self.log(f"Output dir        = {out}")

        # --------------------------------------------------
        # 1. Load K-Agent bundle
        # --------------------------------------------------
        bundle = load_kagent_bundle(inputs.kagent_output_dir)

        gene_embeddings_raw = bundle["gene_embeddings"]
        W_semantic_raw = bundle["W_semantic"]
        intent_vec = np.array(bundle["intent_vec"], dtype=np.float32).reshape(-1)
        S_semantic_init = bundle["S_semantic_init"]
        genes_order = [normalize_gene(g) for g in bundle["genes_order"]]
        gene2idx = {normalize_gene(k): int(v) for k, v in bundle["gene2idx"].items()}
        gene_sentences = {
            normalize_gene(k): list(v)
            for k, v in bundle["gene_sentences"].items()
        }

        gene_embeddings = {
            normalize_gene(k): np.array(v, dtype=np.float32).reshape(-1)
            for k, v in gene_embeddings_raw.items()
        }

        W_semantic = {
            normalize_gene(k): float(v)
            for k, v in W_semantic_raw.items()
        }

        self.log(f"[Step 1] Loaded K-Agent bundle, genes={len(genes_order)}")

        # --------------------------------------------------
        # 2. Load and align PPI
        # --------------------------------------------------
        ppi_df = load_ppi(inputs.ppi_file)
        ppi_df = deduplicate_undirected_edges(ppi_df, weight_col="weight")
        filtered_ppi = align_ppi_to_genes(ppi_df, genes_order)

        ppi_nodes = set(filtered_ppi["gene1"]) | set(filtered_ppi["gene2"])

        self.log(f"[Step 2] Input PPI edges={len(ppi_df)}")
        self.log(f"[Step 3] Aligned PPI nodes={len(ppi_nodes)}, edges={len(filtered_ppi)}")

        # --------------------------------------------------
        # 3. Topology: TOM + edge betweenness
        # --------------------------------------------------
        self.log("[Step 4] Computing topology features: TOM + edge betweenness")

        adj_dense = build_adjacency(
            filtered_ppi=filtered_ppi,
            genes_order=genes_order,
            gene2idx=gene2idx,
            use_col="score_norm",
        )

        filtered_ppi = compute_topology_features_main(
            filtered_ppi=filtered_ppi,
            genes_order=genes_order,
            gene2idx=gene2idx,
            adj_dense=adj_dense,
            edge_betweenness_weight=edge_betweenness_weight,
        )

        # --------------------------------------------------
        # 4. Train GAT and build semantic graph
        # --------------------------------------------------
        self.log("[Step 5] Training GAT and building semantic graph from refined embeddings")

        torch.manual_seed(gat_seed)
        if torch.cuda.is_available():
            torch.cuda.manual_seed_all(gat_seed)
        device = torch.device("cuda:0" if torch.cuda.is_available() else "cpu")

        src, dst = [], []
        for _, row in filtered_ppi.iterrows():
            i = gene2idx[row["gene1"]]
            j = gene2idx[row["gene2"]]
            src.extend([i, j])
            dst.extend([j, i])
        edge_index = torch.tensor([src, dst], dtype=torch.long)

        refined_embeddings = train_semantic_gat(
            gene_embeddings=gene_embeddings,
            genes_order=genes_order,
            edge_index=edge_index,
            device=device,
            hidden_channels=gat_hidden,
            out_channels=gat_out,
            heads=gat_heads,
            epochs=gat_epochs,
            lr=1e-3,
            neg_ratio=gat_neg_ratio,
            dropout=gat_dropout,
        )

        S_sparse_gat = build_semantic_from_gat(
            refined_embeddings,
            topk=topk,
            threshold=threshold,
        )
        S_gat = S_sparse_gat.toarray().astype(np.float32)

        # --------------------------------------------------
        # 5. Node-level semantic scores
        # --------------------------------------------------
        self.log("[Step 6] Computing gene intent and node semantic scores")

        gene_intent_norm, node_sem_norm = compute_gene_intent_and_node_semantic(
            genes_order=genes_order,
            gene_embeddings=gene_embeddings,
            intent_vec=intent_vec,
            W_semantic=W_semantic,
        )

        # --------------------------------------------------
        # 6. Shared-neighbor bonus
        # --------------------------------------------------
        self.log("[Step 7] Computing shared-neighbor bonus")

        filtered_ppi = compute_shared_neighbor_bonus(filtered_ppi)

        # --------------------------------------------------
        # 7. Semantic features + low-evidence penalty
        # --------------------------------------------------
        self.log("[Step 8] Computing semantic fusion and low-evidence penalty")

        filtered_ppi = add_main_semantic_features(
            filtered_ppi=filtered_ppi,
            gene2idx=gene2idx,
            gene_sentences=gene_sentences,
            S_semantic_init=S_semantic_init,
            S_gat=S_gat,
            gene_intent_norm=gene_intent_norm,
            node_sem_norm=node_sem_norm,
            eta_prior_semantic=eta_prior_semantic,
            eta_gat_semantic=eta_gat_semantic,
            low_topo_threshold=low_topo_threshold,
            low_evidence_penalty=low_evidence_penalty,
        )

        # --------------------------------------------------
        # 8. Smooth W_final
        # --------------------------------------------------
        self.log("[Step 9] Computing W_final by smooth additive fusion")

        filtered_ppi = compute_smooth_wfinal(
            filtered_ppi=filtered_ppi,
            lambda_topo=lambda_topo,
            lambda_sem=lambda_sem,
            lambda_intent=lambda_intent,
            lambda_node_sem=lambda_node_sem,
            lambda_shared=lambda_shared,
        )

        # --------------------------------------------------
        # 9. Save reconstructed edge table
        # --------------------------------------------------
        reconstructed = filtered_ppi[[
            "gene1", "gene2",
            "score", "weight", "score_norm",
            "tom_value", "edge_betweenness",
            "S_topo", "S_topo_norm",
            "S_semantic_prior",
            "S_semantic_final_raw", "S_semantic_final",
            "intent_bonus_norm",
            "W_shared_neighbor",
            "node_semantic_bonus_norm",
            "n_shared_sentences",
            "low_evidence_penalty",
            "W_final",
        ]].copy()

        reconstructed = deduplicate_undirected_edges(reconstructed, weight_col="W_final")

        reconstructed_file = os.path.join(out, "dewr_main_reconstructed_edges.csv")
        reconstructed.to_csv(reconstructed_file, index=False, encoding="utf-8-sig")

        # Compatibility file for M-Agent
        compat_file = os.path.join(out, "dewr_reconstructed_edges.csv")
        reconstructed[[
            "gene1", "gene2", "S_topo_norm", "S_semantic_final", "W_final"
        ]].rename(columns={
            "S_topo_norm": "W_topo",
            "S_semantic_final": "W_semantic",
        }).to_csv(compat_file, index=False, encoding="utf-8-sig")

        recon_nodes = set(reconstructed["gene1"]) | set(reconstructed["gene2"])
        recon_edges = len(reconstructed)
        recon_density = _compute_density(len(recon_nodes), recon_edges)

        self.log(f"[SAVE] reconstructed edges -> {reconstructed_file}")
        self.log(f"[SAVE] compatibility edges -> {compat_file}")
        self.log(f"[INFO] reconstructed nodes={len(recon_nodes)}, edges={recon_edges}, density={recon_density:.6f}")

        # --------------------------------------------------
        # 10. Threshold exports
        # --------------------------------------------------
        threshold_rows = []

        for thr in wfinal_thresholds:
            thr = float(thr)
            thr_tag = f"{thr:.2f}".replace(".", "_")
            thr_dir = os.path.join(out, f"Wfinal_ge_{thr_tag}")
            os.makedirs(thr_dir, exist_ok=True)

            sub = reconstructed[reconstructed["W_final"] >= thr].copy()
            sub = deduplicate_undirected_edges(sub, weight_col="W_final")

            node_set = set(sub["gene1"]) | set(sub["gene2"])
            n_nodes = len(node_set)
            n_edges = len(sub)
            dens = _compute_density(n_nodes, n_edges)

            leiden_file = os.path.join(thr_dir, f"dewr_edges_Wfinal_ge_{thr_tag}_for_leiden.csv")
            cytoscape_file = os.path.join(thr_dir, f"dewr_edges_Wfinal_ge_{thr_tag}_for_cytoscape.csv")

            sub[["gene1", "gene2", "W_final"]].to_csv(leiden_file, index=False, encoding="utf-8-sig")
            sub[["gene1", "gene2", "W_final"]].to_csv(cytoscape_file, index=False, encoding="utf-8-sig")

            threshold_rows.append({
                "threshold": thr,
                "num_nodes": int(n_nodes),
                "num_edges": int(n_edges),
                "density": float(dens),
                "mean_wfinal": float(sub["W_final"].mean()) if len(sub) > 0 else 0.0,
                "std_wfinal": float(sub["W_final"].std()) if len(sub) > 0 else 0.0,
                "leiden_file": leiden_file,
                "cytoscape_file": cytoscape_file,
            })

        threshold_summary_file = os.path.join(out, "threshold_summary_main.csv")
        pd.DataFrame(threshold_rows).to_csv(threshold_summary_file, index=False, encoding="utf-8-sig")

        # --------------------------------------------------
        # 11. Save config / frame / result
        # --------------------------------------------------
        config_file = os.path.join(out, "dewr_main_config.json")
        _save_json({
            "version": "main_result_v1",
            "kagent_output_dir": inputs.kagent_output_dir,
            "ppi_file": inputs.ppi_file,
            "output_dir": out,

            "topk": topk,
            "threshold": threshold,
            "gat_seed": gat_seed,
            "gat_device": str(device),
            "gat_epochs": gat_epochs,
            "gat_hidden": gat_hidden,
            "gat_out": gat_out,
            "gat_heads": gat_heads,
            "gat_dropout": gat_dropout,
            "gat_neg_ratio": gat_neg_ratio,
            "gat_training_connected": True,
            "gat_backend": "torch_geometric" if HAS_TORCH_GEOMETRIC else "torch_fallback",
            "edge_betweenness_weight": edge_betweenness_weight,

            "eta_prior_semantic": eta_prior_semantic,
            "eta_gat_semantic": eta_gat_semantic,

            "lambda_topo": lambda_topo,
            "lambda_sem": lambda_sem,
            "lambda_intent": lambda_intent,
            "lambda_node_sem": lambda_node_sem,
            "lambda_shared": lambda_shared,

            "low_topo_threshold": low_topo_threshold,
            "low_evidence_penalty": low_evidence_penalty,
            "wfinal_thresholds": wfinal_thresholds,

            "num_nodes": int(len(recon_nodes)),
            "num_edges": int(recon_edges),
            "density": float(recon_density),
            "w_final_mean": float(reconstructed["W_final"].mean()),
            "w_final_std": float(reconstructed["W_final"].std()),
            "created_at": _now(),
        }, config_file)

        dewr_frame_file = os.path.join(out, "DEWR_Frame.json")
        _save_json({
            "sender": self.name,
            "receiver": "M-Agent",
            "version": "main_result_v1",
            "num_nodes": int(len(recon_nodes)),
            "num_edges": int(recon_edges),
            "weighted_edge_file": "dewr_main_reconstructed_edges.csv",
            "compat_weighted_edge_file": "dewr_reconstructed_edges.csv",
            "threshold_summary_file": "threshold_summary_main.csv",
            "recommended_resolution_range": [0.6, 1.5],
        }, dewr_frame_file)

        outputs = {
            "output_dir": out,
            "num_genes": int(len(recon_nodes)),
            "num_nodes": int(len(recon_nodes)),
            "num_edges": int(recon_edges),
            "density": float(recon_density),

            "reconstructed_edge_file": reconstructed_file,
            "compat_reconstructed_edge_file": compat_file,
            "threshold_summary_file": threshold_summary_file,
            "dewr_frame_file": dewr_frame_file,
            "config_file": config_file,

            "w_final_mean": float(reconstructed["W_final"].mean()),
            "w_final_std": float(reconstructed["W_final"].std()),
        }

        result_file = os.path.join(out, "DEWRAgent_Result.json")
        _save_json({
            "run_id": message.run_id,
            "message_id": message.message_id,
            "sender": self.name,
            "receiver": "M-Agent",
            "task_type": message.task_type,
            "status": "completed",
            "inputs": message.inputs,
            "outputs": outputs,
            "timestamp": _now(),
        }, result_file)

        outputs["result_file"] = result_file

        self.log(f"✅ DEWR-Agent 完成！nodes={len(recon_nodes)}, edges={recon_edges}")

        return AgentMessage(
            message_id=message.message_id,
            run_id=message.run_id,
            sender=self.name,
            receiver=message.sender,
            task_type=message.task_type,
            inputs=message.inputs,
            outputs=outputs,
            status="completed",
        )
