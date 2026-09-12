# agents/e_agent.py
# -*- coding: utf-8 -*-

import os
import json
from pathlib import Path
from datetime import datetime

import numpy as np
import pandas as pd

from agents.base_agent import BaseAgent
from protocol.messages import AgentMessage
from schemas.eagent_schema import EAgentInput

from tools.e_tools.module_loader import load_modules
from tools.e_tools.network_metrics import (
    load_reconstructed_edges,
    build_edge_lookup,
    compute_module_topology_metrics,
)
from tools.e_tools.enrichment_tools import (
    load_enrichment_manifest,
    load_gmt,
    run_enrichment_for_db,
    summarize_enrichment,
    score_enrichment_summary,
)
from tools.e_tools.semantic_metrics import (
    load_kagent_semantic_context,
    compute_module_semantic_metrics,
)


def _now():
    return datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def _save_json(obj, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=2, ensure_ascii=False)


def _minmax(values):
    arr = np.array(values, dtype=float)
    if len(arr) == 0:
        return arr
    vmin = np.nanmin(arr)
    vmax = np.nanmax(arr)
    if not np.isfinite(vmin) or not np.isfinite(vmax) or vmax <= vmin:
        return np.zeros_like(arr, dtype=float)
    return (arr - vmin) / (vmax - vmin)


class EAgent(BaseAgent):
    name = "E-Agent"

    def run(self, message: AgentMessage, run_state=None) -> AgentMessage:
        inputs = EAgentInput(**message.inputs)
        out = inputs.output_dir
        os.makedirs(out, exist_ok=True)
        self.output_dir = out

        self.log("=" * 60)
        self.log("启动 E-Agent：module quality evaluation")
        self.log("=" * 60)

        # --------------------------------------------------
        # 1. Load modules
        # --------------------------------------------------
        modules = load_modules(
            module_summary_file=inputs.module_summary_file,
            magent_result_file=inputs.magent_result_file,
            magent_output_dir=inputs.magent_output_dir,
            min_module_size=inputs.min_module_size,
        )
        self.log(f"[Step 1] Loaded modules: {len(modules)}")

        # --------------------------------------------------
        # 2. Load DEWR network
        # --------------------------------------------------
        edge_df = load_reconstructed_edges(inputs.reconstructed_edge_file)
        edge_lookup = build_edge_lookup(edge_df)
        background_genes = sorted(set(edge_df["gene1"]) | set(edge_df["gene2"]))
        self.log(f"[Step 2] Loaded reconstructed network: nodes={len(background_genes)}, edges={len(edge_df)}")

        # --------------------------------------------------
        # 3. Load K-Agent semantic context
        # --------------------------------------------------
        semantic_context = load_kagent_semantic_context(inputs.kagent_output_dir)
        self.log("[Step 3] Loaded K-Agent semantic context")

        # --------------------------------------------------
        # 4. Load enrichment gene sets
        # --------------------------------------------------
        gmt_files = load_enrichment_manifest(inputs.enrichment_manifest)

        # Reactome is reserved for the Section 2.8 external CorePeel benchmark
        # and must not take part in E-Agent internal enrichment.  The manifest
        # is shared with the benchmark code, so the exclusion is enforced here
        # rather than by editing the manifest.
        excluded = sorted(
            name for name in gmt_files
            if "reactome" in (name + " " + str(gmt_files[name])).lower()
        )
        for name in excluded:
            gmt_files.pop(name)
            self.log(f"[Step 4] Excluded from E-Agent internal enrichment: {name} "
                     f"(reserved for the Section 2.8 benchmark)")

        gene_sets_by_db = {}

        for db_name, gmt_file in gmt_files.items():
            try:
                gene_sets_by_db[db_name] = load_gmt(gmt_file)
                self.log(f"[Step 4] Loaded GMT: {db_name}, sets={len(gene_sets_by_db[db_name])}")
            except Exception as e:
                self.log(f"[WARN] Failed to load GMT {db_name}: {e}")

        db_names = list(gene_sets_by_db.keys())

        # --------------------------------------------------
        # 5. Evaluate each module
        # --------------------------------------------------
        summary_rows = []
        enrich_detail_rows = []

        for m in modules:
            module_id = m["Module_ID"]
            genes = m["Genes"]
            resolution = m.get("Resolution")

            topo_metrics = compute_module_topology_metrics(genes, edge_lookup)
            semantic_metrics = compute_module_semantic_metrics(genes, semantic_context)

            enrich_summary = {}
            all_enrich_this_module = []

            for db_name, gene_sets in gene_sets_by_db.items():
                enrich_df = run_enrichment_for_db(
                    module_genes=genes,
                    background_genes=background_genes,
                    gene_sets=gene_sets,
                    db_name=db_name,
                    adj_p_cutoff=inputs.enrichment_adj_p_cutoff,
                )

                if enrich_df is not None and len(enrich_df) > 0:
                    tmp = enrich_df.copy()
                    tmp.insert(0, "Module_ID", module_id)
                    tmp.insert(1, "Resolution", resolution)
                    all_enrich_this_module.append(tmp)

                enrich_summary.update(
                    summarize_enrichment(
                        enrich_df,
                        db_name=db_name,
                        adj_p_cutoff=inputs.enrichment_adj_p_cutoff,
                        max_terms=inputs.max_terms_per_db,
                    )
                )

            if all_enrich_this_module:
                enrich_detail_rows.append(pd.concat(all_enrich_this_module, ignore_index=True))

            enrich_score = score_enrichment_summary(enrich_summary, db_names)

            row = {
                "Module_ID": module_id,
                "Resolution": resolution,
                "Genes": ",".join(genes),
                "Num_Genes": len(genes),
                **topo_metrics,
                **enrich_summary,
                **enrich_score,
                **semantic_metrics,
            }

            summary_rows.append(row)

        if not summary_rows:
            raise ValueError("E-Agent evaluated 0 modules.")

        summary_df = pd.DataFrame(summary_rows)

        # --------------------------------------------------
        # 6. Four-dimensional confidence scoring
        # --------------------------------------------------
        topology_raw = (
            0.30 * summary_df["PairDensity"].astype(float).values +
            0.35 * summary_df["WeightedDensity"].astype(float).values +
            0.25 * summary_df["Mean_Wfinal"].astype(float).values +
            0.10 * _minmax(summary_df["Internal_Edge_Count"].astype(float).values)
        )

        enrichment_raw = summary_df["Enrichment_RawScore"].astype(float).values

        semantic_raw = (
            0.70 * summary_df["IntentAlignment"].astype(float).values +
            0.30 * _minmax(summary_df["Mean_NodeSemantic"].astype(float).values)
        )

        evidence_raw = (
            0.45 * summary_df["EvidenceGeneRatio"].astype(float).values +
            0.35 * _minmax(summary_df["Mean_LiteratureSupport"].astype(float).values) +
            0.20 * _minmax(summary_df["Mean_ConceptSupport"].astype(float).values)
        )

        summary_df["TopologyScore"] = _minmax(topology_raw)
        summary_df["EnrichmentScore"] = _minmax(enrichment_raw)
        summary_df["SemanticScore"] = _minmax(semantic_raw)
        summary_df["EvidenceScore"] = _minmax(evidence_raw)

        summary_df["ConfidenceScore"] = (
            inputs.topology_weight * summary_df["TopologyScore"] +
            inputs.enrichment_weight * summary_df["EnrichmentScore"] +
            inputs.semantic_weight * summary_df["SemanticScore"] +
            inputs.evidence_weight * summary_df["EvidenceScore"]
        )

        summary_df["EAgent_Decision"] = np.where(
            summary_df["ConfidenceScore"] >= inputs.confidence_accept_threshold,
            "HIGH_CONFIDENCE",
            "LOW_CONFIDENCE",
        )

        # Reasons
        reasons = []
        for _, r in summary_df.iterrows():
            flags = []
            if float(r["TopologyScore"]) < 0.25:
                flags.append("weak_topology")
            if float(r["EnrichmentScore"]) < 0.25:
                flags.append("weak_enrichment")
            if float(r["SemanticScore"]) < 0.25:
                flags.append("low_disease_alignment")
            if float(r["EvidenceScore"]) < 0.25:
                flags.append("insufficient_evidence")
            reasons.append(";".join(flags) if flags else "passed")
        summary_df["Feedback_Reason"] = reasons

        summary_df = summary_df.sort_values(
            ["ConfidenceScore", "EnrichmentScore", "SemanticScore", "TopologyScore"],
            ascending=False,
        ).reset_index(drop=True)

        # --------------------------------------------------
        # 7. Partition-level decision
        # --------------------------------------------------
        high_conf = summary_df[summary_df["EAgent_Decision"] == "HIGH_CONFIDENCE"].copy()
        num_high = len(high_conf)

        accept = bool(num_high >= inputs.min_accepted_modules)

        if accept:
            action = "ACCEPT"
            feedback_target = None
            reason = f"Found {num_high} high-confidence modules."
        else:
            low_reason_counts = {}
            for x in summary_df["Feedback_Reason"].tolist():
                for flag in str(x).split(";"):
                    if flag and flag != "passed":
                        low_reason_counts[flag] = low_reason_counts.get(flag, 0) + 1

            if not low_reason_counts:
                action = "ADJUST_RESOLUTION"
                feedback_target = "M-Agent"
                reason = "Few high-confidence modules despite no dominant failure flag."
            else:
                dominant = sorted(low_reason_counts.items(), key=lambda x: x[1], reverse=True)[0][0]
                if dominant == "weak_topology":
                    action = "ADJUST_DEWR_OR_MODULE_RESOLUTION"
                    feedback_target = "DEWR-Agent/M-Agent"
                elif dominant == "weak_enrichment":
                    action = "ADJUST_RESOLUTION"
                    feedback_target = "M-Agent"
                elif dominant == "low_disease_alignment":
                    action = "ADJUST_KAGENT_OR_DEWR_SEMANTIC_WEIGHTS"
                    feedback_target = "K-Agent/DEWR-Agent"
                elif dominant == "insufficient_evidence":
                    action = "EXPAND_KAGENT_CONTEXT"
                    feedback_target = "K-Agent"
                else:
                    action = "ADJUST_RESOLUTION"
                    feedback_target = "M-Agent"

                reason = f"Dominant diagnostic flag: {dominant}"

        best_resolution = None
        if "Resolution" in summary_df.columns and summary_df["Resolution"].notna().any():
            tmp = (
                summary_df.groupby("Resolution", dropna=True)["ConfidenceScore"]
                .mean()
                .reset_index()
                .sort_values("ConfidenceScore", ascending=False)
            )
            if len(tmp) > 0:
                best_resolution = tmp.iloc[0]["Resolution"]

        diagnostics = {
            "accept": accept,
            "action": action,
            "feedback_target": feedback_target,
            "reason": reason,
            "num_modules_evaluated": int(len(summary_df)),
            "num_high_confidence_modules": int(num_high),
            "confidence_accept_threshold": float(inputs.confidence_accept_threshold),
            "min_accepted_modules": int(inputs.min_accepted_modules),
            "best_resolution": None if best_resolution is None else float(best_resolution),
            "score_weights": {
                "topology": float(inputs.topology_weight),
                "enrichment": float(inputs.enrichment_weight),
                "semantic": float(inputs.semantic_weight),
                "evidence": float(inputs.evidence_weight),
            },
        }

        # --------------------------------------------------
        # 8. Save outputs
        # --------------------------------------------------
        evaluation_summary_file = os.path.join(out, "module_evaluation_summary.csv")
        summary_df.to_csv(evaluation_summary_file, index=False, encoding="utf-8-sig")

        if enrich_detail_rows:
            enrich_detail_df = pd.concat(enrich_detail_rows, ignore_index=True)
        else:
            enrich_detail_df = pd.DataFrame()

        enrichment_detail_file = os.path.join(out, "module_enrichment_details.csv")
        enrich_detail_df.to_csv(enrichment_detail_file, index=False, encoding="utf-8-sig")

        diagnostics_file = os.path.join(out, "eagent_diagnostics.json")
        _save_json(diagnostics, diagnostics_file)

        outputs = {
            "eagent_output_dir": out,
            "evaluation_summary_file": evaluation_summary_file,
            "enrichment_detail_file": enrichment_detail_file,
            "diagnostics_file": diagnostics_file,
            "accept": accept,
            "best_resolution": diagnostics["best_resolution"],
            "num_modules_evaluated": int(len(summary_df)),
            "num_high_confidence_modules": int(num_high),
            "diagnostics": diagnostics,
        }

        result_file = os.path.join(out, "EAgent_Result.json")
        _save_json({
            "run_id": message.run_id,
            "message_id": message.message_id,
            "sender": self.name,
            "receiver": "MACP-Agent",
            "task_type": message.task_type,
            "status": "completed",
            "inputs": message.inputs,
            "outputs": outputs,
            "timestamp": _now(),
        }, result_file)

        outputs["result_file"] = result_file

        self.log(f"✅ E-Agent 完成！modules={len(summary_df)}, high_conf={num_high}, accept={accept}")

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
