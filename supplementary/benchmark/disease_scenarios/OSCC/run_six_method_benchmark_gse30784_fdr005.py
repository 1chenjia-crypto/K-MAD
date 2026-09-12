#!/usr/bin/env python3
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get('KMAD_PROJECT_ROOT', _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------
import json
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

ROOT = Path(PROJECT_ROOT)
OSCC = ROOT / 'multi-disease/OSCC'
OUT = OSCC / 'six_method_benchmark_v2_fdr005'
OUT.mkdir(parents=True, exist_ok=True)

PPI = OSCC / 'ppi_fdr005/GSE30784_candidate_ppi_edges_score700.tsv'
KMAD = ROOT / 'runs/oral_epithelial_dysplasia_oral_squamous_cell_carcinoma_oral_epithelial_dysplasia_to_oral_squamous_cell_carcinoma_progres_20260831_134114/MAgent_output/multi_resolution_module_summary.csv'
BASE = ROOT / 'bib-kmad/benchmark-v2/scenarios/oral_dysplasia_oscc_fdr005'
MCODE = OSCC / 'mcode-module'
OT = {
    'dysplastic_oral_keratinocyte': OSCC / 'Dysplastic Oral Keratinocyte.tsv',
    'oral_cavity_squamous_cell_carcinoma': OSCC / 'oral cavity squamous cell carcinoma.tsv',
}
REACTOME = ROOT / 'KMAP_multiagent/resources/enrichment_db/Reactome_2022.gmt'
WHITE = {
    'gwasCredibleSets', 'geneBurden', 'eva', 'genomicsEngland', 'gene2Phenotype',
    'uniprotVariants', 'orphanet', 'clingen', 'cancerGeneCensus', 'intogen',
    'evaSomatic', 'cancerBiomarkers'
}


def clean_cols(df):
    df.columns = [str(x).replace('\ufeff', '').strip() for x in df.columns]
    return df


def modules_csv(path, resolution=None):
    d = clean_cols(pd.read_csv(path))
    if resolution is not None and 'Resolution' in d.columns:
        d = d[np.isclose(pd.to_numeric(d['Resolution'], errors='coerce'), resolution)]
    return [
        {
            'module_id': str(r['Module']),
            'genes': sorted({x.strip().upper() for x in str(r['Genes']).split(';') if x.strip() and x.strip().lower() != 'nan'}),
        }
        for _, r in d.iterrows()
    ]


def mcode_modules(path):
    out = []
    def key(f):
        stem = f.stem.replace('module', '')
        return int(stem) if stem.isdigit() else stem
    for f in sorted(Path(path).glob('module*.csv'), key=key):
        d = clean_cols(pd.read_csv(f))
        if 'shared name' in d.columns:
            col = 'shared name'
        elif 'name' in d.columns:
            col = 'name'
        else:
            col = next(x for x in d.columns if x.lower() in {'gene', 'gene_symbol', 'symbol'})
        genes = sorted({str(x).strip().upper() for x in d[col] if str(x).strip() and str(x).strip().lower() != 'nan'})
        out.append({'module_id': f.stem, 'genes': genes})
    return out


def gene_universe(path):
    d = clean_cols(pd.read_csv(path, sep='\t'))
    a = next(x for x in d.columns if x.lower() == 'gene1')
    b = next(x for x in d.columns if x.lower() == 'gene2')
    return {str(x).strip().upper() for x in pd.concat([d[a], d[b]]) if str(x).strip()}


def ot_genes(path):
    d = clean_cols(pd.read_csv(path, sep='\t'))
    if 'symbol' not in d.columns:
        raise RuntimeError(f'Missing symbol column in {path}')
    out = set()
    global_positive = set()
    for _, r in d.iterrows():
        sym = str(r['symbol']).strip().upper()
        if not sym:
            continue
        try:
            if str(r.get('globalScore', '')) not in {'No data', 'nan', 'NaN', 'None', ''} and float(r.get('globalScore')) > 0:
                global_positive.add(sym)
        except (TypeError, ValueError):
            pass
        for c in WHITE:
            if c not in d.columns:
                continue
            v = str(r[c])
            try:
                if v not in {'No data', 'nan', 'NaN', 'None', ''} and float(v) > 0:
                    out.add(sym)
                    break
            except ValueError:
                continue
    return out, len(d), len(global_positive)


def gmt(path):
    rows = []
    with Path(path).open(encoding='utf-8') as f:
        for line in f:
            z = line.rstrip('\n').split('\t')
            if len(z) >= 3:
                rows.append((z[0], {x.strip().upper() for x in z[2:] if x.strip()}))
    return rows


def bh(values):
    x = np.asarray(values, float)
    if len(x) == 0:
        return x
    order = np.argsort(x)
    q = np.empty(len(x))
    q[order] = np.minimum.accumulate((x[order] * len(x) / np.arange(1, len(x) + 1))[::-1])[::-1]
    return np.minimum(q, 1.0)


def wilson(k, n):
    if not n:
        return np.nan, np.nan
    z = 1.959963984540054
    p = k / n
    den = 1 + z * z / n
    center = (p + z * z / (2 * n)) / den
    half = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return center - half, center + half


def main():
    bg = gene_universe(PPI)
    methods = {
        'K-MAD': modules_csv(KMAD, resolution=1.5),
        'PPI-Leiden': modules_csv(BASE / 'ppi_leiden/all_modules.csv', resolution=1.5),
        'Louvain': modules_csv(BASE / 'louvain/all_modules.csv'),
        'MCL': modules_csv(BASE / 'mcl/all_modules.csv'),
        'ClusterONE': modules_csv(BASE / 'clusterone/all_modules.csv'),
        'MCODE': mcode_modules(MCODE),
    }

    refs = {}
    audit = []
    for name, path in OT.items():
        refs[name], raw, global_positive = ot_genes(path)
        audit.append({
            'reference': name,
            'file': str(path),
            'raw_rows': raw,
            'globalScore_positive_genes': global_positive,
            'highconf_genes_white_source_positive': len(refs[name]),
            'ppi_background_genes': len(bg),
            'OT_in_background': len(refs[name] & bg),
            'OT_background_coverage': len(refs[name] & bg) / len(refs[name]) if refs[name] else np.nan,
        })

    pathways = gmt(REACTOME)
    assoc = []
    membership = []
    method_summary = []
    for method, mods in methods.items():
        method_genes = set()
        valid_count = 0
        for mod in mods:
            gs = {x.strip().upper() for x in mod['genes']} & bg
            method_genes.update(gs)
            membership.extend([
                {'method': method, 'module_id': mod['module_id'], 'gene_symbol': g, 'module_size_in_background': len(gs)}
                for g in sorted(gs)
            ])
            if not 3 <= len(gs) <= 100:
                continue
            valid_count += 1
            for term, pw in pathways:
                pw_bg = pw & bg
                ov = gs & pw_bg
                if ov and pw_bg:
                    assoc.append({
                        'method': method,
                        'module_id': mod['module_id'],
                        'Reactome_term': term,
                        'p_value': float(hypergeom.sf(len(ov) - 1, len(bg), len(pw_bg), len(gs))),
                        'module_overlap_genes': ';'.join(sorted(ov)),
                    })
        method_summary.append({
            'method': method,
            'module_count_raw': len(mods),
            'tested_modules_size_3_to_100': valid_count,
            'unique_genes_in_background': len(method_genes),
        })

    A = pd.DataFrame(assoc)
    if A.empty:
        raise RuntimeError('No module/pathway associations generated')
    A['FDR'] = A.groupby('method')['p_value'].transform(lambda x: bh(x.values))
    A['significant'] = A['FDR'] < 0.05

    summaries = []
    detailed = []
    for ref_name, disgenes in refs.items():
        for method, mods in methods.items():
            valid_ids = [
                m['module_id'] for m in mods
                if 3 <= len({x.strip().upper() for x in m['genes']} & bg) <= 100
            ]
            x = A[A['method'] == method].copy()
            x['reference'] = ref_name
            x['OT_disease_genes'] = x['module_overlap_genes'].apply(
                lambda z: ';'.join(sorted(set(str(z).split(';')) & disgenes))
            )
            x['n_disease_genes'] = x['OT_disease_genes'].apply(lambda z: len(set(str(z).split(';')) - {''}))
            x['disease_supported'] = x['significant'] & (x['n_disease_genes'] >= 2)
            detailed.append(x)

            sig = x[x['significant']]
            k = int(x['disease_supported'].sum())
            n = len(sig)
            lo, hi = wilson(k, n)
            counts = sig.groupby('module_id')['disease_supported'].agg(['sum', 'count']).reindex(valid_ids, fill_value=0).values
            rng = np.random.RandomState(42)
            boot = []
            for _ in range(2000):
                if not valid_ids:
                    boot.append(np.nan)
                    continue
                sample = rng.randint(0, len(valid_ids), size=len(valid_ids))
                den = counts[sample, 1].sum()
                boot.append(float(counts[sample, 0].sum() / den) if den else np.nan)
            boot = np.asarray(boot)
            boot = boot[np.isfinite(boot)]
            supported_gene_set = set(';'.join(sig.loc[sig['disease_supported'], 'OT_disease_genes']).split(';')) - {''}
            summaries.append({
                'reference': ref_name,
                'method': method,
                'module_count': len(valid_ids),
                'significant_pairs': n,
                'supported_pairs': k,
                'supported_fraction': k / n if n else np.nan,
                'wilson_low': lo,
                'wilson_high': hi,
                'bootstrap_low': np.percentile(boot, 2.5) if len(boot) else np.nan,
                'bootstrap_high': np.percentile(boot, 97.5) if len(boot) else np.nan,
                'unique_significant_pathways': sig['Reactome_term'].nunique(),
                'unique_supported_pathways': sig.loc[sig['disease_supported'], 'Reactome_term'].nunique(),
                'modules_with_supported_pathway': sig.loc[sig['disease_supported'], 'module_id'].nunique(),
                'OT_genes_recovered': len(supported_gene_set),
                'OT_genes_in_background': len(disgenes & bg),
            })

    primary = pd.DataFrame(summaries)
    details = pd.concat(detailed, ignore_index=True)
    pd.DataFrame(audit).to_csv(OUT / 'opentarget_reference_audit.tsv', sep='\t', index=False)
    pd.DataFrame(membership).to_csv(OUT / 'all_method_module_membership.tsv', sep='\t', index=False)
    pd.DataFrame(method_summary).to_csv(OUT / 'method_module_summary.tsv', sep='\t', index=False)
    A.to_csv(OUT / 'all_module_reactome_associations_raw.tsv', sep='\t', index=False)
    details.to_csv(OUT / 'all_module_reactome_associations_by_reference.tsv', sep='\t', index=False)
    primary.to_csv(OUT / 'benchmark_primary_summary.tsv', sep='\t', index=False)

    manifest = {
        'created_at': datetime.now().isoformat(timespec='seconds'),
        'protocol': 'Standardized six-method Benchmark Protocol v2 adapted to GSE30784 FDR0.05 595-gene exploratory scenario',
        'scenario': 'oral epithelial dysplasia -> oral cavity squamous cell carcinoma',
        'dea_input': str(OSCC / 'GSE30784_OSCC_vs_Dysplasia_DEA/GSE30784_OSCC_vs_Dysplasia_DEG_FDR0.05_logFC1.csv'),
        'dea_threshold_used': 'FDR < 0.05 and abs(logFC) > 1; 595 genes',
        'candidate_ppi': str(PPI),
        'background_gene_universe': 'score>=700 candidate PPI nodes',
        'background_genes': len(bg),
        'methods': list(methods),
        'kmad_run': str(KMAD.parent.parent),
        'baseline_dir': str(BASE),
        'mcode_dir': str(MCODE),
        'opentarget_references': {k: str(v) for k, v in OT.items()},
        'opentarget_highconf_rule': 'gene retained if any frozen white-listed evidence source > 0; globalScore and EuropePMC/literature-only are not sufficient',
        'reactome': str(REACTOME),
        'reactome_fdr_threshold': 0.05,
        'support_rule': 'significant module-Reactome association and >=2 genes in module ∩ Reactome term ∩ Open Targets reference genes',
        'module_size_filter': '3 <= module size in candidate-PPI background <= 100',
        'bootstrap_B': 2000,
        'bootstrap_seed': 42,
        'no_parameter_tuning_after_results': True,
    }
    (OUT / 'benchmark_run_manifest.json').write_text(json.dumps(manifest, indent=2, ensure_ascii=False, sort_keys=True))
    (OUT / 'README.md').write_text(
        'GSE30784 OSCC vs oral epithelial dysplasia six-method benchmark, FDR0.05 595-gene exploratory input.\n'
        'Methods: K-MAD full r=1.5 partition, PPI-Leiden, Louvain, MCL, ClusterONE, MCODE.\n'
        'Open Targets references: oral cavity squamous cell carcinoma and Dysplastic Oral Keratinocyte.\n'
    )

    print(primary[['reference', 'method', 'module_count', 'significant_pairs', 'supported_pairs', 'supported_fraction', 'OT_genes_recovered']].to_string(index=False))
    print(f'OUT={OUT}')


if __name__ == '__main__':
    main()
