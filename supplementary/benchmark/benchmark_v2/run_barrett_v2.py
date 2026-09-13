# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get('KMAD_PROJECT_ROOT', _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import hypergeom

ROOT = Path(PROJECT_ROOT)
BK = ROOT / 'bib-kmad'
OUT = BK / 'benchmark-v2/stage2_with_barrett'
OUT.mkdir(parents=True, exist_ok=True)
WHITE = {'gwasCredibleSets','geneBurden','eva','genomicsEngland','gene2Phenotype','uniprotVariants','orphanet','clingen','cancerGeneCensus','intogen','evaSomatic','cancerBiomarkers'}

def modules(path, method, resolution=None):
    d = pd.read_csv(path)
    d.columns = [str(x).replace('\ufeff','').strip() for x in d.columns]
    if resolution is not None and 'Resolution' in d:
        d = d[np.isclose(pd.to_numeric(d.Resolution, errors='coerce'), resolution)]
    return [{'module_id': str(r['Module']), 'genes': sorted(set(x.strip() for x in str(r.Genes).split(';') if x.strip() != 'nan'))} for _, r in d.iterrows()]

def mcode_dir(path):
    out=[]
    for f in sorted(Path(path).glob('module*.csv')):
        d=pd.read_csv(f); d.columns=[str(x).replace('﻿','').strip() for x in d.columns]
        out.append({'module_id':f.stem,'genes':sorted(set(d['shared name'].astype(str)))})
    return out

def kmad(path):
    d = pd.read_csv(path, sep='\t')
    return [{'module_id': str(mid), 'genes': sorted(set(g.gene_symbol.astype(str)))} for mid, g in d.groupby('Module_ID')]

def graph(path):
    d = pd.read_csv(path, sep='\t' if str(path).endswith('.tsv') else ',')
    d.columns = [str(x).replace('\ufeff','').strip() for x in d.columns]
    a = next(x for x in d.columns if x.lower() == 'gene1'); b = next(x for x in d.columns if x.lower() == 'gene2')
    e = {tuple(sorted((str(r[a]).strip(), str(r[b]).strip()))) for _, r in d.iterrows() if str(r[a]).strip() != str(r[b]).strip()}
    return {x for p in e for x in p}

def ot(path):
    d = pd.read_csv(path, sep='\t'); d.columns = [str(x).replace('\ufeff','').strip() for x in d.columns]
    return {str(r['symbol']).strip().upper() for _, r in d.iterrows() if any((lambda v: v not in ('No data','nan','NaN','None','') and float(v)>0)(str(r[c])) for c in WHITE if c in d.columns)}, len(d)

def gmt(path):
    return [(z[0], set(z[2:])) for z in (x.rstrip('\n').split('\t') for x in open(path, encoding='utf-8')) if len(z) >= 3]

def bh(x):
    x = np.asarray(x, float); o = np.argsort(x); q = np.empty(len(x)); q[o] = np.minimum.accumulate((x[o]*len(x)/np.arange(1,len(x)+1))[::-1])[::-1]; return q

def wilson(k,n):
    if not n: return np.nan,np.nan
    z=1.959963984540054; p=k/n; den=1+z*z/n; c=(p+z*z/(2*n))/den; h=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/den; return c-h,c+h

def main():
    h = BK/'results/ablation'; c = BK/'benchmark-v2/scenarios/colorectal_adenoma_adenocarcinoma'
    frozen = ROOT/'runs/colorectal_adenoma_colorectal_adenocarcinoma_adenoma_carcinoma_sequence_20260828_150607/benchmark_frozen_audit/GSE20916_resolution_1_5_full_partition_membership.tsv'
    H = {'K-MAD':modules(h/'A7_full_kmad/all_modules.csv','K-MAD',1.5),'PPI-Leiden':modules(h/'A0_original_ppi_leiden/all_modules.csv','PPI-Leiden',1.5),'Louvain':modules(BK/'new_baseline/results/louvain/all_modules.csv','Louvain'),'MCL':modules(BK/'new_baseline/results/mcl/all_modules.csv','MCL'),'ClusterONE':modules(BK/'new_baseline/results/clusterone/all_modules.csv','ClusterONE')}
    C = {'K-MAD':kmad(frozen)}
    for m in ('PPI-Leiden','Louvain','MCL','ClusterONE'): C[m]=modules(c/m.lower().replace('-','_')/'all_modules.csv',m)
    C['MCODE']=mcode_dir(ROOT/'multi-disease/colorectal-adenoma/mcode-module')
    frozen_b=ROOT/'runs/Barrett_s_esophagus_esophageal_adenocarcinoma_Barrett_s_esophagus_to_esophageal_adenocarcinoma_progression_20260829_104433/benchmark_frozen_audit/GSE26886_resolution_1_5_full_partition_membership.tsv'; BC={'K-MAD':kmad(frozen_b)}; barrett_c=BK/'benchmark-v2/scenarios/barrett_esophagus_eac'; [BC.__setitem__(m,modules(barrett_c/m.lower().replace('-','_')/'all_modules.csv',m)) for m in ('PPI-Leiden','Louvain','MCL','ClusterONE')]; BC['MCODE']=mcode_dir(ROOT/'multi-disease/barrett-esophagus/mcode-module')
    allmods={'HCC':H,'cirrhosis':H,'colorectal_adenoma':C,'colorectal_adenocarcinoma':C,'Barrett_esophagus':dict((list(BC.items()))),'esophageal_adenocarcinoma':dict((list(BC.items())))}
    bg={'HCC':graph(BK/'new_baseline/results/louvain/input_edges.csv'),'cirrhosis':graph(BK/'new_baseline/results/louvain/input_edges.csv'),'colorectal_adenoma':graph(ROOT/'multi-disease/colorectal-adenoma/ppi/GSE20916_candidate_ppi_edges_score700.tsv'),'colorectal_adenocarcinoma':graph(ROOT/'multi-disease/colorectal-adenoma/ppi/GSE20916_candidate_ppi_edges_score700.tsv'),'Barrett_esophagus':graph(ROOT/'multi-disease/barrett-esophagus/ppi/GSE26886_candidate_ppi_edges_score700.tsv'),'esophageal_adenocarcinoma':graph(ROOT/'multi-disease/barrett-esophagus/ppi/GSE26886_candidate_ppi_edges_score700.tsv')}
    otp={'HCC':BK/'benchmark-dataset/open-target/hcc.tsv','cirrhosis':BK/'benchmark-dataset/open-target/cirrhosis.tsv','colorectal_adenoma':ROOT/'multi-disease/colorectal-adenoma/colorectal-adenoma.tsv','colorectal_adenocarcinoma':ROOT/'multi-disease/colorectal-adenoma/colorectal-adenocarcinoma.tsv','Barrett_esophagus':ROOT/'multi-disease/barrett-esophagus/Barrett-esophagus.tsv','esophageal_adenocarcinoma':ROOT/'multi-disease/barrett-esophagus/esophageal adenocarcinoma.tsv'}
    ref={}; audit=[]
    for s,p in otp.items(): ref[s],raw=ot(p); audit.append({'scenario':s,'raw_rows':raw,'unique_highconf_genes':len(ref[s]),'background_genes':len(bg[s]),'OT_in_background':len(ref[s]&bg[s])})
    paths=gmt(ROOT/'KMAP_multiagent/resources/enrichment_db/Reactome_2022.gmt'); rec=[]; mem=[]
    for s,by in allmods.items():
        for m,rs in by.items():
            for r in rs:
                gs=set(r['genes'])&bg[s]; mem += [{'scenario':s,'method':m,'module_id':r['module_id'],'gene_symbol':x,'module_size':len(gs)} for x in sorted(gs)]
                if not 3<=len(gs)<=100: continue
                for term,pg in paths:
                    k=len(gs&pg); K=len(pg&bg[s])
                    if k and K: rec.append({'scenario':s,'method':m,'module_id':r['module_id'],'Reactome_term':term,'p_value':float(hypergeom.sf(k-1,len(bg[s]),K,len(gs))),'module_overlap_genes':';'.join(sorted(gs&pg))})
    A=pd.DataFrame(rec); A['FDR']=A.groupby(['scenario','method']).p_value.transform(lambda x:bh(x.values)); A['significant']=A.FDR<.05; summ=[]
    for s,by in allmods.items():
        for m,rs in by.items():
            mids=[r['module_id'] for r in rs if 3<=len(set(r['genes'])&bg[s])<=100]; x=A[(A.scenario==s)&(A.method==m)].copy(); x['OT_disease_genes']=x.module_overlap_genes.apply(lambda z:';'.join(sorted(set(z.split(';'))&ref[s]))); x['n_disease_genes']=x.OT_disease_genes.apply(lambda z:len(set(z.split(';'))-{''})); x['disease_supported']=x.significant&(x.n_disease_genes>=2); A.loc[x.index,'OT_disease_genes']=x['OT_disease_genes']; A.loc[x.index,'n_disease_genes']=x['n_disease_genes']; A.loc[x.index,'disease_supported']=x['disease_supported']; sig=x[x.significant]; k=int(x.disease_supported.sum()); n=len(sig); lo,hi=wilson(k,n); rng=np.random.RandomState(42); bs=[]; counts=sig.groupby('module_id').disease_supported.agg(['sum','count']).reindex(mids,fill_value=0).values
            for _ in range(2000):
                sample=rng.randint(0,len(mids),size=len(mids)) if mids else np.array([],dtype=int); num=counts[sample,0].sum() if len(sample) else 0; den=counts[sample,1].sum() if len(sample) else 0; bs.append(float(num/den) if den else np.nan)
            bs=np.asarray(bs); bs=bs[np.isfinite(bs)]; summ.append({'scenario':s,'method':m,'tested_modules':len(mids),'significant_pairs':n,'supported_pairs':k,'supported_fraction':k/n if n else np.nan,'wilson_low':lo,'wilson_high':hi,'unique_significant_pathways':sig.Reactome_term.nunique(),'unique_supported_pathways':sig.loc[sig.disease_supported,'Reactome_term'].nunique(),'modules_with_supported_pathway':sig.loc[sig.disease_supported,'module_id'].nunique(),'OT_genes_in_background':len(ref[s]&bg[s]),'OT_background_coverage':len(ref[s]&bg[s])/len(ref[s]) if ref[s] else np.nan,'bootstrap_low':np.percentile(bs,2.5) if len(bs) else np.nan,'bootstrap_high':np.percentile(bs,97.5) if len(bs) else np.nan})
    pd.DataFrame(mem).to_csv(OUT/'all_method_module_membership.tsv',sep='\t',index=False); A.to_csv(OUT/'all_module_reactome_associations.tsv',sep='\t',index=False); pd.DataFrame(summ).to_csv(OUT/'benchmark_primary_summary.tsv',sep='\t',index=False); pd.DataFrame(audit).to_csv(OUT/'opentarget_reference_audit.tsv',sep='\t',index=False)
    pd.DataFrame([{'scenario':s,'method':m,'module_count':len(allmods[s][m]),'gene_count':len(set(g for r in allmods[s][m] for g in r['genes']))} for s in allmods for m in allmods[s]]).to_csv(OUT/'method_module_summary.tsv',sep='\t',index=False)
    pd.DataFrame([{'scenario':s,'method':m,'status':'historical_reused' if s in ('HCC','cirrhosis') else ('frozen_KMAD' if m=='K-MAD' else 'CRC_rerun'),'seed':'42 or historical frozen','parameters':'resolution=1.5 where applicable'} for s in allmods for m in allmods[s]]+[{'scenario':'all','method':'MCODE','status':'pending_reproducible_rerun','seed':'N/A','parameters':'Cytoscape/MCODE settings pending'}]).to_csv(OUT/'method_parameter_manifest.tsv',sep='\t',index=False)
    manifest={'protocol':'Standardized Benchmark Protocol v2 Stage 1','methods':list(H)+['MCODE'],'excluded_pending':['MCODE'],'reactome_release':'Reactome_2022','background':'scenario candidate PPI node universe','min_module_size':3,'max_module_size':100,'fdr_threshold':0.05,'support_rule':'module intersection pathway intersection OT >= 2','bootstrap_B':2000,'bootstrap_seed':42,'status':'completed'}; (OUT/'benchmark_protocol_v2_manifest.json').write_text(json.dumps(manifest,indent=2)); (OUT/'README.md').write_text('Stage 1 five-method standardized benchmark v2. MCODE pending reproducible Cytoscape rerun; historical output retained.\n')
    print(pd.DataFrame(summ)[['scenario','method','tested_modules','significant_pairs','supported_pairs','supported_fraction','wilson_low','wilson_high']].to_string(index=False))

if __name__=='__main__': main()
