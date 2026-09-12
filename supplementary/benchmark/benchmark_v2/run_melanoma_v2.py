# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get(
    'KMAD_PROJECT_ROOT',
    _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import hypergeom

ROOT = Path(PROJECT_ROOT)
OUT = ROOT / 'multi-disease/melanoma/six_method_benchmark_v2'
OUT.mkdir(parents=True, exist_ok=True)
PPI = ROOT / 'multi-disease/melanoma/ppi/GSE3189_candidate_ppi_edges_score700.tsv'
KMAD = ROOT / 'runs/melanocytic_nevus_melanoma_nevus_to_melanoma_progression_20260829_133601/MAgent_output/multi_resolution_module_summary.csv'
BASE = ROOT / 'bib-kmad/benchmark-v2/scenarios/melanocytic_nevus_melanoma'
MCODE = ROOT / 'multi-disease/melanoma/mcode-module'
OT = {'melanocytic_nevus': ROOT / 'multi-disease/melanoma/melanocytic nevus.tsv', 'melanoma': ROOT / 'multi-disease/melanoma/cutaneous melanoma.tsv'}
WHITE = {'gwasCredibleSets','geneBurden','eva','genomicsEngland','gene2Phenotype','uniprotVariants','orphanet','clingen','cancerGeneCensus','intogen','evaSomatic','cancerBiomarkers'}

def modules_csv(path):
    d = pd.read_csv(path); d.columns = [str(x).strip() for x in d.columns]
    if 'Resolution' in d: d = d[np.isclose(pd.to_numeric(d.Resolution, errors='coerce'), 1.5)]
    return [{'module_id': str(r['Module']), 'genes': sorted(set(str(r['Genes']).split(';')))} for _, r in d.iterrows()]

def mcode_modules(path):
    out=[]
    for f in sorted(Path(path).glob('module*.csv')):
        d=pd.read_csv(f); d.columns=[str(x).replace('\ufeff','').strip() for x in d.columns]
        col = 'shared name' if 'shared name' in d.columns else next(x for x in d.columns if x.lower() in {'name','gene','gene_symbol'})
        out.append({'module_id': f.stem, 'genes': sorted(set(str(x).strip().upper() for x in d[col] if str(x).strip() not in {'','nan'}))})
    return out

def kmad_modules(path):
    d=pd.read_csv(path); d.columns=[str(x).strip() for x in d.columns]
    return [{'module_id': str(r['Module']), 'genes': sorted(set(str(r['Genes']).split(';')))} for _, r in d.iterrows()]

def gene_universe(path):
    d=pd.read_csv(path, sep='\t'); d.columns=[str(x).strip() for x in d.columns]
    a=next(x for x in d.columns if x.lower()=='gene1'); b=next(x for x in d.columns if x.lower()=='gene2')
    return {str(x).strip().upper() for x in pd.concat([d[a],d[b]])}

def ot_genes(path):
    d=pd.read_csv(path, sep='\t'); d.columns=[str(x).strip() for x in d.columns]
    out=set()
    for _,r in d.iterrows():
        for c in WHITE:
            if c in d.columns:
                try:
                    if str(r[c]) not in {'No data','nan','NaN','None',''} and float(r[c])>0: out.add(str(r['symbol']).strip().upper()); break
                except ValueError: pass
    return out, len(d)

def gmt(path):
    return [(z[0], set(x.strip().upper() for x in z[2:])) for z in (x.rstrip().split(chr(9)) for x in open(path, encoding="utf-8")) if len(z)>=3]

def bh(x):
    x=np.asarray(x,float); o=np.argsort(x); q=np.empty(len(x)); q[o]=np.minimum.accumulate((x[o]*len(x)/np.arange(1,len(x)+1))[::-1])[::-1]; return q

def wilson(k,n):
    if not n: return np.nan,np.nan
    z=1.959963984540054; p=k/n; den=1+z*z/n; c=(p+z*z/(2*n))/den; h=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/den; return c-h,c+h

def main():
    bg=gene_universe(PPI)
    methods={"K-MAD":kmad_modules(KMAD),"PPI-Leiden":modules_csv(BASE / "ppi_leiden/all_modules.csv"),"Louvain":modules_csv(BASE / "louvain/all_modules.csv"),"MCL":modules_csv(BASE / "mcl/all_modules.csv"),"ClusterONE":modules_csv(BASE / "clusterone/all_modules.csv"),"MCODE":mcode_modules(MCODE)}
    refs={}; audit=[]
    for name,path in OT.items(): refs[name],raw=ot_genes(path); audit.append({'reference':name,'raw_rows':raw,'highconf_genes':len(refs[name]),'ppi_background_genes':len(bg),'OT_in_background':len(refs[name]&bg)})
    pathways=gmt(ROOT/'KMAP_multiagent/resources/enrichment_db/Reactome_2022.gmt'); rows=[]; membership=[]
    for method,mods in methods.items():
        for mod in mods:
            gs={x.strip().upper() for x in mod['genes']}&bg
            membership += [{'method':method,'module_id':mod['module_id'],'gene_symbol':x,'module_size':len(gs)} for x in sorted(gs)]
            if not 3<=len(gs)<=100: continue
            for term,pw in pathways:
                ov=gs&pw
                if ov:
                    p=float(hypergeom.sf(len(ov)-1,len(bg),len(pw&bg),len(gs)))
                    rows.append({'method':method,'module_id':mod['module_id'],'Reactome_term':term,'p_value':p,'module_overlap_genes':';'.join(sorted(ov))})
    A=pd.DataFrame(rows); A['FDR']=A.groupby('method').p_value.transform(lambda x:bh(x.values)); A['significant']=A.FDR<0.05
    summaries=[]; boot=[]
    for method,mods in methods.items():
        valid=[(str(m['module_id']),{x.strip().upper() for x in m['genes']}&bg) for m in mods if 3<=len({x.strip().upper() for x in m['genes']}&bg)<=100]
        for ref,disgenes in refs.items():
            x=A[A.method==method].copy(); x['OT_disease_genes']=x.module_overlap_genes.apply(lambda z:';'.join(sorted(set(z.split(';'))&disgenes))); x['n_disease_genes']=x.OT_disease_genes.apply(lambda z:len(set(z.split(';'))-{''})); x['disease_supported']=x.significant&(x.n_disease_genes>=2)
            A.loc[x.index,'OT_reference']=ref; A.loc[x.index,'OT_disease_genes']=x.OT_disease_genes; A.loc[x.index,'n_disease_genes']=x.n_disease_genes; A.loc[x.index,'disease_supported']=x.disease_supported
            sig=x[x.significant]; k=int(x.disease_supported.sum()); n=len(sig); lo,hi=wilson(k,n)
            sums=sig.groupby('module_id').disease_supported.agg(['sum','count']).reindex([z[0] for z in valid],fill_value=0).values; rng=np.random.RandomState(42); vals=[]
            for _ in range(2000):
                ix=rng.randint(0,len(valid),size=len(valid)) if valid else []; den=sums[ix,1].sum() if len(ix) else 0; vals.append(sums[ix,0].sum()/den if den else np.nan)
            vals=np.asarray(vals); vals=vals[np.isfinite(vals)]
            summaries.append({'reference':ref,'method':method,'module_count':len(valid),'significant_pairs':n,'supported_pairs':k,'supported_fraction':k/n if n else np.nan,'wilson_low':lo,'wilson_high':hi,'bootstrap_low':np.percentile(vals,2.5) if len(vals) else np.nan,'bootstrap_high':np.percentile(vals,97.5) if len(vals) else np.nan,'unique_significant_pathways':sig.Reactome_term.nunique(),'unique_supported_pathways':sig.loc[sig.disease_supported,'Reactome_term'].nunique(),'modules_with_supported_pathway':sig.loc[sig.disease_supported,'module_id'].nunique(),'OT_genes_recovered':len(set(';'.join(sig.loc[sig.disease_supported,'OT_disease_genes']).split(';'))-{''})})
    pd.DataFrame(audit).to_csv(OUT/'opentarget_reference_audit.tsv',sep='\t',index=False); pd.DataFrame(membership).to_csv(OUT/'all_method_module_membership.tsv',sep='\t',index=False); A.to_csv(OUT/'all_module_reactome_associations.tsv',sep='\t',index=False); pd.DataFrame(summaries).to_csv(OUT/'benchmark_primary_summary.tsv',sep='\t',index=False)
    pd.DataFrame([{'method':m,'module_count':len(v),'unique_genes':len(set(x for z in v for x in z['genes']))} for m,v in methods.items()]).to_csv(OUT/'method_module_summary.tsv',sep='\t',index=False)
    manifest={'protocol':'Standardized Benchmark Protocol v2','methods':list(methods),'reactome':'Reactome_2022','background':str(PPI),'background_genes':len(bg),'fdr':0.05,'min_module_size':3,'support_rule':'module ∩ Reactome ∩ Open Targets >= 2','bootstrap_B':2000,'bootstrap_seed':42,'keywords':['melanocytic nevus','melanoma','nevus to melanoma progression'],'kmad_run':PROJECT_ROOT + '/runs/melanocytic_nevus_melanoma_nevus_to_melanoma_progression_20260829_133601'}
    (OUT/"benchmark_run_manifest.json").write_text(json.dumps(manifest,indent=2)); (OUT/"README.md").write_text("GSE3189 nevus to melanoma six-method Standardized Benchmark Protocol v2. MCODE membership is read from manual module CSV files; overlapping membership is preserved.")

if __name__=='__main__': main()
