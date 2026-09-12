"""Build reference set C: DIRECT disease-specific + somatic-driver-retained OT references.
Frozen construction rule (defined before viewing benchmark results):
  - associatedTargets(enableIndirect:false)  -> DIRECT associations only (no ontology propagation)
  - qualifying whitelist (non-literature/pathway/expression/animal-model high-confidence):
      germline/clinical: gwasCredibleSets, geneBurden, eva, genomicsEngland, gene2Phenotype,
                         uniprotVariants, orphanet, clingen
      somatic driver:    cancerGeneCensus, intogen, evaSomatic, cancerBiomarkers
  - include gene iff >=1 qualifying datasource score>0 in the DIRECT association data.
  DIRECT evidence makes somatic-driver support disease-attributable (no pan-cancer propagation).
"""
import json, urllib.request, urllib.error, time, os
API="https://api.platform.opentargets.org/api/v4/graphql"
OUT=os.path.dirname(os.path.abspath(__file__))+"/direct_reference"
os.makedirs(OUT,exist_ok=True)

GERMLINE_CLINICAL={'gwasCredibleSets','geneBurden','eva','genomicsEngland','gene2Phenotype','uniprotVariants','orphanet','clingen'}
SOMATIC={'cancerGeneCensus','intogen','evaSomatic','cancerBiomarkers'}
QUALIFYING=GERMLINE_CLINICAL|SOMATIC
LITERATURE={'europepmc','uniprot_literature','uniprotLiterature'}

DISEASES={"HCC":"MONDO_0007256","Cirrhosis":"MONDO_0005155",
 "colorectal_adenoma":"MONDO_0005484","colorectal_adenocarcinoma":"MONDO_0005008",
 "melanocytic_nevus":"MONDO_0005073","melanoma":"MONDO_0005012"}

def gql(q,v):
    data=json.dumps({"query":q,"variables":v}).encode()
    req=urllib.request.Request(API,data=data,headers={"Content-Type":"application/json"})
    for _ in range(4):
        try: return json.load(urllib.request.urlopen(req,timeout=120))
        except urllib.error.HTTPError as e:
            b=e.read().decode()[:300]
            if e.code in (429,500,502,503): time.sleep(3); continue
            raise RuntimeError(f"HTTP {e.code}: {b}")
    raise RuntimeError("retries exhausted")

Q='''query($id:String!,$idx:Int!,$size:Int!){ disease(efoId:$id){ id name
 associatedTargets(enableIndirect:false, page:{index:$idx,size:$size}){
  count rows{ target{approvedSymbol} datasourceScores{ id score } } } } }'''

def fetch(did):
    idx=0; size=500; rows=[]; name=None; total=None
    while True:
        r=gql(Q,{"id":did,"idx":idx,"size":size})
        d=r["data"]["disease"]; name=d["name"]; at=d["associatedTargets"]
        total=at["count"]; rows+=at["rows"]
        if len(rows)>=total or not at["rows"]: break
        idx+=1
    return name,total,rows

def build():
    refs={}; audit_rows=[]
    for label,did in DISEASES.items():
        name,total,rows=fetch(did)
        genes={}
        for row in rows:
            g=row["target"]["approvedSymbol"].strip().upper()
            ds={s["id"]:s["score"] for s in row["datasourceScores"] if s["score"] and s["score"]>0}
            qual=[s for s in ds if s in QUALIFYING]
            if qual:
                genes[g]={"qualifying":qual,
                          "germline_clinical":[s for s in qual if s in GERMLINE_CLINICAL],
                          "somatic":[s for s in qual if s in SOMATIC],
                          "literature":[s for s in ds if s in LITERATURE]}
        refs[label]=genes
        print(f"{label:26s} {did} '{name}'  direct_targets={total}  qualifying_genes={len(genes)}")
        json.dump({g:v for g,v in genes.items()}, open(f"{OUT}/ref_C_{label}.json","w"))
        audit_rows.append({"reference":label,"disease_id":did,"disease_name":name,"ot_release":"26.06",
            "direct_target_rows":total,"reference_gene_count":len(genes),
            "somatic_driver_genes":sum(1 for v in genes.values() if v["somatic"]),
            "germline_clinical_genes":sum(1 for v in genes.values() if v["germline_clinical"]),
            "only_somatic":sum(1 for v in genes.values() if v["somatic"] and not v["germline_clinical"]),
            "only_germline_clinical":sum(1 for v in genes.values() if v["germline_clinical"] and not v["somatic"]),
            "has_literature_too":sum(1 for v in genes.values() if v["literature"]) })
    import csv
    with open(f"{OUT}/ref_C_build_audit.tsv","w",newline="") as fh:
        w=csv.DictWriter(fh,fieldnames=list(audit_rows[0]),delimiter="\t"); w.writeheader(); w.writerows(audit_rows)
    return refs

if __name__=="__main__":
    build()
