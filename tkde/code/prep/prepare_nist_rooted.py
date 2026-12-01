"""Deterministic, auditable NIST curation under protocol_v1 (no fitted labels)."""
from pathlib import Path
import collections, hashlib, json, math, numpy as np
ROOT=Path(__import__('sys').argv[1]).resolve()
GASES={'carbon dioxide':('CO2',44.0095),'nitrogen':('N2',28.0134),'methane':('CH4',16.04246),'hydrogen':('H2',2.01588)}
def conversion(unit,mw):
    return {'mmol/g':1.,'mol/g':1000.,'mmol/kg':.001,'mg/g':1/mw,'g/g':1000/mw,'wt%':10/mw,'cm3(STP)/g':1/22.414,'ml(STP)/g':1/22.414}.get(unit)
def main():
    reasons=collections.Counter(); cats=collections.Counter(); gascounts=collections.Counter(); records=[]
    allfiles=sorted((ROOT/'data/nist_snapshot/Library').rglob('*.json'))
    for f in allfiles:
        j=json.loads(f.read_text())
        if 'isotherm_data' not in j:reasons['not_curve']+=1;continue
        if len(j.get('adsorbates',[]))!=1:reasons['not_single_gas']+=1;continue
        ads=j['adsorbates'][0];key=ads.get('name','').lower()
        if key not in GASES:reasons['other_gas']+=1;continue
        gas,mw=GASES[key]
        try:t=float(j.get('temperature'))
        except (ValueError,TypeError):reasons['invalid_T']+=1;continue
        if not 273<=t<=373:reasons['T_outside']+=1;continue
        cat=j.get('category','')
        if cat not in ['','exp']:reasons['not_exp_or_unspecified']+=1;continue
        fac=conversion(j.get('adsorptionUnits'),mw)
        if j.get('pressureUnits')!='bar' or fac is None:reasons['unit_ineligible']+=1;continue
        mat=j.get('adsorbent',{}).get('hashkey');doi=j.get('DOI','').strip().lower()
        if not mat or not doi:reasons['missing_identity']+=1;continue
        p=[];q=[];invalid=False
        for d in j['isotherm_data']:
            try:
                sp=d['species_data']
                if len(sp)!=1:invalid=True;break
                v=float(d['pressure']);w=float(sp[0]['adsorption'])*fac
                if not math.isfinite(v) or not math.isfinite(w) or v<0 or w<0:invalid=True;break
                if v==0:
                    if w!=0:invalid=True;break
                    continue
                if w<=0:invalid=True;break
                p.append(v);q.append(w)
            except (KeyError,ValueError,TypeError):invalid=True;break
        if invalid:reasons['invalid_points']+=1;continue
        if len(p)<6:reasons['too_few_points']+=1;continue
        if any(p[i]>p[i+1] for i in range(len(p)-1)):reasons['pressure_reversal']+=1;continue
        merged={};amb=False
        for v,w in zip(p,q):
            if v in merged and not math.isclose(merged[v],w,rel_tol=1e-12,abs_tol=1e-14):amb=True;break
            merged[v]=w
        if amb:reasons['duplicate_pressure_disagreement']+=1;continue
        if len(merged)<6:reasons['too_few_unique']+=1;continue
        p=sorted(merged);q=[merged[v] for v in p]
        rec={'id':j.get('filename',f.stem),'doi':doi,'material':mat,'material_name':j['adsorbent'].get('name',''),'temperature':t,'gas':gas,'category':cat or 'unspecified','source_path':str(f.relative_to(ROOT)),'source_sha256':hashlib.sha256(f.read_bytes()).hexdigest(),'source_units':j.get('adsorptionUnits'),'p':p,'q':q}
        records.append(rec);cats[cat or 'unspecified']+=1;gascounts[gas]+=1
    groups={}
    for r in records:
        key=(r['doi'],r['material'],r['temperature'],r['gas'])
        if key not in groups or (-len(r['p']),r['id'])<(-len(groups[key]['p']),groups[key]['id']):groups[key]=r
    chosen=sorted(groups.values(),key=lambda x:x['id']);idx={r['id']:i for i,r in enumerate(chosen)}
    pairs=[]
    for key,c in sorted(groups.items()):
        doi,mat,t,gas=key
        if gas!='CO2':continue
        for second in ['N2','CH4','H2']:
            r=groups.get((doi,mat,t,second))
            if r:
                pairid=c['id']+'__'+r['id'];partition=int(hashlib.sha256(doi.encode()).hexdigest()[:2],16)%5
                pairs.append({'id':pairid,'i':idx[c['id']],'j':idx[r['id']],'family':'CO2/'+second,'temperature':t,'doi':doi,'material':mat,'split':'train' if partition<3 else 'validation' if partition==3 else 'test','both_exp':c['category']=='exp' and r['category']=='exp'})
    dest=Path(__import__('sys').argv[2]);dest.mkdir(exist_ok=True)
    payload={'dataset':'NIST ISODB','snapshot_commit':'9e1ee472967d66ec7845e23c5d5b986eca5ff020','curves':chosen,'pairs':pairs,'units':{'pressure':'bar','loading':'mmol/g'}}
    out=dest/'nist.json';out.write_text(json.dumps(payload,separators=(',',':')))
    pool=collections.Counter((r['family'],r['temperature']) for r in pairs)
    summary={'input_json':len(allfiles),'retained_before_representative':len(records),'retained_representative_curves':len(chosen),'pair_count':len(pairs),'pair_sources':len(set(r['doi'] for r in pairs)),'pair_materials':len(set(r['material'] for r in pairs)),'eligible_workload_pools':{str(k):v for k,v in pool.items() if v>=20},'all_pools':{str(k):v for k,v in pool.items()},'categories_before_representative':dict(cats),'gas_counts_before_representative':dict(gascounts),'exclusions':dict(reasons),'output_sha256':hashlib.sha256(out.read_bytes()).hexdigest()}
    (dest/'nist_inventory.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
