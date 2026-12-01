"""R3 finite correctness repair; execute only with frozen root-runner bindings."""
from __future__ import annotations
import argparse,collections,hashlib,json,os,platform,sys,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
sys.path.insert(0,str(HERE/'src'))
from iast_engine import IASTEngine,_library
ARMS={
 'incumbent_continuation':('continuation',False,True),
 'cold_cap':('rank_cap',False,False),
 'indexed_cap':('indexed_cap',False,True),
 'lean_cap':('indexed_cap',False,True),
 'seed_cap':('indexed_cap',True,True),
 'seed_cap_warm':('indexed_warm',True,True),
 'seed_roots':('indexed_roots',True,True),
 'seed_first':('indexed_first',True,True),
 'seed_transport':('indexed_transport',True,True),
 'seed_transport_heap':('rank_bound',True,False)}
CRITICAL=['incumbent_continuation','lean_cap','seed_roots','seed_transport']
NEW_STATS={'cap_sufficient_rejected','history_needed_rejected','origin_solved_tests','origin_witness_tests','origin_mixed_tests','interval_samples','cap_fraction_width_sum','final_fraction_width_sum','cap_tail_rejected'}
PREFIXES=[1,8,16,32,64]
def plain(x):
 if isinstance(x,np.ndarray):return x.tolist()
 if isinstance(x,np.generic):return x.item()
 raise TypeError(type(x).__name__)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def save(p,x):Path(p).write_text(json.dumps(x,indent=2,default=plain)+'\n')
def write(f,x):f.write(json.dumps(x,default=plain,separators=(',',':'))+'\n');f.flush()
def read(p):return [json.loads(x) for x in Path(p).read_text().splitlines() if x]
def counters(r):return {q:v for q,v in r['stats'].items() if q!='seconds'}
def oldstats(r):return {q:v for q,v in counters(r).items() if q not in NEW_STATS}
def exact(a,b):
 return all(np.array_equal(a[x],b[x]) for x in ['pair_indices','scores','score_lower','score_upper']) and oldstats(a)==oldstats(b)
def reorder(base,inc):
 mask=np.ones(len(base),dtype=bool);mask[inc]=False
 return np.concatenate((inc,base[mask[base]]))
def prepare(data,dataset,n):
 family='CO2/CH4' if dataset=='nist' else 'CO2/N2'
 ids=[i for i,p in enumerate(data['pairs']) if p['family']==family and p['temperature']==298.]
 assert len(ids)==(353 if dataset=='nist' else 16010)
 if n!=len(ids):
  assert dataset=='crafted'
  indices=np.random.Generator(np.random.PCG64(9201701)).permutation(len(ids))[:n]
  ids=[ids[int(j)] for j in indices]
 # The full N=16010 scaling subset uses the same permuted order, below.
 pairs=np.array([[data['pairs'][i]['i'],data['pairs'][i]['j']] for i in ids],dtype=np.int64)
 keep=sorted(set(pairs.ravel()));m={v:j for j,v in enumerate(keep)}
 return ids,keep,[data['curves'][i] for i in keep],[[m[i],m[j]] for i,j in pairs]
def prepare_scaling(data,n):
 ids=[i for i,p in enumerate(data['pairs']) if p['family']=='CO2/N2' and p['temperature']==298.]
 order=np.random.Generator(np.random.PCG64(9201701)).permutation(len(ids))[:n]
 ids=[ids[int(j)] for j in order]
 pairs=np.array([[data['pairs'][i]['i'],data['pairs'][i]['j']] for i in ids],dtype=np.int64)
 keep=sorted(set(pairs.ravel()));m={v:j for j,v in enumerate(keep)}
 return ids,keep,[data['curves'][i] for i in keep],[[m[i],m[j]] for i,j in pairs]
def cases(phase):
 if phase=='mechanism':
  return [dict(dataset=d,profile=p,k=k,pool_size=353 if d=='nist' else 16010,arrival_seed=0,length=64) for d in ['nist','crafted'] for p in ['near','far'] for k in [1,50]]
 if phase=='scaling':
  return [dict(dataset='crafted',profile=p,k=k,pool_size=n,arrival_seed=0,length=32) for n in [256,1024,4096,16010] for p in ['near','far'] for k in [1,10,50,200]]
 return [dict(dataset=d,profile=p,k=k,pool_size=353 if d=='nist' else 16010,arrival_seed=s,length=16) for d in ['nist','crafted'] for p in ['small_iid','wide_iid'] for s in [31001,31002,31003] for k in [1,50]]
def workload(c):
 if c['arrival_seed']==0:
  # NIST complete source contains both fixed profiles; use it for all data pools.
  rows=read(ROOT/'transport/results/nist_full/workload.jsonl')
  row=next(r for r in rows if r['profile']==c['profile'] and r['k']==1)
  return [(q['P'],q['y']) for q in row['queries'][:c['length']]]
 z=np.random.Generator(np.random.PCG64(c['arrival_seed'])).standard_normal((c['length'],2))
 ap,ay=(.04,.06) if c['profile']=='small_iid' else (1.4,1.7)
 return [(float(.3*np.exp(ap*a)),float(1/(1+np.exp(-(np.log(.15/.85)+ay*b))))) for a,b in z]
def run(phase,out,cases_override=None,blocks=3,diagnostics=True):
 out=Path(out);out.mkdir(parents=True,exist_ok=False);started=time.perf_counter()
 cpu=min(os.sched_getaffinity(0));os.sched_setaffinity(0,{cpu})
 t=time.perf_counter();_library();load=time.perf_counter()-t
 save(out/'environment.json',{'python':sys.version,'numpy':np.__version__,'platform':platform.platform(),'cpu_affinity':[cpu],'native_sha256':sha(HERE/'src/_iast_engine.so'),'common_compile_load_seconds':load,'timing_diagnostics':False})
 names=['workload','references','gap_probes','queries','seeds','lifecycles','prefixes','diagnostic_queries','diagnostic_seeds','diagnostic_lifecycles']
 files={n:(out/(n+'.jsonl')).open('w') for n in names}
 campaign_cases=cases_override if cases_override is not None else cases(phase)
 arms=list(ARMS) if phase=='mechanism' else CRITICAL
 data_cache={};pool_cache={};failures=[];query_count=0;ref_count=0;diag_count=0
 for index,case in enumerate(campaign_cases):
  d=case['dataset'];n=case['pool_size'];poolkey=(d,n,phase=='scaling')
  if d not in data_cache:data_cache[d]=json.loads((ROOT/f'data/{d}.json').read_text())
  if poolkey not in pool_cache:
   pool_cache[poolkey]=prepare_scaling(data_cache[d],n) if phase=='scaling' else prepare(data_cache[d],d,n)
   ids,keep,curves,pairs=pool_cache[poolkey]
   save(out/f'selection_{d}_{n}.json',{'dataset':d,'global_pair_ids':ids,'global_curve_ids':keep,'pair_count':n,'curve_count':len(keep),'data_sha256':sha(ROOT/f'data/{d}.json'),'selection_order':'PCG64_9201701_prefix' if phase=='scaling' else 'source_order'})
  ids,keep,curves,pairs=pool_cache[poolkey];qs=workload(case)
  cid=f"{d}_{case['profile']}_s{case['arrival_seed']}_n{n}_k{case['k']}"
  ctx={**case,'phase':phase,'case_id':cid,'candidate_count':n};k=case['k']
  write(files['workload'],{**ctx,'queries':[dict(step=j,P=P,y=y) for j,(P,y) in enumerate(qs,1)]})
  refengine=IASTEngine(curves,pairs);refs=[]
  for j,(P,y) in enumerate(qs,1):
   r=refengine.query(P,y,k,'full',tol=1e-12);refs.append(r);ref_count+=1
   write(files['references'],{**ctx,'step':j,'P':P,'y':y,'ids':r['pair_indices'],'scores':r['scores'],'lower':r['score_lower'],'upper':r['score_upper'],'stats':r['stats']})
   if j in [1,len(qs)]:
    g=refengine.query(P,y,min(k+1,n),'full',tol=1e-12)
    scores=sorted(map(float,g['scores']),reverse=True)
    gap=scores[k-1]-scores[k] if len(scores)>k else None
    write(files['gap_probes'],{**ctx,'step':j,'P':P,'y':y,'k_plus_1_ids':g['pair_indices'],'k_plus_1_scores':g['scores'],'absolute_numerical_boundary_gap':gap,'normalized_gap':gap/max(1,abs(scores[k-1])) if gap is not None else None,'supported_count':r['stats']['supported'],'scope':'sorted numerical k+1 output; undefined if fewer than k+1 supported'})
  refengine.close();first_outputs={}
  for block in range(blocks+(1 if diagnostics else 0)):
   diagnostic=block==blocks
   sequence=arms[block%len(arms):]+arms[:block%len(arms)]
   if block%2:sequence=list(reversed(sequence))
   for position,arm in enumerate(sequence):
    method,seeded,incumbent=ARMS[arm]
    t0=time.perf_counter();engine=IASTEngine(curves,pairs,lean_cap=arm=='lean_cap');setup=time.perf_counter()-t0
    engine.set_diagnostics(diagnostic)
    if method.startswith('indexed_'):engine.prepare_cap_index()
    build=engine.build_stats.copy();anchor_bytes=engine.anchor_bytes
    engine.reset_anchors();engine.set_anchor_updates(True)
    t=time.perf_counter();seed=None;base=np.arange(n,dtype=np.int64)
    if seeded:
     seed=engine.query(.3,.15,n,'warm_full',tol=1e-12);base=reorder(base,seed['pair_indices'])
    seed_seconds=time.perf_counter()-t;previous=seed['pair_indices'][:k] if seeded and method.startswith('indexed_') else np.empty(0,dtype=np.int64);outputs=[];prefix_times={}
    for j,(P,y) in enumerate(qs,1):
     order=previous if method.startswith('indexed_') else (reorder(base,previous) if incumbent else None)
     r=engine.query(P,y,k,method,order=order,tol=1e-12);outputs.append(r);previous=r['pair_indices']
     if j in PREFIXES:prefix_times[j]=time.perf_counter()-t0
    observed=time.perf_counter()-t0
    # Inventory collection is explicitly outside the complete paid prefix clock.
    inventory=engine.anchor_inventory();index_bytes=engine.index_bytes;owned_bytes=engine.owned_bytes()
    t=time.perf_counter();engine.close();teardown=time.perf_counter()-t
    cx={**ctx,'block':block if not diagnostic else -1,'position':position,'arm':arm,'method':method,'seeded':seeded,'incumbent_order':incumbent,'diagnostics':diagnostic}
    if seed is not None:write(files['diagnostic_seeds' if diagnostic else 'seeds'],{**cx,'P':.3,'y':.15,'ids':seed['pair_indices'],'scores':seed['scores'],'stats':seed['stats'],'seed_seconds':None if diagnostic else seed_seconds})
    count=collections.Counter(counters(seed)) if seed else collections.Counter();errors=0
    for j,(r,ref) in enumerate(zip(outputs,refs),1):
     eq=bool(np.array_equal(r['pair_indices'],ref['pair_indices']));close=bool(len(r['scores'])==len(ref['scores']) and np.allclose(r['scores'],ref['scores'],rtol=1e-8,atol=1e-10))
     diag_equal=exact(r,first_outputs[arm][j-1]) if diagnostic else True
     if not(eq and close and diag_equal):
      errors+=1;failures.append({**cx,'step':j,'ids_equal':eq,'scores_close':close,'diagnostic_matches_measured':diag_equal})
     count.update(counters(r))
     write(files['diagnostic_queries' if diagnostic else 'queries'],{**cx,'step':j,'P':qs[j-1][0],'y':qs[j-1][1],'ids':r['pair_indices'],'scores':r['scores'],'lower':r['score_lower'],'upper':r['score_upper'],'stats':r['stats'],'query_wall_seconds':None if diagnostic else r['wall_seconds'],'ids_equal':eq,'scores_close':close,'diagnostic_matches_measured':diag_equal})
     if diagnostic:diag_count+=1
     else:query_count+=1
     if j in prefix_times and not diagnostic:
      write(files['prefixes'],{**cx,'length':j,'observed_prefix_seconds':prefix_times[j],'paid_prefix_seconds':prefix_times[j]+teardown,'setup_seconds':setup,'seed_seconds':seed_seconds,'teardown_seconds':teardown,'stats_including_seed':dict(count),'setup_inverse_probes':build['inverse_probes'],'total_pi_probes_including_setup':count['pi_probes']+build['inverse_probes'],'errors':errors})
    if block==0:first_outputs[arm]=outputs
    write(files['diagnostic_lifecycles' if diagnostic else 'lifecycles'],{**cx,'queries':len(outputs),'total_paid_seconds':None if diagnostic else observed+teardown,'setup_seconds':None if diagnostic else setup,'seed_seconds':None if diagnostic else seed_seconds,'teardown_seconds':None if diagnostic else teardown,'build':build,'anchor_bytes':anchor_bytes,'index_bytes':index_bytes,'anchor_inventory':inventory,'owned_bytes':owned_bytes,'stats_including_seed':dict(count),'errors':errors})
  print(json.dumps({'phase':phase,'case_id':cid,'elapsed':time.perf_counter()-started,'failures':len(failures)}),flush=True)
 for f in files.values():f.close()
 summary={'phase':phase,'complete':True,'status':'PASS' if not failures else 'FAIL','elapsed_seconds':time.perf_counter()-started,'cases':len(campaign_cases),'arms':arms,'blocks':blocks,'measured_query_outputs':query_count,'reference_queries':ref_count,'diagnostic_query_outputs':diag_count,'failures':failures,'outputs':{p.name:sha(p) for p in out.glob('*') if p.is_file()}}
 save(out/'summary.json',summary)
 if failures:raise RuntimeError(f'{len(failures)} output failures')
 return summary
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--phase',choices=['mechanism','scaling','arrival'],required=True);ap.add_argument('--out',required=True);a=ap.parse_args();run(a.phase,ROOT/a.out)
