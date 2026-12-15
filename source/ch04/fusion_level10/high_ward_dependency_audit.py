"""Audit full cached Gram charts against stalled selected operator charts."""
import gzip,hashlib,json,os,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
def read(p):return json.loads(Path(p).read_text())
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(1024**2),b''):h.update(b)
 return h.hexdigest()
def save(name,d):
 p=S/name;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def main():
 start=time.monotonic();sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
 from flint import nmod_mat
 from finite_field import sqrt_mod
 from high_ward_modular_left import FourSplitField
 from high_ward_crt_projection import split_primes
 index=read(R/'full-generation-20261130/contact-repair-v2/assembled-gram-ward-index.json');results=[]
 for grade in [[10,0,0],[6,2,0]]:
  tag='-'.join(map(str,grade));pp=H/('general-fast-minor-'+tag+'-plan-v1-complete/parallel-minor-plan.json');plan=read(pp);m=plan['Dimension']
  case=next(c for c in index['Cases'] if c['Grade']==grade);source=R/case['Path'];assert sha(source)==case['SHA256'];assert case['RealMoments']==m
  if case['Format']=='sparse-real-Gram-column-jsonl-gzip':
   with gzip.open(source,'rt') as f:
    header=json.loads(next(f));locations=header['Locations'];columns=[json.loads(line) for line in f]
  else:
   assert case['Format']=='low-weight-real-quantum-coefficients';d=read(source);g=d['Groups'][case['GroupIndex']];assert g['Grade']==grade
   locations=[d['OriginalEntryOrder'][entry] for entry in g['LeadingEntryIndices']]
   columns=[dict(Column=j,Entries=[[i,q] for i,q in enumerate(col) if any(x!='0' for x in q)]) for j,col in enumerate(g['LeadingCoefficients'])]
  positions={tuple(loc):j for j,loc in enumerate(locations)};selected=[positions[tuple(loc)] for loc in plan['Locations']]
  trials=[];replacement=None
  for prime in [1000033,next(split_primes())]:
   field=FourSplitField(prime,sqrt_mod(2,prime),sqrt_mod(-1,prime));matrix=nmod_mat(m,len(locations),prime)
   for col in columns:
    for location,q in col['Entries']:matrix[col['Column'],location]=field.parse(q)[0]
   red,rank=matrix.rref();chart=nmod_mat([[int(matrix[i,j]) for j in selected] for i in range(m)],prime);oldred,oldrank=chart.rref()
   chosen=[next(j for j in range(len(locations)) if int(red[i,j])) for i in range(rank)]
   oldind=[next(j for j in range(len(selected)) if int(oldred[i,j])) for i in range(oldrank)]
   added=[];span=[selected[j] for j in oldind];current=oldrank
   for j in chosen:
    if current==rank:break
    trial=nmod_mat([[int(matrix[i,k]) for k in span+[j]] for i in range(m)],prime);_,nr=trial.rref()
    if nr>current:span.append(j);added.append(j);current=nr
   trials.append(dict(Prime=prime,FullCachedChartRank=rank,OldSelectedOperatorRank=oldrank,DuplicateOldLocations=m-len(set(selected))))
   assert current==rank
   if rank==m:
    replacement=dict(OldIndependentOperatorIndices=oldind,AddedLocations=[locations[j] for j in added],Locations=[plan['Locations'][j] for j in oldind]+[locations[j] for j in added])
   save('progress.json',dict(Stage='auditing-cached-operator-chart-rank',Grade=grade,Trials=trials,Seconds=time.monotonic()-start))
  item=dict(Grade=grade,Dimension=m,SourceCase=case,PriorPlanPath=str(pp),PriorPlanSHA256=sha(pp),PrimeTrials=trials,
   FullCachedChartComplete=all(t['FullCachedChartRank']==m for t in trials),Replacement=replacement,NoCoordinateRemoved=True)
  save('audit-'+tag+'.json',item);results.append(item)
 save('result.json',dict(Passed=True,Audits=results,Seconds=time.monotonic()-start,NoScientificDataChanged=True))
if __name__=='__main__':main()
