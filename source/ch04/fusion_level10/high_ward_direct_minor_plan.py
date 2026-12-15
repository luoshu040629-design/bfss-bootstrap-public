"""Build a missing probe plan directly from the existing repaired Gram case."""
import gzip,hashlib,json,os,random,sys
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE));R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT']);H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
def read(p):return json.loads(Path(p).read_text())
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(1024**2),b''):h.update(b)
 return h.hexdigest()
def main():
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
 from flint import nmod_mat
 from finite_field import sqrt_mod
 from high_ward_modular_left import FourSplitField
 from high_ward_frozen_sources import load_frozen_q_sources
 from high_ward_coefficient_oracle import CoefficientOracle
 from high_ward_general_gram import GramTransport
 from high_ward_probe_cost import split_cost
 cfg=read(HERE/'general-task.json');grade=cfg['Grade'];assert grade==[4,0,4]
 case=next(c for c in read(R/'full-generation-20261130/contact-repair-v2/assembled-gram-ward-index.json')['Cases'] if c['Grade']==grade)
 source=R/case['Path'];assert sha(source)==case['SHA256'] and case['Format']=='sparse-real-Gram-column-jsonl-gzip';m=case['RealMoments'];assert m==1043
 prime=1000033;field=FourSplitField(prime,sqrt_mod(2,prime),sqrt_mod(-1,prime))
 with gzip.open(source,'rt') as stream:
  head=json.loads(next(stream));locations=head['Locations'];assert 8*m*len(locations)<8*1024**3
  matrix=nmod_mat(m,len(locations),prime)
  for line in stream:
   c=json.loads(line)
   for location,q in c['Entries']:matrix[c['Column'],location]=field.parse(q)[0]
 reduced,rank=matrix.rref();assert rank==m,('Repaired case is not complex-linearly full rank; retain missing directions',rank,m)
 chosen=[next(j for j in range(len(locations)) if int(reduced[i,j])) for i in range(rank)];del matrix,reduced
 k=load_frozen_q_sources(str(R),json.dumps(read(HERE/'frozen-source-hashes.json'),sort_keys=True))
 from source.ch04.full_color_rotation import ward as W
 E=GramTransport(k,W,CoefficientOracle(k,W));operators=[];selected_locations=[]
 for j in chosen:
  bi,li,ri=locations[j];b=E.blocks[bi];l,r=b['Rows'][li],b['Rows'][ri]
  assert tuple(x+y for x,y in zip(E.sym.sector(l['SectorID'])['Grade'],E.sym.sector(r['SectorID'])['Grade']))==tuple(grade)
  operators.append(dict(Block={key:b[key] for key in ['Color','Spin','RepresentationDimension']},Left=l,Right=r));selected_locations.append([bi,li,ri])
 rng=random.Random(920261211);seen=set();probes=[];attempt=0;target=2*m+128;pool_target=3*target
 while len(probes)<pool_target:
  assert attempt<1000*pool_target,'Direct probe sampling exhausted'
  op=operators[attempt%m];attempt+=1;l,r=op['Left'],op['Right'];sid=r['SectorID'] if l['SectorID']=='vacuum' else l['SectorID']
  metric=E.sym.sector(sid)['OutputComponentMetricFactors'];ci=rng.randrange(len(metric['Color']));si=rng.randrange(len(metric['Spin']))
  def sample(row):return ((),(),()) if row['SectorID']=='vacuum' else E.local_projection.sample(row['SectorID'],row['SectorRow'],ci,si,rng)
  lm,rm=sample(l),sample(r)
  if lm is None or rm is None:continue
  lm=E.oracle.dagger_preimage(lm)[0]
  if set(lm[2])&set(rm[2]):continue
  mon=tuple(tuple(sorted(a+b)) for a,b in zip(lm,rm))
  if mon in seen:continue
  assert tuple(map(len,mon))==tuple(grade) and not any(E.oracle.weight(mon));seen.add(mon);probes.append(list(map(list,mon)))
  if len(probes)%64==0:(S/'progress.json').write_text(json.dumps(dict(Stage='direct-existing-case-low-cost-probe-plan',Completed=len(probes),Total=pool_target)))
 probes.sort(key=lambda mon:(split_cost(mon),mon))
 data=dict(Passed=True,Grade=grade,Dimension=m,SelectedOriginalEntries=chosen,Operators=operators,Locations=selected_locations,
  Probes=probes[:target],ReservedHigherCostProbes=probes[target:],PriorRows=[],Prime=prime,
  InputHashes=dict(DirectRepairedGramCase=case['SHA256'],GramPlan=sha(R/'gram-contraction-plan.json'),RowGaugeIndex=sha(R/'rational-gauge-v2-index.json')),
  ExistingExactRowsReused=0,DirectRepairedCaseOperators=True,SourceCase=case,
  RepairedCaseEntrySelectionRank=m,NoGramOrInvariantReconstruction=True,NoInvariantBasisColumnDropped=True)
 p=S/'parallel-minor-plan.json';p.write_text(json.dumps(data,separators=(',',':')))
 (S/'result.json').write_text(json.dumps(dict(Passed=True,Grade=grade,Dimension=m,NewProbes=target,PlanSHA256=sha(p),DirectRepairedCaseOperators=True)))
if __name__=='__main__':main()
