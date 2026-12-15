"""Select a certified exact scalar coefficient minor from parallel rows."""
import gzip,hashlib,json,os,sys
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE));R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT']);H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
 from flint import nmod_mat
 from finite_field import sqrt_mod
 from high_ward_modular_left import FourSplitField
 cfg=read(HERE/'general-task.json');path=H/cfg['PlanRoot']/'parallel-minor-plan.json';plan=read(path);m=plan['Dimension'];rows=list(plan['PriorRows']);files=[]
 for label in cfg['ShardLabels']:
  root=H/(label+'-complete');receipt=read(root/'result.json');assert receipt['Passed'] and receipt['PlanSHA256']==sha(path)
  for i in receipt['Completed']:
   p=root/('probe-'+str(i).zfill(5)+'.json');d=read(p);assert d['Passed'];rows.append(d);files.append(dict(Path=str(p),SHA256=sha(p)))
 prime=plan['Prime'];field=FourSplitField(prime,sqrt_mod(2,prime),sqrt_mod(-1,prime));matrix=nmod_mat([[field.parse(q)[0] for q in row['Coefficients']] for row in rows],prime)
 red,rank=matrix.transpose().rref();assert rank<=m
 if rank<m:
  (S/'result.json').write_text(json.dumps(dict(Passed=True,Grade=plan['Grade'],Complete=False,Rank=rank,TargetRank=m,AdditionalProbesRequired=True)));return
 chosen=[next(j for j in range(len(rows)) if red[i,j]) for i in range(rank)];selected=[rows[i] for i in chosen]
 determinant=int(nmod_mat([[field.parse(q)[0] for q in row['Coefficients']] for row in selected],prime).det());assert determinant
 index=read(R/'full-generation-20261130/contact-repair-v2/assembled-gram-ward-index.json');case=next(c for c in index['Cases'] if c['Grade']==plan['Grade']);assert case['RealMoments']==m
 source=R/case['Path'];assert sha(source)==case['SHA256'];values=[[['0','0','0','0'] for j in range(m)] for loc in plan['Locations']]
 if case['Format']=='sparse-real-Gram-column-jsonl-gzip':
  with gzip.open(source,'rt') as stream:
   header=json.loads(next(stream));positions={tuple(loc):i for i,loc in enumerate(header['Locations'])};chosen_locations={positions[tuple(loc)]:i for i,loc in enumerate(plan['Locations'])}
   for line in stream:
    d=json.loads(line);j=d['Column']
    for location,q in d['Entries']:
     if location in chosen_locations:values[chosen_locations[location]][j]=q
 else:
  assert case['Format']=='low-weight-real-quantum-coefficients';d=read(source);g=d['Groups'][case['GroupIndex']];assert g['Grade']==plan['Grade']
  positions={tuple(d['OriginalEntryOrder'][entry]):j for j,entry in enumerate(g['LeadingEntryIndices'])}
  values=[[g['LeadingCoefficients'][j][positions[tuple(loc)]] for j in range(m)] for loc in plan['Locations']]
 result=dict(Passed=True,Grade=plan['Grade'],Dimension=m,CharacterDimension=m,InputHashes=plan['InputHashes'],
   InputFingerprint=hashlib.sha256(json.dumps(plan['InputHashes'],sort_keys=True).encode()).hexdigest(),
   SelectedOriginalEntries=plan['SelectedOriginalEntries'],CoefficientRows=[dict(Monomial=r['Monomial'],Coefficients=r['Coefficients']) for r in selected],
   SelectedEntryHermitianCoordinates=values,Prime=prime,Sqrt2Residue=field.root2,ImaginaryResidue=field.imaginary,
   NonzeroMinorDeterminant=determinant,NonzeroMinorProvesExactIndependence=True,CoordinateSolutionsStillRequireExactReplay=True,
   ExactNativeCoefficientRows=True,ReusedArchivedRows=plan['ExistingExactRowsReused'],AllArchivedRowsRetainedAsCandidates=True,
   RepairedLeadingCoordinateChartPath=str(source),RepairedLeadingCoordinateChartSHA256=case['SHA256'],ParallelProbeInputs=files,
   NoFloatingPointArithmetic=True,IncludedInPhysicalSDP=False)
 if plan.get('RankHoleExtensionProof'):
  result.update(RankHoleExtensionProof=plan['RankHoleExtensionProof'],PriorExactCoefficientInputs=plan['PriorExactCoefficientInputs'],ExtendedPlanSHA256=sha(path))
 if plan.get('DirectRepairedCaseOperators'):
  result.update(DirectRepairedCaseOperators=True,Operators=plan['Operators'],Locations=plan['Locations'],SourceCase=plan['SourceCase'])
 p=S/'minor.json';p.write_text(json.dumps(result,separators=(',',':')))
 (S/'result.json').write_text(json.dumps(dict(Passed=True,Complete=True,Grade=plan['Grade'],Dimension=m,MinorSHA256=sha(p),
   ExactArchivedRowsReused=plan['ExistingExactRowsReused'],ParallelProbeRows=len(rows)-plan['ExistingExactRowsReused'])))
if __name__=='__main__':main()
