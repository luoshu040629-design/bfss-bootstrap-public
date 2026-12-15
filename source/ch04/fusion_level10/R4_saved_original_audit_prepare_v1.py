"""Bind captured raw/Gram states to the exact physical double-trace objective."""
import copy,gzip,json
from fractions import Fraction
from pathlib import Path
from flint import fmpq as F,fmpq_mat as M,arb,ctx
from K_original_capture_audit_prepare_v1 import H,read,save,sha,common as k_common
from high_ward_gram_entry_chart_v1 import transform_rows
ROOT=H/'R4-saved-capture-original-audit-20261215-v1';N=H/'R4-remaining-range-v1/native-solve-v1';KEYS=['0.375-lower','1.350-lower','1.350-upper','0.370-upper','1.300-lower','1.300-upper','0.360-upper','1.250-upper','0.370-lower','1.250-lower']
K=N
def common():
 path=ROOT/'common.json';data=k_common()
 if path.is_file():assert read(path)==data
 else:save(path,data)
 return data
def prepare_case(key,shared):
 key=Path(key).name
 target=ROOT/'cases'/(key+'.json')
 if target.is_file():return read(target)
 case=N/'cases'/key;rec=read(case/'submission.json');ready=case/'R4-audit-capture-ready.json';terminal=case/'terminal-result.json'
 if ready.is_file():
  gate=read(ready);snapshotpath=Path(gate['CaptureManifest']);assert gate['ReadyForOriginalCoordinateAudit'] and sha(snapshotpath)==gate['CaptureManifestSHA256'];snapshot=read(snapshotpath);assert snapshot['AllFullBinaryShardsSHA256Verified'] and snapshot['All348XYAndGlobalXContainedInSavedBinary'];kind='binary';groups={g:dict(Source=v) for g,v in snapshot['Sources'].items()}
 elif terminal.is_file() and read(terminal).get('ReadyForOriginalCoordinateAudit'):
  snapshotpath=terminal;snapshot=read(terminal);assert snapshot['AllMembersSHA256Verified'];kind='terminal';groups={}
  for r in snapshot['MatrixSources']:groups.setdefault(str(r['Node']),dict(Sources=[]))['Sources'].append(r)
  for g,item in groups.items():receipt=next(r for r in snapshot['NodeReceipts'] if str(r['Node'])==g);item.update(Archive=receipt['Archive'],ArchiveSHA256=receipt['ArchiveSHA256'])
 else:return None
 native=Path(rec['NativeManifest']);assert sha(native)==rec['NativeManifestSHA256'];m=read(native)['Points'][rec['Point']];assert m['Variables']==488 and m['Blocks']==348 and m['PrecisionBits']==512 and m['Observable']=='R4' and m['KRemainsFree'] and m['NoAdditionalKEqualityImposed'];assert snapshot['NativeManifestSHA256']==rec['NativeManifestSHA256'];assert Fraction(m['FixedR2'])==27*Fraction(m['PointExactX2']);gram=bool(m.get('CoordinateChart'));sign=m['PhysicalObjectiveSign'];assert sign in [1,-1];symbolicpath=H/'full-raw-chart-v1-complete/objective-R4-symbolic.json';symbolic=read(symbolicpath);assert symbolic['ExactPhysicalObjectivePreserved'] and symbolic['RadiusIsPhysicalR2'];raw={}
 for k,pair in symbolic['Coefficients']:
  factor=F(sign)
  if k==489:k=0;factor*=F(m['FixedR2'])
  old=raw.get(k,(F(0),F(0)));raw[k]=tuple(a+F(b)*factor for a,b in zip(old,pair))
 raw={k:q for k,q in raw.items() if any(q)};rawplan=None
 if gram:
  assert m['CoordinateChartSHA256']==shared['CoordinateChartSHA256'] and sha(m['CoordinateChart'])==shared['CoordinateChartSHA256'];chart=json.loads(gzip.decompress(Path(m['CoordinateChart']).read_bytes()));chart.update(RationalMatrix=M([[F(v) for v in row] for row in chart['RationalMatrix']]),RationalInverse=M([[F(v) for v in row] for row in chart['RationalInverse']]));expected=transform_rows(chart,[raw],[tuple(F(v) for v in q) for q in chart['AnchorOriginalQ']],chart['EntryPowersTwo'],F,M)[0]
 else:
  assert sha(m['GlobalScalingPlanPath'])==m['GlobalScalingPlanSHA256'];rawplan=read(m['GlobalScalingPlanPath']);p=rawplan['Points'][rec['Point']];expected={k:tuple(v*F(2)**p['VariablePowersTwo'][k] for v in q) for k,q in raw.items()}
 assert sha(m['ExactObjectivePath'])==m['ExactObjectiveSHA256'];compiled={k:tuple(F(v) for v in pair) for k,pair in read(m['ExactObjectivePath'])['Coefficients'] if any(F(v) for v in pair)};assert expected==compiled,'Wrong R4 sign, radius, variable powers or inverse chart';constants={};native_indices={};rows_by_physical={}
 for bi,b in shared['Blocks'].items():
  bi=int(bi);nb=b['NativeBlock'] if gram else dict(rawplan['Points'][rec['Point']]['PhysicalToNativeBlock'])[bi]-1;assert m['Orders'][nb]==b['Order'];native_indices[nb]=bi
  if gram:
   assert m['RowsByPhysicalBlock'][str(bi)]==b['Rows'];rows_by_physical[bi]=b['Rows'];records=m['RechartedExactConstantPencils'][str(bi)];constants[bi]=records;fragments=m['Cones'][str(nb)]['Points'][rec['Point']];assert all(p['NativeVariablesSHA256'] in {f['SHA256'] for f in fragments} for p in b['Parts'])
   for r in records:binding=shared['ConstantNativeBindings'][str(bi)+'-'+str(r['Part'])][rec['Point']];assert r['SHA256']==binding['ExactSHA256'] and binding['NativeSHA256'] in {f['SHA256'] for f in fragments}
  else:
   p=rawplan['Points'][rec['Point']];block=p['Blocks'][bi];assert block['Passed'] and block['Order']==b['Order'] and dict(p['PhysicalToNativeBlock'])[bi]-1==nb;rows_by_physical[bi]=block['RowPowersTwo'];assert len(rows_by_physical[bi])==block['Order'];assert block['KernelProofSHA256']==b['Kernel']['AnchorKernelSHA256'][0] and rawplan['ChartSHA256']==b['Kernel']['RawChartSHA256'];assert all(block['ExactParts'][r['Part']]['SHA256']==r['SHA256'] for r in m['OriginalExactPencils'][str(bi)])
 coverage=[]
 for g,item in groups.items():
  if kind=='binary':proof=read(Path(item['Source']['Directory'])/'result.json');assert proof['Passed'] and proof['InputManifestSHA256']==rec['NativeManifestSHA256'];item['NativeBlocks']=proof['Blocks']
  else:item['NativeBlocks']=sorted({r['Block'] for r in item['Sources']})
  coverage+=item['NativeBlocks']
 assert sorted(coverage)==list(range(348));cfg=dict(Passed=True,Key=key,Point=rec['Point'],Sense=rec['Sense'],PhysicalObjectiveSign=sign,PointExactX2=m['PointExactX2'],FixedR2=m['FixedR2'],NativeManifest=str(native),NativeManifestSHA256=rec['NativeManifestSHA256'],SnapshotKind=kind,SnapshotManifest=str(snapshotpath),SnapshotManifestSHA256=sha(snapshotpath),CommonSHA256=sha(ROOT/'common.json'),Groups=groups,Orders=m['Orders'],NativeToPhysical=native_indices,RowsByPhysicalBlock=rows_by_physical,ActualCapturedNativeConditioningBound=True,Constants=constants,GramEntryCoordinates=gram,RawScalingPlan=m.get('GlobalScalingPlanPath'),RawScalingPlanSHA256=m.get('GlobalScalingPlanSHA256'),SignedRawR4Objective=[[k,list(map(str,q))] for k,q in sorted(raw.items())],SignedNativeR4Objective=[[k,list(map(str,q))] for k,q in sorted(compiled.items())],ExactR4ObjectiveSHA256=m['ExactObjectiveSHA256'],SymbolicR4ObjectiveSHA256=sha(symbolicpath),NoKObjectiveCertificationReused=True);save(target,cfg);return cfg
