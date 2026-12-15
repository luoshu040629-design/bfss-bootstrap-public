"""Bind existing exact pencils, full captures and universal kernels for K audits."""
import copy,gzip,hashlib,json,urllib.parse
from fractions import Fraction
from pathlib import Path
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'));ROOT=H/'K-original-capture-audit-v1';K=H/'K-interval-expansion-v1/native-solve-v1'
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def save(p,d):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def transfer(service,record):
 rel=str(Path(record['Path']).relative_to(service['Root']));return dict(record,URL='http://'+service['Service']['Host']+':'+str(service['Service']['Port'])+'/'+service['Token']+'/'+urllib.parse.quote(rel))

def common():
 target=ROOT/'common.json'
 if target.is_file():return read(target)
 rawpath=H/'full-raw-conditioning-v1/global-scaling-plan.json';raw=read(rawpath);nativepath=H/'full-raw-pilots-v1/native-ready.json';sourcepath=H/'full-raw-rechart-export-v1/result.json';source=read(sourcepath);cp=H/'full-raw-gram-chart-v1/gram-chart-complete/exact-Gram-entry-chart.json.gz';chart=json.loads(gzip.decompress(cp.read_bytes()));uniformpath=H/'full-raw-radius-family-v1/universal-kernel-witness.json';uniform=read(uniformpath)
 assert source['Passed'] and source['AllCoefficientInverseIdentitiesChecked'] and source['NoConstraintsDeleted'] and source['All348PhysicalConesTransformed'];assert source['CoordinateChartSHA256']==sha(cp) and chart['GlobalPlanSHA256']==sha(rawpath) and chart['InputManifestSHA256']==sha(nativepath)
 assert uniform['Passed'] and uniform['Blocks']==348 and not uniform['DifferentKernelWitnessBlocks'] and all(r['SameKernelWitness'] for r in uniform['Reports'])
 labels={bi:t['Label'] for t in read(H/'full-raw-export-v1/plan.json')['Tasks'] for bi in t['Blocks']};parts={};blocks={b['BlockIndex']:b for b in source['Blocks']};rawmap=dict(raw['Points']['0.375']['PhysicalToNativeBlock']);certificates={}
 for label,shard in source['Shards'].items():
  service=source['Services'][label]
  for f in shard['Files']:
   bi=f['BlockIndex'];pi=f['Part'];assert f['OriginalA']['SHA256']==raw['Points']['0.375']['Blocks'][bi]['ExactParts'][pi]['SHA256'];assert f['OriginalB']['SHA256']==raw['Points']['1.5']['Blocks'][bi]['ExactParts'][pi]['SHA256'];parts.setdefault(bi,[]).append(dict(Part=pi,Variables=transfer(service,f['ExactVariables']),NativeVariablesSHA256=f['SharedVariables']['SHA256'],AnchorA=transfer(service,f['Points']['0.375']['ExactConstant']),AnchorB=transfer(service,f['Points']['1.5']['ExactConstant'])))
 for bi,b in blocks.items():
  assert b['Passed'] and b['ExactFullDerivativeInverseReplayed'] and b['CommonVariableCoefficientsBothRadiiChecked'] and b['OriginalAllConesPreserved'] and b['NativeBlock']==rawmap[bi]
  proofs=[]
  for point in ['0.375','1.5']:
   anchor=raw['Points'][point]['Blocks'][bi];old=read(H/'full-raw-export-v1/submissions'/(labels[bi]+'.json'));rel=Path(anchor['KernelProofPath']).relative_to(old['OutputRoot']);path=H/'full-raw-export-v1'/(labels[bi]+'-complete')/rel;assert sha(path)==anchor['KernelProofSHA256'];proofs.append(read(path))
  assert all(proofs[0][key]==proofs[1][key] for key in ['OriginalOrder','ReducedOrder','RetainedIndices','KernelColumns','ExactChartSHA256']);assert proofs[0]['ReducedOrder']==b['Order']
  certificates[bi]=dict(OriginalOrder=proofs[0]['OriginalOrder'],ReducedOrder=b['Order'],RetainedIndices=proofs[0]['RetainedIndices'],RawChartSHA256=proofs[0]['ExactChartSHA256'],AnchorKernelSHA256=[raw['Points'][pt]['Blocks'][bi]['KernelProofSHA256'] for pt in ['0.375','1.5']],UniversalKernelWitnessSHA256=sha(uniformpath))
 joint=read(H/'joint-distributed-v1-result.json');assert joint['AllOriginalRowsReplayedExactly'] and joint['CertifiedPhysicalEqualityRank']==6162 and not joint['Legacy196RowsIncluded']
 generated=read(H/'K-interval-expansion-v1/constant-parts-result.json');assert generated['Passed'] and generated['CoordinateChartSHA256']==sha(cp);bindings={}
 for part in generated['Parts']:
  bi=part['BlockIndex'];pi=part['Part'];p=next(r for r in parts[bi] if r['Part']==pi);assert part['AllConstantInverseMapsChecked'] and part['SourceAnchors']['A']['SHA256']==p['AnchorA']['SHA256'] and part['SourceAnchors']['B']['SHA256']==p['AnchorB']['SHA256'];bindings[str(bi)+'-'+str(pi)]={point:dict(ExactSHA256=v['ExactConstant']['SHA256'],NativeSHA256=v['NativeConstant']['SHA256']) for point,v in part['Points'].items()}
 data=dict(Passed=True,CoordinateChart=str(cp),CoordinateChartSHA256=sha(cp),RawGlobalPlanSHA256=sha(rawpath),RawNativeManifestSHA256=sha(nativepath),RechartResultSHA256=sha(sourcepath),UniversalKernelWitnessSHA256=sha(uniformpath),OriginalRowsReplayCertificateSHA256=sha(H/'joint-distributed-v1-result.json'),Blocks={bi:dict(BlockIndex=bi,NativeBlock=b['NativeBlock']-1,Order=b['Order'],Rows=b['Rows'],Parts=sorted(parts[bi],key=lambda x:x['Part']),Kernel=certificates[bi]) for bi,b in blocks.items()},ConstantNativeBindings=bindings,RawKObjective=read(H/'full-raw-chart-v1-complete/objective-K-symbolic.json')['Coefficients'],NativeKObjective=read(H/'full-raw-rechart-export-v1/objective-0p375.json')['Coefficients'],AllSourceInverseAndUniversalKernelBindingsChecked=True,OriginalConstraintRegeneration=False)
 assert len(data['Blocks'])==348 and sorted(b['NativeBlock'] for b in data['Blocks'].values())==list(range(348));save(target,data);target.chmod(0o600);return data

def prepare_case(case,shared):
 rec=read(case/'submission.json');key=case.name;target=ROOT/'cases'/(key+'.json')
 if target.is_file():return read(target)
 phase=case/'phase-transition.json';terminal=case/'terminal-result.json'
 if phase.is_file() and read(phase).get('ReadyForNextPhase'):
  transition=read(phase);capture=Path(transition['CaptureManifest']);assert sha(capture)==transition['CaptureManifestSHA256'];snapshot=read(capture);assert snapshot['AllFullBinaryShardsSHA256Verified'] and snapshot['All348XYAndGlobalXContainedInSavedBinary'];kind='binary';groups={k:dict(Source=v) for k,v in snapshot['Sources'].items()}
 elif terminal.is_file() and read(terminal).get('ReadyForOriginalCoordinateAudit'):
  snapshot=read(terminal);assert snapshot['AllMembersSHA256Verified'] and snapshot['All348XYMatricesPresent'];capture=terminal;kind='terminal';groups={}
  for r in snapshot['MatrixSources']:groups.setdefault(str(r['Node']),dict(Sources=[]))['Sources'].append(r)
  for group,item in groups.items():
   receipt=next(r for r in snapshot['NodeReceipts'] if str(r['Node'])==group);item['Archive']=receipt['Archive'];item['ArchiveSHA256']=receipt['ArchiveSHA256']
 else:return None
 native=Path(rec['NativeManifest']);assert sha(native)==rec['NativeManifestSHA256'];assert snapshot['Point']==rec['Point'] and snapshot['NativeManifestSHA256']==rec['NativeManifestSHA256'];m=read(native)['Points'][rec['Point']];assert m['Variables']==488 and m['Blocks']==348 and m['PrecisionBits']==512 and m['CoordinateChartSHA256']==shared['CoordinateChartSHA256'];assert Fraction(m['FixedR2'])==27*Fraction(m['PointExactX2']);assert m['PhysicalObjectiveSign'] in [1,-1]
 constants={};native_indices={}
 for bi,b in shared['Blocks'].items():
  assert m['RowsByPhysicalBlock'][str(bi)]==b['Rows'] and m['Orders'][b['NativeBlock']]==b['Order'];records=m['RechartedExactConstantPencils'][str(bi)];assert len(records)==len(b['Parts']);assert sorted(r['Part'] for r in records)==[r['Part'] for r in b['Parts']];constants[bi]=records;native_indices[b['NativeBlock']]=int(bi)
  fragments=m['Cones'][str(b['NativeBlock'])]['Points'][rec['Point']];assert all(p['NativeVariablesSHA256'] in {f['SHA256'] for f in fragments} for p in b['Parts'])
  for constant in records:
   binding=shared['ConstantNativeBindings'][str(bi)+'-'+str(constant['Part'])][rec['Point']];assert constant['SHA256']==binding['ExactSHA256'] and binding['NativeSHA256'] in {f['SHA256'] for f in fragments}
 if kind=='binary':
  coverage=[]
  for group,item in groups.items():
   proof=read(Path(item['Source']['Directory'])/'result.json');assert proof['Passed'] and proof['InputManifestSHA256']==rec['NativeManifestSHA256'] and proof['Generation']==snapshot['Generation'];item['NativeBlocks']=proof['Blocks'];coverage+=proof['Blocks']
 else:
  coverage=[]
  for group,item in groups.items():item['NativeBlocks']=sorted({r['Block'] for r in item['Sources']});coverage+=item['NativeBlocks']
 assert sorted(coverage)==list(range(348));data=dict(Passed=True,Key=key,Point=rec['Point'],Sense=rec['Sense'],PhysicalObjectiveSign=m['PhysicalObjectiveSign'],PointExactX2=m['PointExactX2'],FixedR2=m['FixedR2'],NativeManifest=str(native),NativeManifestSHA256=rec['NativeManifestSHA256'],SnapshotKind=kind,SnapshotManifest=str(capture),SnapshotManifestSHA256=sha(capture),CommonSHA256=sha(ROOT/'common.json'),Constants=constants,Groups=groups,NativeToPhysical=native_indices,Orders=m['Orders'],OriginalCoordinateAuditRequired=True,PhysicalBoundCertified=False)
 save(target,data);target.chmod(0o600);return data
