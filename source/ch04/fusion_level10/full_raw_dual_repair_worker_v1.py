"""Build a reusable exact support, project stationarity, and certify or reject PSD."""
import base64,gzip,hashlib,io,json,math,os,shutil,sys,time,traceback,urllib.request,zipfile
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path('/WORK/yangzhenb_work/bfss-l9-delta-20261026/bfss-l9-delta/output/partial-sdp-20261113-x0p4/local-control/runs/SU3-level10-fusion-20261127/ee763812891a');sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'))
from flint import fmpq as F,arb,ctx
from high_ward_active_pencil import NativeQuadratic
from high_ward_dual_repair_math_v1 import ModularRowBasis,solve_corrections,add,scale,corrected_objective
from full_raw_live_checkpoint_decode_v1 import decode_group
from full_raw_original_audit_math import interval_psd
Q=NativeQuadratic(F);S=None;CFG=None;TOP=None;PLAN=None
def read(p):return json.loads(Path(p).read_text())
def sha(path):
 h=hashlib.sha256()
 with Path(path).open('rb') as stream:
  for data in iter(lambda:stream.read(4*1024**2),b''):h.update(data)
 return h.hexdigest()
def save(path,data):
 path=Path(path);path.parent.mkdir(parents=True,exist_ok=True);temp=path.with_suffix(path.suffix+'.tmp');temp.write_text(json.dumps(data,separators=(',',':')));temp.replace(path)
def progress(stage,**values):
 item=dict(Type='dual-repair-progress',Stage=stage,**values);save(S/'progress.json',item);print(json.dumps(item,separators=(',',':')),flush=True)
def download(point,bi,part):
 expected=PLAN['Points'][point]['Blocks'][bi]['ExactParts'][part];rec=next(r for r in TOP['Points'][point]['OriginalExactPencils'][str(bi)] if r['Part']==part);assert rec['SHA256']==expected['SHA256']
 local=Path(expected['Path'])
 if local.is_file():assert sha(local)==rec['SHA256'];return local
 dest=S/('source-'+point.replace('.','p')+'-%03d-%d.exact.jsonl.gz'%(bi,part))
 if dest.is_file():assert sha(dest)==rec['SHA256'];return dest
 opener=urllib.request.build_opener(urllib.request.ProxyHandler({}));temp=dest.with_suffix('.partial')
 for attempt in range(5):
  try:
   with opener.open(rec['URL'],timeout=120) as response:
    length=int(response.headers['Content-Length']);assert shutil.disk_usage(S).free>length+8*1024**3
    with temp.open('wb') as stream:
     for data in iter(lambda:response.read(4*1024**2),b''):stream.write(data)
   assert temp.stat().st_size==length and sha(temp)==rec['SHA256'];temp.replace(dest);return dest
  except Exception:
   if attempt==4:raise
   time.sleep(2)
def support():
 basis=ModularRowBasis(488);buffer=[];scanned=0;rows=0
 ordered=sorted(PLAN['Points']['0.375']['Blocks'],key=lambda b:-b['Order'])
 for block in ordered:
  bi=block['BlockIndex']
  for part in range(len(block['ExactParts'])):
   path=download('0.375',bi,part)
   with gzip.open(path,'rt') as stream:
    for line in stream:
     i,j,row=json.loads(line);rows+=1;buffer.append(dict(Block=bi,Part=part,I=i,J=j,Coefficients=row,SourceExactSHA256=block['ExactParts'][part]['SHA256']))
     if len(buffer)==128:
      delta=basis.extend(buffer);buffer=[]
      if delta:progress('selecting-exact-adjoint-support',Block=bi,Part=part,Rank=len(basis.items),Variables=488,ScannedEntries=rows)
      if len(basis.items)==488:break
   if len(basis.items)==488:break
  scanned+=1
  if len(basis.items)==488:break
 if buffer and len(basis.items)<488:basis.extend(buffer)
 assert len(basis.items)==488,'A complete exact adjoint support was not found; no certification'
 certificate=basis.certificate();certificate.update(ScannedBlocks=scanned,ScannedEntries=rows,Variables=488,InputManifestSHA256=CFG['NativeManifestSHA256'])
 with gzip.open(S/'support-rows.json.gz','wt') as stream:json.dump(basis.items,stream,separators=(',',':'))
 save(S/'support-certificate.json',certificate);progress('full-exact-rank-support-ready',Rank=488,ScannedBlocks=scanned,ScannedEntries=rows)
 return basis.items
def point_data(point):
 auditpath=Path(CFG['AuditRoot'])/point/'result.json';assert sha(auditpath)==CFG['AuditPointSHA256'][point]
 result=read(auditpath);assert result['Generation']==21 and result['OriginalDualPSDAllCertified'] and result['ExactGapIdentitiesPassed']
 assert result['InputManifestSHA256']==CFG['NativeManifestSHA256'] and result['GlobalPlanSHA256']==CFG['GlobalPlanSHA256'] and result['PhysicalConesAudited']==348
 assert set(map(int,result['SourceBlockReports']))==set(range(348))
 rho=[Q.ZERO]*488
 obj=read(Path(CFG['ScaledRoot'])/('objective-'+point.replace('.','p')+'.json'));powers=PLAN['Points'][point]['VariablePowersTwo']
 for k,q in obj['Coefficients']:
  if k:rho[k-1]=scale(Q.parse(q),F(2)**(-powers[k]))
 for path in result['SourceBlockReports'].values():
  b=read(path);assert b['Generation']==21 and b['OriginalDualPSDByExactCongruence']['PositiveSemidefiniteCertified']
  for k,q in b['DerivativeContractions']:rho[k-1]=add(rho[k-1],Q.neg(Q.parse(q)))
 original=Q.parse(result['ExactOriginalScalarValues']['OriginalDualObjective']);t=F(1)
 if point=='1.5':
  assert not obj['Coefficients'] or all(not any(F(v) for v in q) for k,q in obj['Coefficients'])
  value=arb(original[0])+arb(2).sqrt()*arb(original[1]);assert value>0
  while (value*arb(t)).abs_upper()>1:t/=2
  assert value*arb(t)>0
 return result,rho,original,t
def constants(point,items):
 if point=='0.375':return [Q.parse(dict(item['Coefficients']).get(0,['0','0'])) for item in items]
 need={};values={}
 for item in items:need.setdefault((item['Block'],item['Part']),{})[(item['I'],item['J'])]=item
 for (bi,part),entries in need.items():
  path=download(point,bi,part)
  with gzip.open(path,'rt') as stream:
   for line in stream:
    i,j,row=json.loads(line)
    if (i,j) not in entries:continue
    original=entries[(i,j)];assert {k:Q.parse(q) for k,q in row if k}=={k:Q.parse(q) for k,q in original['Coefficients'] if k},'The shared adjoint changed with radius'
    values[(bi,part,i,j)]=Q.parse(dict(row).get(0,['0','0']))
  assert all((bi,part,i,j) in values for i,j in entries)
 return [values[(r['Block'],r['Part'],r['I'],r['J'])] for r in items]
def check_point(point,items,delta,old,original,t):
 changed={item['Block'] for item in items};frozen=Path(CFG['FrozenRoot']);manifest=read(frozen/point/'manifest.json');capture=read(frozen/point/'capture-plan.json');p=PLAN['Points'][point]
 assert capture['Generation']==21 and capture['InputManifestSHA256']==CFG['NativeManifestSHA256'];mapping=dict(p['PhysicalToNativeBlock']);native_to_physical={native-1:bi for bi,native in mapping.items()};results={};groups={}
 for group,rec in manifest['Sources'].items():
  proof=read(Path(rec['Directory'])/'result.json')
  if any(native_to_physical[n] in changed for n in proof['Blocks']):groups[int(group)]=rec
 for group,rec in groups.items():
  x,arrays,corrections,proof=decode_group(rec['Directory'],point,group,21,TOP['Points'][point]['Orders'],488,manifest['GridCandidates'][0],F)
  for bi in sorted(changed):
   native=mapping[bi]-1
   if ('Y',native) not in arrays:continue
   raw=arrays[('Y',native)];n=len(raw);candidate=[[scale((v,F(0)),t) for v in row] for row in raw];powers=p['Blocks'][bi]['RowPowersTwo']
   for item,q in zip(items,delta):
    if item['Block']!=bi:continue
    i,j=item['I'],item['J'];v=scale(q,F(2)**(-powers[i]-powers[j]));candidate[i][j]=add(candidate[i][j],v)
    if i!=j:candidate[j][i]=add(candidate[j][i],v)
   psd=interval_psd(candidate,Q);results[bi]=psd;progress('checking-repaired-original-dual-PSD',Point=point,Block=bi,PSD=psd.get('PositiveSemidefiniteCertified'),Negative=psd.get('NegativeDirectionCertified'))
 assert set(results)==changed
 allpsd=all(r.get('PositiveSemidefiniteCertified') for r in results.values());c0=constants(point,items);objective=corrected_objective(original,t,items,c0,delta)
 value=arb(objective[0])+arb(2).sqrt()*arb(objective[1]);positive=bool(value>0)
 with gzip.open(S/('corrections-'+point.replace('.','p')+'.json.gz'),'wt') as stream:json.dump([dict(Block=item['Block'],I=item['I'],J=item['J'],OriginalDualCorrection=Q.serial(q)) for item,q in zip(items,delta)],stream,separators=(',',':'))
 result=dict(Passed=True,Point=point,SourceGeneration=21,ExactStationarityAfterRepair=True,All348RepairedDualPSDCertified=allpsd,
  ChangedBlocks=sorted(changed),ChangedBlockPSD={str(k):v for k,v in results.items()},UnchangedBlockPSDReused=348-len(changed),PositiveRationalScale=str(t),
  RepairedObjectiveExact=Q.serial(objective),RepairedObjectiveInterval=value.str(100),RepairedObjectiveStrictlyPositive=positive,
  CertifiedAdmittedSDPLowerBound=point=='0.375' and allpsd,CertifiedAdmittedSDPInfeasibility=point=='1.5' and allpsd and positive,
  PhysicalBoundCertified=False,NoModelAssumptionsChanged=True,NoScientificJobsRestarted=True,UnchangedSourceAudit=str(Path(CFG['AuditRoot'])/point/'result.json'))
 save(S/('repair-'+point.replace('.','p')+'.json'),result);return result
def main():
 global S,CFG,TOP,PLAN
 if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
 CFG=read(os.environ['WARD_DUAL_REPAIR_TASK']);S=Path(os.environ['WARD_OUTPUT_ROOT']);S.mkdir(exist_ok=True)
 assert S.parent==Path('/tmp') and S.name.startswith('su3-high-Ward-project-');ctx.prec=1536;ctx.threads=int(os.environ.get('SLURM_CPUS_PER_TASK','1'))
 memory={k:int(v.split()[0])*1024 for k,v in (line.split(':',1) for line in Path('/proc/meminfo').read_text().splitlines())};assert memory['MemAvailable']>=48*1024**3
 assert sha(CFG['NativeManifest'])==CFG['NativeManifestSHA256'] and sha(CFG['GlobalPlan'])==CFG['GlobalPlanSHA256'];TOP=read(CFG['NativeManifest']);PLAN=read(CFG['GlobalPlan'])
 items=support();points=['0.375','1.5'];data=[point_data(point) for point in points];rhs=[[scale(q,t) for q in rho] for old,rho,d,t in data]
 progress('solving-exact-dual-stationarity',Order=488,RightSides=2)
 corrections,backend=solve_corrections(items,rhs,progress);save(S/'exact-adjoint-repair-solve.json',dict(Passed=True,Backend=backend,ExactStationarityReplayed=True))
 results={}
 for point,delta,(old,rho,d,t) in zip(points,corrections,data):results[point]=check_point(point,items,delta,old,d,t)
 save(S/'result.json',dict(Passed=True,Results=results,ExactStationarityRepairComputed=True,PhysicalBoundCertified=False,NativeSolversUnchanged=True))
if __name__=='__main__':
 passed=False
 try:main();passed=True
 except BaseException:
  if S is None:S=Path(os.environ['WARD_OUTPUT_ROOT']);S.mkdir(exist_ok=True)
  save(S/'error.json',dict(Error=traceback.format_exc(),NativeSolversUnchanged=True))
 buffer=io.BytesIO()
 with zipfile.ZipFile(buffer,'w',zipfile.ZIP_DEFLATED) as archive:
  for path in sorted(S.iterdir()):
   if path.name!='progress.json' and (path.name.endswith('.json') or path.name.endswith('.json.gz')):archive.write(path,path.name)
 raw=buffer.getvalue()
 for at in range(0,len(raw),24576):
  part=raw[at:at+24576];print(json.dumps(dict(Type='archive-chunk',Offset=at,Data=base64.b64encode(part).decode(),SHA256=hashlib.sha256(part).hexdigest()),separators=(',',':')),flush=True)
 print(json.dumps(dict(Type='complete',Passed=passed,ArchiveBytes=len(raw),ArchiveSHA256=hashlib.sha256(raw).hexdigest()),separators=(',',':')),flush=True)
 if not passed:sys.exit(1)
