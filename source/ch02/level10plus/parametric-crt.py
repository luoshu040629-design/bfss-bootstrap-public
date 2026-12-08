"""CRT candidates remain isolated until all native equations pass exact GMP replay."""
import argparse,hashlib,importlib.util,json,os,struct,subprocess,time
from pathlib import Path
import numpy as np
r=Path(__file__).resolve().parent;d=Path(os.environ.get('BFSS_GAUGE_WORKDIR',str(r/'next/gauge-fast')));base=r.parent/'largeN-level10-model-assembly-20261125-v1'
if not (base/'crt-reconstruction.py').exists():base=r.parent/'model-assembly-20261125'
spec=importlib.util.spec_from_file_location('crt_reference',base/'crt-reconstruction.py');c=importlib.util.module_from_spec(spec);spec.loader.exec_module(c)
read=lambda p:json.loads(Path(p).read_text());digest=c.digest
def save(p,x):
 p=Path(p);tmp=p.with_suffix('.tmp');tmp.write_text(json.dumps(x,separators=(',',':')));tmp.replace(p)
class Rows(c.Rows):
 def residues(self,index):
  ordinal,column=map(int,self.pivots[index]);values=np.zeros((len(self.primes),len(self.free)+1),dtype=np.int64)
  for t,(prime,stream) in enumerate(zip(self.primes,self.files)):
   stream.seek(int(self.offsets[t][index]));row,col,length=struct.unpack('<QIQ',stream.read(20));assert col==column
   terms=np.frombuffer(stream.read(length*8),dtype='<u4').reshape(-1,2);own=terms[:,0]==column;assert np.count_nonzero(own)==1 and int(terms[own,1][0])==1
   terms=terms[~own];positions=self.slots[terms[:,0].astype(np.int64)];assert np.all(positions>=0);values[t,positions]=terms[:,1]
  return ordinal,column,values
def prepare():
 plan=read(d/'plan.json');assert plan['Passed'] and read(d/'test.json')['Passed'];gauge=read(plan['GaugePath']);assert digest(plan['GaugePath'])==plan['GaugeSHA256']
 assert digest(plan['RationalInputPath'])==plan['RationalInputSHA256'];reports=[read(d/('prime-%d.json'%p)) for p in plan['Primes']]
 assert all(x['Passed'] and x['InputSHA256']==plan['RationalInputSHA256'] and x['Rank']==plan['ExpectedRank'] for x in reports)
 columns=set(j for row,j in reports[0]['Pivots']);assert len(columns)==plan['ExpectedRank']
 assert all({j for row,j in x['Pivots']}==columns for x in reports),'independent RREF pivot columns disagree'
 canonical=sorted(reports[0]['Pivots'],key=lambda pair:pair[1]);maximum=plan['MaximumCoordinate'];masks=np.zeros(maximum+1,dtype=np.int64)
 for j,mask in gauge['VariableWeightMasks']:masks[j]=mask
 free=sorted(set(plan['Component']['Coordinates'])-columns);assert len(free)+len(columns)==plan['Component']['ColumnCount'];slots=np.full(maximum+1,-1,dtype=np.int32)
 for i,j in enumerate(free):slots[j]=i
 slots[0]=len(free);np.save(d/'native-weight-masks.npy',masks);np.save(d/'native-free-slots.npy',slots);np.save(d/'pivot-rows-columns.npy',np.asarray(canonical,dtype=np.int64))
 weights=[c.product(g for bit,g in enumerate(gauge['Generators']) if mask&(1<<bit)) for mask in range(1<<len(gauge['Generators']))];artifacts=[]
 for report in reports:
  p=report['Prime'];path=d/('prime-%d.json.basis.bin'%p);blob=path.read_bytes();marker,prime,rank=struct.unpack_from('<IIQ',blob,0);assert marker==0x01020304 and prime==p and rank==len(columns);position=16;offset={}
  for unused in range(rank):
   row,col,length=struct.unpack_from('<QIQ',blob,position);assert col not in offset;offset[col]=position;position+=20+length*8
  assert position==len(blob) and set(offset)==columns
  np.save(d/('offsets-%d.npy'%p),np.asarray([offset[j] for row,j in canonical],dtype=np.int64));ones=np.ones(len(weights),dtype=np.int64);np.save(d/('roots-%d.npy'%p),ones);np.save(d/('inverse-roots-%d.npy'%p),ones)
  artifacts.append(dict(Prime=p,Path=str(path),SHA256=hashlib.sha256(blob).hexdigest(),BasisCoordinates='rational-gauge'));del blob
 manifest=dict(Prepared=True,InputPath=plan['Component']['Path'],InputSHA256=plan['Component']['SHA256'],Rows=plan['Component']['Rows'],Rank=len(columns),FreeVariables=len(free),OriginalFreeCoordinateIndices=free,Generators=gauge['Generators'],WeightIntegers=weights,Primes=plan['Primes'],BasisFiles=artifacts,HeldOutPrime=plan['Primes'][-1],RecoveryModulusBits=c.product(plan['Primes'][:-1]).bit_length(),ExactOriginalEquationVerificationRequired=True,ModularSourceRowsMayDiffer=True,EveryRREFMatchedByNativePivotColumn=True)
 save(d/'manifest.json',manifest);print(json.dumps({k:v for k,v in manifest.items() if k not in ['OriginalFreeCoordinateIndices','BasisFiles','WeightIntegers']}))
def pilot():
 with Rows(d) as rows:
  indices=sorted(set([0,1,2]+list(map(int,np.linspace(0,rows.manifest['Rank']-1,64)))));count=0
  try:
   for i in indices:
    rational,native=rows.row(i);count+=len(rational['Terms'])
   result=dict(Passed=True,SampledPivotRows=len(indices),Coefficients=count,HeldOutPrime=rows.manifest['HeldOutPrime'],ExactOriginalEquationsVerified=False)
  except ArithmeticError as error:
   result=dict(Passed=False,Error=str(error),MorePrimesRequired=True,FailedPivotIndex=i,Coefficients=count)
 save(d/'pilot-result.json',result);print(json.dumps(result))
 if not result['Passed']:raise SystemExit(83)
def worker(rank,parts):
 assert read(d/'pilot-result.json')['Passed'];started=time.time()
 with Rows(d) as rows:
  first=rank*rows.manifest['Rank']//parts;stop=(rank+1)*rows.manifest['Rank']//parts;stem=d/('part-%03d'%rank);count=0
  try:
   with Path(str(stem)+'.rational.tmp').open('w') as q,Path(str(stem)+'.native.tmp').open('w') as a:
    for i in range(first,stop):
     rational,native=rows.row(i);pivot=rational['OriginalCoordinate'];wp=rows.weights[int(rows.masks[pivot])]
     assert len(rational['Terms'])==len(native['Terms'])
     for (j,num,den),(k,terms) in zip(rational['Terms'],native['Terms']):
      assert j==k and len(terms)==1;rad,an,ad=terms[0];wf=rows.weights[int(rows.masks[j])];num,den,an,ad=map(int,[num,den,an,ad])
      assert an*num>0 and an*an*rad*den*den*wf==num*num*wp*ad*ad,'native gauge inverse identity'
     q.write(json.dumps(rational,separators=(',',':'))+'\n');a.write(json.dumps(native,separators=(',',':'))+'\n');count+=len(rational['Terms'])
   result=dict(Passed=True,Rank=rank,Parts=parts,StartPivotIndex=first,StopPivotIndex=stop,PivotRows=stop-first,Coefficients=count,CRTManifestSHA256=digest(d/'manifest.json'),Seconds=time.time()-started)
   for kind in ['rational','native']:
    path=Path(str(stem)+'.'+kind+'.jsonl');Path(str(stem)+'.'+kind+'.tmp').replace(path);result[kind.title()+'Path']=str(path);result[kind.title()+'SHA256']=digest(path)
  except BaseException as error:
   save(str(stem)+'-result.json',dict(Passed=False,Rank=rank,Error=str(error),Seconds=time.time()-started));raise
 save(str(stem)+'-result.json',result)
def merge(parts):
 manifest=read(d/'manifest.json');count=0;coefficients=0;paths={kind:d/('candidate-map.'+kind+'.jsonl') for kind in ['rational','native']};streams={kind:path.with_suffix('.tmp').open('wb') for kind,path in paths.items()}
 try:
  for rank in range(parts):
   result=read(d/('part-%03d-result.json'%rank));assert result['Passed'] and result['Parts']==parts and result['Rank']==rank and result['StartPivotIndex']==count and result['CRTManifestSHA256']==digest(d/'manifest.json')
   for kind,f in streams.items():
    source=Path(result[kind.title()+'Path']);assert digest(source)==result[kind.title()+'SHA256'];lines=0
    with source.open('rb') as g:
     for line in g:f.write(line);lines+=1
    assert lines==result['PivotRows']
   count=result['StopPivotIndex'];coefficients+=result['Coefficients']
 finally:
  for f in streams.values():f.close()
 assert count==manifest['Rank']
 for kind,path in paths.items():path.with_suffix('.tmp').replace(path)
 verification=d/'verification';verification.mkdir(exist_ok=True);slices=[];hasher=hashlib.sha256();row=0
 with Path(manifest['InputPath']).open('rb') as f:
  for rank in range(parts):
   path=verification/('source-%03d.jsonl'%rank);stop=(rank+1)*manifest['Rows']//parts;h=hashlib.sha256();first=row+1
   with path.open('wb') as g:
    while row<stop:line=next(f);g.write(line);h.update(line);hasher.update(line);row+=1
   slices.append(dict(Rank=rank,Path=str(path),SHA256=h.hexdigest(),FirstOriginalRow=first,LastOriginalRow=row,Rows=stop-first+1))
  assert not f.read(1)
 assert row==manifest['Rows'] and hasher.hexdigest()==manifest['InputSHA256']
 result=dict(Passed=True,CandidateOnly=True,Parts=parts,Coefficients=coefficients,PivotRows=count,SourceSlices=slices,CRTManifestSHA256=digest(d/'manifest.json'))
 for kind,path in paths.items():result[kind.title()+'Path']=str(path);result[kind.title()+'SHA256']=digest(path)
 save(d/'merge-result.json',result)
def verify(rank,parts):
 plan=read(d/'plan.json');merged=read(d/'merge-result.json');assert merged['Passed'] and merged['Parts']==parts;piece=merged['SourceSlices'][rank];assert digest(piece['Path'])==piece['SHA256'] and digest(merged['RationalPath'])==merged['RationalSHA256']
 assert digest(plan['GaugePath'])==plan['GaugeSHA256'] and digest(d/'exact-verify-plus')==read(d/'test.json')['VerifierSHA256']
 path=d/'verification'/('part-%03d-result.json'%rank);raw=path.with_suffix('.gmp.json')
 subprocess.run([str(d/'exact-verify-plus'),piece['Path'],plan['GaugePath'],str(d/'manifest.json'),merged['RationalPath'],'0','1',str(raw)],check=True)
 report=read(raw);assert report['Passed'] and report['SourceRowsRead']==report['RowsCheckedExactly']==piece['Rows'] and report['AllConstantAndFreeCoefficientsExactlyZero']
 save(path,dict(Passed=True,Rank=rank,Parts=parts,RowsCheckedExactly=piece['Rows'],FirstOriginalRow=piece['FirstOriginalRow'],LastOriginalRow=piece['LastOriginalRow'],InputSHA256=piece['SHA256'],RationalMapSHA256=merged['RationalSHA256'],GMPReportSHA256=digest(raw)))
def publish(parts):
 plan=read(d/'plan.json');manifest=read(d/'manifest.json');merged=read(d/'merge-result.json');assert merged['Passed'] and merged['Parts']==parts and merged['CRTManifestSHA256']==digest(d/'manifest.json');count=0;proofs=[]
 for rank in range(parts):
  path=d/'verification'/('part-%03d-result.json'%rank);proof=read(path);piece=merged['SourceSlices'][rank]
  assert proof['Passed'] and proof['Rank']==rank and proof['Parts']==parts and proof['FirstOriginalRow']==count+1 and proof['LastOriginalRow']==piece['LastOriginalRow']
  assert proof['InputSHA256']==piece['SHA256'] and proof['RationalMapSHA256']==merged['RationalSHA256'] and proof['GMPReportSHA256']==digest(path.with_suffix('.gmp.json'));count+=proof['RowsCheckedExactly'];proofs.append(digest(path))
 assert count==manifest['Rows'] and digest(manifest['InputPath'])==manifest['InputSHA256']
 assert digest(merged['NativePath'])==merged['NativeSHA256'] and digest(merged['RationalPath'])==merged['RationalSHA256']
 free=set(manifest['OriginalFreeCoordinateIndices']);pivots=set()
 with Path(merged['NativePath']).open() as f:
  for line in f:
   row=json.loads(line);j=row['OriginalCoordinate'];assert j not in pivots and j not in free and all(not k or k in free for k,c in row['Terms']);pivots.add(j)
 assert len(pivots)==manifest['Rank'] and pivots|free==set(plan['Component']['Coordinates'])
 result=dict(Passed=True,Component=plan['Component']['Index'],InputSHA256=manifest['InputSHA256'],Rows=count,Rank=manifest['Rank'],FreeCoordinates=sorted(free),Method='parallel-rational-gauge-CRT-and-all-native-equation-GMP-verification',OriginalCoordinateMapPath=merged['NativePath'],OriginalCoordinateMapSHA256=merged['NativeSHA256'],ExactOriginalEquationsVerified=True,ExactRankProvedByModularMinorAndNullity=True,EveryNativeCoefficientGaugeInverseVerified=True,ProductIdentitiesStillMandatory=True,OrdinarySDPReady=False,Primes=manifest['Primes'],HeldOutPrime=manifest['HeldOutPrime'],VerificationParts=proofs,CRTManifestSHA256=digest(d/'manifest.json'),ThreeIndependentModularRanksAgree=True,CanonicalPublicationStillRequired=True)
 save(d/'candidate-exact-result.json',result);print(json.dumps({k:v for k,v in result.items() if k not in ['FreeCoordinates','VerificationParts']}))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('mode',choices=['prepare','pilot','worker','merge','verify','publish']);p.add_argument('--rank',type=int);p.add_argument('--parts',type=int,default=64);args=p.parse_args()
 if args.mode in ['worker','verify']:globals()[args.mode](args.rank if args.rank is not None else int(os.environ['SLURM_ARRAY_TASK_ID']),args.parts)
 elif args.mode in ['merge','publish']:globals()[args.mode](args.parts)
 else:globals()[args.mode]()
