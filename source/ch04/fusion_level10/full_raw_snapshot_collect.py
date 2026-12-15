"""Verify terminal x/X/Y archives without needing the released compute nodes."""
import base64,hashlib,json,re,zipfile
from pathlib import Path
def digest(path):
 h=hashlib.sha256()
 with Path(path).open('rb') as stream:
  for data in iter(lambda:stream.read(4*1024**2),b''):h.update(data)
 return h.hexdigest()
def collect(log_path,output,point,expected_nodes,cones,variables=488,input_sha=None):
 output=Path(output);output.mkdir(parents=True,exist_ok=True);handles={};receipts={};matrices={};vectors={}
 try:
  with Path(log_path).open(encoding='utf-8',errors='strict') as stream:
   for line in stream:
    if '"sdp-audit-snapshot-' not in line:continue
    try:item=json.loads(line)
    except ValueError:
     if not line.endswith('\n'):break
     raise ValueError('Malformed complete terminal-state frame')
    if item.get('Point')!=point:continue
    node=item['Node'];job=item['JobID'];assert 0<=node<expected_nodes and re.fullmatch(r'\d+',job)
    name=point.replace('.','p')+'-node-%03d-job-%s'%(node,job);part=output/(name+'.part');target=output/(name+'.zip');key=(node,job)
    if item['Type']=='sdp-audit-snapshot-chunk':
     data=base64.b64decode(item['Data']);assert hashlib.sha256(data).hexdigest()==item['SHA256'];offset=item['Offset']
     if key not in handles:
      path=target if target.is_file() else part;handles[key]=path.open('r+b' if path.is_file() else 'w+b')
     f=handles[key];f.seek(0,2);size=f.tell()
     if offset<size:
      assert offset+len(data)<=size;f.seek(offset);assert f.read(len(data))==data
     else:assert offset==size;f.write(data)
     continue
    assert item['Type']=='sdp-audit-snapshot-complete';assert key in handles;handles.pop(key).close()
    path=target if target.is_file() else part;assert path.stat().st_size==item['ArchiveBytes'] and digest(path)==item['ArchiveSHA256']
    if path==part:part.replace(target)
    with zipfile.ZipFile(target) as archive:
     metadata=json.loads(archive.read('snapshot.json'));assert metadata['Point']==point and metadata['Node']==node and metadata['JobID']==job
     assert metadata['CapturedAfterNativeProcessReturned'] and metadata['InputManifestSHA256']==input_sha
     files=metadata['Files'];assert len(files)==item['FileCount'];assert set(archive.namelist())=={'snapshot.json'}|{f['Path'] for f in files}
     for info in files:
      rel=Path(info['Path']);assert not rel.is_absolute() and '..' not in rel.parts
      h=hashlib.sha256();size=0
      with archive.open(info['Path']) as member:
       for data in iter(lambda:member.read(4*1024**2),b''):size+=len(data);h.update(data)
      assert size==info['Bytes'] and h.hexdigest()==info['SHA256']
      ref=dict(Archive=str(target),Member=info['Path'],SHA256=info['SHA256'],Node=node,JobID=job)
      match=re.fullmatch(r'out/([XY])_matrix_(\d+)\.txt',info['Path'])
      if match:
       kind,block=match[1],int(match[2]);assert 0<=block<cones;mk=(kind,block)
       if mk in matrices:assert matrices[mk]['SHA256']==ref['SHA256'],'Inconsistent duplicate terminal matrix'
       else:matrices[mk]=ref
      elif info['Path']=='out/x.txt':
       dims=archive.read(info['Path']).split();assert len(dims)>=2 and int(dims[0])==variables and int(dims[1])==1 and len(dims)==variables+2
       if vectors:assert ref['SHA256']==next(iter(vectors.values()))['SHA256'],'Inconsistent terminal x vectors'
       vectors[node]=ref
    assert node not in receipts or receipts[node]['ArchiveSHA256']==item['ArchiveSHA256']
    receipt=dict(Point=point,Node=node,JobID=job,Archive=str(target),ArchiveSHA256=item['ArchiveSHA256'],ReturnCode=metadata['ReturnCode'],AllTerminalFilesHashChecked=True)
    receipts[node]=receipt;(output/(name+'.json')).write_text(json.dumps(receipt,indent=2))
 finally:
  for f in handles.values():f.close()
 missing={kind:[b for b in range(cones) if (kind,b) not in matrices] for kind in ['X','Y']};complete=set(receipts)==set(range(expected_nodes))
 result=dict(Point=point,Passed=True,ArchivedNodes=len(receipts),ExpectedNodes=expected_nodes,AllExpectedTerminalStatesPresent=complete,
  MissingMatrices=missing,HasGlobalXVector=bool(vectors),Variables=variables,NativeCones=cones,
  ReadyForOriginalCoordinateAudit=complete and bool(vectors) and not any(missing.values()),
  NodeReceipts=[receipts[n] for n in sorted(receipts)],VectorSources=list(vectors.values()),
  MatrixSources=[dict(Kind=kind,Block=b,**ref) for (kind,b),ref in sorted(matrices.items())],
  RoundedTextCandidate=True,PhysicalBoundCertified=False)
 (output/'archive-manifest.json').write_text(json.dumps(result,separators=(',',':')));return result
