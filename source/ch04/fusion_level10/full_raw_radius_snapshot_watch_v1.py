"""Collect each finished production point from durable login-host logs."""
import fcntl,json,sys,time,traceback
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
from full_raw_snapshot_collect import collect,digest
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'));P=H/'full-raw-radius-pilots-v1'
def read(p):return json.loads(Path(p).read_text())
def save(p,data):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(data,separators=(',',':')));t.replace(p)
def main():
 lock=(P/'snapshot-collector.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);done={}
 while not (P/'native-ready.json').is_file():save(P/'snapshot-collection-status.json',dict(Stage='waiting-for-native-input-manifest',NoScientificJobsChanged=True));time.sleep(5)
 manifest=read(P/'native-ready.json');source_sha=digest(P/'native-ready.json');assert manifest['Passed']
 for point in ['0.280000', '0.436667', '0.593333', '0.750000', '0.906667', '1.063333', '1.220000']:
  p=P/'terminal-states'/point/'archive-manifest.json'
  if p.is_file():
   old=read(p)
   if old['ReadyForOriginalCoordinateAudit']:done[point]=old
 while len(done)<7:
  status=read(P/'status.json') if (P/'status.json').is_file() else {};ended=status.get('EndedPoints',{})
  for point in ['0.280000', '0.436667', '0.593333', '0.750000', '0.906667', '1.063333', '1.220000']:
   if point in done or not ended.get(point):continue
   m=manifest['Points'][point];label='radius-SDP-'+point.replace('.','p')+'-v1'
   result=collect(P/(label+'.stdout'),P/'terminal-states'/point,point,m['NodeCount'],m['Blocks'],m['Variables'],source_sha)
   if not result['ReadyForOriginalCoordinateAudit']:
    save(P/'snapshot-collection-incomplete.json',dict(Point=point,ArchivedNodes=result['ArchivedNodes'],ExpectedNodes=result['ExpectedNodes'],MissingMatrices=result['MissingMatrices'],HasGlobalXVector=result['HasGlobalXVector'],NoScientificJobsChanged=True));continue
   done[point]=result
  save(P/'snapshot-collection-status.json',dict(Stage='waiting-for-terminal-state' if not done else 'terminal-states-partly-collected',
   CollectedPoints=sorted(done),ExpectedPoints=['0.280000', '0.436667', '0.593333', '0.750000', '0.906667', '1.063333', '1.220000'],ReadyForOriginalCoordinateAudit={point:True for point in done},NoScientificJobsChanged=True))
  if len(done)<7:time.sleep(5)
 save(P/'terminal-states-result.json',dict(Passed=True,CollectedPoints=sorted(done),AllExpectedTerminalStatesPresent=True,
  AllNativeXAndYMatricesHashChecked=True,InputManifestSHA256=source_sha,OriginalCoordinateAuditPending=True,PhysicalBoundCertified=False,
  Manifests={point:str(P/'terminal-states'/point/'archive-manifest.json') for point in done}))
 save(P/'snapshot-collection-status.json',dict(Stage='both-terminal-states-ready-for-original-coordinate-audit',CollectedPoints=sorted(done),Complete=True,PhysicalBoundCertified=False))
if __name__=='__main__':
 try:main()
 except BaseException:save(P/'snapshot-collection-error.json',dict(Error=traceback.format_exc(),NoScientificJobsChanged=True));raise
