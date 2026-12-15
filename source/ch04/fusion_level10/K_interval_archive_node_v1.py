"""Serve one immutable, fully hashed terminal/checkpoint archive from its own node."""
import functools,http.server,json,os,secrets,shutil,socket,socketserver,sys,tarfile,threading,time
from pathlib import Path
from K_interval_runtime_v1 import read,save,sha
spec=read(sys.argv[1]);job=spec['JobID'];node=spec['Node'];root=Path('/tmp')/('su3-K-interval-'+job);manifest=Path(spec['NativeManifest']);m=read(manifest)['Points'][spec['Point']];assert root.is_dir() and not root.is_symlink() and root.stat().st_uid==os.getuid();returned=read(root/'native-return.json');assert returned['JobID']==job and returned['Node']==node and returned['NativeManifestSHA256']==sha(manifest)
receipt=root/'full-terminal-archive.json';archive=root/'full-terminal-and-checkpoint.tar.gz'
if not receipt.is_file():
 assert shutil.disk_usage(root).free>8*1024**3,'Scratch margin below archive guard';paths=[p for folder in ['out','checkpoint'] for p in sorted((root/folder).rglob('*')) if p.is_file()]
 paths += [p for p in [root/'input-ready.json',root/'native-return.json',root/'memory-guard-trigger.json',root/'seed/x.txt',root/'seed/block_timings'] if p.is_file()];files=[]
 for p in paths:
  assert p.resolve().is_relative_to(root.resolve()) and not p.is_symlink();files.append(dict(Path=str(p.relative_to(root)),Bytes=p.stat().st_size,SHA256=sha(p)))
 members=dict(Passed=True,JobID=job,Node=node,Point=spec['Point'],NativeManifestSHA256=sha(manifest),CapturedAfterNativeReturned=True,Files=files);save(root/'archive-members.json',members);temporary=archive.with_suffix('.partial')
 with tarfile.open(temporary,'w:gz',compresslevel=1) as tf:
  for p,info in zip(paths,files):tf.add(p,arcname=info['Path'],recursive=False);assert sha(p)==info['SHA256'],'File changed after native return'
  tf.add(root/'archive-members.json',arcname='archive-members.json',recursive=False)
 temporary.replace(archive);save(receipt,dict(Passed=True,JobID=job,Node=node,Path=str(archive),Bytes=archive.stat().st_size,SHA256=sha(archive),FileCount=len(files),CheckpointFiles=sum(f['Path'].startswith('checkpoint/') for f in files)))
record=read(receipt);token=secrets.token_hex(32)
class Handler(http.server.BaseHTTPRequestHandler):
 def log_message(self,*a):pass
 def do_GET(self):
  if self.path!='/'+token+'/archive':self.send_error(403);return
  self.send_response(200);self.send_header('Content-Length',str(record['Bytes']));self.end_headers()
  try:
   with archive.open('rb') as stream:shutil.copyfileobj(stream,self.wfile,4*1024**2)
  except (BrokenPipeError,ConnectionResetError):pass
class Server(socketserver.ThreadingMixIn,http.server.HTTPServer):daemon_threads=True
server=Server(('0.0.0.0',0),Handler);addresses=[a[4][0] for a in socket.getaddrinfo(socket.gethostname(),None,socket.AF_INET)];host=next((a for a in addresses if a.startswith('12.')),socket.gethostname());print(json.dumps(dict(Type='K-terminal-archive-ready',JobID=job,Node=node,Host=host,Port=server.server_port,Token=token,Archive=record)),flush=True);threading.Thread(target=server.serve_forever,daemon=True).start();gate=Path(m['NativeStartupGateDirectory'])/(job+'-terminal-archived.json')
while not gate.is_file():time.sleep(.5)
assert read(gate)['AllMembersSHA256Verified'];server.shutdown()
