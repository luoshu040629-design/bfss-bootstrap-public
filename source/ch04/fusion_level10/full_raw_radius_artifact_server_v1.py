"""Allowlisted transfer of the additional radius-family fragments."""
import http.server,json,os,socket,socketserver,sys,urllib.parse
from pathlib import Path
cfg=json.loads(Path(sys.argv[1]).read_text());source=Path(cfg['Root']);root=source.resolve();token=cfg['Token']
assert root.is_dir() and root.name.startswith('su3-high-Ward-project-radius-')
allowed={str(Path(p).relative_to(source)):Path(p).resolve() for p in cfg['Files']}
assert all(root in p.parents for p in allowed.values())
class Handler(http.server.BaseHTTPRequestHandler):
 def log_message(self,*a):pass
 def do_GET(self):
  prefix='/'+token+'/';rel=urllib.parse.unquote(self.path).split('?',1)[0]
  if not rel.startswith(prefix):self.send_error(403);return
  path=allowed.get(rel[len(prefix):])
  if path is None or not path.is_file():self.send_error(404);return
  self.send_response(200);self.send_header('Content-Length',str(path.stat().st_size));self.end_headers()
  try:
   with path.open('rb') as stream:
    for data in iter(lambda:stream.read(4*1024**2),b''):self.wfile.write(data)
  except (BrokenPipeError,ConnectionResetError):pass
class Server(socketserver.ThreadingMixIn,http.server.HTTPServer):daemon_threads=True
server=Server(('0.0.0.0',0),Handler);addresses=[x[4][0] for x in socket.getaddrinfo(socket.gethostname(),None,socket.AF_INET)];host=next((x for x in addresses if x.startswith('12.')),socket.gethostname())
print(json.dumps(dict(Type='artifact-server-ready',Node=socket.gethostname(),Host=host,Port=server.server_port,JobID=os.environ['SLURM_JOB_ID'])),flush=True);server.serve_forever()
