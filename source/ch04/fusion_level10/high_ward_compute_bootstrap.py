"""Run on node-local storage and stream a verified archive to the login relay.

WORK inputs and HOME sources remain read-only on the compute node. The
login-side srun process owns stdout, so compute-node HOME write permission
is not required. Failed node-local stages remain available for diagnosis.
"""
import base64, hashlib, io, json, os, shutil, socket, subprocess, sys, tempfile, zipfile
from pathlib import Path
HERE=Path(__file__).resolve().parent

def emit(**data):print(json.dumps(data,separators=(',',':')),flush=True)

def main():
 assert shutil.disk_usage(tempfile.gettempdir()).free >= 1024**3
 mem=dict(line.split(':',1) for line in Path('/proc/meminfo').read_text().splitlines())
 assert int(mem['MemAvailable'].split()[0])*1024 >= 8*1024**3, 'Less than 8 GiB actual free RAM'
 stage=Path(tempfile.mkdtemp(prefix='su3-high-Ward-'))/'characters'
 sys.path.insert(0,str(HERE))
 from prepare_high_ward import prepare
 receipt=prepare(os.environ['WARD_DATA_ROOT'],stage)
 shutil.copy2(HERE/'high_ward_character_driver.py',stage/'high_ward_character_driver.py')
 emit(Type='progress',Stage='node-local-ready',Directory=str(stage),Host=socket.gethostname(),
      JobID=os.environ.get('SLURM_JOB_ID'),Receipt=receipt)
 subprocess.run([sys.executable,'-u',str(stage/'high_ward_character_driver.py')],check=True)
 result=json.loads((stage/'character-driver-result.json').read_text());assert result['Passed']
 archive=io.BytesIO();files=[]
 with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
  for p in sorted(stage.rglob('*')):
   if p.is_file() and '__pycache__' not in p.parts:
    raw=p.read_bytes();name=str(p.relative_to(stage));z.writestr(name,raw)
    files.append(dict(Path=name,Bytes=len(raw),SHA256=hashlib.sha256(raw).hexdigest()))
 raw=archive.getvalue();digest=hashlib.sha256(raw).hexdigest()
 for offset in range(0,len(raw),24576):
  part=raw[offset:offset+24576]
  emit(Type='archive-chunk',Offset=offset,Data=base64.b64encode(part).decode(),SHA256=hashlib.sha256(part).hexdigest())
 emit(Type='complete',Passed=True,ArchiveBytes=len(raw),ArchiveSHA256=digest,Files=files,Result=result)

if __name__=='__main__':main()
