"""Shared I/O and measured Slurm resource selection for the new K interval."""
import hashlib,json,subprocess,time
from pathlib import Path
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'));ROOT=H/'K-interval-expansion-v1/native-solve-v1';R=Path('/WORK/yangzhenb_work/bfss-l9-delta-20261026/bfss-l9-delta/output/partial-sdp-20261113-x0p4/local-control/runs/SU3-level10-fusion-20261127/ee763812891a');PY=str(R/'runtime-py311/bin/python');B='/rmprog/slurm/v22.05.7/bin/'
def read(p):return json.loads(Path(p).read_text())
def save(p,d):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for data in iter(lambda:f.read(4*1024**2),b''):h.update(data)
 return h.hexdigest()
def alive(pid):
 p=Path('/proc')/str(pid)/'cmdline';return p.is_file() and bool(p.read_bytes())
def command(args):
 for attempt in range(3):
  try:return subprocess.check_output(args,universal_newlines=True,timeout=18)
  except (subprocess.TimeoutExpired,subprocess.CalledProcessError):
   if attempt==2:raise
   time.sleep(2**attempt)
def resources():
 excluded=set(command([B+'sinfo','-h','-N','-p','gnall','-o','%N']).split())|{'ibc12b11n27','ibc11b11n35','ibc13b07n04'};health=H/'unrestricted-equation-node-health-v1.json'
 if health.is_file():excluded.update(read(health).get('UnavailableNodes',{}))
 limits=[]
 for line in command([B+'sacctmgr','-nP','show','assoc','where','user=yangzhenb','format=GrpTRES']).splitlines():
  for item in line.replace('|',',').split(','):
   if item.startswith('cpu='):limits.append(int(item[4:]))
 assert limits,'Cannot determine account CPU quota';quota=min(limits);jobs=[]
 for line in command([B+'squeue','-h','-u','yangzhenb','-o','%i|%200j|%T|%C|%N']).splitlines():
  x=line.split('|');jobs.append(dict(JobID=x[0],Name=x[1].strip(),State=x[2],CPUs=int(x[3]),Nodes=x[4]))
 running=sum(j['CPUs'] for j in jobs if j['State'] in ['RUNNING','COMPLETING','CONFIGURING']);pool={}
 for line in command([B+'sinfo','-h','-N','-p','cnall,cnmix,memtest,cntest','-o','%N|%t|%C|%e|%P']).splitlines():
  x=line.split('|')
  try:free=int(x[2].split('/')[1]);mem=int(x[3])
  except (ValueError,IndexError):continue
  if x[0] in excluded or x[1] not in ['idle','mix'] or mem<131072 or not free:continue
  pool[x[0]]=dict(Node=x[0],CPUs=free,FreeMemoryMiB=mem,Partition=x[4].rstrip('*'))
 return quota,running,pool,excluded,jobs
def choose(orders,pool,budget,reserved):
 desired=(sum(n**3 for n in orders)+max(orders)**3-1)//max(orders)**3;choices=[]
 for partition in {r['Partition'] for r in pool.values()}:
  nodes=[r for r in pool.values() if r['Partition']==partition and r['Node'] not in reserved]
  for count in range(1,min(desired,len(nodes),budget)+1):
   candidates=sorted(nodes,key=lambda r:(-min(r['CPUs'],budget//count),-r['FreeMemoryMiB'],r['Node']))[:count];pernode=min(budget//count,min(r['CPUs'] for r in candidates))
   if pernode:choices.append(dict(Partition=partition,Nodes=[r['Node'] for r in candidates],NodeCount=count,RanksPerNode=pernode,Ranks=count*pernode,DesiredNodeGroups=desired,NodeGroupsDerivedFrom='ceil(sum(order^3)/max(order^3))'))
 return max(choices,key=lambda a:(a['NodeCount'],a['Ranks'])) if choices else None
def iterations(path):
 p=Path(path)
 if not p.is_file():return []
 text=p.read_text();i=text.find('[')+1;rows=[];decoder=json.JSONDecoder()
 if not i:return []
 while i<len(text):
  while i<len(text) and (text[i].isspace() or text[i]==','):i+=1
  if i==len(text) or text[i]==']':break
  try:r,i=decoder.raw_decode(text,i)
  except ValueError:break
  if isinstance(r,dict) and 'iteration' in r:rows.append(r)
 return rows
