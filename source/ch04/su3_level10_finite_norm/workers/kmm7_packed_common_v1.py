"""Immutable paths and allocation checks for dedicated big/shared small cones."""
import hashlib,json,os,re,socket,subprocess
from pathlib import Path
R=Path('/WORK/yangzhenb_work/bfss-l9-delta-20261026/bfss-l9-delta/output/partial-sdp-20261113-x0p4/local-control/runs/SU3-level10-fusion-20261127/ee763812891a')
F=R/'finite-norm-sdp-20261204';L=F/'finite-form-strictness-v2/k-minmax-seven-v1';H=Path('/home/yangzhenb/bfss-su3-recovery-20261203/finite-norm-sdp-20261204');B='/rmprog/slurm/v22.05.7/bin/';P=L/'packed-distribution-v1'
def read(p):return json.loads(Path(p).read_text())
def save(p,d):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);t=p.with_name(p.name+'.%d.tmp'%os.getpid());t.write_text(json.dumps(d,indent=2));t.replace(p)
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for z in iter(lambda:f.read(4*1024*1024),b''):h.update(z)
 return h.hexdigest()
def numbers(text):
 out=[]
 for token in text.split(','):
  a=token.split('-');out.extend(range(int(a[0]),int(a[-1])+1))
 assert len(out)==len(set(out));return out
def allocation(job,components=2):
 cpus={};hosts=[];roles={}
 for component in range(components):
  key=job+'+'+str(component) if components>1 else job
  raw=subprocess.check_output([B+'scontrol','show','job','-dd',key],universal_newlines=True,timeout=25)
  group=[]
  for names,ids in re.findall(r'Nodes=(\S+)\s+CPU_IDs=(\S+)',raw):
   for host in subprocess.check_output([B+'scontrol','show','hostnames',names],universal_newlines=True,timeout=25).split():
    assert host not in cpus;cpus[host]=numbers(ids);roles[host]='big' if component==0 else 'small';group.append(host)
  hosts+=sorted(group)
 return dict(JobID=job,LogicalHosts={str(i):host for i,host in enumerate(hosts)},AllocatedCPUIds=cpus,Roles=roles,PhysicalCPUCount=sum(map(len,cpus.values())),OnlyOwnedCPUs=True)
def bind_worker(plan,rpn):
 host=socket.gethostname().split('.')[0];logical=next(int(i) for i,n in plan['LogicalHosts'].items() if n==host);local=int(os.environ['SLURM_LOCALID']);rank=logical*rpn+local
 assert 0<=local<rpn;cpus=set(plan['AllocatedCPUIds'][host]);assert cpus<=os.sched_getaffinity(0);os.sched_setaffinity(0,cpus)
 raw={k:os.environ.get(k) for k in ['SLURM_PROCID','SLURM_NTASKS','SLURM_NNODES','SLURM_NODEID','SLURM_LOCALID','PMIX_RANK']}
 os.environ.update(SLURM_PROCID=str(rank),SLURM_NTASKS=str(len(plan['LogicalHosts'])*rpn),SLURM_NNODES=str(len(plan['LogicalHosts'])),SLURM_NODEID=str(logical),SLURM_LOCALID=str(local),OMPI_MCA_hwloc_base_binding_policy='none',OMPI_MCA_mpi_yield_when_idle='1',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
 return rank,logical,local,dict(Node=host,AppliedCPUs=sorted(cpus),OnlyOwnedCPUs=True,RawSlurm=raw)
