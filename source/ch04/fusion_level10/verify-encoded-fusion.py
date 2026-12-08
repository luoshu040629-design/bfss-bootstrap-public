"""Replay encoded fusion identities with exact sparse F_p^2 arithmetic.

This validates reductions at three primes; it is not a global moment rank,
CRT reconstruction, or a numerical SDP certificate.
"""
import argparse,datetime,hashlib,json,os,time,traceback
try:
    import resource
except ImportError:
    resource=None  # Windows local verification; cluster workers provide RSS.
from pathlib import Path
import numpy as np
from scipy import sparse
from finite_field import QuadraticField

PRIMES=(1000033,1000037,1000081)

def save(path,data):
    path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_name(path.name+'.'+str(os.getpid())+'.tmp')
    tmp.write_text(json.dumps(data,indent=2));tmp.replace(path)

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

class SparseField:
    def __init__(self,p):self.f=QuadraticField(p);self.p=p
    def mod(self,a):
        a=a.tocsr();a.sum_duplicates();a.data%=self.p;a.eliminate_zeros();return a
    def add(self,a,b):return tuple(self.mod(x+y) for x,y in zip(a,b))
    def sub(self,a,b):return tuple(self.mod(x-y) for x,y in zip(a,b))
    def product(self,a,b):
        k=a[0].shape[1]
        if k*(self.p-1)**2>np.iinfo(np.int64).max//2:raise OverflowError('exact sparse dot requires chunking')
        ac=self.mod(a[0]@b[0]);bd=self.mod(a[1]@b[1]);ad=self.mod(a[0]@b[1]);bc=self.mod(a[1]@b[0])
        return self.mod(ac+self.f.d*bd),self.mod(ad+bc)
    def zero(self,a):return all(self.mod(x.copy()).nnz==0 for x in a)
    def identity(self,n):return sparse.eye(n,dtype=np.int64,format='csr'),sparse.csr_matrix((n,n),dtype=np.int64)
    def decode(self,data,name,dagger=False):
        packet=data['Arrays'][name];shape=tuple(packet['Shape']);entries=packet['Entries']
        assert len(shape)>=2 and all(isinstance(n,int) and n>0 for n in shape)
        nrow=shape[0];ncol=int(np.prod(shape[1:]));rows=[];cols=[];vals=[[],[]]
        cat=[self.f.coefficient(c,dagger=dagger) for c in data['Catalog']]
        seen=set()
        for idx,ci in entries:
            assert len(idx)==len(shape) and all(1<=i<=n for i,n in zip(idx,shape))
            row=idx[0]-1;col=0
            for i,n in zip(idx[1:],shape[1:]):col=col*n+i-1
            assert (row,col) not in seen,'duplicate encoded sparse coordinate'
            seen.add((row,col));rows.append(row);cols.append(col)
            z=cat[ci-1];vals[0].append(z[0]);vals[1].append(z[1])
        return tuple(self.mod(sparse.coo_matrix((np.asarray(v,dtype=np.int64),(rows,cols)),shape=(nrow,ncol))) for v in vals)

def transpose(a):return tuple(x.T.tocsr() for x in a)

def load(root,kind,key):
    path=root/('encoded-sectors' if kind=='sector' else 'encoded-vertices')/(key+'.json')
    receipt=json.loads((root/'encoding-completed'/(kind+'-'+key+'.json')).read_text())
    assert receipt['Passed'] and receipt['OutputSHA256']==sha(path),'encoded artifact provenance'
    d=json.loads(path.read_text());assert d['ID']==key and d['ExactEncodingReplay'] and d['IndexBase']==1
    return d

def verify_one(root,task,p):
    kind=task['Kind'];key=task['ID'];d=load(root,kind,key);f=SparseField(p);checks=0
    if kind=='vertex':
        mats={name:f.decode(d,name) for name in d['Arrays']}
        bars={name:transpose(f.decode(d,name,dagger=True)) for name in d['Arrays']}
        for name,a in mats.items():
            for other,b in bars.items():
                residual=f.product(a,b)
                if name==other:residual=f.sub(residual,f.identity(a[0].shape[0]))
                assert f.zero(residual),('CG orthonormality',key,p,name,other)
                checks+=1
    else:
        basis=f.decode(d,'Basis');bar=transpose(f.decode(d,'Basis',dagger=True));metric=f.decode(d,'BasisMetric')
        assert f.zero(f.sub(f.product(basis,bar),metric)),('basis metric',key,p);checks+=1
        for rec in d['Records']:
            pref=load(root,'sector',rec['PrefixSectorID']);bp=f.decode(pref,'Basis')
            l=f.decode(d,rec['CoefficientArray']);columns=np.asarray(rec['OriginalColumns'],dtype=np.int64)-1
            assert len(set(columns.tolist()))==len(columns),'distinct original path columns'
            original=tuple(x[:,columns].tocsr() for x in basis)
            assert f.zero(f.sub(f.product(l,bp),original)),('original recursion replay',key,p,rec['PrefixSectorID'])
            checks+=1
    return checks

def run(root,worker):
    config=json.loads((root/('modular-audit-worker-%d.json'%worker)).read_text())
    for name,digest in config['Sources'].items():assert sha(root/name)==digest,('source hash',name)
    tasks=config['Tasks'];results=[];started=time.monotonic()
    def report(stage,**more):
        save(root/'modular-audit-workers'/('%d.json'%worker),dict(Stage=stage,Time=datetime.datetime.now().isoformat(),
            JobID=os.environ.get('SLURM_JOB_ID'),Worker=worker,Done=len(results),Total=len(tasks)*len(PRIMES),
            PeakRSSKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss if resource else None,**more))
    try:
        for task in tasks:
            for p in PRIMES:
                report('replaying-finite-field-identities',Kind=task['Kind'],ID=task['ID'],Prime=p)
                checks=verify_one(root,task,p)
                results.append(dict(Kind=task['Kind'],ID=task['ID'],Prime=p,IdentityChecks=checks,Passed=True))
        save(root/'modular-audit-results'/('%d.json'%worker),dict(Passed=True,Worker=worker,Tests=results,
            Seconds=time.monotonic()-started,Primes=PRIMES,Scope='encoded fusion basis identities only; no global moment rank or SDP claim'))
        report('modular-fusion-audit-complete',Passed=True)
    except Exception:
        err=traceback.format_exc();save(root/'modular-audit-failures'/('%d.json'%worker),dict(Error=err,Worker=worker,TestsPassed=len(results)))
        report('failed',Error=err);raise

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,default=Path(__file__).resolve().parent);ap.add_argument('--worker',type=int,required=True)
    args=ap.parse_args();run(args.root,args.worker)
