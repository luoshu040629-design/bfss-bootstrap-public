"""Recursive bosonic symbol evaluation in the verified fusion basis.

No component polynomial or full many-leaf tensor is materialized. This is
the zero-contraction term of a Gram evaluator; quantum contractions are
not silently replaced by commuting-field multiplication.
"""
import datetime,importlib.util,json,time,traceback
from pathlib import Path
import numpy as np
from scipy import sparse
R=Path(__file__).resolve().parent
sp=importlib.util.spec_from_file_location('encoded_audit',R/'verify-encoded-fusion.py');A=importlib.util.module_from_spec(sp);sp.loader.exec_module(A)

class Evaluator:
    def __init__(self,root,prime,points,dagger=False,report=None):
        self.root=Path(root);self.f=A.SparseField(prime);self.points=points;self.dagger=dagger
        self.data={};self.values={};self.vertices={};self.report=report or (lambda **kw:None)
    def scale(self,a,z):
        p=self.f.p;d=self.f.f.d
        return self.f.mod(a[0]*z[0]+a[1]*(d*z[1]%p)),self.f.mod(a[0]*z[1]+a[1]*z[0])
    def zeros(self,shape):return tuple(sparse.csr_matrix(shape,dtype=np.int64) for _ in range(2))
    def matrix(self,data,name):return self.f.decode(data,name,dagger=self.dagger)
    def vertex(self,key,mu):
        ck=(key,mu)
        if ck in self.vertices:return self.vertices[ck]
        d=A.load(self.root,'vertex',key);shape=d['Dimensions'];full=self.matrix(d,str(mu));slices=[]
        for i in range(shape[2]):
            parts=[]
            for a in full:
                c=a.tocoo();mask=c.col%shape[2]==i
                parts.append(sparse.coo_matrix((c.data[mask],(c.row[mask],c.col[mask]//shape[2])),shape=shape[:2]).tocsr())
            slices.append(tuple(parts))
        self.vertices[ck]=slices;return slices
    def combine(self,color,spin,prev,field):
        # A field value is an 8 by 9 array in the product coordinate basis.
        z=np.stack([x.toarray() for x in field]);out=self.zeros((color[0][0].shape[0],spin[0][0].shape[0]))
        for j,s in enumerate(spin):
            ce=self.zeros(color[0][0].shape)
            for i,c in enumerate(color):ce=self.f.add(ce,self.scale(c,(int(z[0,i,j]),int(z[1,i,j]))))
            if self.f.zero(ce):continue
            out=self.f.add(out,self.f.product(self.f.product(ce,prev),A.transpose(s)))
        return out
    def evaluate(self,key):
        if key in self.values:return self.values[key]
        d=A.load(self.root,'sector',key);assert d['Grade'][2]==0,'Grassmann sectors require the exterior kernel'
        if d['BaseField'] is not None:
            out=[self.points[d['BaseField']]]
        else:
            grade=d['Grade'];field=self.points['P' if grade[1]>0 else 'X'];out=None
            for rec in d['Records']:
                prev=self.evaluate(rec['PrefixSectorID']);cc=self.vertex(rec['ColorVertexID'],rec['ColorMultiplicity']);ss=self.vertex(rec['SpinVertexID'],rec['SpinMultiplicity'])
                if out is None:out=[self.zeros((cc[0][0].shape[0],ss[0][0].shape[0])) for _ in range(d['PBWRows'])]
                l=self.matrix(d,rec['CoefficientArray']);entries={}
                for part,m in enumerate(l):
                    coo=m.tocoo()
                    for i,j,v in zip(coo.row,coo.col,coo.data):entries.setdefault((int(i),int(j)),[0,0])[part]=int(v)
                used=sorted({j for i,j in entries});coupled={j:self.combine(cc,ss,prev[j],field) for j in used}
                for (i,j),v in entries.items():out[i]=self.f.add(out[i],self.scale(coupled[j],v))
            assert out is not None
        assert len(out)==d['PBWRows'];self.values[key]=out
        self.report(Sector=key,Grade=d['Grade'],Rows=len(out),CachedSectors=len(self.values))
        return out

def independent_two_leaf(e,key):
    """Independent contraction order: first close both spin indices with fields."""
    d=A.load(e.root,'sector',key);assert sum(d['Grade'])==2 and d['Grade'][2]==0
    recs=d['Records'];basis=e.matrix(d,'Basis');raw=[]
    first=e.points['X' if d['Grade'][0]>0 else 'P'];second=e.points['P' if d['Grade'][1]>0 else 'X']
    for rec in recs:
        cv=A.load(e.root,'vertex',rec['ColorVertexID']);sv=A.load(e.root,'vertex',rec['SpinVertexID'])
        c=e.matrix(cv,str(rec['ColorMultiplicity']));s=e.matrix(sv,str(rec['SpinMultiplicity']))
        # Independent direct contraction in the original two-leaf tensor bases.
        result=e.zeros((c[0].shape[0],s[0].shape[0]));cols=[[],[]]
        for j in range(s[0].shape[0]):
            sj=tuple(sparse.csr_matrix(x[j].toarray().reshape(sv['Dimensions'][1:])) for x in s)
            w=e.f.product(e.f.product(first,sj),A.transpose(second))
            v=e.f.product(c,tuple(sparse.csr_matrix(x.toarray().reshape(-1,1)) for x in w))
            for part in range(2):cols[part].append(v[part])
        result=tuple(sparse.hstack(v,format='csr') for v in cols);raw.append((rec,result))
    out=None
    for rec,val in raw:
        l=e.matrix(d,rec['CoefficientArray']);assert l[0].shape[1]==1
        if out is None:out=[e.zeros(val[0].shape) for _ in range(d['PBWRows'])]
        for i in range(len(out)):out[i]=e.f.add(out[i],e.scale(val,(int(l[0][i,0]),int(l[1][i,0]))))
    return out

def main():
    assert json.loads((R/'fusion-modular-audit-result.json').read_text())['Passed']
    cfg=json.loads((R/'fusion-point-kernel-config.json').read_text())
    for n,h in cfg['Sources'].items():assert A.sha(R/n)==h,('source hash',n)
    manifest=json.loads((R/'projection-manifest.json').read_text());tests=[]
    def report(**kw):A.save(R/'fusion-point-kernel-progress.json',dict(Time=datetime.datetime.now().isoformat(),Stage='recursive-bosonic-symbols',**kw))
    try:
        for prime in A.PRIMES:
            rng=np.random.default_rng(20261127);points={name:(sparse.csr_matrix(rng.integers(0,prime,(8,9),dtype=np.int64)),sparse.csr_matrix((8,9),dtype=np.int64)) for name in ['X','P']}
            e=Evaluator(R,prime,points,report=report)
            small=[t for t in manifest['Sectors'] if t['Grade'] in [[2,0,0],[1,1,0],[0,2,0]]]
            for t in small:
                a=e.evaluate(t['ID']);b=independent_two_leaf(e,t['ID'])
                assert all(e.f.zero(e.f.sub(x,y)) for x,y in zip(a,b)),('independent two-leaf contraction',t['ID'],prime)
                tests.append(dict(ID=t['ID'],Prime=prime,Rows=len(a),IndependentTwoLeafReplay=True))
            large=[t for t in manifest['Sectors'] if t['Grade'] in [[3,0,0],[3,1,0],[5,0,0]]]
            for grade in [[3,0,0],[3,1,0],[5,0,0]]:
                t=max([x for x in large if x['Grade']==grade],key=lambda x:x['ExpectedRows']);start=time.monotonic();out=e.evaluate(t['ID'])
                tests.append(dict(ID=t['ID'],Prime=prime,Grade=grade,Rows=len(out),OutputShape=out[0][0].shape,Seconds=time.monotonic()-start,EvaluationCompleted=True))
        result=dict(Passed=True,Tests=tests,Primes=A.PRIMES,FullQuantumGramGenerated=False,Scope='zero-contraction bosonic symbols only; does not replace Moyal-Clifford quantum Gram products')
        A.save(R/'fusion-point-kernel-result.json',result);print(json.dumps(result),flush=True)
    except Exception:
        A.save(R/'fusion-point-kernel-result.json',dict(Passed=False,Error=traceback.format_exc(),Tests=tests));raise

if __name__=='__main__':main()
