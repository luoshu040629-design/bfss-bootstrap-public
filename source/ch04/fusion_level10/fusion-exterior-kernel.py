"""Statistics-preserving fusion evaluation with Grassmann-valued fermions.

External Grassmann probes evaluate PBW symbols only. Canonical fermion
contractions must be performed with the full 128-component metric before
this evaluation; the probes do not replace the operator Clifford algebra.
"""
import datetime,importlib.util,json,time,traceback
from pathlib import Path
import numpy as np
from scipy import sparse
R=Path(__file__).resolve().parent
sp=importlib.util.spec_from_file_location('point',R/'fusion-point-kernel.py');M=importlib.util.module_from_spec(sp);sp.loader.exec_module(M)
A=M.A

class ExteriorEvaluator(M.Evaluator):
    def evaluate(self,key):
        if key in self.values:return self.values[key]
        d=A.load(self.root,'sector',key)
        if d['BaseField'] is not None:out=[self.points[d['BaseField']]]
        else:
            grade=d['Grade'];field=self.points['psi' if grade[2]>0 else 'P' if grade[1]>0 else 'X'];out=None
            for rec in d['Records']:
                prev=self.evaluate(rec['PrefixSectorID']);cc=self.vertex(rec['ColorVertexID'],rec['ColorMultiplicity']);ss=self.vertex(rec['SpinVertexID'],rec['SpinMultiplicity'])
                if out is None:out=[{} for _ in range(d['PBWRows'])]
                l=self.matrix(d,rec['CoefficientArray']);entries={}
                for part,m in enumerate(l):
                    coo=m.tocoo()
                    for i,j,v in zip(coo.row,coo.col,coo.data):entries.setdefault((int(i),int(j)),[0,0])[part]=int(v)
                coupled={}
                for j in sorted({j for i,j in entries}):
                    ans={}
                    for left,u in prev[j].items():
                        for right,z in field.items():
                            if left&right:continue
                            assert right==0 or right&(right-1)==0,'one new leaf at each recursion step'
                            sign=-1 if sum((left>>(bit+1)).bit_count() for bit in range(right.bit_length()) if (right>>bit)&1)%2 else 1
                            mask=left|right;v=self.combine(cc,ss,u,z)
                            if sign<0:v=self.scale(v,(self.f.p-1,0))
                            ans[mask]=self.f.add(ans.get(mask,self.zeros(v[0].shape)),v)
                    coupled[j]=ans
                for (i,j),coef in entries.items():
                    for mask,v in coupled[j].items():out[i][mask]=self.f.add(out[i].get(mask,self.zeros(v[0].shape)),self.scale(v,coef))
            assert out is not None
        self.values[key]=out;self.report(Sector=key,Grade=d['Grade'],Rows=len(out),CachedSectors=len(self.values))
        return out

def bilinear_direct(e,d,first,second):
    out=None
    for rec in d['Records']:
        cd=A.load(e.root,'vertex',rec['ColorVertexID']);sd=A.load(e.root,'vertex',rec['SpinVertexID'])
        c=e.matrix(cd,str(rec['ColorMultiplicity']));s=e.matrix(sd,str(rec['SpinMultiplicity']));cols=[[],[]]
        for j in range(s[0].shape[0]):
            sj=tuple(sparse.csr_matrix(x[j].toarray().reshape(sd['Dimensions'][1:])) for x in s)
            w=e.f.product(e.f.product(first,sj),A.transpose(second))
            v=e.f.product(c,tuple(sparse.csr_matrix(x.toarray().reshape(-1,1)) for x in w))
            for part in range(2):cols[part].append(v[part])
        value=tuple(sparse.hstack(v,format='csr') for v in cols);l=e.matrix(d,rec['CoefficientArray']);assert l[0].shape[1]==1
        if out is None:out=[e.zeros(value[0].shape) for _ in range(d['PBWRows'])]
        for i in range(len(out)):out[i]=e.f.add(out[i],e.scale(value,(int(l[0][i,0]),int(l[1][i,0]))))
    return out

def main():
    cfg=json.loads((R/'fusion-exterior-kernel-config.json').read_text())
    for n,h in cfg['Sources'].items():assert A.sha(R/n)==h,('source hash',n)
    assert json.loads((R/'fusion-point-kernel-result.json').read_text())['Passed']
    manifest=json.loads((R/'projection-manifest.json').read_text());tests=[]
    grades=sorted({tuple(t['Grade']) for t in manifest['Sectors']});selected=[max([t for t in manifest['Sectors'] if tuple(t['Grade'])==g],key=lambda t:t['ExpectedRows']) for g in grades]
    try:
        for p in A.PRIMES:
            rng=np.random.default_rng(20261128)
            def random_matrix(shape):return sparse.csr_matrix(rng.integers(0,p,shape,dtype=np.int64)),sparse.csr_matrix(shape,dtype=np.int64)
            points={'X':{0:random_matrix((8,9))},'P':{0:random_matrix((8,9))},'psi':{1<<j:random_matrix((8,16)) for j in range(3)}}
            def report(**kw):A.save(R/'fusion-exterior-kernel-progress.json',dict(Time=datetime.datetime.now().isoformat(),Stage='recursive-exterior-symbols',Prime=p,TestsPassed=len(tests),**kw))
            e=ExteriorEvaluator(R,p,points,report=report)
            for t in selected:
                start=time.monotonic();v=e.evaluate(t['ID'])
                assert len(v)==t['ExpectedRows']
                assert all(mask.bit_count()==t['Grade'][2] for row in v for mask in row),'fermion degree preserved'
                tests.append(dict(Prime=p,Grade=t['Grade'],Rows=len(v),Seconds=time.monotonic()-start,Passed=True))
            for t in [t for t in manifest['Sectors'] if t['Grade']==[0,0,2]]:
                d=A.load(R,'sector',t['ID']);v=e.evaluate(t['ID'])
                ab=bilinear_direct(e,d,points['psi'][1],points['psi'][2]);ba=bilinear_direct(e,d,points['psi'][2],points['psi'][1])
                for row,x,y in zip(v,ab,ba):assert e.f.zero(e.f.sub(row[3],e.f.sub(x,y))),('two-fermion exterior sign',t['ID'],p)
                tests.append(dict(Prime=p,ID=t['ID'],IndependentFermionExchangeReplay=True,Passed=True))
            lowpoints=dict(points,psi={1:points['psi'][1],2:points['psi'][2]});low=ExteriorEvaluator(R,p,lowpoints)
            t=next(t for t in selected if t['Grade']==[0,0,3]);v=low.evaluate(t['ID'])
            assert all(all(low.f.zero(x) for x in row.values()) for row in v),'three fermions vanish with only two exterior generators'
            tests.append(dict(Prime=p,ExteriorDimensionTwoCubicVanishing=True,Passed=True))
        A.save(R/'fusion-exterior-kernel-result.json',dict(Passed=True,Tests=tests,GradesCovered=len(grades),
             FullFermionAntisymmetryRetained=True,FullQuantumGramGenerated=False,Scope='PBW symbol evaluation; full canonical contractions remain separate'))
    except Exception:
        A.save(R/'fusion-exterior-kernel-result.json',dict(Passed=False,Error=traceback.format_exc(),Tests=tests));raise

if __name__=='__main__':main()
