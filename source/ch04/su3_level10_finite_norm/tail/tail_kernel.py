"""Exact point evaluation of the existing recursive SU(3) five-X basis.

No solver, Monte Carlo task, production data, or model is changed.  The
physical asymptotic assumptions are recorded separately from these algebraic
checks.  Coordinates below refer to the frozen rationalized-v2 row basis.
"""
import gzip,hashlib,json,time
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

W=Path(__file__).resolve().parent
R=Path('D:/CodexRuns/SU3-level10-fusion-20261127')
Z=(F(0),F(0));ONE=(F(1),F(0))
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[0],-a[1]
def mul(a,b):return a[0]*b[0]+2*a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def inv(a):
    d=a[0]*a[0]-2*a[1]*a[1];assert d
    return a[0]/d,-a[1]/d
def ser(a):return [str(x) for x in a]
def catalog(d):
    ans=[]
    for c in d['Catalog']:
        assert int(c['Imaginary']['Numerator'])==0,'Q(sqrt2) real coefficients required'
        s=c['Real'];assert s['SquareClassPrimes'] in ([],[2])
        q=F(int(s['Numerator']),int(s['Denominator']))
        ans.append((q,F(0)) if not s['SquareClassPrimes'] else (F(0),q))
    return ans
def sparse_rows(d,name):
    out=defaultdict(list);cat=catalog(d)
    for (i,j),k in d['Arrays'][name]['Entries']:out[i-1].append((j-1,cat[k-1]))
    return out
def transpose_exp(matrix,point,t):
    """Finite exact exponential of a nilpotent Chevalley generator."""
    m=[[F(v) for v in row] for row in matrix];n=len(point)
    term=list(point);out=list(point)
    for degree in range(1,n+1):
        term=[sum(m[i][j]*term[i] for i in range(n))*F(t,degree) for j in range(n)]
        if not any(term):return out
        out=[a+b for a,b in zip(out,term)]
    raise AssertionError('Chevalley matrix not nilpotent')

class Evaluate:
    def __init__(self,data):
        self.data=data;self.sec=data['Sectors'];self.ver=data['Vertices'];self.cg={};self.mat={}
        primitive=data['Extra']['rationalized-v2-primitive-operators.json']
        self.primitive=primitive
        original={x['Name']:x for x in data['Extra']['original-representations.json']['Representations']}
        self.original=original;weights={}
        for rec in primitive['PrimitiveRepresentations']:
            if rec['Name']=='spinor':continue
            rows=sparse_rows(primitive,rec['Name']);old=original[rec['Name']]['Weights']
            ww=[]
            for i in range(primitive['Arrays'][rec['Name']]['Shape'][0]):
                choices={tuple(old[j]) for j,q in rows[i]};assert len(choices)==1
                ww.append(next(iter(choices)))
            weights[rec['Group'],tuple(rec['Irrep'])]=ww
        weights['color',(0,0)]=[(0,0)];weights['spin',(0,0,0,0)]=[(0,0,0,0)]
        pending=[v for v in data['Extra']['fusion-plan.json']['Vertices'] if v['ID'] in self.ver]
        while pending:
            advanced=False
            for v in list(pending):
                ka,kb,kc=[(v['Group'],tuple(v[k])) for k in ('A','B','C')]
                if ka not in weights or kb not in weights:continue
                d=self.ver[v['ID']];wa,wb=weights[ka],weights[kb];out=[None]*d['Dimensions'][0]
                for arr in d['Arrays'].values():
                    for (i,j,k),ci in arr['Entries']:
                        ww=tuple(a+b for a,b in zip(wa[j-1],wb[k-1]));assert out[i-1] in (None,ww)
                        out[i-1]=ww
                assert all(w is not None for w in out)
                if kc in weights:assert weights[kc]==out
                else:weights[kc]=out
                pending.remove(v);advanced=True
            assert advanced,'weight dependency closure'
        self.weights=weights
    def vertex(self,key,mu,i):
        ck=key,mu
        if ck not in self.cg:
            d=self.ver[key];cat=catalog(d);out=defaultdict(list)
            for (o,a,b),ci in d['Arrays'][str(mu)]['Entries']:out[o-1].append((a-1,b-1,cat[ci-1]))
            self.cg[ck]=out
        return self.cg[ck][i]
    def matrix(self,key,name):
        ck=key,name
        if ck not in self.mat:self.mat[ck]=sparse_rows(self.sec[key],name)
        return self.mat[ck]
    def point(self,trial):
        """Generic complexified orbit of a center invariant under root-1 SU(2)."""
        c=self.original['color'];n=c['Dimension'];zero=[i for i,w in enumerate(c['Weights']) if not any(w)]
        assert len(zero)==2
        equations=[]
        for m in (c['E'][0],c['F'][0]):
            for j in range(n):
                row=[F(m[i][j]) for i in zero]
                if any(row):equations.append(row)
        a,b=equations[0];center=[F(0)]*n;center[zero[0]]=b;center[zero[1]]=-a
        assert any(center)
        assert all(sum(row[k]*center[zero[k]] for k in range(2))==0 for row in equations)
        # Sparse orbit points make exact evaluation much cheaper.  Root-2
        # followed by root-1 gives a nonzero highest color component while
        # preserving the SU(2)-stabilized center's conjugacy class.
        cp=transpose_exp(c['F'][1],center,trial+1)
        cp=transpose_exp(c['F'][0],cp,trial+2)
        if trial:
            cp=transpose_exp(c['E'][0],cp,trial)
            cp=transpose_exp(c['E'][1],cp,trial+1)
        v=self.original['vector'];sp=[F(0)]*v['Dimension']
        sp[0]=F(1);sp[4]=F(1)
        if trial:sp[8]=F(trial)
        if trial==2:sp[1]=F(1);sp[5]=F(2)
        def transformed(name,p):
            rows=sparse_rows(self.primitive,name)
            return [sumq(mul(q,(p[j],F(0))) for j,q in rows[i]) for i in range(len(p))]
        self.cp=transformed('color',cp);self.sp=transformed('vector',sp)
        self.eval.cache_clear()
        return {'Trial':trial,'OriginalColorCenter':[str(z) for z in center],
                'OriginalColorOrbitPoint':[str(z) for z in cp], 'OriginalVectorOrbitPoint':[str(z) for z in sp]}
    @lru_cache(None)
    def eval(self,sid,ci,si):
        d=self.sec[sid]
        if d['BaseField'] is not None:
            assert d['BaseField']=='X'
            return (mul(self.cp[ci],self.sp[si]),)
        n=d['Arrays']['BasisMetric']['Shape'][0];out=[Z]*n
        for rec in d['Records']:
            matrix=self.matrix(sid,rec['CoefficientArray']);size=d['Arrays'][rec['CoefficientArray']]['Shape'][1]
            raw=[Z]*size
            for pc,ec,c in self.vertex(rec['ColorVertexID'],rec['ColorMultiplicity'],ci):
                if not any(self.cp[ec]):continue
                for ps,es,s in self.vertex(rec['SpinVertexID'],rec['SpinMultiplicity'],si):
                    if not any(self.sp[es]):continue
                    factor=mul(mul(c,s),mul(self.cp[ec],self.sp[es]))
                    prev=self.eval(rec['PrefixSectorID'],pc,ps);assert len(prev)==size
                    for j,q in enumerate(prev):
                        if any(q):raw[j]=add(raw[j],mul(factor,q))
            for i,entries in matrix.items():
                for j,q in entries:
                    if any(raw[j]):out[i]=add(out[i],mul(q,raw[j]))
        return tuple(out)
    def highest(self,t):
        c=tuple(t['Color']);a,b,cc,d=t['Spin'];s=(2*(a+b+cc)+d,2*(b+cc)+d,2*cc+d,d)
        wc=self.weights['color',c];ws=self.weights['spin',tuple(t['Spin'])]
        assert wc.count(c)==ws.count(s)==1
        return self.eval(t['ID'],wc.index(c),ws.index(s))
def sumq(values):
    out=Z
    for v in values:out=add(out,v)
    return out

if __name__=='__main__':
    started=time.monotonic();archive=W/'tail-evaluation-closure.json.gz';data=json.loads(gzip.decompress(archive.read_bytes()))
    manifest=json.loads((R/'projection-manifest.json').read_text(encoding='utf-8-sig'))
    targets=[t for t in manifest['Sectors'] if t['Grade']==[5,0,0] and t['Color'][0]==t['Color'][1] and t['Spin'] in [[1,0,0,0],[3,0,0,0],[5,0,0,0]]]
    assert len(targets)==18
    e=Evaluate(data);maps=[];trials=[]
    for trial in range(3):
        trials.append(e.point(trial))
        for k,t in enumerate(targets):
            v=e.highest(t);assert any(any(z) for z in v),(t['Color'],t['Spin'],'zero orbit evaluation')
            pivot=next(i for i,z in enumerate(v) if any(z));normalized=[mul(q,inv(v[pivot])) for q in v]
            if trial==0:
                assert len(v)==t['ExpectedRows']
                rows=[]
                for j in range(len(v)):
                    if j==pivot:continue
                    row=[Z]*len(v);row[j]=ONE;row[pivot]=neg(normalized[j]);rows.append([ser(z) for z in row])
                maps.append(dict(SectorID=t['ID'],Color=t['Color'],Spin=t['Spin'],OriginalRows=len(v),RetainedRows=len(v)-1,
                                 TailRank=1,PivotRowOneBased=pivot+1,TailFunctional=[ser(z) for z in normalized],RetainedRowMap=rows))
            else:assert [ser(z) for z in normalized]==maps[k]['TailFunctional'],('held-out orbit exact identity',k,trial)
            print(json.dumps(dict(Trial=trial,Color=t['Color'],Spin=t['Spin'],Rows=len(v),Seconds=round(time.monotonic()-started,2))),flush=True)
    answer=dict(Schema='SU3-L10-exact-two-cluster-tail-kernel-v1',CoefficientField='Q(sqrt(2))',
                SourceArchiveSHA256=hashlib.sha256(archive.read_bytes()).hexdigest(),SourceSHA256=data['SourceSHA256'],
                TailModel='X_aI = r H_a n_I + lower powers; H in SU3 orbit of SU2-stabilized Cartan center',
                LeadingMapRankBound='CP2 multiplicity-free color irreps (p,p) times Sym5(vector) spins 1,3,5',
                SamplingIsNotPhysicalDomainProof=True,ExactOrbitTrials=trials,Maps=maps,
                RemovedRowDirections=sum(t['TailRank'] for t in maps),Seconds=time.monotonic()-started)
    (W/'exact-tail-kernel-maps.json').write_text(json.dumps(answer,indent=2),encoding='utf-8')
    print(json.dumps(dict(Passed=True,Maps=len(maps),Removed=answer['RemovedRowDirections'],Seconds=answer['Seconds'])))
