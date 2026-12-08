"""Recursive PBW evaluation in the exactly rationalized component gauge.

Physical Gram traces require the stored component metric. Returned arrays
are divided by the component and multiplicity positive radical scales.
This is a symbol evaluator, not a replacement for quantum contractions.
"""
import importlib.util,json
from pathlib import Path
import numpy as np
from scipy import sparse
R=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('exterior',R/'fusion-exterior-kernel.py');E=importlib.util.module_from_spec(spec);spec.loader.exec_module(E)
A=E.A

class IntegerSparseField(A.SparseField):
    def mod(self,a):
        assert np.issubdtype(a.dtype,np.integer),('noninteger finite-field storage',str(a.dtype))
        return super().mod(a)
    def product(self,a,b):
        assert all(np.issubdtype(x.dtype,np.integer) for x in a+b),'floating-point finite-field multiplication forbidden'
        return super().product(a,b)

A.SparseField=IntegerSparseField

class RationalEvaluator(E.ExteriorEvaluator):
    def __init__(self,root,prime,points,dagger=False,report=None):
        super().__init__(root,prime,points,dagger,report)
        receipt=json.loads((self.root/'rational-gauge-v2-result.json').read_text());assert receipt['Passed']
        idx=self.root/'rational-gauge-v2-index.json';assert A.sha(idx)==receipt['IndexSHA256']
        self.index={x['Path']:x for x in json.loads(idx.read_text())['Artifacts']}
        gr=json.loads((self.root/'radical-gauge-result.json').read_text());gp=self.root/'exact-radical-gauge.json';assert A.sha(gp)==gr['OutputSHA256']
        self.gauge=json.loads(gp.read_text())
        self.profiles={(x['Group'],tuple(x['Irrep'])):x['SquareClasses'] for x in self.gauge['RepresentationComponentProfiles']}
        # Scale the elementary fields as well as the recursive coefficients.
        self.points={}
        for name,masks in points.items():
            spin=[0,0,0,1] if name=='psi' else [1,0,0,0]
            left=self.component_diagonal('color',[1,1],inverse=True);right=self.component_diagonal('spin',spin,inverse=True)
            self.points[name]={mask:self.f.product(self.f.product(left,v),right) for mask,v in masks.items()}
    def root_product(self,ps):
        z=(1,0)
        for p in ps:z=self.f.f.mul(z,self.f.f.root(p))
        return z
    def component_diagonal(self,group,irrep,inverse=False,squared=False):
        vals=[self.root_product(ps) for ps in self.profiles[(group,tuple(irrep))]]
        if squared:vals=[self.f.f.mul(x,x) for x in vals]
        if inverse:vals=[self.f.f.inv(x) for x in vals]
        return tuple(sparse.diags(np.array([x[k] for x in vals],dtype=np.int64),dtype=np.int64,format='csr') for k in range(2))
    def load(self,kind,key):
        ck=(kind,key)
        if ck not in self.data:
            name='rationalized-v2-'+('vertices' if kind=='vertex' else 'sectors')+'/'+key+'.json'
            p=self.root/name;assert A.sha(p)==self.index[name]['OutputSHA256']
            d=json.loads(p.read_text());assert d['ExactPositiveSquareRootReplay'] and d['CoefficientField']=='Q(i,sqrt(2))'
            self.data[ck]=d
        return self.data[ck]
    def vertex(self,key,mu):
        ck=(key,mu)
        if ck not in self.vertices:
            d=self.load('vertex',key);shape=d['Dimensions'];full=self.matrix(d,str(mu));slices=[]
            for i in range(shape[2]):
                parts=[]
                for a in full:
                    c=a.tocoo();mask=c.col%shape[2]==i
                    parts.append(sparse.coo_matrix((c.data[mask],(c.row[mask],c.col[mask]//shape[2])),shape=shape[:2]).tocsr())
                slices.append(tuple(parts))
            self.vertices[ck]=slices
        return self.vertices[ck]
    def evaluate(self,key):
        if key in self.values:return self.values[key]
        d=self.load('sector',key)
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
                for j in sorted({j for i,j in entries}):
                    coupled={}
                    for left,u in prev[j].items():
                        for right,z in field.items():
                            if left&right:continue
                            assert right==0 or right&(right-1)==0
                            sign=-1 if sum((left>>(bit+1)).bit_count() for bit in range(right.bit_length()) if (right>>bit)&1)%2 else 1
                            mask=left|right;v=self.combine(cc,ss,u,z)
                            if sign<0:v=self.scale(v,(self.f.p-1,0))
                            coupled[mask]=self.f.add(coupled.get(mask,self.zeros(v[0].shape)),v)
                    for (i,jj),coef in entries.items():
                        if jj!=j:continue
                        for mask,v in coupled.items():out[i][mask]=self.f.add(out[i].get(mask,self.zeros(v[0].shape)),self.scale(v,coef))
            assert out is not None
        self.values[key]=out;self.report(Sector=key,Grade=d['Grade'],Rows=len(out),CachedSectors=len(self.values))
        return out
    def restore_original_component(self,key,row,value):
        d=self.load('sector',key)
        a=self.component_diagonal('color',d['Color']);b=self.component_diagonal('spin',d['Spin'])
        z=self.root_product(self.gauge['Sectors'][key][row]['PrimeFactors'])
        return self.scale(self.f.product(self.f.product(a,value),b),z)

