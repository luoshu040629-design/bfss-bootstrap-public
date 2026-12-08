"""Exact modular application of the reduced full Clifford contraction map."""
import importlib.util,json
from pathlib import Path
import numpy as np
from scipy import sparse
R=Path(__file__).resolve().parent
def module(name,file):
    spec=importlib.util.spec_from_file_location(name,R/file);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
Q=module('q4','exact-q4-v2.py');A=module('audit','verify-encoded-fusion.py')

def scale(f,a,z):return f.mod(a[0]*z[0]+a[1]*(f.f.d*z[1]%f.p)),f.mod(a[0]*z[1]+a[1]*z[0])
def matrix(f,entries,shape,dagger=False):
    rows=[];cols=[];vs=[[],[]]
    for ij,q in entries:
        z=Q.embed(Q.parse(q),f.f,dagger=dagger);rows.append(ij[0]);cols.append(ij[1]);vs[0].append(z[0]);vs[1].append(z[1])
    return tuple(f.mod(sparse.coo_matrix((np.array(v,dtype=np.int64),(rows,cols)),shape=shape)) for v in vs)
def load(root,f):
    root=Path(root);receipt=json.loads((root/'fermion-contact-map-v2-result.json').read_text());assert receipt['Passed']
    path=root/'fermion-contact-map-v2-exact.json';assert A.sha(path)==receipt['OutputSHA256']
    data=json.loads(path.read_text());groups=[]
    for g in data['Groups']:
        d=matrix(f,g['Entries'],g['Shape']);bar=matrix(f,g['Entries'],g['Shape'],dagger=True)
        q=Q.F(g['Weight']);weight=q.numerator*pow(q.denominator,f.p-2,f.p)%f.p
        groups.append(dict(g,D=d,Bar=bar,WeightResidue=weight))
    return data,groups
def apply(f,groups,matrices):
    out={}
    for g in groups:
        source=matrices.get(g['SourceBlock'])
        if source is None or f.zero(source):continue
        val=scale(f,f.product(f.product(g['Bar'],source),A.transpose(g['D'])),(g['WeightResidue'],0));target=g['TargetBlock']
        if target in out:out[target]=f.add(out[target],val)
        else:out[target]=val
    return out
