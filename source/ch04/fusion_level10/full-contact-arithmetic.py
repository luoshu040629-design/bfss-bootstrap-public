"""Finite-field evaluation of exact reduced bosonic and fermionic contacts."""
import importlib.util,json
from pathlib import Path
R=Path(__file__).resolve().parent
s=importlib.util.spec_from_file_location('fermion_arithmetic',R/'fermion-map-arithmetic.py');F=importlib.util.module_from_spec(s);s.loader.exec_module(F)
A=F.A;Q=F.Q;scale=F.scale
def load(root,f):
    root=Path(root);receipt=json.loads((root/'complete-contact-map-result.json').read_text());assert receipt['Passed']
    path=root/'complete-contact-map-exact.json';assert A.sha(path)==receipt['OutputSHA256'];data=json.loads(path.read_text());groups=[]
    for g in data['Groups']:
        d={k:F.matrix(f,v,g['Shape']) for k,v in g['Fields'].items()}
        bar={k:F.matrix(f,v,g['Shape'],dagger=True) for k,v in g['Fields'].items()}
        q=Q.F(g['Weight']);weight=q.numerator*pow(q.denominator,f.p-2,f.p)%f.p
        groups.append(dict(g,D=d,Bar=bar,WeightResidue=weight))
    return data,groups
def apply(f,groups,matrices):
    out={}
    for g in groups:
        source=matrices.get(g['SourceBlock'])
        if source is None or f.zero(source):continue
        for left,right,phase in [('psi','psi',1),('X','P',f.f.ip),('P','X',-f.f.ip)]:
            if left not in g['D'] or right not in g['D']:continue
            val=scale(f,f.product(f.product(g['Bar'][left],source),A.transpose(g['D'][right])),(g['WeightResidue']*phase%f.p,0))
            target=g['TargetBlock']
            out[target]=f.add(out[target],val) if target in out else val
    return out
