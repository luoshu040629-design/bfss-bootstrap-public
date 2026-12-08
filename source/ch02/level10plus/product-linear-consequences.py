"""Derive exact affine consequences without removing any product identity."""
import importlib.util,json
from pathlib import Path
spec=importlib.util.spec_from_file_location('algebra',Path(__file__).with_name('incremental-algebra.py'))
a=importlib.util.module_from_spec(spec);spec.loader.exec_module(a)

def affine(doc):
    assert len(doc['Indices'])==len(doc['Coefficients'])
    out={}
    for j,v in zip(doc['Indices'],doc['Coefficients']):
        value=a.add(out.get((j,),{}),a.decode(v))
        if value:out[(j,)]=value
        else:out.pop((j,),None)
    if doc['Constant']:out[()]=a.decode(doc['Constant'])
    return out

def add_scaled(target,source,scale):
    for m,c in source.items():
        value=a.add(target.get(m,{}),a.mul(c,scale))
        if value:target[m]=value
        else:target.pop(m,None)

def multiply(left,right):
    out={}
    for m,c in left.items():
        for n,d in right.items():add_scaled(out,{tuple(sorted(m+n)):a.mul(c,d)},a.ONE)
    return out

def derive(relations):
    products={};groups={};rows=[];certificates=[]
    for relation in relations:
        j=relation['Index'];assert j not in products
        factors=relation['AffineFactors'];assert len(factors)==2
        products[j]=multiply(*[affine(doc) for doc in factors])
    for j,p in products.items():
        assert all(not(set(m)&set(products)) for m in p),'auxiliary product coordinate in original factor'
        degree=max(map(len,p),default=-1);equation={(j,):a.ONE}
        if degree<=1:
            add_scaled(equation,p,{1:a.Q(-1)})
            kind='affine-product'
        else:
            assert degree==2
            leading=p[min(p)];normal={m:a.mul(c,a.inv(leading)) for m,c in p.items()}
            signature=json.dumps([[m,a.encode(c)] for m,c in sorted(normal.items())],separators=(',',':'))
            if signature not in groups:
                groups[signature]=(j,leading);continue
            representative,scale=groups[signature]
            add_scaled(equation,{(representative,):a.ONE},a.mul({1:a.Q(-1)},a.mul(leading,a.inv(scale))))
            kind='proportional-products'
        # Independently expand the auxiliary coordinates in every consequence.
        residual={}
        for m,c in equation.items():
            assert len(m)<=1
            add_scaled(residual,products[m[0]] if m and m[0] in products else {m:a.ONE},c)
        assert not residual,'derived consequence does not vanish as an exact polynomial'
        js=sorted(m[0] for m in equation if m)
        rows.append(dict(Indices=js,Coefficients=[a.encode(equation[(i,)]) for i in js],Constant=a.encode(equation.get((),{}))))
        certificates.append(dict(ProductIndex=j,Kind=kind,ExactPolynomialResidualZero=True))
    return rows,dict(Passed=True,Products=len(products),AdditionalLinearEquations=len(rows),QuadraticProportionalityClasses=len(groups),AllConsequencesExactlyVerified=True,AllOriginalProductIdentitiesStillMandatory=True,Certificates=certificates)
