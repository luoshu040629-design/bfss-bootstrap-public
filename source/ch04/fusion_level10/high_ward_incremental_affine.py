"""Exact second-stage affine reduction without eliminating the old system again."""
try:
    from . import ward_auxiliary as A
except ImportError:
    import ward_auxiliary as A
ONE=A.ONE;ZERO=A.ZERO;CONSTANT='__affine_one__'


def substitute(record,chart,passthrough=()):
    """Pull one equality through a cached affine chart, keeping auxiliary columns."""
    coefficients={};rhs=A.parse(record.get('RHS',0));keep=set(map(str,passthrough))
    for variable,value in record['Coefficients'].items():
        variable=str(variable);value=A.parse(value)
        if value==ZERO:continue
        if variable in keep:
            mapped=dict(Offset=ZERO,Terms={variable:ONE})
        else:
            mapped=chart[variable]
        shift=A.mul(value,A.parse(mapped['Offset']));rhs=A.add(rhs,(-shift[0],-shift[1]))
        A.axpy(coefficients,{str(k):A.parse(v) for k,v in mapped['Terms'].items()},value)
    return dict(Coefficients=coefficients,RHS=rhs)


def compose(old_chart,new_chart):
    """Compose coordinate or Gram-entry affine maps without rebuilding a tensor."""
    result={}
    for variable,mapped in old_chart.items():
        transformed=substitute(dict(Coefficients=mapped['Terms']),new_chart)
        rhs=transformed['RHS']
        result[str(variable)]=dict(Offset=A.add(A.parse(mapped['Offset']),(-rhs[0],-rhs[1])),
            Terms=transformed['Coefficients'])
    return result


def reduce(rows,variables,auxiliary_columns=(),admitted_prior_auxiliary_rows=None):
    variables=list(map(str,variables));aux=list(map(str,auxiliary_columns))
    assert len(set(variables+aux))==len(variables)+len(aux) and CONSTANT not in variables+aux
    if aux and admitted_prior_auxiliary_rows is None:
        raise ValueError('Provide the admitted old auxiliary couplings explicitly before joint elimination')
    inputs=list(admitted_prior_auxiliary_rows or [])+list(rows);packed=[]
    for record in inputs:
        row={str(k):A.parse(v) for k,v in record['Coefficients'].items() if A.parse(v)!=ZERO}
        assert set(row)<=set(variables+aux)
        rhs=A.parse(record.get('RHS',0))
        if rhs!=ZERO:row[CONSTANT]=(-rhs[0],-rhs[1])
        packed.append(row)
    projected=A.eliminate_auxiliaries(packed,aux);basis={};retained=[]
    for original,witness0 in projected['RetainedEquations']:
        row=dict(original);witness=dict(witness0)
        for pivot,(old,combination) in basis.items():
            factor=row.get(pivot,ZERO)
            if factor!=ZERO:
                factor=(-factor[0],-factor[1]);A.axpy(row,old,factor);A.axpy(witness,combination,factor)
        candidates=[v for v in variables if row.get(v,ZERO)!=ZERO]
        if not candidates:
            if row.get(CONSTANT,ZERO)!=ZERO:
                return dict(Consistent=False,ExactContradiction=row,Witness=witness,OldSystemReeliminated=False)
            continue
        pivot=candidates[0];scale=A.inv(row[pivot]);row={k:A.mul(scale,v) for k,v in row.items()}
        witness={k:A.mul(scale,v) for k,v in witness.items()};basis[pivot]=(row,witness);retained.append(row)
    free=[v for v in variables if v not in basis]
    chart={v:dict(Offset=ZERO,Terms={v:ONE}) for v in free}
    for pivot,(row,_) in reversed(list(basis.items())):
        c=row.get(CONSTANT,ZERO);offset=(-c[0],-c[1]);terms={}
        for v,q in row.items():
            if v in (pivot,CONSTANT):continue
            q=(-q[0],-q[1]);mapped=chart[v];offset=A.add(offset,A.mul(q,mapped['Offset']));A.axpy(terms,mapped['Terms'],q)
        chart[pivot]=dict(Offset=offset,Terms=terms)
    for row,_ in projected['RetainedEquations']:
        offset=row.get(CONSTANT,ZERO);terms={}
        for v,q in row.items():
            if v==CONSTANT:continue
            offset=A.add(offset,A.mul(q,chart[v]['Offset']));A.axpy(terms,chart[v]['Terms'],q)
        assert offset==ZERO and not terms,'Exact affine substitution replay'
    return dict(Consistent=True,OldVariables=variables,NewFreeVariables=free,NewEqualityRank=len(basis),
        Chart=chart,RowWitnesses=[w for _,w in basis.values()],AuxiliaryRank=projected['AuxiliaryRank'],
        AllRetainedRowsReplayed=True,AuxiliaryVariablesSetToZero=False,OldSystemReeliminated=False)
