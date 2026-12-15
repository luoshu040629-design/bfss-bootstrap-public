"""Factorized top-order Ward tensors with one cached Gram half.

These are executable algebraic kernels, not projected moment equations.
The weight-eleven image of the weight-ten row remains an exact expression
delta_Q(A^dagger) star B.  It must never be replaced by an empty list of
cached rows.  The other half is reduced in complete existing weight spaces.
"""
import hashlib,json
from fractions import Fraction


def split_ward(generator,left,right,ward):
    """Independent executable meaning of the saved two-term expression."""
    try:from .high_ward_row_action import RowSuperderivation
    except ImportError:from high_ward_row_action import RowSuperderivation
    action=RowSuperderivation(generator,ward)
    assert ward.parity(left)==0 and ward.parity(right)==1
    a=ward.dagger(left)
    return ward.P.linear([(1,ward.product(action.apply(a),right)),
                          (1,ward.product(a,action.apply(right)))])


def expand_left_component(engine,task,component,left_row,right_row):
    """Execute a saved boundary expression when a downstream projector needs it.

    No tensor component or multiplicity row is inferred from a missing CG.
    Expanding the polynomial is optional; the saved expression is exact.
    """
    left=engine.by_id[task['LeftSector']];right=engine.by_id[task['RightSector']]
    assert 0<=left_row<left['ExpectedRows'] and 0<=right_row<right['ExpectedRows']
    ci=component['ColorComponent'];ri=component['RightComponent'];value={}
    terms=component['LeftActionTerms'] if 'LeftActionTerms' in component else [(component['LeftComponent'],component['Alpha'],engine.Q.serial(engine.Q.ONE))]
    for ell,alpha,c in terms:
        a=engine.W.dagger(engine.sym.component(left['ID'],left_row,ci,ell))
        engine.add(value,engine.actions[alpha].apply(a),engine.Q.parse(c))
    b=engine.sym.component(right['ID'],right_row,ci,ri)
    result=engine.W.product(value,b)
    return engine.W.P.scaled(result,component.get('LeftExpressionScale',1))


def compatible_components(engine,left,right):
    ls,rs=tuple(left['Spin']),tuple(right['Spin'])
    ell=engine.hw('spin',ls);lw=engine.oracle.rep_weight('spin',ls,ell)
    options=[]
    for alpha in range(16):
        qw=engine.oracle.rep_weight('spin',(0,0,0,1),alpha)
        rw=tuple(a-b for a,b in zip(lw,qw))
        options.extend((ri,alpha,rw) for ri in engine.oracle.weight_indices('spin',rs,rw))
    assert options,'No compatible tensor component in a planned channel'
    rhw=engine.hw('spin',rs)
    return ell,lw,sorted(options,key=lambda t:(t[0]!=rhw,t[0],t[1]))


def right_map(engine,left,right,ell,lw,ri,alpha):
    """Project only the weight-nine input.  No weight-eleven row is omitted."""
    desired=engine.targets(right,tuple(left['Spin']))
    ci=engine.hw('color',left['Color'])
    targets,selected=engine.weighted_targets(right,desired,lw,ell)
    ident='component-'+hashlib.sha256(json.dumps([tuple(left['Spin']),tuple(right['Spin']),ell,ri,alpha]).encode()).hexdigest()
    def compute():
        before=len(engine.local_projection.proofs)
        full=engine.local_projection.project(right,ci,[(ri,alpha,engine.Q.ONE)],targets,None,
            membership='complete-Cartan-weight-space')
        result=[[row[j] for j in selected] for row in full]
        for proof in engine.local_projection.proofs[before:]:
            proof['FullSolution']=[[engine.Q.serial(q) for q in row] for row in full]
            proof['ExtractedOutputMap']=list(enumerate(selected))
            proof['OtherIrreducibleComponentsRemovedByExactSchurOrthogonality']=True
        return result
    return engine.cached_action('right',right,tuple(left['Spin']),ident,compute),desired,ident


def generate(engine,left,right):
    from ward_scope import weight
    from high_ward_boundary_packets import gram_halves
    assert left['Color']==right['Color'] and left['Grade'][2]%2==0 and right['Grade'][2]%2==1
    assert weight(left['Grade'])==10 and weight(right['Grade'])==9
    ell,lw,options=compatible_components(engine,left,right)
    ci=engine.hw('color',left['Color'])
    # This is the normalization independently tested by the Stage-A gate.
    assert engine.sym.sector(left['ID'])['OutputComponentMetricFactors']['Color'][ci]==1
    ls,rs=tuple(left['Spin']),tuple(right['Spin'])
    vertex=engine.vertices.get(('spin',rs,(0,0,0,1),ls))
    if vertex in engine.available_vertices:
        beta=engine.hw('spin',rs);coupling=engine.sym.vertex_component(vertex,1,ell)
        targets=engine.targets(right,ls)
        coefficients=engine.cached_action('right',right,ls,vertex,
            lambda:engine.local_projection.project(right,ci,coupling,targets,ell))
        metric=engine.sym.sector(left['ID'])['OutputComponentMetricFactors']['Spin']
        bw=engine.oracle.rep_weight('spin',rs,beta);indices=set()
        for alpha in range(16):
            qw=engine.oracle.rep_weight('spin',(0,0,0,1),alpha)
            indices.update(engine.oracle.weight_indices('spin',ls,tuple(a+b for a,b in zip(bw,qw))))
        terms=[]
        for li in sorted(indices):
            for ri,alpha,c in engine.sym.vertex_component(vertex,1,li):
                if ri==beta:terms.append((li,alpha,engine.Q.serial(engine.Q.scale(c,Fraction(metric[li])))))
        assert terms,'Stored exact CG has an empty reverse contraction'
        maps=dict(Left=[[] for _ in range(left['ExpectedRows'])],LeftTargets=[],
            Right=coefficients,RightTargets=targets,Beta=beta)
        _,rows,proof=gram_halves(engine,left,right,maps)
        dimension=next(b['RepresentationDimension'] for b in engine.blocks if b['Color']==right['Color'] and b['Spin']==right['Spin'])
        component=dict(ColorComponent=ci,LeftComponent=ell,RightComponent=beta,VertexID=vertex,
            LeftActionTerms=terms,LeftExpressionScale=dimension,
            LeftBoundaryExpression=dict(Operation='weighted-sum-of-exact-row-Q-actions-then-canonical-star',
                InputWeight=10,BoundaryImageWeight=11,RightInputWeight=9,
                RightSectorID=right['ID'],IncludeAllStarContactOrders=True),
            RightReducedAction=[[engine.Q.serial(q) for q in row] for row in coefficients],
            RightTargets=[dict(SectorID=s['ID'],Row=i) for s,i in targets],
            RightGramRows=engine.real_rows(rows),PacketProofs=proof['PacketProofs'],
            RightTraceFactor=proof['RightTraceFactor'],LeftTraceFactor=proof['LeftTraceFactor'])
        return dict(Passed=True,Components=[component],ReusedAvailableExactCG=True,
            BoundaryImageWeight=11,NewHighestWeightSpaceBuilt=False,GlobalMomentMinorBuilt=False,
            BothWardTermsRetained=True,RightGramHalfProjectedExactly=True,
            FactorizedBoundaryChannelGenerated=True,LeftBoundaryInvariantCoordinateProjectionPending=True,
            RawMomentWardRowsProduced=False,PhysicalDomainAndAuxiliaryAdmissionPending=True)
    components=[]
    for tested,(ri,alpha,rw) in enumerate(options,1):
        coefficients,targets,ident=right_map(engine,left,right,ell,lw,ri,alpha)
        maps=dict(Left=[[] for _ in range(left['ExpectedRows'])],LeftTargets=[],
            Right=coefficients,RightTargets=targets,Beta=ri,LeftComponent=ell,ComponentWard=True)
        _,rows,proof=gram_halves(engine,left,right,maps)
        nonzero=any(any(q) for row in coefficients for q in row)
        components.append(dict(LeftComponent=ell,RightComponent=ri,Alpha=alpha,ColorComponent=ci,
            IntertwinerComponent=ident,RightReducedAction=[[engine.Q.serial(q) for q in row] for row in coefficients],
            RightTargets=[dict(SectorID=s['ID'],Row=i) for s,i in targets],
            RightGramRows=engine.real_rows(rows),PacketProofs=proof['PacketProofs'],
            RightTraceFactor=proof['RightTraceFactor'],
            LeftBoundaryExpression=dict(Operation='canonical-star-product',
                Left=dict(Operation='graded-Q-bracket',Alpha=alpha,
                    Argument=dict(Operation='physical-adjoint',SectorID=left['ID'],Component=[ci,ell],AllMultiplicityRows=True)),
                Right=dict(SectorID=right['ID'],Component=[ci,ri],AllMultiplicityRows=True),
                IncludeAllStarContactOrders=True,FirstOrderRowActionExactBecauseInputWeight=10),
            RightActionSelectsNonzeroInvariantComponent=nonzero))
        # A nonzero reduced action certifies the chosen CG component without
        # constructing a new CG. Otherwise retain every compatible component;
        # zero right action does not imply zero left boundary action.
        if nonzero:
            components=components[-1:];break
    return dict(Passed=True,Components=components,CompatibleComponentsTested=tested,
        AllCompatibleComponentsRetainedUnlessNonzeroIntertwinerCertified=not nonzero,
        SharedScalarInvariantMultiplicity=1,NoMissingCGSetToZero=True,
        BoundaryImageWeight=11,NewHighestWeightSpaceBuilt=False,GlobalMomentMinorBuilt=False,
        BothWardTermsRetained=True,RightGramHalfProjectedExactly=True,
        FactorizedBoundaryChannelGenerated=True,LeftBoundaryInvariantCoordinateProjectionPending=True,
        RawMomentWardRowsProduced=False,PhysicalDomainAndAuxiliaryAdmissionPending=True)
