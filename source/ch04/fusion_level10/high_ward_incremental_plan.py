"""Plan incremental Ward construction using the existing finite-norm model."""
from collections import defaultdict
from fractions import Fraction
try:
    from .ward_scope import weight
    from .high_ward_multiplier_plan import channels
except ImportError:
    from ward_scope import weight
    from high_ward_multiplier_plan import channels


def hamiltonian_trace_is_usable(proof):
    factor=(proof or {}).get('HermitianTraceEqualsLambdaH',[])
    return bool(proof and proof.get('Passed') and
        proof.get('AllPolynomialCoefficientsReplayed') and
        proof.get('HCommutatorsDerivedFromCompleteQWard') and
        proof.get('ExistingHEnergyConstraintsRetained') and
        proof.get('PhysicalDomainAssumptionsUnchanged') and proof.get('Hbar')=='1/3' and
        len(factor)==4 and Fraction(factor[0])>0 and all(Fraction(q)==0 for q in factor[1:]))


def build(manifest,inventory,h_normalization=None):
    by=defaultdict(list)
    for sector in manifest['Sectors']:by[tuple(sector['Grade'])].append(sector)
    records=[];needed=set()
    for source in inventory['Records']:
        if source['Family']!='QBracket' or not source['MultiplierMultiplicity']:continue
        grade=tuple(source['MultiplierGrade']);w=weight(grade)
        if w<=13:continue
        assert w in (15,17,19)
        if grade==(0,4,1):
            records.append(dict(Grade=list(grade),Weight=w,CharacterSources=source['MultiplierMultiplicity'],
                Stage='completed-P4-sector',ReuseExistingFourteenSourceProof=True,NoP2psiRebuildRequired=True))
            continue
        options=[]
        for left in by:
            right=tuple(a-b for a,b in zip(grade,left))
            if min(right)<0 or right not in by or left[2]%2 or right[2]%2!=1:continue
            cap=9 if w<19 else 10
            if weight(left)>cap or weight(right)>9:continue
            cs=channels(by[left],by[right]);count=sum(c['SourceRows'] for c in cs)
            if cs:options.append((count,weight(left),left,right,cs))
        assert options,('No cached row split',grade)
        count,_,left,right,cs=min(options,key=lambda item:(item[0],item[1],item[2],item[3]))
        for c in cs:needed.update([c['LeftSector'],c['RightSector']])
        records.append(dict(Grade=list(grade),Weight=w,CharacterSources=source['MultiplierMultiplicity'],
            Stage='A-existing-Gram' if w<19 else 'B-boundary-action',LeftGrade=list(left),RightGrade=list(right),
            LeftWeight=weight(left),RightWeight=weight(right),SpanningRowProducts=count,Channels=cs,
            CompleteSpanReason='surjective species-wise symmetric/exterior multiplication; invariant projection is exact for compact groups',
            StarProductLowerSourceWeightBound=w-6,OldLowerWardSpanReplayRequired=True,
            AuxiliaryExtensionRequired=grade in [(2,0,5),(0,1,5)],
            CachedGramRightTerm=True,LeftActionNeedsNewHighestWeightBasis=False,
            ActionImagesMustPassCurrentFiniteNormRowAdmission=True))
    assert len(records)==25 and sum(r['CharacterSources'] for r in records)==13798
    h_certified=hamiltonian_trace_is_usable(h_normalization)
    return dict(Passed=True,Stages=records,NeededCachedRowSectors=sorted(needed),
        IndependentProductionFamily='QBracket',StandaloneHProduction=('disabled-derived' if h_certified else 'awaiting-normalization-proof'),
        HamiltonianTraceProof=h_normalization,ExistingHEnergyConstraintsRetained=True,
        Baseline=dict(RawCoordinates=6654,FinitePSDCones=348,FinitePointFreeVariables=5338,OldRawGramPackets=353),
        OldAuxiliaryEliminationReused=True,OldAdmittedAuxiliaryCouplingsMustBeIncludedInJointElimination=True,
        AuxiliaryMomentsNeverSetToZero=True,CGPhasesFromActualSU3AdjointAndMetric=True,
        TimeReversalAndCPReductionDeferredUntilExactConeEmbedding=True,
        NoPredictedFreeVariableCollapse=True,NoNewHighestWeightEquations=True,
        FullHighWardExtensionComplete=False,NewSDPStarted=False)


def main():
    import argparse,hashlib,json
    from pathlib import Path
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest',type=Path,required=True)
    parser.add_argument('--inventory',type=Path,required=True)
    parser.add_argument('--h-proof',type=Path)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    inputs={}
    def load(path):
        raw=path.read_bytes();inputs[str(path)]=hashlib.sha256(raw).hexdigest();return json.loads(raw)
    manifest=load(args.manifest);inventory=load(args.inventory)
    inventory=inventory.get('Inventory',inventory)
    proof=load(args.h_proof) if args.h_proof else None
    result=build(manifest,inventory,proof);result['InputSHA256']=inputs
    args.output.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(dict(Output=str(args.output),Groups=len(result['Stages']),
        StandaloneHProduction=result['StandaloneHProduction'],FullHighWardExtensionComplete=False)))


if __name__=='__main__':main()
