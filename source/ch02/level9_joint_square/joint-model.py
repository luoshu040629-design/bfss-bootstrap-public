"""Exact lifted pencil substitution, common faces, and SDPB input sealing."""
import argparse,importlib.util,json,os,subprocess,time
from fractions import Fraction as Q
from pathlib import Path
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'model';EX=ROOT/'exact';LIFT=ROOT/'lifted';REF=ROOT.parent/'largeN-native9-x0p356-20261126-v1';BIN=REF/'reduction/fast-projection'
def module(name,path):
    s=importlib.util.spec_from_file_location(name,ROOT/path);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
R=module('reduced','reduced-sdpb.py');E=R.E;F=module('phasefold','native9_phase_fold.py')
def read(p):return json.loads(Path(p).read_text())
def dump(p,d):Path(p).write_text(json.dumps(d,indent=2))
def reduce(rank):
    OUT.mkdir(exist_ok=True);began=time.time();gate=read(EX/'gate.json');assert gate['Passed'] and gate['AllOriginalEqualitiesVerifiedExactly'];lift=read(LIFT/'result.json')
    if rank>=len(lift['Cones']):return
    c=lift['Cones'][rank];source=Path(c['Path']);assert R.digest(source)==c['SHA256'];name='block-{:03d}'.format(rank);full=OUT/(name+'-full.jsonl');report=OUT/(name+'-substitution.json');target=OUT/(name+'.jsonl')
    existing=OUT/(name+'-result.json')
    if existing.exists():
        previous=read(existing)
        if previous.get('Passed') and previous.get('SourceSHA256')==c['SHA256'] and previous.get('ExactGateSHA256')==R.digest(EX/'gate.json') and R.digest(target)==previous['SHA256']:
            print(json.dumps(dict(ReusedExactCone=rank,SourceSHA256=c['SHA256'])),flush=True);return
    subprocess.check_call([str(v) for v in [BIN/'gram-substitute',source,EX/'gauge.json',EX/'manifest.json',EX/'rational-map.jsonl',EX/'zero-map.jsonl',full,report]])
    assert read(report)['Passed'];entries={}
    with full.open() as f:
        h=json.loads(next(f))
        for l in f:
            d=json.loads(l);entries[d['I'],d['J']]={j:E.decode(a) for j,a in d['Terms']}
    selected,face=R.common_face(entries,h['Dimension']);assert face['ExactKernelVerified'];inv={j:i+1 for i,j in enumerate(selected)}
    with target.open('w') as f:
        f.write(json.dumps(dict(Block=rank,Kind=c['Kind'],Dimension=len(selected),OriginalDimension=h['Dimension'],OriginalPrincipalCoordinates=selected,FaceProof=face),separators=(',',':'))+'\n')
        for (i,j),r in sorted(entries.items()):
            if i in inv and j in inv:f.write(json.dumps(dict(I=inv[i],J=inv[j],Terms=R.encoded_row(r)),separators=(',',':'))+'\n')
    phase=None
    if c['Kind']=='native9-Gram' and len(selected):
        try:phase=F.fold(target)
        except AssertionError as error:phase=dict(Passed=False,Applied=False,Reason=str(error),FullExactRealificationRetained=True)
    with target.open() as f:final=json.loads(next(f))
    d=dict(Passed=True,Rank=rank,Kind=c['Kind'],Dimension=final['Dimension'],OriginalDimension=h['Dimension'],Path=str(target),SourceSHA256=c['SHA256'],SHA256=R.digest(target),ExactSubstitution=True,ExactCommonKernelVerified=True,ExactGateSHA256=R.digest(EX/'gate.json'),PhaseFold=phase,Seconds=time.time()-began);dump(OUT/(name+'-result.json'),d);print(json.dumps(d),flush=True)
def seal():
    began=time.time();gate=read(EX/'gate.json');lift=read(LIFT/'result.json');assert gate['Passed'];blocks=[read(OUT/('block-{:03d}-result.json'.format(k))) for k in range(len(lift['Cones']))];assert all(b['Passed'] and b['ExactCommonKernelVerified'] and R.digest(b['Path'])==b['SHA256'] for b in blocks)
    manifest=read(EX/'manifest.json');free=manifest['OriginalFreeCoordinateIndices'];needed=set()
    objectives={label:R.field_row(read(LIFT/('objective-'+label+'.json'))) for label in ['x','K']}
    for row in objectives.values():needed.update(row)
    cm=read(LIFT/'coordinate-map.json');needed.update([cm['X'],cm['Square']]);needed.update(j for original,j in cm['Products']);needed.update(j for original,j in cm['OriginalToCompact'] if original in dict(cm['Products']))
    if 'ExtraSquareCoordinate' in cm:needed.add(cm['ExtraSquareCoordinate'])
    mapping={}
    with (EX/'native-map.jsonl').open() as f:
        for l in f:
            d=json.loads(l)
            if d['OriginalCoordinate'] in needed:mapping[d['OriginalCoordinate']]={j:E.decode(a) for j,a in d['Terms']}
    objectives={label:E.substitute(row,mapping) for label,row in objectives.items()};assert all(set(row)<=(set(free)|{0}) for row in objectives.values())
    kind=read(ROOT/'joint-config.json').get('ObjectiveType','xmin');assert kind in ['xmin','Klower','Kupper'];active=objectives['x' if kind=='xmin' else 'K'];sign=-1 if kind=='Kupper' else 1;active={j:{d:q*sign for d,q in a.items()} for j,a in active.items()}
    paths=[b['Path'] for b in blocks];power=-72;objective={j:{d:q*Q(1,2**72) for d,q in a.items()} for j,a in active.items()};target=OUT/('xmin.dat-s' if kind=='xmin' else kind+'.dat-s');sizes=R.write_sdpa(target,objective,free,paths,1)
    observables={j:R.encoded_row(mapping.get(j,{j:E.ONE})) for j in sorted(needed-{0})};coordinate_doc=dict(OriginalFreeCoordinateIndices=free,Objectives={label:R.encoded_row(row) for label,row in objectives.items()},ActiveObjective=R.encoded_row(active),ObjectiveType=kind,Observables=observables,OriginalToCompact=cm['OriginalToCompact'],X=cm['X'],Square=cm['Square'],Products=cm['Products'])
    if 'ExtraSquareCoordinate' in cm:coordinate_doc['ExtraSquareCoordinate']=cm['ExtraSquareCoordinate']
    dump(OUT/'coordinates.json',coordinate_doc)
    result=dict(Passed=True,ReadyForSDPB=True,Model='exact same-source native9 joint square relaxation',X2Interval=lift.get('X2Interval',[[0,1],[89,250]]),ObjectiveType=kind,Objective={'xmin':'minimize x2','Klower':'minimize K','Kupper':'minimize -K'}[kind],InputFormat='SDPA sparse',SDPA=dict(Path=str(target),SHA256=R.digest(target)),ReducedVariables=len(free),PSDDimensions=sizes,ObjectiveScaleExactPowerTwo=power,AllOriginalEqualitiesVerifiedExactly=True,AllGramCommonKernelsVerifiedExactly=True,LiftedEquations=lift['Equations'],ProductLocalizerPairs=lift['LocalizerPairs'],ExactGateSHA256=R.digest(EX/'gate.json'),Blocks=blocks,NoPhysicalClosureClaimWithoutRankOneCheck=True,Seconds=time.time()-began);dump(OUT/'result.json',result);print(json.dumps({k:v for k,v in result.items() if k!='Blocks'}),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['reduce','seal']);p.add_argument('--rank',type=int);a=p.parse_args()
    if a.mode=='reduce':reduce(a.rank if a.rank is not None else int(os.environ['SLURM_PROCID']))
    else:
        seal()
        module('seed','joint-seed.py').main()
