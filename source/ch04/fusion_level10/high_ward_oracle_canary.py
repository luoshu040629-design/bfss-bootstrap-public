"""Independent frozen-polynomial and physical-metric regression of coefficient access."""
import hashlib,json,os,sys,time,traceback
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
START=time.monotonic()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(name,data):
    p=S/name;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(data,indent=2));t.replace(p)
def main():
    S.mkdir(parents=True,exist_ok=True)
    memory=int(next(x.split()[1] for x in Path('/proc/meminfo').read_text().splitlines() if x.startswith('MemAvailable:')))
    assert memory>=32*1024**2
    from high_ward_frozen_sources import load_frozen_q_sources
    from high_ward_coefficient_oracle import CoefficientOracle,EMPTY
    kernel=load_frozen_q_sources(str(R),json.dumps(json.loads((HERE/'frozen-source-hashes.json').read_text()),sort_keys=True))
    from source.ch04.full_color_rotation import ward as W
    oracle=CoefficientOracle(kernel,W);sym=kernel.symbols;Q=kernel.legacy.S.Q
    manifest=json.loads((R/'projection-manifest.json').read_text());checks=[]
    grades=[[1,0,0],[0,1,0],[0,0,1],[2,0,0],[0,0,2],[1,1,0],[1,2,0],[0,1,2]]
    for grade in grades:
        tasks=[t for t in manifest['Sectors'] if t['Grade']==grade]
        tasks.sort(key=lambda t:len(sym.sector(t['ID'])['OutputComponentMetricFactors']['Color'])*len(sym.sector(t['ID'])['OutputComponentMetricFactors']['Spin']))
        task=tasks[0];sid=task['ID'];n=0
        for row in sorted(set([0,min(1,task['ExpectedRows']-1)])):
            poly=sym.component(sid,row,0,0)
            mons=sorted(poly);selected=mons[:6]+mons[-6:]
            for mon in selected:
                assert oracle.coefficient(sid,row,0,0,mon)==poly[mon],('Exact recursion',grade,row,mon)
                n+=1
            dagger=W.dagger(poly)
            for mon in list(dagger)[:8]:
                assert oracle.coefficient(sid,row,0,0,mon,dagger=True)==dagger[mon],('Physical dagger',grade,row,mon)
                n+=1
        checks.append(dict(Grade=grade,Checks=n,SectorID=sid))
        save('progress.json',dict(Stage='frozen-polynomial-regression',Checks=checks,Seconds=time.monotonic()-START))
    # Independent complete primitive traces, including nonidentity component
    # metrics and the fermionic physical adjoint. No inverse recursion here.
    blocks=json.loads((R/'gram-contraction-plan.json').read_text())['Blocks'];tracechecks=[]
    for grade in [[1,0,0],[0,1,0],[0,0,1]]:
        block=next(b for b in blocks if any(row['Grade']==grade for row in b['Rows']))
        row=next(row for row in block['Rows'] if row['Grade']==grade)
        metric=sym.sector(row['SectorID'])['OutputComponentMetricFactors'];poly={}
        for ci,hc in enumerate(metric['Color']):
            for si,hs in enumerate(metric['Spin']):
                left=W.dagger(sym.component(row['SectorID'],row['SectorRow'],ci,si))
                right=sym.component(row['SectorID'],row['SectorRow'],ci,si)
                for lm,a in left.items():
                    for rm,b in right.items():
                        if set(lm[2])&set(rm[2]):continue
                        mon=tuple(tuple(sorted(x+y)) for x,y in zip(lm,rm))
                        sign=W.B.perm_sign(lm[2]+rm[2])
                        from fractions import Fraction
                        z=Q.scale(Q.mul(a,b),Fraction(sign*hc*hs,block['RepresentationDimension']))
                        kernel.legacy.S.addto(poly,mon,z)
        for mon,z in poly.items():assert oracle.leading_entry(block,row,row,mon)==z,('Full primitive trace',grade,mon)
        tracechecks.append(dict(Grade=grade,Checks=len(poly),IdenticallyZero=not poly))
    charts={}
    for tag in ['2-4-0','1-3-2','0-2-0']:
        p=R/'hermitian-entry-maps'/(tag+'.json')
        if p.is_file():
            d=json.loads(p.read_text());row={k:v for k,v in d.items() if not isinstance(v,list)}
            row['Keys']=list(d);row['ChosenEntryIndices']=d.get('ChosenEntryIndices',[])[:6]
            row['RecipeSample']=d.get('Recipe',[])[:2]
            if d.get('SourceMap'):
                src=json.loads((R/d['SourceMap']).read_text())
                row['SourceKeys']=list(src);row['SourceEntrySample']=src.get('Entries',[])[:2]
            charts[tag]=row
    candidates=[p.name for p in R.iterdir() if p.is_file() and any(s in p.name for s in ['hermitian','coordinate-chart','low-weight'])]
    result=dict(Passed=True,RecursiveChecks=checks,PhysicalLeadingTraceChecks=tracechecks,
                ChartSummaries=charts,HermitianCandidateFiles=candidates,Seconds=time.monotonic()-START,
                OracleSHA256=sha(HERE/'high_ward_coefficient_oracle.py'),CodeSHA256=sha(HERE/Path(__file__).name),
                ExactArithmetic=True,CompleteHighWardProjection=False)
    save('result.json',result);print(json.dumps(dict(Passed=True,OutputRoot=str(S),Seconds=result['Seconds'])),flush=True)
if __name__=='__main__':
    try:main()
    except Exception:
        save('error.json',dict(Error=traceback.format_exc()));raise
