"""Choose a character-complete complex auxiliary basis, without adding Gram rows.

The original virtual psi^4 covariants are reused read-only. A nonzero
131-square coefficient minor plus the exact character upper bound certifies
completeness. Physical-adjoint realification and joint Ward elimination
remain separate required stages; auxiliaries are never fixed to zero.
"""
import hashlib,importlib.util,json,multiprocessing,os,random,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
ORACLE=None;OPS=None


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def read(path):return json.loads(path.read_text())
def save(name,data):(S/name).write_text(json.dumps(data,separators=(',',':')))
def evaluate(mon):return [[str(v) for v in ORACLE.leading_entry(*op,mon)] for op in OPS]


def main():
    global ORACLE,OPS
    start=time.monotonic()
    from high_ward_frozen_sources import load_frozen_q_sources
    from high_ward_coefficient_oracle import CoefficientOracle
    from high_ward_virtual_overlay import install
    kernel=load_frozen_q_sources(str(R),json.dumps(read(HERE/'frozen-source-hashes.json'),sort_keys=True));Q=kernel.legacy.S.Q
    overlay=install(kernel.symbols)
    virtual_ids={(tuple(t['Color']),tuple(t['Spin'])):t for t in overlay['Sectors']}
    from source.ch04.full_color_rotation import ward as W
    ORACLE=CoefficientOracle(kernel,W)
    gate_path=R/'full-generation-20261130/ward-closure-result.json';gate=read(gate_path)
    assert gate['Passed'] and sha(R/'full-generation-20261130/ward-closure.json')==gate['OutputSHA256']
    dimension=next(g['ScalarMultiplicity'] for g in gate['AdditionalGrades'] if g['Grade']==[1,0,6]);assert dimension==131
    physical=read(R/'projection-manifest.json')['Sectors'];virtual=read(R/'virtual-psi4-fusion-plan.json')['Sectors']
    left={(tuple(t['Color']),tuple(t['Spin'])):t for t in physical if t['Grade']==[1,0,2]}
    OPS=[];descriptions=[];matched=0
    for right in virtual:
        key=(tuple(right['Color']),tuple(right['Spin']))
        if key not in left:continue
        auxiliary=virtual_ids[key];assert auxiliary['PBWRows']==right['ExpectedRows']
        l=left[key];matched+=1;meta=kernel.symbols.sector(l['ID']);metric=meta['OutputComponentMetricFactors']
        block=dict(Color=l['Color'],Spin=l['Spin'],RepresentationDimension=len(metric['Color'])*len(metric['Spin']))
        for li in range(l['ExpectedRows']):
            for ri in range(right['ExpectedRows']):
                a=dict(SectorID=l['ID'],SectorRow=li,Grade=[1,0,2]);b=dict(SectorID=auxiliary['ID'],SectorRow=ri,Grade=[0,0,4])
                OPS.append((block,a,b));descriptions.append(dict(Block=block,Left=a,Right=b))
    assert matched==55 and len(OPS)==1673
    # Independently compare selected virtual component coefficients before
    # using the reverse recursion on the complete auxiliary trace products.
    checks=0
    for op in OPS[::max(1,len(OPS)//3)]:
        row=op[2];poly=kernel.symbols.component(row['SectorID'],row['SectorRow'],0,0)
        for mon in list(poly)[:2]:
            assert ORACLE.coefficient(row['SectorID'],row['SectorRow'],0,0,mon)==poly[mon]
            checks+=1
    from high_ward_minor_prepare import sample_support
    import high_ward_minor_prepare as preparer
    preparer.ORACLE=ORACLE;preparer.OPS=OPS
    spec=importlib.util.spec_from_file_location('auxiliary_minor_field',R/'finite_field.py');F=importlib.util.module_from_spec(spec);spec.loader.exec_module(F)
    prime=1000033;r2=F.sqrt_mod(2,prime);imag=F.sqrt_mod(-1,prime)
    def embed(q):
        total=0
        for value,factor in zip(q,[1,r2,imag,r2*imag]):
            assert value.denominator%prime
            total+=value.numerator*pow(value.denominator,prime-2,prime)*factor
        return total%prime
    rng=random.Random(231006);basis={};rows=[];seen=set();attempt=0
    workers=min(int(os.environ.get('SLURM_CPUS_PER_TASK','1')),8)
    with multiprocessing.get_context('fork').Pool(workers) as pool:
        while len(rows)<dimension:
            batch=[]
            while len(batch)<workers and attempt<30000:
                op_index=attempt%len(OPS);attempt+=1;mon=sample_support(op_index,rng)
                if mon is None or mon in seen:continue
                seen.add(mon);batch.append(mon)
            assert batch,'No independent auxiliary coefficient found within sampling limit'
            for mon,values in zip(batch,pool.imap(evaluate,batch,chunksize=1)):
                row=[embed(Q.parse(q)) for q in values]
                for pivot,old in basis.items():
                    factor=row[pivot]
                    if factor:row=[(a-factor*b)%prime for a,b in zip(row,old)]
                pivot=next((i for i,q in enumerate(row) if q),None)
                if pivot is None:continue
                scale=pow(row[pivot],prime-2,prime);basis[pivot]=[q*scale%prime for q in row]
                rows.append(dict(Monomial=list(map(list,mon)),Coefficients=values,Pivot=pivot))
                if len(rows)==dimension:break
            save('progress.json',dict(Stage='complete-Xpsi6-auxiliary-minor',Rank=len(rows),CharacterDimension=dimension,
                 OvercompleteColumns=len(OPS),Attempts=attempt,Workers=workers,Seconds=time.monotonic()-start))
    selected=[row['Pivot'] for row in rows]
    sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));from flint import nmod_mat
    matrix=nmod_mat([[embed(Q.parse(row['Coefficients'][j])) for j in selected] for row in rows],prime)
    determinant=int(matrix.det());assert determinant
    save('auxiliary-minor.json',dict(Passed=True,Grade=[1,0,6],Dimension=dimension,OvercompleteColumns=len(OPS),
         SelectedColumns=selected,Operators=[descriptions[j] for j in selected],
         CoefficientRows=[dict(Monomial=row['Monomial'],Coefficients=[row['Coefficients'][j] for j in selected]) for row in rows],
         Prime=prime,SquareRoot2=r2,ImaginaryRoot=imag,NonzeroMinorDeterminant=determinant,
         ExactCharacterUpperBound=dimension,CharacterGateSHA256=sha(gate_path),Overlay=overlay,
         CompleteComplexAuxiliarySpace=True,PhysicalAdjointRealificationPending=True,NoAuxiliarySetToZero=True,
         NoPhysicalGramRowAdded=True,IndependentVirtualCoefficientChecks=checks))
    save('result.json',dict(Passed=True,ComplexAuxiliaryDimension=dimension,CompleteComplexAuxiliarySpace=True,
         OvercompleteProducts=len(OPS),MinorSHA256=sha(S/'auxiliary-minor.json'),Workers=workers,
         PhysicalAdjointRealificationPending=True,JointWardEliminationPending=True,NewSDPStarted=False,Seconds=time.monotonic()-start))
if __name__=='__main__':main()
