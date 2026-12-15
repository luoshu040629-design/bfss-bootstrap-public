"""Generate contracted high Ward candidates from hash-pinned multiplier rows.

Run with a manifest containing GeneratorFile/GeneratorSHA256,
TasksFile/TasksSHA256, CoordinateBasis, Hbar="1/3" and MomentWeightCutoff.
Each JSONL task has ID, Family (QBracket/HBracket), MultiplierGrade, and
Components [{GeneratorComponent, Coefficient, Polynomial}]. Polynomials use
the physical exporter format [[[[X indices],[P indices],[F indices]],Q4]].
Invariant contraction coefficients are supplied by the representation
construction, not guessed here. Outputs are raw candidates pending moment
projection and domain admission, and may involve auxiliary scalar moments.
"""
import argparse
import hashlib
import json
from fractions import Fraction as F
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]))  # repository root for `source`
from source.ch04.full_color_rotation import physical_model as P, ward as W
from ward_scope import families, eligible


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parse_poly(records):
    out = {}
    for mon, coefficient in records:
        if len(mon) != 3 or len(coefficient) != 4:
            raise ValueError('Expected an X/P/F monomial and a Q4 coefficient')
        for seq, size in zip(mon,(72,72,128)):
            if any(type(k) is not int or k < 0 or k >= size for k in seq) or list(seq) != sorted(seq):
                raise ValueError('Invalid component monomial')
        if len(set(mon[2])) != len(mon[2]):
            raise ValueError('Repeated Grassmann generator')
        if any(isinstance(v,float) for v in coefficient):
            raise TypeError('Inexact polynomial coefficient')
        P.addto(out,tuple(map(tuple,mon)),tuple(F(v) for v in coefficient))
    return P.clean(out)


def generate(manifest_path, output):
    manifest_path = Path(manifest_path).resolve()
    manifest = json.loads(manifest_path.read_text(encoding='utf-8'))
    base = manifest_path.parent
    generator_path, tasks_path = (base/manifest[k] for k in ('GeneratorFile','TasksFile'))
    for path, key in ((generator_path,'GeneratorSHA256'),(tasks_path,'TasksSHA256')):
        if sha(path) != manifest[key]:
            raise ValueError('Source hash mismatch: '+str(path))
    if F(manifest['Hbar']) != F(1,3):
        raise ValueError('This SU(3) entry point requires canonical hbar=1/3')
    data = json.loads(generator_path.read_text(encoding='utf-8'))
    if data.get('CoefficientOrder') != ['1','sqrt2','i','i sqrt2']:
        raise ValueError('Generator coefficient-field convention differs')
    if data['CoordinateBasis'] != manifest['CoordinateBasis']:
        raise ValueError('Multiplier and generator coordinate bases differ')
    generators = {'QBracket':[parse_poly(q) for q in data['SuperchargeComponents']],
                  'HBracket':[parse_poly(data['Scalars']['H'])]}
    if len(generators['QBracket']) != 16:
        raise ValueError('Expected all sixteen supercharge components')
    for family,polys in generators.items():
        expected_weight = 7 if family == 'QBracket' else 8
        expected_parity = 1 if family == 'QBracket' else 0
        if any(not p or max(map(W.weight,p)) != expected_weight or W.parity(p) != expected_parity for p in polys):
            raise ValueError('Physical generator grading/parity differs')
    defs = {f['Name']:f for f in families()}
    cutoff = manifest.get('MomentWeightCutoff',20)
    output = Path(output)
    if output.exists():
        raise FileExistsError('Refusing to overwrite an existing candidate stream')
    seen = set()
    partial = output.with_name(output.name+'.partial')
    # A failed run keeps an explicitly incomplete .partial stream; downstream
    # consumers must require the completion receipt and matching output hash.
    with tasks_path.open(encoding='utf-8') as source, partial.open('x',encoding='utf-8') as sink:
        for line in source:
            task = json.loads(line)
            family = task['Family']
            if task['ID'] in seen:
                raise ValueError('Repeated multiplier task ID')
            seen.add(task['ID'])
            if family not in generators or not eligible(defs[family],task['MultiplierGrade'],cutoff):
                raise ValueError('Multiplier is outside the configured bracket scope')
            parts = []
            for item in task['Components']:
                index = item['GeneratorComponent']
                if type(index) is not int or not 0 <= index < len(generators[family]):
                    raise ValueError('Invalid generator component')
                multiplier = parse_poly(item['Polynomial'])
                for mon in multiplier:
                    if tuple(map(len,mon)) != tuple(task['MultiplierGrade']):
                        raise ValueError('Multiplier content differs from its certified task')
                if any(isinstance(v,float) for v in item['Coefficient']):
                    raise TypeError('Inexact contraction coefficient')
                coefficient = tuple(F(v) for v in item['Coefficient'])
                if len(coefficient) != 4:
                    raise ValueError('Expected a Q4 invariant contraction coefficient')
                parts.append((coefficient,generators[family][index],multiplier))
            if not parts:
                raise ValueError('A task must specify its invariant contraction components')
            polynomial = W.contracted_ward(parts,operation='graded_commutator',cutoff=cutoff)
            record = W.candidate_record(polynomial,source_hashes={
                'Manifest':sha(manifest_path),'Generators':manifest['GeneratorSHA256'],
                'Tasks':manifest['TasksSHA256'],'TaskLine':hashlib.sha256(line.encode()).hexdigest()},cutoff=cutoff)
            record.update(ID=task['ID'],Family=family,MultiplierGrade=task['MultiplierGrade'])
            sink.write(json.dumps(record,separators=(',',':'))+'\n')
    partial.replace(output)
    receipt = dict(Passed=True,OutputSHA256=sha(output),Tasks=len(seen),
                   SourceHashes={str(p):sha(p) for p in (manifest_path,generator_path,tasks_path,
                                Path(W.__file__),HERE/'ward_scope.py',Path(W.Pa.__file__))},
                   AllOutputScalarInvariants=True,DomainAdmissionPending=True,
                   MomentProjectionPending=True,IncludedInPhysicalSDP=False)
    output.with_name(output.name+'.receipt.json').write_text(json.dumps(receipt,indent=2)+'\n',encoding='utf-8')
    return receipt


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('manifest')
    parser.add_argument('output')
    args = parser.parse_args()
    print(json.dumps(generate(args.manifest,args.output),indent=2))
