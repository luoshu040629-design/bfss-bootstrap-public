"""One cutoff contract for annihilator products and graded Ward brackets.

Integer weight is d=2*nX+4*nP+3*nF. A canonical contraction removes six
units. Q/H have weights 7/8, but their graded adjoints raise weight by at
most 1 and 2, respectively. Keep the existing products and enumerate the bracket families
separately. Character counting does not establish operator-domain admission.
"""
import argparse
import json


def weight(grade):
    return sum(a*b for a, b in zip(grade, (2, 4, 3)))


def families():
    old = [
        dict(Name='H', Color=[0, 0], SpinDoubled=[0, 0, 0, 0], GeneratorWeight=8, Parity=0),
        dict(Name='Gauss', Color=[1, 1], SpinDoubled=[0, 0, 0, 0], GeneratorWeight=6, Parity=0),
        dict(Name='J', Color=[0, 0], SpinDoubled=[2, 2, 0, 0], GeneratorWeight=6, Parity=0),
        dict(Name='Q', Color=[0, 0], SpinDoubled=[1, 1, 1, 1], GeneratorWeight=7, Parity=1),
    ]
    for rec in old:
        rec.update(Operation='product', GeneratorFamily=rec['Name'], OutputWeightShift=rec['GeneratorWeight'])
    brackets = []
    for rec in old:
        if rec['Name'] in ('Q', 'H'):
            item = dict(rec)
            item.update(Name=rec['Name']+'Bracket', Operation='graded_commutator',
                        OutputWeightShift=rec['GeneratorWeight']-6)
            brackets.append(item)
    return old + brackets


def output_shift(family):
    # Legacy configurations omit Operation and retain the product cutoff.
    operation = family.get('Operation', 'product')
    if operation not in ('product', 'graded_commutator'):
        raise ValueError('Unknown Ward operation: '+operation)
    shift = family['GeneratorWeight'] - (6 if operation == 'graded_commutator' else 0)
    if family.get('OutputWeightShift', shift) != shift:
        raise ValueError('Inconsistent Ward cutoff contract')
    return shift


def eligible(family, grade, cutoff=20):
    return (grade[2] % 2 == family['Parity'] and
            weight(grade) + output_shift(family) <= cutoff)


def two_row_split(grade, row_cutoff=10):
    """Content-level spanning check, not an irrep multiplicity assertion."""
    nx, np, nf = grade
    for x in range(nx+1):
        for p in range(np+1):
            for f in range(nf+1):
                left, right = (x,p,f), (nx-x,np-p,nf-f)
                if weight(left) <= row_cutoff and weight(right) <= row_cutoff:
                    return [list(left),list(right)]
    return None


def make_plan(cutoff=20):
    if cutoff < 8:
        raise ValueError('This BFSS scope requires cutoff >= 8')
    fs = families()
    grouped = {}
    records = []
    for np in range(cutoff//4 + 1):
        for nf in range(cutoff//3 + 1):
            xs = []
            for nx in range(cutoff//2 + 1):
                grade = (nx, np, nf)
                active = [f for f in fs if eligible(f, grade, cutoff)]
                if active:
                    xs.append(nx)
                for f in active:
                    records.append(dict(Family=f['Name'], Grade=list(grade),
                                        MultiplierWeight=weight(grade),
                                        OutputWeightBound=weight(grade)+output_shift(f),
                                        MultiplierTwoRowSplit=two_row_split(grade)))
            if xs:
                grouped[np, nf] = xs
    return dict(Schema='SU3-Ward-output-cutoff-v1', MomentWeightCutoff=cutoff,
                Families=fs, Groups=[dict(P=p, F=f, XDegrees=x)
                                    for (p, f), x in sorted(grouped.items())],
                FermionDegrees=sorted({f for p, f in grouped}),
                Records=records, WardEquationsGenerated=False,
                DomainAdmissionPending=True, SDPStarted=False)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cutoff', type=int, default=20)
    parser.add_argument('--output')
    args = parser.parse_args()
    data = json.dumps(make_plan(args.cutoff), indent=2)
    if args.output:
        from pathlib import Path
        Path(args.output).write_text(data+'\n', encoding='utf-8')
    else:
        print(data)
