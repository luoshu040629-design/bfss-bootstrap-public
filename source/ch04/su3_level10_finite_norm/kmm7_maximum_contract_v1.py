"""Validate the objective reversal and the numerical minimum before warm maximum."""
import gzip
import hashlib
import json
import re
from decimal import Decimal as D, localcontext
from pathlib import Path


def read(path):
    return json.loads(Path(path).read_text())


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def model_pair(minimum_path, maximum_path):
    minimum_path, maximum_path = Path(minimum_path), Path(maximum_path)
    minimum, maximum = read(minimum_path), read(maximum_path)
    assert minimum['ObjectiveSign'] == 1 and maximum['ObjectiveSign'] == -1
    assert minimum['Point'] == maximum['Point']
    for model in [minimum, maximum]:
        assert model['Passed'] and model['Variables'] == 5338 and model['Blocks'] == 348
        assert model['TauRemoved'] and model['TraceCapRemoved']
        assert model['PhysicalKOneBasedIndex'] == 1
    excluded = {'Header', 'Objective', 'ObjectiveSign'}
    left = {k: v for k, v in minimum.items() if k not in excluded}
    right = {k: v for k, v in maximum.items() if k not in excluded}
    assert left == right, 'objective reversal changed a physical coefficient or coordinate'
    headers = []
    for model in [minimum, maximum]:
        header = model['Header']
        assert sha(header['Path']) == header['SHA256']
        with gzip.open(header['Path'], 'rt') as stream:
            lines = stream.read().splitlines()
        assert len(lines) == 5 and lines[0] == '* sdpb.objectiveConst 0'
        assert int(lines[1]) == 5338 and int(lines[2]) == 348
        assert list(map(int, lines[3].split())) == model['Orders']
        cost = list(map(D, lines[4].split()))
        assert len(cost) == 5338 and cost[0] == model['ObjectiveSign']
        assert all(value == 0 for value in cost[1:])
        headers.append(lines)
    assert headers[0][:4] == headers[1][:4]
    return dict(Passed=True, Point=minimum['Point'], Variables=5338, Blocks=348,
                MinModelSHA256=sha(minimum_path), MaxModelSHA256=sha(maximum_path),
                PhysicalCoefficientsUnchanged=True, PhysicalCoordinatesUnchanged=True,
                OnlyPhysicalKObjectiveReversed=True, ObjectiveConstantZero=True)


def completed_minimum(spec):
    assert spec['Phase'] == 'min'
    folder = Path(spec['SolveFolder'])
    done = read(folder / 'completion.json')
    assert done['PassedNumerical'] and done['JobID'] == spec['JobID']
    assert done['ModelSHA256'] == spec['ModelSHA256'] == sha(spec['Model'])
    assert done['Phase'] == 'min' and done['PrecisionBits'] == 512
    text = (folder / 'out/out.txt').read_text()
    fields = {m[1]: m[2].strip().strip('"') for m in
              re.finditer(r'^(\w+)\s*=\s*(.*?)\s*;', text, re.M)}
    assert fields['terminateReason'] == 'found primal-dual optimal solution'
    with localcontext() as ctx:
        ctx.prec = 256
        values = {k: D(fields[k]) for k in
                  ['primalObjective', 'dualObjective', 'dualityGap', 'primalError', 'dualError']}
        assert all(value.is_finite() for value in values.values())
        assert abs(values['dualityGap']) <= D('1e-12')
        assert 0 <= values['primalError'] <= D('1e-40')
        assert 0 <= values['dualError'] <= D('1e-40')
        assert all(D(done['NativeValues'][k]) == value for k, value in values.items())
        x = (folder / 'out/x.txt').read_text().split()
        assert list(map(int, x[:2])) == [5338, 1] and len(x) == 5340
        assert all(D(value).is_finite() for value in x[2:])
        assert abs(D(x[2]) - values['primalObjective']) <= D('1e-100') * (1 + abs(D(x[2])))
    metadata = read(folder / 'checkpoint/checkpoint.json')
    assert metadata['options']['precision_actual'] == '512'
    return done
