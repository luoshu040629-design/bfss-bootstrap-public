"""Stage the enlarged character inventory without submitting cluster jobs.

Inputs are read only. The destination must be new; existing production
configs and hash receipts are never overwritten by a cutoff extension.
"""
import argparse
import hashlib
import json
import shutil
from pathlib import Path
from ward_scope import make_plan


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def prepare(data_root, destination, cutoff=20):
    data_root = Path(data_root).resolve()
    destination = Path(destination).resolve()
    here = Path(__file__).resolve().parent
    required = ('moment-character-seeds-result.json', 'SU3-L10-inventory.json')
    missing = [str(data_root/n) for n in required if not (data_root/n).is_file()]
    if missing:
        raise FileNotFoundError('Generated inputs required: '+', '.join(missing))
    plan = make_plan(cutoff)
    seeds = json.loads((data_root/required[0]).read_text())
    if not seeds.get('Passed'):
        raise ValueError('Existing even-seed receipt did not pass')
    for degree in (f for f in plan['FermionDegrees'] if f%2 == 0):
        rec = next((r for r in seeds['Seeds'] if r['Degree'] == degree), None)
        if rec is None or sha(data_root/rec['Path']) != rec['SHA256']:
            raise ValueError('Missing or mismatched even seed F'+str(degree))
    files = ('ward_scope.py', 'moment-character-core.py', 'full-moment-ward-seeds.py',
             'full-moment-ward-character-worker.py', 'full-moment-ward-character-finalize.py')
    # Validate all sources before any filesystem mutation.
    sources = {n: sha(here/n) for n in files}
    destination.mkdir(parents=True, exist_ok=False)
    for name in files:
        shutil.copy2(here/name, destination/name)
    for sub in ('full-moment-ward-character-results', 'full-moment-ward-character-progress'):
        (destination/sub).mkdir()
    cfg = dict(plan, DataRoot=str(data_root), Sources=sources,
               InputHashes={str(data_root/n):sha(data_root/n) for n in required})
    for name in ('full-moment-ward-seeds-config.json', 'full-moment-ward-character-production-config.json'):
        (destination/name).write_text(json.dumps(cfg, indent=2)+'\n', encoding='utf-8')
    receipt = dict(Schema='SU3-high-Ward-stage-v1', Sources=sources,
                   DataRoot=str(data_root), Destination=str(destination),
                   Groups=len(plan['Groups']), MomentWeightCutoff=cutoff,
                   SubmittedJobs=[], CharacterCountsComputed=False,
                   WardEquationsGenerated=False, DomainAdmissionPending=True)
    (destination/'stage-receipt.json').write_text(json.dumps(receipt, indent=2)+'\n', encoding='utf-8')
    return receipt


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data-root', required=True)
    parser.add_argument('--destination', required=True)
    parser.add_argument('--cutoff', type=int, default=20)
    args = parser.parse_args()
    print(json.dumps(prepare(args.data_root, args.destination, args.cutoff), indent=2))
