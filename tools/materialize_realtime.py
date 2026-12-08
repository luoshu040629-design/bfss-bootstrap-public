"""Prepare a fresh fitted-radius L8 runtime from the verified archived inputs.

Copies and verifies sources and unpacks coefficient tables. No SDP is solved
and no scheduler/remote connection is started.
"""
import argparse
import hashlib
import importlib.util
import json
import shutil
import sys
from pathlib import Path

sys.dont_write_bytecode = True
ROOT=Path(__file__).resolve().parents[1]


def digest(data):return hashlib.sha256(data).hexdigest()


def materialize(destination):
    destination=Path(destination).resolve()
    assert not destination.exists() or not any(destination.iterdir()), 'use an empty output directory'
    sources=ROOT/'source/ch03/realtime_fit'
    assets={p.name:p for p in (sources/'L8').iterdir() if p.is_file()}
    for p in sources.iterdir():
        if p.is_file() and p.suffix in {'.py','.wls','.wl'} and p.name not in {'prepare.py','collect.py','accept_repair.py','plot_current_bounds.py'}:
            assets.setdefault(p.name,p)
    for p in (ROOT/'inputs/ch03/realtime_fit/L8').iterdir():
        if p.is_file():assets[p.name]=p
    assets['prepare.py']=sources/'portable_prepare.py'
    destination.mkdir(parents=True,exist_ok=True)
    for name,path in assets.items():
        assert Path(name).name==name
        shutil.copyfile(path,destination/name)
        assert (destination/name).read_bytes()==path.read_bytes()
    numeric=json.loads((destination/'input-manifest.json').read_text())
    for name,expected in numeric.items():
        assert digest((destination/name).read_bytes())==expected, name
    symbolic=json.loads((destination/'audit-model-manifest.json').read_text())
    for name,expected in symbolic['Files'].items():
        assert digest((destination/name).read_bytes())==expected, name
    spec=importlib.util.spec_from_file_location('archived_seed_codec',destination/'seed_codec.py')
    codec=importlib.util.module_from_spec(spec);spec.loader.exec_module(codec)
    tables=codec.unpack((destination/'source-tables.xz').read_bytes())
    hashes=json.loads((destination/'source-tables.json').read_text())
    assert set(tables)==set(hashes)
    for name,data in tables.items():
        target=(destination/name).resolve()
        assert target.is_relative_to(destination) and target!=destination
        raw=json.dumps(data,separators=(',',':'),allow_nan=False).encode()
        assert digest(raw)==hashes[name],name
        target.parent.mkdir(parents=True,exist_ok=True)
        target.write_bytes(raw)
    for name,expected in symbolic['RawTableHashes'].items():
        assert digest((destination/name).read_bytes())==expected,name
    assert symbolic['X2Exact']=='3705721611463/9000000000000'
    result=dict(Passed=True,Directory=str(destination),CopiedFiles=len(assets),DecodedTables=len(tables),
                X2Exact=symbolic['X2Exact'],NumericManifestVerified=True,SymbolicManifestVerified=True,
                RawTableHashesVerified=True,SolverRun=False,JobSubmitted=False)
    (destination/'materialized-inputs.json').write_text(json.dumps(result,indent=2)+'\n')
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--destination',required=True)
    args=parser.parse_args()
    print(json.dumps(materialize(args.destination),indent=2))
