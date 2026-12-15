"""Exercise the released backend on a second independently frozen channel."""
import json,os,sys
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'));S=Path(os.environ['WARD_OUTPUT_ROOT'])
def read(p):return json.loads(Path(p).read_text())
def main():
 from high_ward_singlet_boundary_project import main as run,modular_sources,sha
 cfg=read(HERE/'boundary-projection-task.json');assert cfg['KernelTag']=='8b0ecb910778b394c7a0' and cfg['DeferIncrementalRank'] and not cfg.get('ModularBackendValidation')
 gate=read(H/'modular-left-gate-result-v1.json');assert gate['Passed'] and gate['SourceSHA256']==modular_sources()
 run();result=read(S/'result.json');assert result['Passed'] and result['LeftProjectionBackend']=='four-split-modular-CRT'
 reference=next(p for p in [H/'parallel-boundary-reused-second-v1/raw-real-ward-rows.json',H/'general-singlet-boundary-second-v1-complete/raw-real-ward-rows.json'] if p.is_file())
 old=read(reference);new=read(S/'raw-real-ward-rows.json');assert old['Passed'] and old['Rows']==new['Rows']
 result.update(ReleasedBackendUsed=True,SecondFrozenChannelExactlyEqual=True,RealRowsCompared=len(old['Rows']),FrozenRawRowsSHA256=sha(reference),SourceSHA256=modular_sources(),NewIndependentPhysicalEqualityClaim=False)
 (S/'result.json').write_text(json.dumps(result,indent=2))
if __name__=='__main__':main()
