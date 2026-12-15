"""Certify screened exact row reduction and the bad-prime fallback on real data."""
import json,os,sys,time
from fractions import Fraction as F
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
def main():
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
 from high_ward_q2_rref import exact_rref
 import ward_auxiliary as A
 started=time.monotonic()
 path=H/'general-boundary-rank-native-v1-complete/incremental-rank-proof.json'
 old=json.loads(path.read_text());assert old['Passed'] and len(old['Rows'])==12
 basis=[{j:A.parse(q) for j,q in row} for row in old['Rows']];rows=[]
 for repeat in range(16):
  for i,row in enumerate(basis):
   out={};A.axpy(out,row,(F(repeat+1),F(repeat%3)))
   A.axpy(out,basis[(i+1)%12],(F(repeat),F(1)))
   rows.append(out)
 reduced,proof=exact_rref(rows,threads=min(int(os.environ.get('SLURM_CPUS_PER_TASK','1')),8))
 assert len(reduced)==12 and proof['AllInputRowsReplayed'] and proof['ModularRowPrefilter']['Used']
 bad=[{0:(F(1),F(0))},{1:(F(1000033),F(0))}]
 recovered,badproof=exact_rref(bad,screening_primes=[1000033])
 assert len(recovered)==2 and badproof['ModularRowPrefilter']['TentativeRank']==1 and badproof['ModularRowPrefilter']['ExactFallbackRequired']
 (S/'result.json').write_text(json.dumps(dict(Passed=True,RealModelRows=len(rows),ExactRank=12,
   ScreenedCharacteristicZeroInputRows=len(proof['ModularRowPrefilter']['SelectedInputRows']),AllRowsReplayedExactly=True,
   UnluckyPrimeRankLossRecoveredExactly=True,RealModelProof=proof,BadPrimeProof=badproof,Seconds=time.monotonic()-started)))
if __name__=='__main__':main()
