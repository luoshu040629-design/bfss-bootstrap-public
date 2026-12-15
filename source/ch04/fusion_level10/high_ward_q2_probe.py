"""Exercise the installed exact field backend before large incremental reductions."""
import json,os,sys
from fractions import Fraction as F
from pathlib import Path
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
def main():
 from high_ward_q2_rref import exact_rref
 rows=[{2:(F(1),F(1)),7:(F(3),F(0))},
       {2:(F(0),F(1)),7:(F(2),F(-1))},
       {2:(F(1),F(2)),7:(F(5),F(-1))}]
 basis,proof=exact_rref(rows)
 assert len(basis)==2 and proof['AllInputRowsReplayed']
 (S/'result.json').write_text(json.dumps(dict(Passed=True,Rank=2,Proof=proof,NoScientificInputChanged=True)))
if __name__=='__main__':main()
