"""Compare a whole modular source shard with already certified exact rows."""
import json,os,sys
from fractions import Fraction
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
S=Path(os.environ['WARD_OUTPUT_ROOT']);H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
def read(path):return json.loads(Path(path).read_text())
def reduce_rows(rows,prime):
 out=[]
 for row in rows:
  result={}
  for j,parts in row:
   q=tuple(Fraction(str(a)) for a in parts)
   assert len(q)==2 and all(a.denominator%prime for a in q)
   reduced=tuple(a.numerator*pow(a.denominator,-1,prime)%prime for a in q)
   if any(reduced):result[j]=reduced
  out.append(result)
 return out
def main():
 from high_ward_homogeneous_project import main as run,source_backend_hashes,sha
 run();result=read(S/'result.json');new=read(S/'raw-modular-ward-rows.json');proof=read(S/'single-prime-projection-proof.json')
 oldroot=H/'general-homogeneous-source-gate-v8-complete';old=read(oldroot/'raw-real-ward-rows.json');certificate=read(oldroot/'result.json')
 assert certificate['WholeSourceProjectionPassed'] and certificate['All24OriginalProductSourceContactResidualsReplayed']
 assert new['SourceGrade']==old['SourceGrade']==[2,3,1] and new['SelectedSourceIndices']==old['SelectedSourceIndices']
 assert len(new['Rows'])==len(old['Rows'])==24
 assert reduce_rows(new['Rows'],new['Prime'])==reduce_rows(old['Rows'],new['Prime']),'Whole exact-reference modular rows differ'
 assert proof['AllFourEmbeddingsReplayed'] and not proof['ExactRHSProviderCalled'] and not proof['AdaptiveCRTUsed']
 result.update(All24ExactReferenceRowsMatchModuloPrime=True,CertifiedExactReferenceSHA256=sha(oldroot/'raw-real-ward-rows.json'),
  CertifiedContactProofSHA256=sha(oldroot/'contact-equivalence-proof.json'),SourceSHA256=source_backend_hashes(),
  GateLicensesModularSchedulingOnly=True,ExactEquationsCertified=False,FinalSDPInput=False)
 (S/'result.json').write_text(json.dumps(result,indent=2))
if __name__=='__main__':main()
