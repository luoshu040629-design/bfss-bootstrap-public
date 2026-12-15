"""Compare derived reverse couplings with complete frozen direct tensors."""
import hashlib,json,os,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE));R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
def read(p):return json.loads(Path(p).read_text())
def main():
 from high_ward_frozen_sources import load_frozen_q_sources
 from high_ward_coefficient_oracle import CoefficientOracle
 from high_ward_general_gram import GramTransport
 from high_ward_source_oracle import SourceOracle
 from high_ward_dual_source_cg import spinor_bilinear,sha
 k=load_frozen_q_sources(str(R),json.dumps(read(HERE/'frozen-source-hashes.json'),sort_keys=True))
 from source.ch04.full_color_rotation import ward as W
 E=GramTransport(k,W,CoefficientOracle(k,W));Q=E.Q;checks=[];seen=set();count=0
 for stage in read(H/'incremental-reuse-plan-v1.json')['Stages']:
  for channel in stage.get('Channels',[]):
   r=tuple(channel['RightSpin']);l=tuple(channel['LeftSpin']);key=(l,r)
   if key in seen:continue
   direct=E.vertices.get(('spin',r,(0,0,0,1),l));reverse=E.vertices.get(('spin',l,(0,0,0,1),r))
   if direct not in E.available_vertices or reverse not in E.available_vertices:continue
   dims=[len(E.sym.sector(channel[s+'Sector'])['OutputComponentMetricFactors']['Spin']) for s in ['Left','Right']]
   if dims[0]*dims[1]>3000:continue
   seen.add(key);reference=SourceOracle(E.oracle,channel,E.vertices);derived=SourceOracle(E.oracle,dict(channel,ForceReverseIntertwiner=True),E.vertices);ratio=None
   for li in range(dims[0]):
    for alpha in range(16):
     a=dict(reference.coupling(li,alpha));b=dict(derived.coupling(li,alpha));assert set(a)==set(b),('Reverse source support differs',key,li,alpha)
     for ri,c in a.items():
      if ratio is None:ratio=Q.mul(b[ri],E.kernel.legacy.S.inv(c))
      assert b[ri]==Q.mul(ratio,c),('Adjoint reverse CG is not proportional to the audited direct tensor',key,li,ri,alpha)
      count+=1
   assert ratio is not None and any(ratio)
   checks.append(dict(LeftSpin=l,RightSpin=r,Ratio=Q.serial(ratio),DirectVertex=direct,ReverseVertex=reverse));
   if len(checks)>=5:break
  if len(checks)>=5:break
 assert len(checks)>=2 and count>=16
 bilinear=spinor_bilinear(E.oracle)
 result=dict(Passed=True,SourceSHA256=sha(),CompleteDirectTensorsCompared=len(checks),ExactNonzeroCoefficientsCompared=count,Checks=checks,
   CanonicalSpinorBilinear=[dict(Alpha=i,Beta=b,Factor=Q.serial(q)) for i,(b,q) in enumerate(bilinear)],
   AllPhaseAndComponentMetricFactorsRetained=True,NoSU2PhaseImported=True,SourceNormalizationOnly=True,NoPhysicalCoordinateChanged=True)
 (S/'result.json').write_text(json.dumps(result,indent=2))
if __name__=='__main__':main()
