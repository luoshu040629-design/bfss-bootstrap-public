"""Gate boundary kernels with full star brackets and a cached Gram replay."""
import hashlib,json,os,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
START=time.monotonic()

def save(name,d):(S/name).write_text(json.dumps(d,separators=(',',':')))
def main():
 from high_ward_frozen_sources import load_frozen_q_sources
 from high_ward_coefficient_oracle import CoefficientOracle
 from high_ward_general_gram import GramTransport
 from high_ward_boundary_kernel import compatible_components,right_map,generate
 k=load_frozen_q_sources(str(R),json.dumps(json.loads((HERE/'frozen-source-hashes.json').read_text()),sort_keys=True))
 from source.ch04.full_color_rotation import ward as W
 # Direct canonical products exercise the actual installed algebra modules.
 from high_ward_boundary_regression import canonical_cases
 checks=canonical_cases()
 e=GramTransport(k,W,CoefficientOracle(k,W),lambda stage,**d:save('progress.json',dict(Stage=stage,Seconds=time.monotonic()-START,**d)),cache_directory=S/'action-cache')
 a=e.sector([4,0,0],[1,1],[2,1,0,0]);b=e.sector([3,0,1],[1,1],[2,0,0,1])
 old=e.action_maps(a,b)
 from high_ward_boundary_packets import gram_halves
 lhs,rhs,half_proof=gram_halves(e,a,b,old);full,_=e.raw_rows(a,b,old)
 for l,r,reference in zip(lhs,rhs,full):
  combined=dict(l)
  for j,q in r.items():
   z=e.Q.add(combined.get(j,e.Q.ZERO),q)
   if any(z):combined[j]=z
   else:combined.pop(j,None)
  assert combined==reference,'Separate Gram halves do not replay the complete Ward row'
 ell,lw,options=compatible_components(e,a,b)
 ls=tuple(a['Spin']);vertex=old['VertexID'];coupling=e.sym.vertex_component(vertex,1,ell)
 targets=e.targets(b,ls)
 new=e.cached_action('right',b,ls,vertex,lambda:e.local_projection.project(b,e.hw('color',a['Color']),coupling,targets,ell))
 assert new==old['Right'] and [(s['ID'],i) for s,i in targets]==[(s['ID'],i) for s,i in old['RightTargets']]
 # Run the actual boundary path on a small nonauxiliary channel, not only
 # a fixture or the old <=9 constructor.
 left=e.sector([3,1,0],[0,0],[0,0,0,0]);right=e.sector([0,0,3],[0,0],[0,0,0,1])
 boundary=generate(e,left,right);assert boundary['Passed'] and boundary['BoundaryImageWeight']==11 and boundary['ReusedAvailableExactCG']
 save('boundary-kernel.json',boundary)
 save('projection-certificates.json',dict(Passed=True,Certificates=e.local_projection.proofs))
 save('result.json',dict(Passed=True,FullCanonicalProductChecksPassed=True,FullCanonicalBoundaryCases=checks,
     SharedStageARightActionMatchedExactly=True,ActualWeightTenBoundaryChannelPassed=True,
     CompleteStageAGramHalfCoordinatesReplayed=True,FullWardRowsCompared=len(full),
     BoundarySourceGrade=[3,1,3],BoundarySourceRows=left['ExpectedRows']*right['ExpectedRows'],
     KernelSHA256=hashlib.sha256((S/'boundary-kernel.json').read_bytes()).hexdigest(),
     LeftBoundaryInvariantCoordinateProjectionPending=True,RawMomentWardRowsProduced=False,
     FullHighWardExtensionComplete=False,NewSDPStarted=False,Seconds=time.monotonic()-START))
if __name__=='__main__':main()
