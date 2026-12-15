"""Exercise the actual489-vector/ZIP/derivative/PSD audit worker on one toy cone."""
import gzip,hashlib,json,os,sys,uuid,zipfile
from pathlib import Path
W=Path(__file__).resolve().parent;sys.path.insert(0,str(W/'local-pydeps'));sys.path.insert(0,str(Path(__file__).resolve().parent))
import full_raw_global_x2_original_audit_worker_v1 as A
from flint import fmpq as F,ctx

def main():
 root=W/('synthetic-global-audit-worker-'+uuid.uuid4().hex[:12]);root.mkdir();folder=root/'block-000';folder.mkdir();ctx.prec=1536
 def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
 def save(p,data):Path(p).write_text(json.dumps(data),encoding='utf-8');return p
 source_native=save(root/'source-native.json',{'Source':'native'});source_plan=save(root/'source-plan.json',{'Source':'plan'})
 chart=root/'chart.json.gz'
 with gzip.open(chart,'wt') as stream:json.dump(dict(Variables=488,PhysicalConesPreserved=348,NoConstraintsDeleted=True,
  RationalInverse=[['1' if i==j else '0' for j in range(488)] for i in range(488)],RowRadicalPowers=[0]*488,ColumnRadicalPowers=[1]+[0]*487,
  EntryPowersTwo=[0]*488,AnchorOriginalQ=[['0','0']]*488,InputManifestSHA256=sha(source_native),GlobalPlanSHA256=sha(source_plan)),stream)
 kernel=save(root/'kernel.json',dict(Passed=True,Block=0,Point='min-x2',ReducedOrder=1,OriginalOrder=1,ExactChartSHA256='toy-raw-chart'))
 original=folder/'source-0.exact.jsonl.gz';radial=folder/'source-radius-0.exact.jsonl.gz'
 with gzip.open(original,'wt') as stream:stream.write(json.dumps([0,0,[[0,['1','0']],[1,['0','1/2']]]])+'\n')
 with gzip.open(radial,'wt') as stream:stream.write(json.dumps([0,0,['3/7','0']])+'\n')
 block=dict(BlockIndex=0,Passed=True,Order=1,RowPowersTwo=[2],KernelProofSHA256=sha(kernel),ExactParts=[dict(SHA256=sha(original))])
 plan=save(root/'global-plan.json',dict(Variables=489,ChartSHA256='toy-raw-chart',CoordinateChartSHA256=sha(chart),Points={'min-x2':dict(VariablePowersTwo=[0]*490,PhysicalToNativeBlock=[[0,1]],Blocks=[block])}))
 raw_x=('489 1\n'+'\n'.join(['1/4']+['0']*487+['1/8'])+'\n').encode();raw_X=b'1 1\n2\n';raw_Y=b'1 1\n3\n';archive=root/'snapshot.zip'
 with zipfile.ZipFile(archive,'w') as stream:
  stream.writestr('snapshot.json',json.dumps({'InputManifestSHA256':'toy-current-native-sha'}));stream.writestr('out/x.txt',raw_x);stream.writestr('out/X_matrix_0.txt',raw_X);stream.writestr('out/Y_matrix_0.txt',raw_Y)
 def ref(name,raw):return dict(Archive=str(archive),Member=name,SHA256=hashlib.sha256(raw).hexdigest())
 radius_rec=dict(Part=0,SHA256=sha(radial),URL='not-used-because-verified-cache-exists')
 cfg=dict(Point='min-x2',CoordinateChart=str(chart),CoordinateChartSHA256=sha(chart),GlobalPlan=str(plan),SourceNativeManifest=str(source_native),SourceNativeManifestSHA256=sha(source_native),
  SourceGlobalPlan=str(source_plan),SourceGlobalPlanSHA256=sha(source_plan),RadiusDerivatives={'0':[radius_rec]},NativeManifestSHA256='toy-current-native-sha',GlobalPlanSHA256=sha(plan),KernelCertificates={'0':dict(Path=str(kernel),SHA256=sha(kernel))})
 task=save(root/'task.json',cfg);os.environ['WARD_ORIGINAL_AUDIT_TASK']=str(task);A.configure();base=A.W;base.CFG=cfg;base.S=root;base.PLAN=json.loads(plan.read_text());base.TOP={'Points':{'min-x2':{'OriginalExactPencils':{'0':[dict(Part=0,SHA256=sha(original),URL='not-used') ]}}}}
 base.X=base.vector(ref('out/x.txt',raw_x));base.SOURCES={('X',0):ref('out/X_matrix_0.txt',raw_X),('Y',0):ref('out/Y_matrix_0.txt',raw_Y)}
 assert len(base.X)==489 and base.X[0]==(F(0),F(1,4)) and base.X[-1]==(F(1,8),F(0))
 base.run_block(0);report=json.loads((folder/'audit-result.json').read_text())
 assert report['OriginalMomentGramPSD']['PositiveSemidefiniteCertified'] and report['NativeXCandidatePSD']['PositiveSemidefiniteCertified'] and report['OriginalDualPSDByExactCongruence']['PositiveSemidefiniteCertified']
 assert report['OriginalRadiusDerivativeReplayed'] and report['RadiusDerivativeVariableIndex']==489 and report['ExactQuadraticOriginalCandidate']
 assert 489 in dict(report['DerivativeContractions']) and not report['PhysicalBoundCertified']
 # Mutating a source manifest must be rejected before another audit can run.
 source_native.write_text('mutated',encoding='utf-8')
 try:A.configure()
 except AssertionError:pass
 else:raise AssertionError('Changed source manifest accepted')
 print('Actual489 ZIP vector, inverse quadratic chart, radius-derivative merge, full block PSD/identities and source-SHA rejection passed')
if __name__=='__main__':main()
