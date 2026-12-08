"""Preserve every physical coefficient while removing only auxiliary tau rows."""
import subprocess
from finite_form_common_v3 import *
def assemble(model_path,indices,output,executable):
 model=read(model_path);assert model['Passed'] and model['Variables']==5338 and model['Blocks']==348 and model['TauRemoved'] and model['TraceCapRemoved'] and model['PhysicalKOneBasedIndex']==1 and model['ObjectiveSign'] in (-1,1)
 assert sha(Path(model['SourceModelPath']))==model['SourceModelSHA256'];header=model['Header'];assert sha(Path(header['Path']))==header['SHA256'];indices=list(indices);assert len(indices)==len(set(indices)) and all(0<=b<348 for b in indices)
 tmp=output.with_name(output.name+'.tmp');args=[str(executable),str(tmp),header['Path']]
 for b in indices:
  rec=model['BlockRecords'][b];assert rec['BlockIndex']==b
  if 'SharedVariablesPath' in rec:
   source=rec['SharedVariablesPath'];constant=rec['ConstantsNativePath'];assert sha(Path(source))==rec['SharedVariablesSHA256'] and sha(Path(constant))==rec['ConstantsNativeSHA256']
  else:source=rec['Path'];constant='-';assert sha(Path(source))==rec['SHA256']
  args.extend([str(b+1),str(rec['SolverOrder']),source,constant])
 p=subprocess.run(args,stdout=subprocess.PIPE,stderr=subprocess.PIPE,universal_newlines=True,timeout=3600);assert p.returncode==0,p.stderr;result=json.loads(p.stdout);assert result['Passed'] and result['KObjectiveSign']==model['ObjectiveSign'] and result['Variables']==5338 and result['Blocks']==348 and result['RemovedTauRecords']==sum(model['Orders'][b] for b in indices);os.replace(str(tmp),str(output));return dict(result,BlocksAssembled=indices,OutputSHA256=sha(output),ModelSHA256=sha(model_path),NoTraceCapBlock=True)
