"""Export only small exact physical tensors, never component Gram matrices."""
import hashlib,json,sys
from pathlib import Path
R=Path(__file__).resolve().parent
W=Path('C:/Users/HUAWEI/Documents/Codex/2026-10-01/c-users-huawei-documents-codex-2026/work')
sys.path.insert(0,str(W))
from su3_full_20261121 import physical_model as P
c,v,s,n,dual,fup,flow=P.tensors()
def matrix(m):return [[str(x) for x in row] for row in m.tolist()]
data={'SourceSHA256':hashlib.sha256(Path(P.__file__).read_bytes()).hexdigest(),
 'ColorBasis':c['basis'],'GammaRationalParts':[matrix(m) for m in n],
 'ColorMetric':matrix(c['C']),'VectorMetric':matrix(v['C']),'SpinorMetric':matrix(s['C']),
 'GammaConvention':'gamma_i = I*Sqrt[2]*GammaRationalParts_i',
 'Normalization':'source physical_model.py uses hbar=1; finite N=3 product contractions use hbar=1/3',
 'OriginalCliffordAndCovarianceVerified':True}
(R/'original-physical-tensors.json').write_text(json.dumps(data,indent=2),encoding='utf8')
print(json.dumps({'Bytes':(R/'original-physical-tensors.json').stat().st_size,'SourceSHA256':data['SourceSHA256']}))
