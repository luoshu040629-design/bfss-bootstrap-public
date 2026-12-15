"""Recover a source intertwiner from its audited Hilbert-adjoint reverse.

For C: L tensor S -> R, use the inverse canonical Clifford matrix B
and stored Hermitian metrics to form D: R tensor S -> L. The common
nonzero scalar normalization is immaterial for a Ward source span.
No SU(2) phase, unavailable tensor component, or numerical fit is used.
"""
import hashlib,json
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))

def sha():return hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
def enabled():
 p=H/'dual-source-CG-gate-result-v1.json'
 if not p.is_file():return False
 d=json.loads(p.read_text());return bool(d.get('Passed') and d.get('SourceSHA256')==sha())

def coupling_available(channel,vertices,available,allow_reverse=None):
 r=tuple(channel['RightSpin']);l=tuple(channel['LeftSpin']);q=(0,0,0,1)
 if vertices.get(('spin',r,q,l)) in available:return True
 if allow_reverse is None:allow_reverse=enabled()
 return bool(allow_reverse and vertices.get(('spin',l,q,r)) in available)

@lru_cache(maxsize=8)
def spinor_bilinear(oracle):
 exact=getattr(oracle,'exact',oracle);Q=exact.Q;W=exact.W;sym=exact.sym
 manifest=json.loads((exact.root/'projection-manifest.json').read_text())
 psi=next(s for s in manifest['Sectors'] if s['Grade']==[0,0,1] and s['Color']==[1,1] and s['Spin']==[0,0,0,1])
 h=sym.sector(psi['ID'])['OutputComponentMetricFactors']['Spin'];assert len(h)==16
 weights=[exact.rep_weight('spin',(0,0,0,1),i) for i in range(16)]
 colors=exact.weight_indices('color',(1,1),(0,0));chosen=None
 for ci in colors:
  vectors=[{((),(),(f,)):q for f,q in sym.primitive_terms('psi',ci,alpha)} for alpha in range(16)]
  records=[]
  for alpha,w in enumerate(weights):
   beta=next(i for i,v in enumerate(weights) if v==tuple(-x for x in w))
   bracket=W.product(vectors[beta],vectors[alpha],bracket=True);assert set(bracket)<={((),(),())}
   value=bracket.get(((),(),()),Q.ZERO)
   records.append((beta,value))
  if all(any(v) for beta,v in records):
   chosen=[(beta,Q.scale(exact.kernel.legacy.S.inv(v),Fraction(1,1)/Fraction(str(h[beta])))) for beta,v in records];break
 assert chosen,'A nondegenerate canonical spinor bilinear is required'
 assert len({beta for beta,q in chosen})==16
 return tuple(chosen)

def reverse_coupling(source,left_index,alpha):
 O=source.O;Q=source.Q;beta,factor=spinor_bilinear(getattr(O,'exact',O))[alpha]
 left_metric=source.lmeta['OutputComponentMetricFactors']['Spin'];right_metric=source.rmeta['OutputComponentMetricFactors']['Spin']
 out=[]
 for ri in range(len(right_metric)):
  for li,b,c in source.sym.vertex_component(source.reverse_vertex,1,ri):
   if li!=left_index or b!=beta:continue
   scale=Fraction(str(right_metric[ri]))/Fraction(str(left_metric[left_index]))
   value=Q.mul(Q.conj(c),Q.scale(factor,scale))
   if any(value):out.append((ri,value))
 return tuple(out)
