"""Complete homogeneous-source Ward coefficients, batched across channels.

Selected PBW leading sources span the homogeneous d=19 space. Product
source contact remainders are covered by the separately enforced complete
lower-source Ward basis; they are never simply discarded.
"""
try:from .high_ward_source_oracle import SourceOracle
except ImportError:from high_ward_source_oracle import SourceOracle
try:from .high_ward_selected_rows import SelectedRowOracle
except ImportError:from high_ward_selected_rows import SelectedRowOracle

class HomogeneousSourceWard:
 def __init__(self,engine,selected,grade,select_rows=True,probe_lookup=False,typed_coefficients=False):
  self.E=engine;self.O=engine.oracle;self.Q=engine.Q;self.W=engine.W;self.vertices=engine.vertices
  self.grade=tuple(grade);self.selected=selected;self.channels=[];self.positions={};ids={};self.source_cache={};self.select_rows=select_rows;self.row_oracle_cache={};self.probe_lookup=probe_lookup;self.typed_coefficients=typed_coefficients
  for i,rec in enumerate(selected):
   c=rec['Channel'];key=c['LeftSector'],c['RightSector']
   if key not in ids:ids[key]=len(self.channels);self.channels.append(c)
   k=ids[key];assert (k,rec['LeftRow'],rec['RightRow']) not in self.positions
   self.positions[k,rec['LeftRow'],rec['RightRow']]=i
  self.pairs_by_channel=[tuple(sorted((lr,rr) for (ci,lr,rr) in self.positions if ci==k)) for k in range(len(self.channels))]
  # The batch projector's RHS count is the selected source count, rather
  # than the sum of all overcomplete channel multiplicity products.
  self.left=dict(ExpectedRows=len(selected));self.right=dict(ExpectedRows=1)
 def coefficient(self,mon):
  Q=self.Q;out=[Q.ZERO]*len(self.selected)
  if self.O not in self.source_cache:
   oracle=SelectedRowOracle(self.O) if self.select_rows else self.O;self.row_oracle_cache[self.O]=oracle
   factory=SourceOracle
   if self.probe_lookup:
    try:from .high_ward_probe_lookup import ProbeLookupSourceOracle
    except ImportError:from high_ward_probe_lookup import ProbeLookupSourceOracle
    factory=ProbeLookupSourceOracle
   self.source_cache[self.O]=[factory(oracle,c,self.vertices,selected_pairs=self.pairs_by_channel[k] if self.select_rows else None) for k,c in enumerate(self.channels)]
  sources=self.source_cache[self.O]
  for alpha,index in enumerate(self.E.local_projection.reverse):
   functional=index.coefficient(mon,self.grade)
   for before,c in functional.items():
    for k,source in enumerate(sources):
     for (lr,rr),q in source.coefficients(alpha,before):
      i=self.positions.get((k,lr,rr))
      if i is not None:out[i]=Q.add(out[i],Q.mul(c,q))
  return out
