"""Full color-singlet boundary contraction using short-row coefficient indices."""
try:from .high_ward_short_star_index import RightStarIndex
except ImportError:from high_ward_short_star_index import RightStarIndex

class SingletBoundaryCoefficients:
 def __init__(self,engine,left,right):
  self.E=engine;self.O=engine.oracle;self.Q=engine.Q;self.W=engine.W;self.left=left;self.right=right
  assert left['Color']==right['Color']==[0,0] and left['Grade'][2]==0 and right['Grade']==[1,1,1]
  self.vertex=engine.vertices['spin',tuple(right['Spin']),(0,0,0,1),tuple(left['Spin'])]
  assert self.vertex in engine.available_vertices
  metric=engine.sym.sector(left['ID'])['OutputComponentMetricFactors']['Spin'];self.coupling=[]
  for li,h in enumerate(metric):
   for ri,alpha,c in engine.sym.vertex_component(self.vertex,1,li):self.coupling.append((li,ri,alpha,self.Q.scale(c,h)))
  from high_ward_gram_scope import action_grades
  grades=action_grades(left['Grade']);self.index={}
  for ri in sorted({r for l,r,a,c in self.coupling}):
   polynomials={}
   for row in range(right['ExpectedRows']):
    for mon,q in engine.sym.component(right['ID'],row,0,ri).items():polynomials.setdefault(mon,[]).append((row,q))
   try:from .high_ward_principal_pullback import enabled
   except ImportError:from high_ward_principal_pullback import enabled
   self.index[ri]=RightStarIndex(polynomials,engine.W,self.Q,grades,zero_contact_fastpath=enabled())
  # Enumerate star preimages once per right component, then dispatch by
  # their left Cartan weight instead of revisiting them for every CG term.
  self.weight_buckets={}
  for li,ri,alpha,c in self.coupling:
   lw=self.O.rep_weight('spin',tuple(left['Spin']),li);qw=self.O.rep_weight('spin',(0,0,0,1),alpha)
   expected=(0,0)+tuple(q-w for q,w in zip(qw,lw))
   self.weight_buckets.setdefault((ri,expected),[]).append((li,alpha,c))

 def coefficient_term(self,mon,li,ri,alpha,left_provider=None):
  Q=self.Q;out=[Q.ZERO]*(self.left['ExpectedRows']*self.right['ExpectedRows'])
  lw=self.O.rep_weight('spin',tuple(self.left['Spin']),li);qw=self.O.rep_weight('spin',(0,0,0,1),alpha)
  expected=(0,0)+tuple(q-w for q,w in zip(qw,lw))
  for lm,rm,c in self.index[ri].candidates(mon):
   if self.O.weight(lm)!=expected:continue
   left=left_provider(lm) if left_provider else self.E.local_projection.rhs(self.left['ID'],0,((li,alpha,Q.ONE),),lm,True)
   if not any(any(q) for q in left):continue
   for j,b in self.index[ri].right[rm]:
    for i,a in enumerate(left):
     if any(a):
      k=i*self.right['ExpectedRows']+j;out[k]=Q.add(out[k],Q.mul(c,Q.mul(a,b)))
  return out

 def coefficient_reference(self,mon):
  assert not any(self.O.weight(mon))
  Q=self.Q;out=[Q.ZERO]*(self.left['ExpectedRows']*self.right['ExpectedRows'])
  for li,ri,alpha,c in self.coupling:
   values=self.coefficient_term(mon,li,ri,alpha)
   out=[Q.add(a,Q.mul(c,b)) for a,b in zip(out,values)]
  return out

 def coefficient(self,mon):
  assert not any(self.O.weight(mon))
  Q=self.Q;out=[Q.ZERO]*(self.left['ExpectedRows']*self.right['ExpectedRows'])
  for ri,index in self.index.items():
   for lm,rm,star in index.candidates(mon):
    terms=self.weight_buckets.get((ri,self.O.weight(lm)),())
    for li,alpha,c in terms:
     left=self.E.local_projection.rhs(self.left['ID'],0,((li,alpha,Q.ONE),),lm,True)
     factor=Q.mul(c,star)
     for j,b in index.right[rm]:
      rb=Q.mul(factor,b)
      for i,a in enumerate(left):
       if any(a):
        k=i*self.right['ExpectedRows']+j;out[k]=Q.add(out[k],Q.mul(a,rb))
  return out
