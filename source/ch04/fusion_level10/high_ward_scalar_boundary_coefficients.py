"""Scalar bosonic row x psi^3 boundary coefficients without product expansion."""
from functools import lru_cache

class ScalarBoundaryCoefficients:
 def __init__(self,engine,left,right):
  self.E=engine;self.O=engine.oracle;self.Q=engine.Q;self.W=engine.W;self.left=left;self.right=right
  assert left['Color']==right['Color']==[0,0] and left['Spin']==[0,0,0,0]
  assert left['Grade'][2]==0 and right['Grade']==[0,0,3] and right['Spin']==[0,0,0,1]
  self.vertex=engine.vertices['spin',(0,0,0,1),(0,0,0,1),(0,0,0,0)]
  assert self.vertex in engine.available_vertices
  self.coupling=engine.sym.vertex_component(self.vertex,1,0)
  self.fermions={}
  for f in range(128):self.fermions.setdefault(self.O.weight(((),(),(f,))),[]).append(f)

 @lru_cache(maxsize=20000)
 def clifford(self,f,rf,target):
  value=self.W.product({((),(),(f,)):self.W.P.ONE},{((),(),rf):self.W.P.ONE}).get(((),(),target),self.W.P.ZERO)
  return self.Q.parse(value)

 def coefficient(self,mon):
  Q=self.Q;out=[Q.ZERO]*(self.left['ExpectedRows']*self.right['ExpectedRows'])
  assert not any(self.O.weight(mon)),'Scalar coefficient probe must have zero Cartan weight'
  fs=mon[2];boson_weight=self.O.weight((mon[0],mon[1],()))
  for ri,alpha,c in self.coupling:
   if len(fs)==4:
    choices=[(f,tuple(g for j,g in enumerate(fs) if j!=i)) for i,f in enumerate(fs)]
   elif len(fs)==2:
    qw=(0,0)+self.O.rep_weight('spin',(0,0,0,1),alpha)
    needed=tuple(a-b for a,b in zip(qw,boson_weight));choices=[]
    for f in self.fermions.get(needed,[]):
     bar=self.W.B.action()['f']['bar'][f]
     if bar not in fs:choices.append((f,tuple(sorted(fs+(bar,)))))
   else:continue
   for f,rf in choices:
    factor=self.clifford(f,rf,fs)
    if not any(factor):continue
    lm=(mon[0],mon[1],(f,));rm=((),(),rf)
    actual_weight=self.O.weight(lm);expected=(0,0)+self.O.rep_weight('spin',(0,0,0,1),alpha)
    if actual_weight!=expected:continue
    left=self.E.local_projection.rhs(self.left['ID'],0,((0,alpha,Q.ONE),),lm,True)
    if not any(any(q) for q in left):continue
    right=dict(self.O.component(self.right['ID'],0,ri,rm))
    for i,a in enumerate(left):
     if not any(a):continue
     for j,b in right.items():
      k=i*self.right['ExpectedRows']+j
      out[k]=Q.add(out[k],Q.mul(c,Q.mul(factor,Q.mul(a,b))))
  return out
