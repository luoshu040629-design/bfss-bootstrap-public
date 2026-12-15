"""Pull invariant raw Gram forms into a certified visible chart, preserving phases."""
try:from .high_ward_partial_pencil import array_items
except ImportError:from high_ward_partial_pencil import array_items

def targets(retained_order,solver_order,phases,i,j,part):
 assert 0<=i<=j<retained_order and part in [0,1]
 assert solver_order in [retained_order,2*retained_order] and len(phases)==retained_order
 exponent=(part+phases[j]-phases[i])%4;outpart=exponent%2;sign=1 if exponent<2 else -1
 if outpart and (solver_order==retained_order or i==j):return [('imaginary-zero',i,j,sign)]
 if solver_order==retained_order:return [('entry',i,j,sign)]
 r=retained_order
 if outpart:return [('entry',i,r+j,-sign),('entry',j,r+i,sign)]
 return [('entry',i,j,sign),('entry',r+i,r+j,sign)]

class RawFrame:
 def __init__(self,Q,raw_to_old,gauge_pivots,gauges,baseline_radius):
  self.Q=Q;self.old=dict(raw_to_old);self.gp=set(gauge_pivots);self.gauges=gauges;self.baseline=baseline_radius
  assert len(self.gp)==len(gauges)==2 and not self.gp.intersection(self.old)
  assert not {0,426}.intersection(self.old)
  assert all(g.get(j,Q.ZERO)==Q.ZERO for g in gauges for j in [0,26,426])
 def original(self,entries):
  Q=self.Q;seen=set();old={};actions=[Q.ZERO,Q.ZERO];constant=Q.ZERO;parameter=Q.ZERO
  for j,raw in entries:
   assert isinstance(j,int) and 0<=j<6654 and j not in seen;seen.add(j);q=Q.parse(raw)
   for k,g in enumerate(self.gauges):
    value=g.get(j,Q.ZERO)
    if value!=Q.ZERO:actions[k]=Q.add(actions[k],Q.mul(q,value))
   if j==0:constant=Q.add(constant,q)
   elif j==426:parameter=Q.add(parameter,Q.mul(q,(Q.F(0),Q.F('1/12'))))
   elif j in self.gp:continue
   else:
    assert j in self.old,'Unknown raw moment cannot be assigned zero'
    Q.accumulate(old,self.old[j],q)
  assert all(q==Q.ZERO for q in actions),'A Gram functional depends on an invisible raw gauge direction'
  Q.accumulate(old,0,Q.add(constant,Q.scale(parameter,self.baseline)))
  return [[j,Q.serial(q)] for j,q in sorted(old.items())],parameter

def packets(record,frame,part,parts):
 """Every source form and expected target is seen; coefficients are read by owners."""
 assert 0<=part<parts;seen=set();r=record['RetainedOrder'];n=record['SolverOrder'];phases=record['RawDiagonalPhases']
 for form in array_items(record['RawFormsPath'],'Forms'):
  label=form['Label'];assert label[:2]==['entry',record['OriginalBlockIndex']]
  i,j,fieldpart=label[2:];key=(i,j,fieldpart);assert key not in seen;seen.add(key)
  placements=targets(r,n,phases,i,j,fieldpart);owned=[t for t in placements if t[1]%parts==part]
  original,parameter=frame.original(form['Entries']) if owned else (None,None)
  yield dict(SourceKey=key,Targets=placements,Owned=owned,Original=original,Parameter=parameter,
   BothGaugeActionsExactlyZero=bool(owned))
