"""Exact batched substitution using only source columns touched by each batch."""
try:from .high_ward_partial_pencil import AffineChart,Quadratic
except ImportError:from high_ward_partial_pencil import AffineChart,Quadratic

class NativeQuadratic(Quadratic):
 def parse(self,q):return tuple(v if isinstance(v,self.F) else self.F(str(v)) for v in q)

class ActiveAffineChart(AffineChart):
 def __init__(self,*args,matrix_factory=None,**kwargs):
  super().__init__(*args,**kwargs);self.factory=matrix_factory;self.group_position={}
  self.batch_stats=dict(Batches=0,FullPivotColumns=0,ActivePivotColumns=0)
 def matrix(self,m,n):
  if self.factory is not None:return self.factory(m,n)
  from flint import fmpq_mat
  return fmpq_mat(m,n)
 def prepare_batches(self):
  parent={p:p for p in self.pivots}
  def root(p):
   while parent[p]!=p:parent[p]=parent[parent[p]];p=parent[p]
   return p
  owners={}
  for p in self.pivots:
   for k in self.replacement[p]:
    if k in [0,self.radius]:continue
    if k in owners:parent[root(p)]=root(owners[k])
    else:owners[k]=p
  components={}
  for p in self.pivots:components.setdefault(root(p),[]).append(p)
  self.groups=[]
  for pivots in components.values():
   targets=sorted({k for p in pivots for k in self.replacement[p]})
   if not targets:continue
   index={k:i for i,k in enumerate(targets)};right=self.matrix(2*len(pivots),len(targets))
   for i,p in enumerate(pivots):
    for k,q in self.replacement[p].items():right[2*i,index[k]]=q[0];right[2*i+1,index[k]]=q[1]
   group=len(self.groups);self.groups.append((pivots,targets,right))
   for i,p in enumerate(pivots):self.group_position[p]=(group,i)
 def substitute_batch(self,batch,baseline_radius):
  if self.groups is None:self.prepare_batches()
  Q=self.Q;out=[];data=[];active={}
  for original,parameter in batch:
   row={};coefficients={}
   for k,raw in original:
    q=Q.parse(raw)
    if q==Q.ZERO:continue
    if k==0:Q.accumulate(row,0,q)
    elif k in self.position:Q.accumulate(row,self.position[k],q)
    else:
     assert k in self.replacement,'Unknown source coordinate'
     if not self.replacement[k]:continue
     coefficients[k]=q;group,j=self.group_position[k];active.setdefault(group,set()).add(j)
   if parameter!=Q.ZERO:Q.accumulate(row,0,Q.scale(parameter,-baseline_radius));Q.accumulate(row,self.radius,parameter)
   out.append(row);data.append(coefficients)
  self.batch_stats['Batches']+=1
  for group,used in active.items():
   pivots,targets,right=self.groups[group];indices=sorted(used);selected=[pivots[j] for j in indices]
   self.batch_stats['FullPivotColumns']+=len(pivots);self.batch_stats['ActivePivotColumns']+=len(selected)
   if len(indices)==len(pivots):subright=right
   else:
    subright=self.matrix(2*len(indices),len(targets))
    for i,j in enumerate(indices):
     for k in range(len(targets)):subright[2*i,k]=right[2*j,k];subright[2*i+1,k]=right[2*j+1,k]
   left=self.matrix(2*len(batch),2*len(selected))
   for i,row in enumerate(data):
    for j,p in enumerate(selected):
     a,b=row.get(p,Q.ZERO)
     if a:left[2*i,2*j]=a;left[2*i+1,2*j+1]=a
     if b:left[2*i,2*j+1]=2*b;left[2*i+1,2*j]=b
   product=left*subright
   for i,row in enumerate(out):
    for j,k in enumerate(targets):Q.accumulate(row,k,Q.parse([product[2*i,j],product[2*i+1,j]]))
  return out
