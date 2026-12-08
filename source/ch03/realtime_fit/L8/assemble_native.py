import sys,json
from pathlib import Path
sys.path[:0]=[r'D:\CodexRuns\bfss-level8-static\python-mosek11']
import numpy as np
from scipy import sparse
root=Path(__file__).resolve().parent
def load(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def aff(a):
 pos=np.array(a['positions'],dtype=int).reshape(-1,2)-1
 return sparse.csr_matrix((a['values'],(pos[:,0],pos[:,1])),shape=a['shape']),np.array(a['constant'])
def encode(A,c):
 A=sparse.coo_matrix(A);nz=A.data!=0
 return dict(shape=list(A.shape),positions=np.column_stack([A.row[nz]+1,A.col[nz]+1]).tolist(),values=A.data[nz].tolist(),constant=np.asarray(c).ravel().tolist())
parts=[load(root/'numeric-blocks'/f'block-{i}.json') for i in range(1,28)];layout=load(root/'layout-L8.json');stat=load(root/'static-numeric-L8.json');red=np.load(root/'nested-affine-reduction.npz');ci=red['constant'];P=sparse.csr_matrix(red['projection']);npv=len(ci);nf=P.shape[1]
names=set(['bfssFullEnd$'+str(i) for i in range(1,5)]);counter=0
for part in parts:
 names.update(part['variables'])
 for field in ['BVariables','DVariables']:
  for row in part['descriptor'][field]:
   for s in row:counter=max(counter,int(s.split('$')[-1]))
y=[]
for block in stat['blocks']:
 n=block['dimension'];mat=[[f'bfssFullY${counter+min(i,j)*n+max(i,j)+1}' for j in range(n)] for i in range(n)];counter+=n*n;names.update(s for row in mat for s in row);y.append(mat)
ell=f'bfssFullEll${counter+1}';names.add(ell);names=sorted(names);n=len(names);vp={s:i for i,s in enumerate(names)}
(root/'variable-names-L8.json').write_text(json.dumps(names));(root/'static-dual-layout-L8.json').write_text(json.dumps(y))
def embed(A,local):
 A=A.tocoo();return sparse.csr_matrix((A.data,(A.row,np.array([vp[s] for s in local])[A.col])),shape=(A.shape[0],n))
def scalar(a,local):
 ii=[];jj=[];vv=[];dv=np.zeros(n);pv=np.zeros(npv)
 for pos,v in zip(a['linear_positions'],a['linear_values']):
  k=pos[1]-1
  if k<npv:pv[k]+=v
  else:dv[vp[local[k-npv]]]+=v
 for pos,v in zip(a['quadratic_positions'],a['quadratic_values']):
  i,j=pos[1]-1,pos[2]-1
  if j<npv and i>=npv:i,j=j,i
  if not (i<npv<=j):raise ValueError(('non-bilinear static identity',pos))
  ii.append(i);jj.append(vp[local[j-npv]]);vv.append(v)
 R=sparse.csr_matrix((vv,(ii,jj)),shape=(npv,n))
 return sparse.vstack([P.T@R,sparse.csr_matrix(dv+ci@R)],format='csr'),np.r_[P.T@pv,a['constant']+ci@pv]
Ab=sparse.csr_matrix((nf+1,n));cb=np.zeros(nf+1);At=Ab.copy();ct=cb.copy();blocks=[]
for part in parts:
 B,b=scalar(part['boundary'],part['variables']);T,t=scalar(part['integral'],part['variables']);Ab+=B;cb+=b;At-=T;ct-=t
 for block in part['blocks']:
  B,b=aff(block['base']);I,i=aff(block['inverse']);blocks.append(dict(dimension=block['dimension'],base=encode(embed(B,part['variables']),b),inverse=encode(embed(I,part['variables']),i)))
Ab=Ab.tolil();Ab[-1,vp[ell]]=-1
for name in ['bfssFullEnd$1','bfssFullEnd$2']:Ab[-1,vp[name]]=-9*0.4117468457181111
Ab=Ab.tocsr()
# Endpoint cone is the realification of [[a,u+iv],[u-iv,b]].
endpoint=[['bfssFullEnd$1','bfssFullEnd$3',None,'-bfssFullEnd$4'],['bfssFullEnd$3','bfssFullEnd$2','bfssFullEnd$4',None],[None,'bfssFullEnd$4','bfssFullEnd$1','bfssFullEnd$3'],['-bfssFullEnd$4',None,'bfssFullEnd$3','bfssFullEnd$2']]
ir=[];ic=[];v=[]
for k,(i,j) in enumerate(zip(*np.tril_indices(4))):
 s=endpoint[i][j]
 if s:ir.append(k);ic.append(vp[s.lstrip('-')]);v.append(-1. if s.startswith('-') else 1.)
end=sparse.csr_matrix((v,(ir,ic)),shape=(10,n));zero=lambda rows:encode(sparse.csr_matrix((rows,n)),np.zeros(rows))
blocks.append(dict(dimension=4,base=encode(end,np.zeros(10)),inverse=zero(10)))
for block,mat in zip(stat['blocks'],y):
 B,b=aff(block['affine']);dim=block['dimension'];i,j=np.tril_indices(dim);cols=np.array([vp[mat[a][bb]] for a,bb in zip(i,j)]);w=np.where(i==j,1.,2.);M=B@P;mc=b+B@ci
 yy=sparse.csr_matrix((np.ones(len(cols)),(np.arange(len(cols)),cols)),shape=(len(cols),n));blocks.append(dict(dimension=dim,base=encode(yy,np.zeros(len(cols))),inverse=zero(len(cols))))
 # trace(Y M) doubles off-diagonal entries of symmetric real matrices.
 F=sparse.vstack([M.T,sparse.csr_matrix(mc)],format='csr')@sparse.diags(w)@yy;Ab-=F
for component in ['real','imag']:
 terminal=[];constant=[];signvec=[]
 for part in parts:
  A,c=aff(part['terminal_'+component]);terminal.append(embed(A,part['variables']));constant.extend(c);signvec.extend(part['sign_'+component])
 A0=sparse.vstack(terminal+[Ab],format='csr');c0=np.r_[constant,cb];T0=sparse.vstack([sparse.csr_matrix((len(constant),n)),At],format='csr');tc=np.r_[np.zeros(len(constant)),ct];M=A0.shape[0];Az=sparse.csr_matrix((M,n));cz=np.zeros(M)
 for sign in [1,-1]:
  sc=sign*np.r_[signvec,np.zeros(nf+1)];data=dict(level=8,beta=2.,x2=0.4117468457181111,part=component,sign=sign,dynamic_irreps=27,level8_dynamic_irreps=17,retained_level6_dynamic_irreps=10,static_block_offset=82,n=n,ell=vp[ell]+1,Assembly='blockwise sparse numeric assembly from independently saved symbolic dynamics',eqbase=encode(A0,c0),eqsign=encode(sparse.csr_matrix((M,n)),sc),eqtime=encode(T0,tc),blocks=blocks)
  path=root/f'numeric-L8-{component}-sign{sign}.json';path.write_text(json.dumps(data,separators=(',',':')));print('ASSEMBLED',component,sign,'variables',n,'eqshape',data['eqbase']['shape'],'cones',len(blocks),'bytes',path.stat().st_size,flush=True)
