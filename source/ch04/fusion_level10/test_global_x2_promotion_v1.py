import ast,gzip,hashlib,json,sys,uuid
from pathlib import Path
W=Path(__file__).resolve().parent;sys.path.insert(0,str(W/'local-pydeps'));sys.path.insert(0,str(Path(__file__).resolve().parent))
import full_raw_global_x2_fragments_worker_v1 as X
tree=ast.parse((W/'full_raw_global_x2_controller_v1.py').read_text(encoding='utf-8'));scope={'sys':sys,'R':W}
exec(compile(ast.Module(body=[node for node in tree.body if isinstance(node,ast.FunctionDef) and node.name=='headers'],type_ignores=[]),'production-headers','exec'),scope)
headers=scope['headers']
from flint import fmpq as F,arb,ctx

def main():
 root=W/('synthetic-global-x2-'+uuid.uuid4().hex[:12]);root.mkdir();X.S=root;X.FETCH.S=root
 a=[[0,0,['2','1/3']],[0,1,['1/5','0']],[1,1,['3','0']]];b=[[0,0,['4','-2/7']],[0,1,['1/5','0']],[1,1,['9','0']]];refs=[]
 for name,rows in [('a.gz',a),('b.gz',b)]:
  p=root/name
  with gzip.open(p,'wt') as stream:
   for row in rows:stream.write(json.dumps(row)+'\n')
  refs.append(dict(Path=str(p),SHA256=hashlib.sha256(p.read_bytes()).hexdigest()))
 result=X.convert(dict(BlockIndex=0,Part=0,A=refs[0],B=refs[1],RowPowersTwo=[2,-3],NativeBlock=1));ctx.prec=1536;expected={}
 for aa,bb in zip(a,b):
  i,j,ra=aa;ca=tuple(F(v) for v in ra);cb=tuple(F(v) for v in bb[2]);d=X.radius_derivative(ca,cb)
  for u in [F(-3,8),F(0),F(9,8),F(2)]:assert tuple(x+u*y for x,y in zip(ca,d))==tuple(x+u*F(8,9)*(y-x) for x,y in zip(ca,cb))
  if any(d):expected[(489,1,i+1,j+1)]=(arb(d[0])+arb(2).sqrt()*arb(d[1]))*arb(2)**([2,-3][i]+[2,-3][j])
 seen=set()
 with gzip.open(result['SharedVariables']['Path'],'rt') as stream:
  for line in stream:
   *parts,text=line.split();key=tuple(map(int,parts));assert key not in seen;seen.add(key);exact=expected[key]
   assert (exact-arb(text)).abs_upper()<exact.abs_lower()*arb('1e-250')
 assert seen==set(expected) and len(seen)==2
 for sign in [1,-1]:
  text,offset=headers({'Coefficients':[[0,[str(sign*3)+'/8','0']],[489,[str(sign),'0']]]},[2,2]);lines=text.splitlines()
  assert lines[1]=='489' and lines[2]=='2';coefficients=lines[4].split();assert len(coefficients)==489 and all(arb(v)==0 for v in coefficients[:-1]) and arb(coefficients[-1])==sign
  assert abs(float(offset)-sign*3/8)<1e-15 and lines[0].startswith('* sdpb.objectiveConst ')
 print('Global489 radius lift, exact anchor identities, native variable/sign/congruence/rounding, and min/max objective offsets passed')
if __name__=='__main__':main()
