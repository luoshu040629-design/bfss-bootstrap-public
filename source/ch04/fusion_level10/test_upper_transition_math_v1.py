import gzip,hashlib,json,tempfile
from pathlib import Path
from fractions import Fraction
from full_raw_upper_transition_math_v1 import upper_header,negate_symbolic_objective,copy_cached_body
header='* sdpb.objectiveConst 0.375\n2\n1\n2\n1.25e-10 -3.50\n'
new,offset=upper_header(header,2,[2],'0.375');assert offset=='-0.375' and new.endswith('-1.25e-10 3.50\n')
source=dict(Coefficients=[[0,['3/8','0']],[1,['2/3','1/7']],[2,['-1','0']]])
changed=negate_symbolic_objective(source)
assert changed['Coefficients']==[[0,['-3/8','0']],[1,['-2/3','-1/7']],[2,['1','0']]] and source['Coefficients'][0][1][0]=='3/8'
root=Path(__file__).resolve().parent/('upper-body-fixture-'+__import__('uuid').uuid4().hex[:12]);root.mkdir()
parts=[gzip.compress(b'1 1 1 1 3.125\n'),gzip.compress(b'0 1 2 2 -7\n')];old=root/'old.gz';target=root/'new.gz';old.write_bytes(gzip.compress(header.encode())+b''.join(parts))
records=[dict(Bytes=len(p),SHA256=hashlib.sha256(p).hexdigest()) for p in parts]
copy_cached_body(old,target,header,new,records);assert gzip.decompress(target.read_bytes())==new.encode()+b'1 1 1 1 3.125\n0 1 2 2 -7\n'
bad=[dict(r) for r in records];bad[0]['SHA256']='0'*64
try:copy_cached_body(old,root/'rejected.gz',header,new,bad)
except AssertionError:pass
else:raise AssertionError('Changed native body was accepted')
print('Upper objective sign/constant and unchanged SHA-verified concatenated native body passed')
