"""Change only the objective sign; reuse native body bytes with SHA checks."""
import gzip,hashlib,shutil,zlib
from fractions import Fraction

def negative_token(text):
 Fraction(text)
 if text.startswith('-'):return text[1:]
 if text.startswith('+'):text=text[1:]
 return '-'+text if Fraction(text) else '0'

def upper_header(lower,variables,orders,offset):
 lines=lower.splitlines();indices=[i for i,line in enumerate(lines) if line.strip() and not line.lstrip().startswith('*')]
 assert len(indices)==4 and int(lines[indices[0]])==variables and int(lines[indices[1]])==len(orders)
 assert list(map(int,lines[indices[2]].split()))==orders
 tokens=lines[indices[3]].split();assert len(tokens)==variables;lines[indices[3]]=' '.join(negative_token(t) for t in tokens)
 directive='* sdpb.objectiveConst ';found=[i for i,line in enumerate(lines) if line.startswith(directive)]
 assert len(found)<=1
 if found:assert Fraction(lines[found[0]][len(directive):])==Fraction(offset);lines[found[0]]=directive+negative_token(offset)
 else:lines.insert(0,directive+negative_token(offset))
 result='\n'.join(lines)+'\n'
 data=[line for line in result.splitlines() if line.strip() and not line.startswith('*')]
 assert [Fraction(v) for v in data[-1].split()]==[-Fraction(v) for v in tokens]
 return result,negative_token(offset)

def negate_symbolic_objective(source):
 result=dict(source);result['Coefficients']=[[k,[str(-Fraction(a)),str(-Fraction(b))]] for k,(a,b) in source['Coefficients']]
 result.update(Objective='minimize negative K (maximize K)',PhysicalObjectiveSign=-1,NoConstraintsChanged=True)
 return result

def copy_cached_body(source,destination,lower_header,new_header,fragments):
 """The first concatenated gzip member is the old header, all others are checked."""
 with open(source,'rb') as original,open(destination,'wb') as output:
  decoder=zlib.decompressobj(31);decoded=bytearray()
  while not decoder.eof:
   part=original.read(65536);assert part,'Incomplete native header member';decoded.extend(decoder.decompress(part))
   assert len(decoded)<16*1024**2,'Unexpected native header size'
  assert bytes(decoded)==lower_header.encode();original.seek(original.tell()-len(decoder.unused_data))
  output.write(gzip.compress(new_header.encode(),compresslevel=1))
  for fragment in fragments:
   remaining=fragment['Bytes'];digest=hashlib.sha256()
   while remaining:
    raw=original.read(min(4*1024**2,remaining));assert raw,'Incomplete cached native fragment';digest.update(raw);output.write(raw);remaining-=len(raw)
   assert digest.hexdigest()==fragment['SHA256'],'Cached scientific body SHA mismatch'
  assert not original.read(1),'Unexpected native body suffix'
