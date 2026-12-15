"""Convert immutable coefficient tables once per exact or finite field."""
from functools import lru_cache
class TypedSymbols:
 def __init__(self,exact,field):self.exact=exact;self.field=field;self.arrays={};self.reverse_vertices={}
 def __getattr__(self,name):return getattr(self.exact,name)
 @lru_cache(maxsize=60000)
 def vertex_component(self,*args):return tuple((a,b,self.field.parse(q)) for a,b,q in self.exact.vertex_component(*args))
 @lru_cache(maxsize=1024)
 def primitive_terms(self,*args):return tuple((a,self.field.parse(q)) for a,q in self.exact.primitive_terms(*args))
 def array_rows(self,metadata,array):
  key=id(metadata),array
  if key not in self.arrays:
   rows=self.exact.array_rows(metadata,array)
   self.arrays[key]=(metadata,{i:tuple((j,self.field.parse(q)) for j,q in row) for i,row in rows.items()})
  assert self.arrays[key][0] is metadata
  return self.arrays[key][1]
 def reverse_vertex_entries(self,vertex,count,left,spinor):
  key=vertex,count
  if key not in self.reverse_vertices:
   index={}
   for ri in range(count):
    for li,b,q in self.vertex_component(vertex,1,ri):index.setdefault((li,b),[]).append((ri,q))
   self.reverse_vertices[key]={k:tuple(v) for k,v in index.items()}
  return self.reverse_vertices[key].get((left,spinor),())
 def clear(self):self.vertex_component.cache_clear();self.primitive_terms.cache_clear();self.arrays.clear();self.reverse_vertices.clear()
