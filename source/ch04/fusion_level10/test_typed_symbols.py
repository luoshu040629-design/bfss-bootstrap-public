import unittest
from types import SimpleNamespace
from .high_ward_typed_symbols import TypedSymbols
from .high_ward_modular_left import FourSplitField
from .test_auxiliary_realification import Q
class TypedSymbolsTests(unittest.TestCase):
 def test_fixed_tables_are_converted_once_and_keep_complex_parts(self):
  counts=dict(vertex=0,primitive=0,array=0);q=Q.parse(['1/3','2/5','-1/2','3/7']);meta={}
  def vertex(*args):counts['vertex']+=1;return [(2,3,q)]
  def primitive(*args):counts['primitive']+=1;return [(4,q)]
  def array(*args):counts['array']+=1;return {0:[(1,q)],2:[]}
  exact=SimpleNamespace(vertex_component=vertex,primitive_terms=primitive,array_rows=array,sentinel='kept');field=FourSplitField(41,17,9);view=TypedSymbols(exact,field)
  for _ in range(3):
   self.assertEqual(view.vertex_component('v',1,0),((2,3,field.parse(q)),));self.assertEqual(view.primitive_terms('X',0,0),((4,field.parse(q)),));self.assertEqual(view.array_rows(meta,'a'),{0:((1,field.parse(q)),),2:()})
  self.assertEqual(counts,dict(vertex=1,primitive=1,array=1));self.assertEqual(view.sentinel,'kept')
 def test_reverse_intertwiner_index_keeps_every_matching_term(self):
  data={0:[(2,1,Q.ONE),(3,1,Q.ONE)],1:[(2,1,Q.parse([0,0,1,0]))],2:[(2,0,Q.ONE)]};calls=[]
  def vertex(v,m,i):calls.append(i);return data[i]
  field=FourSplitField(17,6,4);view=TypedSymbols(SimpleNamespace(vertex_component=vertex),field)
  self.assertEqual(view.reverse_vertex_entries('v',3,2,1),((0,field.ONE),(1,field.parse([0,0,1,0]))));self.assertEqual(view.reverse_vertex_entries('v',3,9,1),());self.assertEqual(calls,[0,1,2])
