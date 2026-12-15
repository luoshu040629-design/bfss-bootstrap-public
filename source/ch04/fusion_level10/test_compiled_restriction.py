import random,unittest
from . import ward_auxiliary as A
from .high_ward_compiled_restriction import CompiledRestriction
from .high_ward_shared_restriction import substitute,reduce_rows
from .high_ward_joint_nuisance import split_raw,attach_actions

class CompiledRestrictionTests(unittest.TestCase):
 def test_compiled_map_matches_complete_original_substitution(self):
  back={0:{2:A.parse([2,1]),3:A.parse([-1,2])},1:{3:A.parse([3,-1]),4:A.ONE}}
  free={2,3,4,5};released=[{0:A.parse(2),3:A.parse([1,1])},{1:A.parse(-3)},{4:A.parse(7)}]
  gauges=[{0:A.ONE,1:A.parse([1,-1])},{3:A.parse(2),4:A.parse([2,1])}]
  basis=[{2:A.ONE,3:A.parse([2,-1]),6654:A.parse(3)}, {3:A.ONE,4:A.parse([1,2]),6655:A.parse(-2)}]
  compiled=CompiledRestriction(back,free,released,gauges,basis,A);rng=random.Random(6312)
  for _ in range(24):
   original={j:A.parse([rng.randrange(-3,4),rng.randrange(-2,3)]) for j in [0,1,2,3,4,5,6654,6784]}
   physical,aux=split_raw(original,A);row,actions=substitute(physical,back,free,released,gauges,A)
   expected=attach_actions(reduce_rows(row,basis,A),aux,actions,A)
   self.assertEqual(compiled.apply(original),expected)
 def test_released_parameter_and_auxiliary_never_alias(self):
  compiled=CompiledRestriction({},set(range(6)),[{2:A.ONE}], [{},{}],[],A)
  out=compiled.apply({2:A.ONE,6654:A.parse(3)})
  self.assertEqual(out[6654],A.ONE);self.assertEqual(out[-133],A.parse(3))
 def test_a_previous_joint_auxiliary_row_is_retained_across_cohorts(self):
  compiled=CompiledRestriction({},set(range(10)),[],[{},{}],[{-133:A.ONE,7:A.ONE}],A)
  self.assertEqual(compiled.apply({6654:A.ONE,8:A.ONE}),{7:A.parse(-1),8:A.ONE})
if __name__=='__main__':unittest.main()
