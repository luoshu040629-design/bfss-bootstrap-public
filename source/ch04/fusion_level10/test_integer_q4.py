import pickle,random,unittest
from fractions import Fraction
from .high_ward_integer_q4 import IntegerQ4,IntegerQ4Value,NativeQ4FastParse
from .high_ward_native_q4 import NativeQ4

class IntegerQ4Tests(unittest.TestCase):
 def test_exact_operations_and_nested_cancellations(self):
  ref=NativeQ4();rng=random.Random(310065)
  for field in [IntegerQ4(),NativeQ4FastParse()]:
   for _ in range(120):
    a=[Fraction(rng.randrange(-7,8),rng.randrange(1,12)) for i in range(4)];b=[Fraction(rng.randrange(-7,8),rng.randrange(1,12)) for i in range(4)]
    x,y=field.parse(a),field.parse(b);r,s=ref.parse(a),ref.parse(b)
    for actual,expected in [(field.add(x,y),ref.add(r,s)),(field.mul(x,y),ref.mul(r,s)),(field.conj(x),ref.conj(r)),
      (field.scale(x,Fraction(7,15)),ref.scale(r,Fraction(7,15))),
      (field.add(field.mul(x,y),field.neg(field.mul(x,y))),ref.ZERO)]:
     self.assertEqual(field.serial(actual),ref.serial(expected))
 def test_unreduced_values_survive_worker_transport(self):
  field=IntegerQ4();value=field.scale(field.parse(['1/7','2/5','3/11','4/13']),Fraction(7,9));copy=pickle.loads(pickle.dumps(value))
  self.assertEqual(field.serial(copy),field.serial(value));self.assertEqual(copy,value)
  self.assertEqual(IntegerQ4Value((2,0,0,0),2),field.ONE)
  with self.assertRaises(TypeError):hash(copy)
 def test_floats_are_rejected(self):
  for field in [IntegerQ4(),NativeQ4FastParse()]:
   with self.assertRaises(TypeError):field.parse(0.1)
   with self.assertRaises(TypeError):field.parse([0.1,0,0,0])
   with self.assertRaises(TypeError):field.scale(field.ONE,0.1)
