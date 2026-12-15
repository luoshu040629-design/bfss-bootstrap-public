import hashlib,json,tempfile,unittest
from pathlib import Path
try:from .high_ward_zero_scalar import certified_zero_scalar_grade
except ImportError:from high_ward_zero_scalar import certified_zero_scalar_grade

class ZeroScalarTest(unittest.TestCase):
 def setUp(self):
  self.tmp=tempfile.TemporaryDirectory();self.root=Path(self.tmp.name)
  self.path=self.root/'common-moment-character-inventory.json'
  self.path.write_text(json.dumps(dict(Passed=True,WardRelationsApplied=False,
   Grades=[dict(Grade=[8,1,0],SingletMoments=0),dict(Grade=[10,0,0],SingletMoments=53)])))
  self.receipt=self.root/'moment-character-production-result.json'
  self.receipt.write_text(json.dumps(dict(Passed=True,OutputSHA256=hashlib.sha256(self.path.read_bytes()).hexdigest())))
 def tearDown(self):self.tmp.cleanup()
 def test_pinned_zero(self):self.assertEqual(certified_zero_scalar_grade(self.root,[8,1,0])['SingletMoments'],0)
 def test_nonzero(self):self.assertIsNone(certified_zero_scalar_grade(self.root,[10,0,0]))
 def test_unknown(self):self.assertIsNone(certified_zero_scalar_grade(self.root,[12,0,0]))
 def test_tampering(self):
  self.path.write_text(self.path.read_text()+' ')
  with self.assertRaises(AssertionError):certified_zero_scalar_grade(self.root,[8,1,0])
 def test_no_missing_certificate_shortcut(self):
  self.receipt.unlink();self.assertIsNone(certified_zero_scalar_grade(self.root,[8,1,0]))
if __name__=='__main__':unittest.main()
