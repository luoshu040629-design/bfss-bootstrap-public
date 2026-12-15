import copy,unittest
from .high_ward_verified_raw_selection import admit

class VerifiedSelectionTests(unittest.TestCase):
 def test_identical_input_and_complete_exact_certificate_required(self):
  sources=[dict(Path='x',SHA256='a')]
  cert=dict(Passed=True,InputRows=3,Sources=sources,OriginalRowSubsetSpansEveryInputExactly=True,
   SelectedRows=1,SelectedInputIndices=[2],ExactSpanProof=dict(Passed=True,Rank=1,AllInputRowsReplayed=True,
   NonzeroOriginalInputMinor=dict(InputRows=[2],Determinant=7)))
  self.assertEqual(admit(cert,sources,3),[2])
  bad=copy.deepcopy(cert);bad['ExactSpanProof']['AllInputRowsReplayed']=False
  with self.assertRaises(AssertionError):admit(bad,sources,3)
  with self.assertRaises(AssertionError):admit(cert,list(reversed(sources))+sources,3)
  with self.assertRaises(AssertionError):admit(cert,sources,4)
if __name__=='__main__':unittest.main()
