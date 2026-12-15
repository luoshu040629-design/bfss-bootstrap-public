"""A reused block plus new columns must equal a fresh coefficient row."""
import hashlib,importlib.util,json,os,tempfile,unittest
from pathlib import Path
from unittest.mock import patch

class ReuseTest(unittest.TestCase):
 def test_existing_rows_and_partially_extended_channel(self):
  path=Path(__file__).with_name('high_ward_leading_source_batch.py')
  with tempfile.TemporaryDirectory() as td,patch.dict(os.environ,{'WARD_DATA_ROOT':td,'WARD_OUTPUT_ROOT':td}):
   spec=importlib.util.spec_from_file_location('reuse_batch',path);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
   m.H=Path(td);m.S=Path(td);m.CHECKED=True
   olddir=m.H/'old-complete';olddir.mkdir();p=olddir/'probe-000.json';p.write_text(json.dumps(dict(Passed=True,Index=0,Rows=[[0,7],[1,11]])))
   class Source:
    def __init__(self,values):self.values=values;self.calls=0
    def coefficients(self,alpha,mon):self.calls+=1;return self.values
   a=Source([((0,0),(7,7))]);b=Source([((0,0),(11,11)),((1,0),(13,13))]);c=Source([((0,0),(17,17))])
   m.SOURCES=[a,b,c];m.EXACT=[a,b,c];m.NEW_CHANNELS={1,2}
   m.PLAN=dict(Alpha=0,PriorProbeCount=1,PriorCandidateColumns=2,PriorShardLabels=['old'])
   m.REUSE={str(p):hashlib.sha256(p.read_bytes()).hexdigest()};m.POSITIONS={(0,0,0):0,(1,0,0):1,(1,1,0):2,(2,0,0):3}
   m.evaluate((0,[[],[],[]]));reused=json.loads((m.S/'probe-000.json').read_text())['Rows']
   self.assertEqual(a.calls,0);self.assertEqual(b.calls,1);self.assertEqual(c.calls,1)
   m.evaluate((1,[[],[],[]]));fresh=json.loads((m.S/'probe-001.json').read_text())['Rows']
   self.assertEqual(reused,fresh);self.assertEqual(reused,[[0,7],[1,11],[2,13],[3,17]])
   m.REUSE[str(p)]='0'*64
   with self.assertRaises(AssertionError):m.evaluate((0,[[],[],[]]))

if __name__=='__main__':unittest.main()
