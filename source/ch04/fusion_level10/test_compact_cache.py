import gzip,hashlib,json,tempfile,unittest
from pathlib import Path
from .high_ward_compact_cache import write_cache

class CompactCacheTests(unittest.TestCase):
 def test_all_exact_rows_and_metadata_round_trip(self):
  rows=[[],[[-133,['1/7','0']],[6654,['2','-3/5']]],[[7,['9'*300,'0']]]]
  metadata=dict(AuxiliaryColumns=[-133],ReleasedColumns=[6654],NoMomentSetToZero=True)
  with tempfile.TemporaryDirectory() as folder:
   p=Path(folder)/'derived.jsonl.gz';receipt=write_cache(p,iter(rows),metadata)
   with gzip.open(p,'rt',encoding='utf-8') as stream:records=[json.loads(line) for line in stream]
   self.assertEqual(receipt['SHA256'],hashlib.sha256(p.read_bytes()).hexdigest())
  self.assertEqual(records[0]['Data'],metadata);self.assertEqual([r['Entries'] for r in records[1:]],rows)
  self.assertEqual([r['Index'] for r in records[1:]],list(range(3)));self.assertEqual(receipt['Rows'],3)
if __name__=='__main__':unittest.main()
