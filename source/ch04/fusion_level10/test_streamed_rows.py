import hashlib,json,tempfile,unittest
from pathlib import Path
from .high_ward_streamed_rows import read_selected

class StreamedRowsTests(unittest.TestCase):
 def test_small_chunks_and_large_rows_preserve_exact_bytes_and_metadata(self):
  rows=[[],[[2,['1/3','0']],[-133,['9'*400,'-2/7']]],[[6654,['2','0']]]]
  raw=json.dumps(dict(Passed=True,Rows=rows,Note='边界',Sources=[dict(Path='x',SHA256='a')]),ensure_ascii=False).encode()
  with tempfile.TemporaryDirectory() as folder:
   p=Path(folder)/'rows.json';p.write_bytes(raw);calls=[]
   def convert(row):calls.append(row);return ('exact',row)
   selected,meta,receipt=read_selected(p,[2,0],convert,chunk_size=7)
  self.assertEqual(selected,[('exact',rows[0]),('exact',rows[2])]);self.assertEqual(len(calls),2)
  self.assertEqual(meta['Note'],'边界');self.assertEqual(receipt['FileSHA256'],hashlib.sha256(raw).hexdigest())
  self.assertEqual(receipt['SelectedInputIndices'],[0,2]);self.assertEqual(receipt['InputRows'],3)
 def test_invalid_array_or_missing_row_is_rejected(self):
  for raw in [b'{"Rows":[[],]}',b'{"Rows":[[] []]}',b'{"Rows":[[]',b'{"Rows":[]}']:
   with self.subTest(raw=raw),tempfile.TemporaryDirectory() as folder:
    p=Path(folder)/'rows.json';p.write_bytes(raw)
    with self.assertRaises((ValueError,AssertionError)):read_selected(p,[1],chunk_size=1)
 def test_duplicate_requested_index_is_rejected(self):
  with self.assertRaises(AssertionError):read_selected('unused',[0,0])
if __name__=='__main__':unittest.main()
