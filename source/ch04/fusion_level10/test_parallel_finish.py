"""Check that distributed Lie auditing detects a corrupted invariant."""
import importlib.util,os,pickle,tempfile,unittest
from pathlib import Path
from fractions import Fraction
from source.ch04.full_color_rotation import ward as W

class DistributedFinishTests(unittest.TestCase):
    def test_relay_worker_can_be_pickled_for_forked_processes(self):
        import sys
        from unittest.mock import patch
        path=Path(__file__).with_name('high_ward_project_relay.py')
        with tempfile.TemporaryDirectory(prefix='ward-relay-regression-') as td:
            previous=sys.modules.get('high_ward_relay_task')
            with patch.dict(os.environ,{'WARD_OUTPUT_ROOT':td}):
                spec=importlib.util.spec_from_file_location('ward_relay_test',path)
                M=importlib.util.module_from_spec(spec);spec.loader.exec_module(M);M.HERE=Path(td)
                worker=M.HERE/'high_ward_test_worker.py';worker.write_text('def evaluate(x):return x+1\n')
                try:
                    loaded=M.load_worker(worker.name)
                    restored=pickle.loads(pickle.dumps(loaded.evaluate))
                    self.assertEqual(restored(6),7)
                finally:
                    if previous is None:sys.modules.pop('high_ward_relay_task',None)
                    else:sys.modules['high_ward_relay_task']=previous

    def test_inplace_cache_and_expired_job_query(self):
        from unittest.mock import patch
        path=Path(__file__).with_name('high_ward_audit_inplace.py')
        with tempfile.TemporaryDirectory(prefix='ward-inplace-regression-') as td:
            previous=os.environ.get('WARD_OUTPUT_ROOT');os.environ['WARD_OUTPUT_ROOT']=td
            try:
                spec=importlib.util.spec_from_file_location('ward_inplace_test',path)
                M=importlib.util.module_from_spec(spec);spec.loader.exec_module(M)
                p=Path(td)/'cache.gz';p.write_bytes(b'old cache');inode=p.stat().st_ino
                poly={((0,),(),()):(Fraction(1,3),Fraction(0),Fraction(0),Fraction(0))}
                record=M.dump_existing(p,poly)
                self.assertEqual(M.load(record),poly);self.assertEqual(p.stat().st_ino,inode)
                self.assertEqual(len(list(Path(td).iterdir())),1)
                with patch('subprocess.check_output',return_value='12|other|RUNNING\n'):
                    self.assertEqual(M.queue('13'),'')
                    self.assertEqual(M.queue('12'),'other|RUNNING')
            finally:
                if previous is None:os.environ.pop('WARD_OUTPUT_ROOT',None)
                else:os.environ['WARD_OUTPUT_ROOT']=previous

    def test_streaming_finalize_resumes_partial_output_without_new_inodes(self):
        import contextlib,gzip,io,json
        path=Path(__file__).with_name('high_ward_audit_inplace.py')
        with tempfile.TemporaryDirectory(prefix='ward-finalize-regression-') as td:
            from unittest.mock import patch
            with patch.dict(os.environ,{'WARD_OUTPUT_ROOT':td}):
                spec=importlib.util.spec_from_file_location('ward_finalize_test',path)
                M=importlib.util.module_from_spec(spec);spec.loader.exec_module(M)
                root=Path(td);target=root/'target';target.mkdir()
                poly={((0,),(),()):(Fraction(1,3),Fraction(0),Fraction(0),Fraction(0))}
                p=root/'summed.pkl.gz';p.touch();record=M.dump_existing(p,poly)
                for name in ['candidate.json.gz','result.json']:(target/name).write_bytes(b'partial')
                (root/'safe-to-finalize.json').write_text('{}')
                before={str(p.relative_to(root)):p.stat().st_ino for p in root.rglob('*') if p.is_file()}
                manifest={'InputHashes':{'Code':'frozen'},'InputFingerprint':'inputs'}
                with contextlib.redirect_stdout(io.StringIO()):
                    M.finalize(target,manifest,[{'File':record,'Weights':[2]}],[{'Passed':True}],{'Stage':'ready'})
                after={str(p.relative_to(root)):p.stat().st_ino for p in root.rglob('*') if p.is_file()}
                self.assertEqual(before,after)
                with gzip.open(target/'candidate.json.gz','rt') as stream:data=json.load(stream)
                self.assertEqual(data['Polynomial'],[[[[0],[],[]],['1/3','0','0','0']]])
                result=json.loads((target/'result.json').read_text())
                self.assertTrue(result['Passed']);self.assertEqual(result['CandidateSHA256'],M.sha(target/'candidate.json.gz'))
                proof=json.loads((root/'safe-to-finalize.json').read_text())
                self.assertEqual(proof['Stage'],'complete');self.assertEqual(proof['Terms'],1)

    def test_exact_scalar_and_non_scalar_are_distinguished_after_partition(self):
        path=Path(__file__).with_name('high_ward_parallel_finish.py')
        with tempfile.TemporaryDirectory(prefix='ward-partition-regression-') as td:
            previous=os.environ.get('WARD_OUTPUT_ROOT');os.environ['WARD_OUTPUT_ROOT']=td
            try:
                spec=importlib.util.spec_from_file_location('ward_finish_test',path)
                M=importlib.util.module_from_spec(spec);spec.loader.exec_module(M)
                physical=W.P.build();poly={}
                for name in ['T','Y']:
                    for mon,q in physical[name].items():W.P.addto(poly,mon,q)
                buckets=[{} for _ in range(M.N)]
                for mon,q in poly.items():buckets[M.bucket(mon)][mon]=q
                checked=0
                for edge in W.B.action()['raise']:
                    totals=[{} for _ in range(M.N)]
                    for packet in buckets:
                        for mon,q in W.P.derive(packet,edge).items():M.addto(totals[M.bucket(mon)],mon,q)
                    self.assertTrue(all(not row for row in totals));checked+=1
                self.assertEqual(checked,6)
                highest=max(range(72),key=lambda j:sum(x*x for x in W.B.action()['x']['wt'][j]))
                bad=dict(poly);mon=((highest,),(),());M.addto(bad,mon,W.P.ONE)
                self.assertFalse(W.is_scalar_invariant(bad))
                self.assertTrue(any(W.P.derive(bad,e) for e in W.B.action()['raise']))
                record=M.dump('checkpoint.pkl.gz',poly);self.assertEqual(M.load(record),poly)
                with Path(record['Path']).open('ab') as stream:stream.write(b'corrupted')
                with self.assertRaises(AssertionError):M.load(record)
            finally:
                if previous is None:os.environ.pop('WARD_OUTPUT_ROOT',None)
                else:os.environ['WARD_OUTPUT_ROOT']=previous

if __name__=='__main__':unittest.main()
