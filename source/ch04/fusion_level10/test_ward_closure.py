"""Exact regression checks for the high-Ward cutoff and auxiliary projection.

Run from the repository root:
python -m unittest discover -s source/ch04/fusion_level10 -p test_ward_closure.py -v
"""
import importlib.util
import gzip
import json
import pickle
import random
import subprocess
import tempfile
import unittest
from fractions import Fraction as F
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from ward_scope import make_plan, families, eligible, weight, two_row_split
from ward_auxiliary import eliminate_auxiliaries, connected_components, parse, mul, inv, ONE
from prepare_high_ward import prepare
from source.ch04.full_color_rotation import basis as B, pairing as Pa, ward as W


class WardClosureTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.x = next(i for i,j in enumerate(B.action()['x']['bar']) if i == j)
        cls.f = 0
        cls.fb = B.action()['f']['bar'][0]
        cls.hbar = F(1,3)

    def poly(self,x=0,p=0,fs=(),coefficient=None):
        return {((self.x,)*x,(self.x,)*p,tuple(sorted(fs))):coefficient or B.Z1}

    def reference(self,a,b):
        parity = Pa.symbol_parity(a)*Pa.symbol_parity(b)
        out = dict(Pa.star(a,b,hbar=self.hbar))
        for m,z in Pa.star(b,a,hbar=self.hbar).items():
            sign = 1 if parity else -1
            out[m] = B.zadd(out.get(m,B.Z0),(sign*z[0],sign*z[1]))
        return {m:z for m,z in out.items() if z != B.Z0}

    def test_scope_and_parity(self):
        fs = {f['Name']:f for f in families()}
        self.assertFalse(eligible(fs['Q'],(8,0,1)))
        self.assertTrue(eligible(fs['QBracket'],(8,0,1)))
        self.assertTrue(eligible(fs['QBracket'],(2,0,5)))
        self.assertTrue(eligible(fs['QBracket'],(0,1,5)))
        self.assertTrue(eligible(fs['QBracket'],(0,4,1)))
        self.assertIsNone(two_row_split((0,4,1)))
        self.assertTrue(eligible(fs['HBracket'],(0,0,6)))
        self.assertTrue(eligible(fs['HBracket'],(7,1,0)))
        self.assertFalse(eligible(fs['QBracket'],(9,0,1)))
        self.assertFalse(eligible(fs['QBracket'],(8,0,0)))
        plan = make_plan()
        self.assertIn(6,plan['FermionDegrees'])
        self.assertTrue(any(g['P']==4 and g['F']==1 for g in plan['Groups']))
        self.assertEqual(max(r['MultiplierWeight'] for r in plan['Records'] if r['Family']=='QBracket'),19)
        self.assertEqual(max(r['MultiplierWeight'] for r in plan['Records'] if r['Family']=='HBracket'),18)

    def test_cancel_before_cutoff(self):
        g,a = self.poly(x=2,fs=(self.f,)),self.poly(x=8,fs=(self.fb,))
        self.assertIn(26,{W.weight(m) for m in Pa.star(g,a,hbar=self.hbar)})
        got = Pa.graded_commutator(g,a,hbar=self.hbar)
        self.assertEqual(got,self.reference(g,a))
        self.assertEqual({W.weight(m) for m in got},{20})

    def test_triple_supercharge_contact_is_kept(self):
        g,a = self.poly(x=2,fs=(self.f,)),self.poly(x=4,p=2,fs=(self.fb,))
        got = Pa.graded_commutator(g,a,hbar=self.hbar)
        self.assertEqual(got,self.reference(g,a))
        self.assertEqual({W.weight(m) for m in got},{8,20})
        # Independent three-contraction coefficient for x^2 eta_a, x^4 p^2 eta_bar(a).
        k = B.action()['x']['pair'][self.x][0]
        c = B.action()['f']['pair'][self.f][0]
        low = ((self.x,)*4,(),())
        self.assertEqual(got[low],(-self.hbar**3*k*k*c/2,F(0)))

    def test_hamiltonian_third_derivative(self):
        g,a = self.poly(x=4),self.poly(x=3,p=3)
        got = Pa.graded_commutator(g,a,hbar=self.hbar)
        self.assertEqual(got,self.reference(g,a))
        k = B.action()['x']['pair'][self.x][0]
        self.assertEqual(got[((self.x,)*4,(),())],(F(0),-6*(self.hbar*k)**3))
        self.assertEqual({W.weight(m) for m in got},{8,20})

    def test_both_parities_and_quantum_jacobi(self):
        rng = random.Random(20261209)
        words = [(),(self.f,),(self.fb,),tuple(sorted((self.f,self.fb)))]
        for case in range(60):
            a = self.poly(x=rng.randrange(5),p=rng.randrange(4),fs=rng.choice(words))
            b = self.poly(x=rng.randrange(5),p=rng.randrange(4),fs=rng.choice(words))
            with self.subTest(case=case):
                self.assertEqual(Pa.graded_commutator(a,b,hbar=self.hbar),self.reference(a,b))
        q = dict(self.poly(p=1,fs=(self.f,)))
        q.update(self.poly(x=2,fs=(self.fb,)))
        a = self.poly(x=3,p=1)
        lhs = Pa.graded_commutator(q,Pa.graded_commutator(q,a,hbar=self.hbar),hbar=self.hbar)
        rhs = Pa.graded_commutator(Pa.star(q,q,hbar=self.hbar),a,hbar=self.hbar)
        self.assertEqual(lhs,rhs)

    def test_q4_wrapper_and_no_global_hbar_mutation(self):
        before = tuple(B.action()['x']['pair'])
        g = {m:(F(1),F(2),F(3),F(4)) for m in self.poly(x=2,fs=(self.f,))}
        a = {m:(F(2),F(1),F(4),F(3)) for m in self.poly(x=8,fs=(self.fb,))}
        got = W.product(g,a,bracket=True)
        expected = W.P.linear([(1,W.product(g,a)),(1,W.product(a,g))])
        self.assertEqual(got,expected)
        self.assertEqual(before,tuple(B.action()['x']['pair']))
        with self.assertRaises(ValueError):
            W.contracted_ward([(W.P.ONE,g,a)],operation='product',cutoff=20)
        self.assertEqual(W.contracted_ward([(W.P.ONE,g,a)],operation='graded_commutator'),got)
        self.assertEqual(W.dagger(W.dagger(g)),g)
        self.assertEqual(W.dagger(W.product(g,a)),W.product(W.dagger(a),W.dagger(g)))

    def test_auxiliary_elimination_and_cross_family_cancellation(self):
        # Never replace u=0. Only x-y=0 follows after eliminating u.
        rows = [{'x':1,'u':1},{'y':1,'u':1}]
        result = eliminate_auxiliaries(rows,['u'])
        self.assertEqual(result['AuxiliaryRank'],1)
        self.assertEqual(result['RetainedEquations'][0][0],{'y':ONE,'x':(-F(1),F(0))})
        self.assertFalse(result['AuxiliaryVariablesSetToZero'])
        self.assertEqual(connected_components(rows),[['u','x','y']])
        # Irrational pivot and two auxiliary columns, in non-lexical pivot order.
        out = eliminate_auxiliaries([{'b':[0,1],'x':1},{'a':1,'b':2,'y':1},
                                     {'a':1,'b':[2,1],'z':1}],['a','b'])
        self.assertEqual(out['AuxiliaryRank'],2)
        self.assertEqual(len(out['RetainedEquations']),1)
        self.assertEqual(mul(parse([0,1]),inv(parse([0,1]))),ONE)

    def test_x_psi6_cannot_be_a_cutoff_ten_gram_entry(self):
        rows = [(x,p,f) for x in range(6) for p in range(3) for f in range(4)
                if weight((x,p,f)) <= 10]
        self.assertFalse(any(tuple(a+b for a,b in zip(u,v)) == (1,0,6)
                             for u in rows for v in rows))

    def test_physical_su3_virial(self):
        g = W.P.build()
        got = W.product(g['H'],g['D'],bracket=True)
        expected = {}
        for key,mult in [('T',F(-2,3)),('u',F(4,3)),('Y',F(1,3))]:
            for mon,q in g[key].items():
                W.P.addto(expected,mon,tuple(mult*x for x in (-q[2],-q[3],q[0],q[1])))
        self.assertEqual(got,W.P.clean(expected))
        self.assertTrue(W.is_scalar_invariant(got))

    def test_nonzero_x_psi6_scalar_invariant(self):
        from source.ch04.full_color_rotation import representations as R
        g = W.P.build()
        gf = [{m:c[0] for m,c in q.items() if m[2] and not m[0] and not m[1]}
              for q in g['gauss']]
        metric = R.color()['C'].inv()
        f4 = {}
        for a in range(8):
            for b in range(8):
                factor = F(metric[a,b])
                if not factor:
                    continue
                for m,c in gf[a].items():
                    for n,e in gf[b].items():
                        seq = m[2]+n[2]
                        if len(set(seq)) == 4:
                            key = ((),(),tuple(sorted(seq)))
                            f4[key] = f4.get(key,F(0))+factor*c*e*B.perm_sign(seq)
        f4 = {m:c for m,c in f4.items() if c}
        self.assertTrue(W.is_scalar_invariant({m:(c,F(0),F(0),F(0)) for m,c in f4.items()}))
        self.assertTrue(W.is_scalar_invariant(g['Y']))
        # A single nonzero coefficient proves Y*F4 is a nonzero invariant;
        # it is unnecessary to expand its entire exterior polynomial.
        target = (0,16,18,93,94,111)
        coefficient = W.P.ZERO
        for mon,c in g['Y'].items():
            if mon[0] == (0,) and set(mon[2]).issubset(target):
                rest = tuple(k for k in target if k not in mon[2])
                factor = f4.get(((),(),rest),F(0))*B.perm_sign(mon[2]+rest)
                coefficient = tuple(a+factor*b for a,b in zip(coefficient,c))
        self.assertEqual(coefficient,(F(0),F(0),F(0),F(2)))

    def test_seed_extension_through_five_reuses_matching_even_degree(self):
        # F5 needs the cached F4 intermediate, which must not be compared to F2.
        spec = importlib.util.spec_from_file_location('test_five_seed_core',HERE/'moment-character-core.py')
        core = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(core)
        import hashlib, shutil
        from math import comb
        with tempfile.TemporaryDirectory() as folder:
            stage = Path(folder)
            names = ('moment-character-core.py','full-moment-ward-seeds.py')
            for name in names:
                shutil.copy2(HERE/name,stage/name)
            series, seeds = [{0:1}], []
            for degree in range(5):
                if degree:
                    series.append(core.extend(series,core.FERMION,True))
                if degree%2 == 0:
                    path = stage/('F%d.pkl.gz'%degree)
                    with gzip.open(path,'wb') as stream:
                        pickle.dump(series[degree],stream)
                    seeds.append(dict(Degree=degree,Path=path.name,
                                      SHA256=hashlib.sha256(path.read_bytes()).hexdigest()))
            (stage/'moment-character-seeds-result.json').write_text(json.dumps(dict(Passed=True,Seeds=seeds)))
            (stage/'full-moment-ward-seeds-config.json').write_text(json.dumps(dict(
                Sources={n:hashlib.sha256((stage/n).read_bytes()).hexdigest() for n in names},
                FermionDegrees=list(range(6)))))
            result = subprocess.run([sys.executable,str(stage/'full-moment-ward-seeds.py')],
                                    capture_output=True,text=True,timeout=60)
            self.assertEqual(result.returncode,0,result.stderr)
            receipt = json.loads((stage/'full-moment-ward-seeds-result.json').read_text())
            self.assertTrue(receipt['IndependentEvenSeedRegressionPassed'])
            f5 = next(r for r in receipt['Seeds'] if r['Degree']==5)
            self.assertEqual(f5['Dimension'],comb(128,5))

    def test_spinor_minuscule_tensor_and_auxiliary_p4_source(self):
        from high_ward_multiplier_plan import spinor_tensor, spin_dimension, compile_plan
        spinor=(0,0,0,1)
        self.assertEqual(spinor_tensor((0,0,0,0)),{spinor})
        self.assertEqual(sorted(spin_dimension(s) for s in spinor_tensor(spinor)),[1,9,36,84,126])
        rows=dict(Sectors=[
            dict(ID='X4-adjoint-scalar',Grade=[4,0,0],Color=[1,1],Spin=[0,0,0,0],ExpectedRows=3),
            dict(ID='psi',Grade=[0,0,1],Color=[1,1],Spin=list(spinor),ExpectedRows=1)])
        inventory=dict(Records=[dict(Family='QBracket',MultiplierGrade=[0,4,1],MultiplierMultiplicity=3),
                                dict(Family='HBracket',MultiplierGrade=[0,0,0],MultiplierMultiplicity=1)])
        moments=dict(Cases=[dict(Grade=[0,0,0],IndependentSingletMoments=1,Path='vacuum.json',
                                SHA256='test-only',SelectedSplit=dict(LeftGrade=[0]*3,RightGrade=[0]*3))])
        plan=compile_plan(rows,inventory,moments)
        self.assertEqual(plan['QSpanningSourceRows'],3)
        self.assertEqual(plan['QRecords'][0]['EffectiveLeftGrade'],[0,4,0])
        self.assertEqual(plan['QRecords'][0]['Channels'][0]['LeftSpeciesRelabel'],{'X':'P'})
        self.assertFalse(plan['GramRowsAdded'])

    def test_weak_domain_shell_bounds_do_not_claim_strong_domains(self):
        from high_ward_weak_domain import estimate,audit
        q=estimate('QBracket',[8,0,1]);h=estimate('HBracket',[7,1,0])
        self.assertEqual(q['MaximumOutputGrowth'],'17/2')
        self.assertEqual(q['BoundaryShellPower'],'-2')
        self.assertEqual(h['MaximumOutputGrowth'],'17/2')
        self.assertEqual(h['BoundaryShellPower'],'-7/2')
        # A hypothetical nonzero pure-X^9 scalar would reach a marginal source
        # but is absent by the exact inventory. Do not infer strong L2 domains.
        d=audit(dict(Records=[dict(Family='QBracket',MultiplierGrade=[8,0,1],MultiplierMultiplicity=1)]))
        self.assertTrue(d['Passed'])
        self.assertFalse(d['StrongL2DomainOfAllSourcesClaimed'])
        self.assertFalse(d['PhysicalDomainCertifiedUnconditionally'])

    def test_staged_character_pipeline(self):
        spec = importlib.util.spec_from_file_location('test_character_core',HERE/'moment-character-core.py')
        core = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(core)
        import hashlib
        with tempfile.TemporaryDirectory() as folder:
            data = Path(folder)/'inputs'
            data.mkdir()
            series = [{0:1}]
            for _ in range(2):
                series.append(core.extend(series,core.FERMION,True))
            seeds = []
            for degree in (0,2):
                path = data/('F%d.pkl.gz'%degree)
                with gzip.open(path,'wb') as stream:
                    pickle.dump(series[degree],stream)
                seeds.append(dict(Degree=degree,Path=path.name,
                                  SHA256=hashlib.sha256(path.read_bytes()).hexdigest()))
            (data/'moment-character-seeds-result.json').write_text(json.dumps(dict(Passed=True,Seeds=seeds)))
            # The known X^2 scalar and color-adjoint scalar multiplicities
            # independently check the existing-inventory replay branch.
            (data/'SU3-L10-inventory.json').write_text(json.dumps(dict(grades=[dict(
                grade=[2,0,0],multiplets=[dict(color=c,spin9_doubled_orthonormal=[0]*4,multiplicity=1)
                                        for c in ([0,0],[1,1])])])))
            stage = Path(folder)/'new-stage'
            receipt = prepare(data,stage,8)
            self.assertEqual(receipt['SubmittedJobs'],[])
            with self.assertRaises(FileExistsError):
                prepare(data,stage,8)
            def run(script,*args):
                result = subprocess.run([sys.executable,str(stage/script),*map(str,args)],
                                        capture_output=True,text=True,timeout=60)
                self.assertEqual(result.returncode,0,result.stderr)
            run('full-moment-ward-seeds.py')
            cfg = json.loads((stage/'full-moment-ward-character-production-config.json').read_text())
            for group in cfg['Groups']:
                run('full-moment-ward-character-worker.py',group['P'],group['F'])
            run('full-moment-ward-character-finalize.py')
            result = json.loads((stage/'full-moment-ward-character-inventory.json').read_text())
            self.assertTrue(result['Passed'])
            self.assertGreater(result['OriginalInventoryRegressions'],0)
            self.assertFalse(result['WardEquationsGenerated'])
            self.assertIn('QBracket',result['MultiplierMultiplicitiesByFamily'])


if __name__ == '__main__':
    unittest.main()
