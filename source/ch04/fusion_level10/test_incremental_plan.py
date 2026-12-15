"""Require the actual normalized trace proof before removing H production."""
import sys,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from .high_ward_incremental_plan import hamiltonian_trace_is_usable


class IncrementalPlanTests(unittest.TestCase):
    def proof(self):
        return dict(Passed=True,AllPolynomialCoefficientsReplayed=True,
            HCommutatorsDerivedFromCompleteQWard=True,ExistingHEnergyConstraintsRetained=True,
            PhysicalDomainAssumptionsUnchanged=True,Hbar='1/3',
            HermitianTraceEqualsLambdaH=['16/3','0','0','0'])

    def test_trace_proof_is_required(self):
        self.assertTrue(hamiltonian_trace_is_usable(self.proof()))
        self.assertFalse(hamiltonian_trace_is_usable(None))
        for field in ['Passed','AllPolynomialCoefficientsReplayed',
                      'HCommutatorsDerivedFromCompleteQWard','ExistingHEnergyConstraintsRetained',
                      'PhysicalDomainAssumptionsUnchanged']:
            proof=self.proof();proof[field]=False
            self.assertFalse(hamiltonian_trace_is_usable(proof),field)

    def test_a_different_hbar_or_complex_trace_cannot_disable_H(self):
        proof=self.proof();proof['Hbar']='1'
        self.assertFalse(hamiltonian_trace_is_usable(proof))
        for factor in [['0','0','0','0'],['-16/3','0','0','0'],['16/3','0','1','0']]:
            proof=self.proof();proof['HermitianTraceEqualsLambdaH']=factor
            self.assertFalse(hamiltonian_trace_is_usable(proof))
