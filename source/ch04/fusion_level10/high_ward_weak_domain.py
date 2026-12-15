"""Conditional shell estimates for high Q/H brackets, not strong domains.

A source A need not satisfy A|Omega> in L2 to give a weak Ward identity.
The estimates here explicitly assume uniform cluster-tail and derivative
control; a radial density exponent alone does not establish those bounds.
"""
import argparse,hashlib,json
from fractions import Fraction as F
from pathlib import Path

def estimate(family,grade):
    x,p,f=grade;e=F(x)+F(p,2);terms={}
    if family=='QBracket':
        if x:terms['one-contraction-dX']=e-1
        if p:terms['one-contraction-dP']=e+F(1,2)
        if f:terms['one-contraction-dF']=e+F(1,2)
        if p>=2 and f:terms['three-contraction']=e-1
        boundary=e-10
    elif family=='HBracket':
        if x:terms['kinetic-dX']=e-F(1,2)
        if p:
            terms['bosonic-force-dP']=e+1
            terms['fermionic-force-dP']=e-F(1,2)
        if f:terms['fermion-mass-dF']=e+1
        if p>=3:terms['three-contraction-bosonic-potential']=e-F(1,2)
        if p and f>=2:terms['three-contraction-Yukawa']=e-F(1,2)
        boundary=e-11
    else:raise ValueError('This audit only covers Q/H weak brackets')
    maximum=max(terms.values(),default=None)
    return dict(SourceGrowth=str(e),OutputTermGrowth={k:str(v) for k,v in terms.items()},
                MaximumOutputGrowth=None if maximum is None else str(maximum),
                BoundaryShellPower=str(boundary),
                FiniteCombinedExpectationUnderAssumptions=maximum is None or maximum<9,
                BoundaryVanishesUnderAssumptions=boundary<0)

def audit(inventory):
    records=[]
    for r in inventory['Records']:
        if r['Family'] not in ('QBracket','HBracket') or not r['MultiplierMultiplicity']:continue
        d=estimate(r['Family'],r['MultiplierGrade'])
        records.append(dict(Family=r['Family'],MultiplierGrade=r['MultiplierGrade'],
                            Multiplicity=r['MultiplierMultiplicity'],**d))
    passed=all(r['FiniteCombinedExpectationUnderAssumptions'] and r['BoundaryVanishesUnderAssumptions'] for r in records)
    return dict(Schema='SU3-high-Ward-weak-domain-conditional-v1',Passed=passed,Records=records,
        Assumptions=[
            'Uniform multicluster shell probability P(R<r<2R)=O(R^-9), corresponding to radial density O(r^-10)',
            'Uniform Born-Oppenheimer Gaussian/Fock derivative estimates, including simultaneous and hierarchical cluster limits',
            'On shell, X=O(R), P=O(R^1/2), bounded fermions, [X,X]=O(R^1/2), and bosonic force [X,[X,X]]=O(R^3/2)',
            'For every source, ||A Omega||_shell=O(R^e)||Omega||_shell with e=nX+nP/2, including physical adjoints',
            '||[Q,chi_R] Omega||=O(R^-1)||Omega||_shell and ||[H,chi_R] Omega||=O(R^-2)||Omega||_shell',
            'Supersymmetric ground-state equations hold on compactly supported test domains'],
        Argument='Cauchy-Schwarz on the cutoff shell gives Q boundary O(R^(e-10)) and H boundary O(R^(e-11)); output growth <9 gives integrable combined brackets.',
        StrongL2DomainOfAllSourcesClaimed=False,IndividualDivergentMomentsAssignedPhysicalValues=False,
        PhysicalDomainCertifiedUnconditionally=False,
        PSDGramRowsMustRemainFiniteNormFiltered=True,
        AssemblyRequirement='Use the whole finite bracket form. Project jointly and eliminate undefined moment directions as auxiliaries, or use an explicitly justified finite-dimensional linear extension. Do not separately equate divergent summands to physical expectations.',
        AdditionalSDPConstraintsExported=False)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('inventory');p.add_argument('output');a=p.parse_args()
    path=Path(a.inventory);data=json.loads(path.read_text(encoding='utf-8-sig'))
    out=audit(data.get('Inventory',data));out['InventorySHA256']=hashlib.sha256(path.read_bytes()).hexdigest()
    target=Path(a.output)
    if target.exists():raise FileExistsError('Refusing to overwrite an existing conditional audit')
    target.write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(dict(Passed=out['Passed'],Grades=len(out['Records']),
        MaximumGrowth=max(F(r['MaximumOutputGrowth']) for r in out['Records'] if r['MaximumOutputGrowth'] is not None).__str__(),
        PhysicalDomainCertifiedUnconditionally=False)))
