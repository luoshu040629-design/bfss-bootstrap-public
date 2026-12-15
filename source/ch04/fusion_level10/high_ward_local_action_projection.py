"""Project covariant row actions using tiny exact coefficient minors.

Membership is certified by equivariance of Q and the CG contraction and
completeness of the frozen PBW highest-weight row spaces. An invertible
coefficient minor then determines the exact identity; fresh coefficient
probes independently replay the implementation. No row polynomial is
materialized and no global scalar-moment minor is constructed.
"""
import hashlib,json,random
from collections import defaultdict
from functools import lru_cache
try:from .high_ward_reverse_index import ReverseIndex
except ImportError:from high_ward_reverse_index import ReverseIndex


class LocalActionProjection:
    def __init__(self,engine):
        self.E=engine;self.O=engine.oracle;self.Q=engine.Q;self.sym=engine.sym
        gate=engine.root/'basis-finalize-result.json';data=json.loads(gate.read_text());assert data['Passed']
        self.basis_proof=hashlib.sha256(gate.read_bytes()).hexdigest()
        try:from .high_ward_principal_pullback import enabled
        except ImportError:from high_ward_principal_pullback import enabled
        use_principal=enabled()
        self.reverse=[ReverseIndex(g,engine.W,principal_fastpath=use_principal) for g in engine.generators]
        self.proofs=[]

    def sample(self,sid,row,ci,si,rng):
        d=self.sym.sector(sid)
        if d['BaseField'] is not None:
            terms=self.sym.primitive_terms(d['BaseField'],ci,si)
            if not terms:return None
            index,q=rng.choice(terms);mon=[(),(),()];mon[['X','P','psi'].index(d['BaseField'])]=(index,)
            return tuple(mon)
        field='psi' if d['Grade'][2] else 'P' if d['Grade'][1] else 'X'
        for _ in range(40):
            rec=rng.choice(d['Records']);rows=self.sym.array_rows(d,rec['CoefficientArray'])[row]
            cc=self.sym.vertex_component(rec['ColorVertexID'],rec['ColorMultiplicity'],ci)
            ss=self.sym.vertex_component(rec['SpinVertexID'],rec['SpinMultiplicity'],si)
            if not rows or not cc or not ss:continue
            pr,_=rng.choice(rows);pc,ec,_=rng.choice(cc);ps,es,_=rng.choice(ss)
            mon=self.sample(rec['PrefixSectorID'],pr,pc,ps,rng)
            if mon is None:continue
            primitive=self.sym.primitive_terms(field,ec,es)
            if not primitive:continue
            physical,_=rng.choice(primitive)
            result,sign=self.E.kernel.legacy.S.append_variable(mon,field,physical)
            if sign:return result
        return None

    @lru_cache(maxsize=20000)
    def rhs(self,sid,ci,coupling,mon,dagger):
        source=self.E.by_id[sid];out=[self.Q.ZERO]*source['ExpectedRows']
        for component,alpha,c in coupling:
            functional=self.reverse[alpha].coefficient(mon,tuple(source['Grade']))
            for before,q in functional.items():
                factor=self.Q.mul(c,q)
                if dagger:
                    before,phase=self.O.dagger_preimage(before);factor=self.Q.mul(factor,phase)
                for row,value in self.O.component(sid,ci,component,before):
                    if dagger:value=self.Q.conj(value)
                    out[row]=self.Q.add(out[row],self.Q.mul(factor,value))
        return tuple(out)

    def solve_many(self,matrix,rhs):
        Q=self.Q;n=len(matrix);count=len(rhs[0]);work=[list(a)+list(b) for a,b in zip(matrix,rhs)]
        for col in range(n):
            pivot=next(i for i in range(col,n) if any(work[i][col]));work[col],work[pivot]=work[pivot],work[col]
            inv=self.E.kernel.legacy.S.inv(work[col][col]);work[col]=[Q.mul(inv,q) for q in work[col]]
            for i in range(n):
                if i==col or not any(work[i][col]):continue
                factor=work[i][col];work[i]=[Q.add(a,Q.neg(Q.mul(factor,b))) for a,b in zip(work[i],work[col])]
        result=[[work[i][n+j] for i in range(n)] for j in range(count)]
        for i,row in enumerate(matrix):
            for j,coefficients in enumerate(result):
                value=Q.ZERO
                for a,b in zip(row,coefficients):value=Q.add(value,Q.mul(a,b))
                assert value==rhs[i][j],'Exact local coefficient solve replay'
        return result

    def project(self,source,ci,coupling,targets,component,dagger=False,membership='covariant-CG-highest-weight'):
        Q=self.Q;coupling=tuple((a,b,tuple(c)) for a,b,c in coupling);by_grade=defaultdict(list)
        for offset,op in enumerate(targets):
            sector,row=op[:2];si=op[2] if len(op)==3 else component
            by_grade[tuple(sector['Grade'])].append((offset,sector,row,si))
        result=[[Q.ZERO]*len(targets) for _ in range(source['ExpectedRows'])]
        for grade,ops in sorted(by_grade.items()):
            sector=ops[0][1]
            n=len(ops);basis={};rows=[];monomials=[];seen=set();rng=random.Random(231100+sum(grade)+n)
            for attempt in range(max(500,200*n)):
                _,chosen,row,si=ops[attempt%n];mon=self.sample(chosen['ID'],row,ci,si,rng)
                if mon is None:continue
                if dagger:mon=self.O.dagger_preimage(mon)[0]
                if mon in seen:continue
                seen.add(mon)
                values=[self.O.coefficient(s['ID'],row,ci,si,mon,dagger=dagger) for _,s,row,si in ops]
                reduced=list(values)
                for pivot,old in basis.items():
                    c=reduced[pivot]
                    if any(c):reduced=[Q.add(a,Q.neg(Q.mul(c,b))) for a,b in zip(reduced,old)]
                pivot=next((i for i,q in enumerate(reduced) if any(q)),None)
                if pivot is None:continue
                inv=self.E.kernel.legacy.S.inv(reduced[pivot]);basis[pivot]=[Q.mul(inv,q) for q in reduced]
                rows.append(values);monomials.append(mon)
                self.E.progress('local-row-action-minor',Grade=grade,Rank=len(rows),TargetRank=n)
                if len(rows)==n:break
            assert len(rows)==n,('Local row coefficient minor incomplete',sector['ID'],len(rows),n)
            rhs=[self.rhs(source['ID'],ci,coupling,mon,dagger) for mon in monomials]
            coefficients=self.solve_many(rows,rhs)
            for i,vector in enumerate(coefficients):
                for (offset,_,_,_),q in zip(ops,vector):result[i][offset]=q
            holdouts=0;probe_records=[]
            for attempt in range(max(128,40*n)):
                _,chosen,row,si=ops[attempt%n];mon=self.sample(chosen['ID'],row,ci,si,rng)
                if mon is None:continue
                if dagger:mon=self.O.dagger_preimage(mon)[0]
                if mon in seen:continue
                seen.add(mon)
                values=[self.O.coefficient(s['ID'],row,ci,si,mon,dagger=dagger) for _,s,row,si in ops]
                actual=self.rhs(source['ID'],ci,coupling,mon,dagger)
                for i,vector in enumerate(coefficients):
                    predicted=Q.ZERO
                    for a,b in zip(values,vector):predicted=Q.add(predicted,Q.mul(a,b))
                    assert predicted==actual[i],'Fresh local-action coefficient replay'
                probe_records.append(dict(Monomial=list(map(list,mon)),
                    Values=[Q.serial(q) for q in values],RHS=[Q.serial(q) for q in actual]))
                holdouts+=1
                if holdouts>=8:break
            self.proofs.append(dict(Source=source['ID'],Target=sector['ID'],Grade=grade,LocalDimension=n,
                TargetOffsets=[offset for offset,_,_,_ in ops],
                TargetColumns=[dict(SectorID=s['ID'],Row=row,Component=si) for _,s,row,si in ops],
                CoefficientMonomials=[list(map(list,m)) for m in monomials],
                Matrix=[[Q.serial(q) for q in row] for row in rows],
                RHS=[[Q.serial(q) for q in row] for row in rhs],ExtraExactProbes=holdouts,
                ProbeRecords=probe_records,
                FrozenPBWCompletenessProofSHA256=self.basis_proof,
                MembershipByExactCovariantCGAndCanonicalDerivation=membership=='covariant-CG-highest-weight',
                MembershipByColorCovarianceAndCompleteCartanWeightSpace=membership=='complete-Cartan-weight-space',
                ExactIdentityInCertifiedRowSpan=True,FullPolynomialExpansionPerformed=False))
        return result
