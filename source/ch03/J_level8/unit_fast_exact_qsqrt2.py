"""Exact sparse linear elimination in Q(sqrt(2)), with modular rank proposals.

Input numbers are rational pairs from exact source algebra. Decimal source
approximations must never be passed here as a substitute for that algebra.
"""
import json,sys
from dataclasses import dataclass
from pathlib import Path
sys.path.insert(0,'D:/CodexRuns/bfss-nonstationary-a1.05-20261118/solver-deps')
from flint import fmpq,fmpq_mat,fmpz

@dataclass(frozen=True)
class Q2:
    a:object=0
    b:object=0
    def __post_init__(self):
        object.__setattr__(self,'a',fmpq(self.a));object.__setattr__(self,'b',fmpq(self.b))
    def __bool__(self):return bool(self.a or self.b)
    def __float__(self):
        a=int(self.a.numerator)/int(self.a.denominator)
        b=int(self.b.numerator)/int(self.b.denominator)
        return a+(2.0**.5)*b
    def __add__(self,other):
        if not isinstance(other,Q2):other=Q2(other)
        return Q2(self.a+other.a,self.b+other.b)
    __radd__=__add__
    def __neg__(self):return Q2(-self.a,-self.b)
    def __sub__(self,other):return self+-other if isinstance(other,Q2) else self+Q2(-other)
    def __mul__(self,other):
        if not isinstance(other,Q2):other=Q2(other)
        return Q2(self.a*other.a+2*self.b*other.b,self.a*other.b+self.b*other.a)
    __rmul__=__mul__
    def __truediv__(self,other):
        if not isinstance(other,Q2):other=Q2(other)
        denominator=other.a**2-2*other.b**2
        if not denominator:raise ZeroDivisionError
        return self*Q2(other.a/denominator,-other.b/denominator)
    def pair(self):return [str(self.a),str(self.b)]
    def mod(self,prime,root):
        def rational(x):return int(x.numerator)%prime*pow(int(x.denominator)%prime,-1,prime)%prime
        return (rational(self.a)+root*rational(self.b))%prime

ZERO=Q2();ONE=Q2(1)
def decode(pair):return Q2(*pair)

def split_prime(start):
    p=start+1
    p+=(7-p)%8
    while not fmpz(p).is_prime():p+=8
    root=pow(2,(p+1)//4,p);assert root*root%p==2
    return p,root

def modular_plan(rows,prime,root):
    """Finite-field Gaussian rank with exact unit-column propagation."""
    from functools import lru_cache
    @lru_cache(maxsize=200000)
    def residue(v): return v.mod(prime,root)
    basis={}; selected=[]; pivots=[]; unit_columns=set(); dependents={}
    def fixed(j):
        unit_columns.add(j); pending=[j]
        for col in pending:
            for pivot in dependents.pop(col, ()):
                row=basis[pivot]; row.pop(col,None)
                if len(row)==1 and pivot not in unit_columns:
                    unit_columns.add(pivot); pending.append(pivot)
    for index,(entries,constant) in enumerate(rows):
        row={}
        for j,v in entries.items():
            if not v: continue
            value=residue(v)  # Keep denominator checks even on removed columns.
            if value and j not in unit_columns: row[j]=value
        while row:
            j=min(row)
            if j not in basis:
                scale=pow(row[j],-1,prime)
                row={k:v*scale%prime for k,v in row.items()}
                basis[j]=row; selected.append(index); pivots.append(j)
                if len(row)==1: fixed(j)
                else:
                    for k in row:
                        if k!=j: dependents.setdefault(k,set()).add(j)
                break
            factor=row[j]
            for k,v in basis[j].items():
                w=(row.get(k,0)-factor*v)%prime
                if w: row[k]=w
                else: row.pop(k,None)
    return selected,pivots


def eliminate(rows,n_variables):
    """Return a full affine map; accept only exact all-row reconstruction.

    Rows represent constant + sum coefficient_j x_j = 0. Both rational
    components of every replay residual must be literally zero.
    """
    p1,t1=split_prime(2**29);p2,t2=split_prime(p1+1000)
    selected,pivots=modular_plan(rows,p1,t1);held,_=modular_plan(rows,p2,t2)
    if len(held)!=len(selected):raise ArithmeticError('Independent prime ranks disagree')
    rank=len(pivots);pivot_set=set(pivots);free=[j for j in range(n_variables) if j not in pivot_set];where={j:i for i,j in enumerate(pivots)};fwhere={j:i for i,j in enumerate(free)}
    if not rank:
        if any(entries or constant for entries,constant in rows):raise ArithmeticError('Unresolved nonzero row')
        return [(ZERO,{j:ONE}) for j in range(n_variables)],dict(rank=0,free_variables=n_variables,all_rows_exact=True)
    A=fmpq_mat(2*rank,2*rank);B=fmpq_mat(2*rank,len(free)+1)
    for i,index in enumerate(selected):
        entries,constant=rows[index];rhs=-constant;B[i,0]=rhs.a;B[rank+i,0]=rhs.b
        for j,value in entries.items():
            if j in where:
                k=where[j];A[i,k]=value.a;A[i,rank+k]=2*value.b;A[rank+i,k]=value.b;A[rank+i,rank+k]=value.a
            else:
                k=fwhere[j]+1;B[i,k]=-value.a;B[rank+i,k]=-value.b
    X=A.solve(B,algorithm='dixon');assert A*X==B
    affine=[None]*n_variables
    for j in free:affine[j]=(ZERO,{j:ONE})
    for i,j in enumerate(pivots):
        constant=Q2(X[i,0],X[rank+i,0]);terms={}
        for k,f in enumerate(free,1):
            value=Q2(X[i,k],X[rank+i,k])
            if value:terms[f]=value
        affine[j]=(constant,terms)
    for index,(entries,constant) in enumerate(rows):
        replay=constant;terms={}
        for j,value in entries.items():
            offset,mapping=affine[j];replay+=value*offset
            for k,a in mapping.items():
                coefficient=terms.get(k,ZERO)+value*a
                if coefficient:terms[k]=coefficient
                else:terms.pop(k,None)
        if replay or terms:raise ArithmeticError('Exact original row replay failed at '+str(index))
    return affine,dict(original_rows=len(rows),variables=n_variables,rank=rank,free_variables=len(free),selected_original_rows=selected,pivot_columns=pivots,free_columns=free,rank_lower_bound_prime=p1,heldout_prime=p2,heldout_rank=len(held),all_rows_exact=True,rank_upper_bound_proof='All original rows annihilate the full affine map with independent unit free coordinates',coefficient_field='Q(sqrt(2))',numerical_row_scaling=False,small_coefficients_trimmed=False)

def check_atlas(atlas_path):
    """Affine redundant systems from exact source permutation matrices."""
    atlas=json.loads(Path(atlas_path).read_text());n=atlas['rank'];reports=[]
    for block in atlas['generator_matrices_Qsqrt2']:
        action=[[decode(v) for v in row] for row in block];h=[Q2(i+1,(i%3)-1) for i in range(n)];rows=[]
        for i in range(n):
            entries={i:ONE}
            entries.update({n+j:-v for j,v in enumerate(action[i]) if v});rows.append((entries,-h[i]))
        for i in range(n):
            entries={n+i:ONE}
            entries.update({j:-v for j,v in enumerate(action[i]) if v});rows.append((entries,sum((a*b for a,b in zip(action[i],h)),ZERO)))
        _,report=eliminate(rows,2*n);assert report['rank']==n and report['free_variables']==n;reports.append(report)
    return dict(passed=True,source_family=atlas['family'],redundant_affine_systems_checked=len(reports),both_rational_field_components_exact=True,all_original_rows_replayed_exactly=True,full_physical_step1_complete=False,tests=reports)

if __name__=='__main__':
    atlas=Path(sys.argv[1]);report=check_atlas(atlas);out=atlas.with_name(atlas.stem+'-elimination-check.json');out.write_text(json.dumps(report,indent=2));print(json.dumps({k:v for k,v in report.items() if k!='tests'},indent=2))
