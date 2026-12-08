"""Fixed-radius elimination on exact source rows. Keep all other equalities explicit."""
import argparse
import ast
from collections import Counter
from fractions import Fraction
from functools import lru_cache
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
import sys

sys.path.insert(0, "D:/CodexRuns/bfss-nonstationary-a1.05-20261118/solver-deps")
from flint import fmpq

ROOT = Path(__file__).resolve().parents[1] / "outputs/finiteN-fixed-x17over40-20261120"
SOURCE = ROOT / "source"
KIN = ROOT / "exact-kinematics"
N = 8750
TARGET = '17/40'
PHYSICAL_N = 8


def read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def write(path, obj):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(obj, indent=2), encoding="utf-8")
    tmp.replace(path)


def product_class(a, b):
    return (a // math.gcd(a, b)) * (b // math.gcd(a, b))


@lru_cache(None)
def root_parts(arg):
    q = Fraction(arg)
    rad = q.numerator * q.denominator
    outer = 1
    p = 2
    while p*p <= rad:
        while rad % (p*p) == 0:
            rad //= p*p
            outer *= p
        p += 1
    return rad, Fraction(outer, q.denominator)


@lru_cache(None)
def scalar(s):
    """Parse Wolfram rational multiples of a single nonnegative square root."""
    if 'Sqrt' not in s:
        return 1, fmpq(s)
    def decode(node):
        if isinstance(node,ast.Constant) and type(node.value) is int:
            return 1,Fraction(node.value)
        if isinstance(node,ast.UnaryOp) and isinstance(node.op,ast.USub):
            r,q=decode(node.operand)
            return r,-q
        if isinstance(node,ast.Call) and isinstance(node.func,ast.Name) and node.func.id=='sqrt':
            r,q=decode(node.args[0])
            if r!=1: raise ValueError(s)
            return root_parts(q)
        if isinstance(node,ast.BinOp):
            a,x=decode(node.left);b,y=decode(node.right)
            if isinstance(node.op,ast.Div):
                y=1/(y*b)
            elif not isinstance(node.op,ast.Mult):
                raise ValueError(s)
            return product_class(a,b), x*y*math.gcd(a,b)
        raise ValueError(s)
    rad,rational=decode(ast.parse(s.replace('Sqrt[','sqrt(').replace(']',')'),mode='eval').body)
    return rad, fmpq(rational.numerator, rational.denominator)


def chunks(folder, pattern, dictionary, rebuilt=False):
    for f in sorted(folder.glob(pattern)):
        data = read(f)
        ids = data['ids'] if rebuilt else range(data['offset']+1, data['offset']+1+data['rows'])
        # Approximate source rows are retained in the archive for provenance but
        # must not be parsed as exact algebraic coefficients. They are skipped at
        # this boundary and never enter the exact rank calculation.
        flags = [rebuilt or data.get('raw_exact',[True]*len(ids))[k] for k in range(len(ids))]
        vec = [{N: dictionary[data['constant'][k]]} if flags[k] else {}
               for k in range(len(ids))]
        for (i,j),value in zip(data['positions'], data['values'], strict=True):
            k=i-1
            if flags[k]:
                vec[k][j-1] = dictionary[value]
        for k, (i, row) in enumerate(zip(ids, vec, strict=True)):
            yield i, row, flags[k]


class SquareClasses:
    """Proof-producing diagonal coordinate scaling x_j=sqrt(d_j) u_j."""
    def __init__(self):
        self.parent = {}
        self.weight = {}

    def find(self, i):
        path = []
        while i in self.parent:
            path.append(i)
            i = self.parent[i]
        factor = 1
        for j in reversed(path):
            factor = product_class(factor, self.weight[j])
            self.parent[j], self.weight[j] = i, factor
        return i, factor

    def link(self, i, j, multiplier):
        a, u = self.find(i)
        b, v = self.find(j)
        factor = product_class(product_class(u,v), multiplier)
        if a == b:
            if factor != 1:
                raise ArithmeticError(f'Inconsistent square classes at source row {-i}, column {j+1}')
        else:
            self.parent[a], self.weight[a] = b, factor


def echelon(rows, order, prime=None):
    basis = {}
    pivots = []
    for source_id, source in rows:
        if prime:
            row = {k: int(v.numerator)%prime * pow(int(v.denominator),-1,prime)%prime for k,v in source.items()}
            row = {k:v for k,v in row.items() if v}
        else:
            row = source.copy()
        while row:
            pivot = min(row, key=order.__getitem__)
            if pivot == N:
                raise ArithmeticError(f'Constant contradiction at original row {source_id}, prime={prime}')
            leading = row.pop(pivot)
            if pivot not in basis:
                if prime:
                    inv = pow(leading, -1, prime)
                    basis[pivot] = {j:v*inv%prime for j,v in row.items()}
                else:
                    basis[pivot] = {j:v/leading for j,v in row.items()}
                pivots.append((source_id,pivot))
                break
            for j,v in basis[pivot].items():
                value = row.get(j,0) - leading*v
                if prime:
                    value %= prime
                if value:
                    row[j] = value
                else:
                    row.pop(j,None)
    return basis,pivots


def substitute(row, chart):
    result = {}
    for j, value in row.items():
        for k, a in chart[j].items():
            b = result.get(k,0) + value*a
            if b:
                result[k] = b
            else:
                result.pop(k,None)
    return result


def run(with_kin,with_ward=False,with_gram=False):
    mode='full-fixed-source' if with_gram else 'with-ward' if with_ward else 'with-kinematics' if with_kin else 'archive-exact'
    out=ROOT/mode
    out.mkdir(exist_ok=True)
    meta=read(SOURCE/'eq-ready.json')
    assert meta['vars']==N and meta['radius']==TARGET
    d={i:(kind,s) for i,kind,s in read(SOURCE/'coefficients-after-eq.json')}
    raw={}
    for i,row,source_exact in chunks(SOURCE,'eq-[0-9]*.json',d):
        if source_exact and all(k!='approximate' for k,s in row.values()):
            raw[i]={j:scalar(s) for j,(k,s) in row.items() if s!='0'}
    n_archive=len(raw)
    if with_kin:
        meta_kin=read(KIN/'rows-ready.json')
        assert meta_kin['original_row_ids']==21162
        dk={i+1:s for i,s in enumerate(read(KIN/'scalar-dictionary.json'))}
        for i,row,_ in chunks(KIN,'rows-[0-9]*.json',dk,True):
            raw[i]={j:scalar(s) for j,s in row.items() if s!='0'}
    q_original_ids={i for i in range(1,29239) if 10581<=(i-1)%14619<14617}
    original_rows=set(raw)
    if with_ward:
        ward=ROOT/'exact-ward'
        ward_meta=read(ward/'completed.json')
        assert ward_meta['words']==207 and len(q_original_ids)==8072
        dw=dict(enumerate(read(ward/'scalar-dictionary.json'),1))
        for i,row,_ in chunks(ward,'rows-[0-9]*.json',dw,True):
            assert i>meta['rows']
            raw[i]={j:scalar(s) for j,s in row.items() if s!='0'}
    if with_gram:
        gram=ROOT/'exact-gram'
        assert read(gram/'rows-ready.json')['symmetry_rows']==15408
        dg=dict(enumerate(read(gram/'scalar-dictionary.json'),1))
        for i,row,_ in chunks(gram,'symrows-[0-9]*.json',dg,True):
            assert 29238<i<=44646
            raw[i]={j:scalar(s) for j,s in row.items() if s!='0'}
            original_rows.add(i)
    radius=raw[44647]
    assert radius[N]==(1,-fmpq(TARGET)) and len(radius)==2
    gauge=SquareClasses()
    for i,row in raw.items():
        for j,(d0,v) in row.items():
            gauge.link(-i,j,d0)
    anchor,factor=gauge.find(N)
    def scale(j):
        comp,r=gauge.find(j)
        return product_class(r,factor) if comp==anchor else r
    scales=[scale(j) for j in range(N+1)]
    assert scales[N]==1
    rational=[]
    for i,row in raw.items():
        drow=scale(-i)
        vec={}
        for j,(d0,v) in row.items():
            t=d0*scales[j]*drow
            n=math.isqrt(t)
            if n*n!=t:
                raise ArithmeticError(f'Scale replay failed at {i}/{j}')
            vec[j]=v*n/drow
        rational.append((i,vec))
    # Order the radius first and prefer sparse original rows and low-fill columns.
    rational.sort(key=lambda p:(p[0]!=44647,len(p[1]),p[0]))
    freq=Counter(j for _,row in rational for j in row)
    order={j:k for k,j in enumerate(sorted(range(N),key=lambda j:(freq[j],j)))}
    order[N]=N
    primes=[2147483647,1000000007]
    proposals=[]
    for prime in primes:
        _,piv=echelon(rational,order,prime)
        proposals.append(piv)
        print(mode,'modular rank',prime,len(piv),flush=True)
    selected={i for i,j in proposals[0]}
    basis,piv=echelon(((i,r) for i,r in rational if i in selected),order)
    free=sorted(set(range(N))-basis.keys())
    assert all(len(p)==len(piv) for p in proposals)
    chart={j:{j:fmpq(1)} for j in free+[N]}
    for j in sorted(basis,key=order.__getitem__,reverse=True):
        chart[j]={k:-v for k,v in substitute(basis[j],chart).items()}
    for i,row in rational:
        if substitute(row,chart):
            raise ArithmeticError(f'Exact source row {i} did not vanish')
    covered=original_rows.copy()
    if with_ward:
        high_checks=read(ROOT/'ward-high-selector-audit.json')
        assert all(v['left_and_right_inverse_exact'] for v in high_checks.values())
        word_groups=read(ROOT/'exact-ward'/'ward-test-basis.json')
        assert [(w['word'],w['component_tests'],w['old_nontrivial_rows']) for w in word_groups
                if w['component_tests']!=w['old_nontrivial_rows']]==[(['Psi'],1,0)]
        # Q has open spinor/word indices in the invariant tensor space. A full-rank
        # evaluation matrix on that space tests precisely its zero tensor. Archive
        # row centers are separately replayed on the final chart.
        covered.update(q_original_ids)
    mixed=sorted(set(range(1,meta['rows']+1))-covered)
    dest=out/'affine-chart.jsonl.gz'
    with gzip.open(dest,'wt',encoding='utf-8') as stream:
        for j in range(N):
            stream.write(json.dumps([scales[j],{str(k):str(v) for k,v in chart[j].items()}],separators=(',',':'))+'\n')
    write(out/'remaining-row-ids.json',mixed)
    result=dict(N=globals().get('PHYSICAL_N',8),x2=TARGET,original_variables=N,original_equalities=meta['rows'],
                archive_exact_rows=n_archive,exact_rows_processed=len(raw),exact_rank=len(piv),
                free_after_exact_subset=len(free),remaining_explicit_rows=len(mixed),both_primes=primes,
                modular_ranks=[len(p) for p in proposals],all_processed_rows_exactly_replayed=True,
                free_coordinates_are_independent_identities=True,source_coordinates='x_j = sqrt(scale_j) * chart_j(u); constant column 8750, all variable columns zero-based',
                exact_chart_sha256=hashlib.sha256(dest.read_bytes()).hexdigest(),
                remaining_semantics='Evaluate every remaining original row and all 38 original Gram blocks on this chart. No dropped mixed-source rows and no coordinate cap.',
                additional_component_Ward_rows=len(raw)-len(original_rows),
                archived_row_ids_covered=len(covered),Ward_tests='unisolvent component tests' if with_ward else None,
                full_recompiled_rank_established=not mixed,
                scope_of_rank='exact tensor source in the specified test spaces; historical finite-precision exports require a separate provenance comparison',
                solver_submitted=False)
    write(out/'rank-audit.json',result)
    write(out/'rank-witness.json',dict(free_columns=free,pivot_rows_and_columns=piv,first_prime_pivots=proposals[0]))
    print(json.dumps(result),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--with-kinematics',action='store_true');parser.add_argument('--with-ward',action='store_true');parser.add_argument('--with-gram',action='store_true')
    args=parser.parse_args();run(args.with_kinematics or args.with_ward or args.with_gram,args.with_ward or args.with_gram,args.with_gram)
