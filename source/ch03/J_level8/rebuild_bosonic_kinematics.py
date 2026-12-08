"""Exact X/P kinematic sub-block of the full BFSS source, through level eight.

This is a source and elimination regression, not a replacement BFSS model.
Every fermionic/EEB/dynamical block remains pending until separately rebuilt.
"""
import gzip,itertools,json,time
from functools import lru_cache
from pathlib import Path
from exact_qsqrt2 import Q2,ZERO,ONE,eliminate
HERE=Path(__file__).resolve().parent;START=time.time()

@lru_cache(None)
def pairings(n):
    def build(xs):
        if not xs:return [()]
        first,*rest=xs;result=[]
        for k,other in enumerate(rest):
            for tail in build(rest[:k]+rest[k+1:]):result.append(tuple(sorted(((first,other),)+tail)))
        return result
    return tuple(build(list(range(n))))

def canon(p):return tuple(sorted(tuple(sorted(pair)) for pair in p))
def moment(word,p):return ('M',tuple(word),canon(p))
def product(left,right):
    if left is None:return right
    if right is None:return left
    return ('T',)+tuple(sorted((left,right),key=repr))
def level(word):return sum(1 if x=='X' else 2 for x in word)

def main():
    labels=[];where={};rows=[];row_tags=[]
    def variable(label,part):
        key=(label,part)
        if key not in where:where[key]=len(labels);labels.append(key)
        return where[key]
    def add(terms,constant=0,tag=''):
        entries={}
        for label,part,coefficient in terms:
            if not coefficient:continue
            j=variable(label,part);value=entries.get(j,ZERO)+Q2(coefficient)
            if value:entries[j]=value
            else:entries.pop(j,None)
        if entries or constant:rows.append((entries,Q2(constant)));row_tags.append(tag)
    def complex_equation(terms,constant=0,tag=''):
        for part in ['Re','Im']:add([(m,part,c) for m,c in terms],constant if part=='Re' else 0,tag+'-'+part)
    words=[w for n in [2,4,6,8] for w in itertools.product(['X','P'],repeat=n) if level(w)<=8]
    for word in words:
        n=len(word);rotated=word[1:]+word[:1];reversed_word=word[::-1];sign=(-1)**word.count('P')
        for p in pairings(n):
            current=moment(word,p);rot=moment(rotated,canon((((a-1)%n,(b-1)%n) for a,b in p)));rev=moment(reversed_word,canon(((n-1-a,n-1-b) for a,b in p)))
            terms=[(current,1),(rot,-1)];constant=0
            j=next(b if a==0 else a for a,b in p if a==0 or b==0)
            bracket=1 if (word[0],word[j])==('X','P') else -1 if (word[0],word[j])==('P','X') else 0
            rest=[(a,b) for a,b in p if a!=0 and b!=0]
            if bracket and j%2==1 and all((a<j and b<j) or (a>j and b>j) for a,b in rest):
                left=moment(word[1:j],tuple((a-1,b-1) for a,b in rest if a<j)) if j>1 else None
                right=moment(word[j+1:],tuple((a-j-1,b-j-1) for a,b in rest if a>j)) if j+1<n else None
                correction=product(left,right)
                if correction is None:constant-=bracket
                else:terms.append((correction,-bracket))
            complex_equation(terms,constant,'cyclicity')
            add([(current,'Re',1),(rev,'Re',-sign)],tag='hermiticity-Re')
            add([(current,'Im',1),(rev,'Im',sign)],tag='hermiticity-Im')
    # The only independent outer products in this sector have level <= 5.
    xx=moment(('X','X'),((0,1),));xp=moment(('X','P'),((0,1),));px=moment(('P','X'),((0,1),))
    lifted=sorted({label for label,part in labels if label[0]=='T'},key=repr)
    assert set(lifted)=={product(xx,xx),product(xx,xp),product(xx,px)}
    complex_equation([(product(xx,xp),1),(product(xx,px),-1),(xx,-1)],tag='lifted-CCR')
    add([(product(xx,xx),'Im',1)],tag='lifted-hermiticity')
    add([(product(xx,xp),'Re',1),(product(xx,px),'Re',1)],tag='lifted-hermiticity-Re')
    add([(product(xx,xp),'Im',1),(product(xx,px),'Im',-1)],tag='lifted-hermiticity-Im')
    parent=list(range(len(labels)))
    def find(j):
        while parent[j]!=j:parent[j]=parent[parent[j]];j=parent[j]
        return j
    for entries,c in rows:
        js=list(entries)
        for j in js[1:]:parent[find(j)]=find(js[0])
    components={}
    for j in range(len(labels)):components.setdefault(find(j),[]).append(j)
    affine=[None]*len(labels);reports=[];global_rank=0
    for columns in sorted(components.values(),key=len):
        selected_rows=[i for i,(row,c) in enumerate(rows) if row and find(next(iter(row)))==find(columns[0])];local={j:i for i,j in enumerate(columns)};local_rows=[({local[j]:v for j,v in rows[i][0].items()},rows[i][1]) for i in selected_rows]
        mapping,report=eliminate(local_rows,len(columns));report.update(original_columns=columns,original_row_ids=selected_rows);reports.append(report);global_rank+=report['rank']
        for i,j in enumerate(columns):
            c,terms=mapping[i];affine[j]=(c,{columns[k]:v for k,v in terms.items()})
        if len(reports)%20==0:print('EXACT_COMPONENTS',len(reports),len(components),flush=True)
    # A second pass in global, original coordinates proves the final map.
    for index,(entries,c) in enumerate(rows):
        value=c;terms={}
        for j,a in entries.items():
            offset,mapping=affine[j];value+=a*offset
            for k,b in mapping.items():
                v=terms.get(k,ZERO)+a*b
                if v:terms[k]=v
                else:terms.pop(k,None)
        assert not value and not terms,('original exact source row',index)
    for m,expected in [(xp,Q2('1/2')),(px,Q2('-1/2'))]:
        offset,terms=affine[where[(m,'Re')]];assert offset==expected and not terms
    for m in [xx,xp,px]:
        assert any(affine[where[(m,'Im')]][1]) if m!=xx else not affine[where[(m,'Im')]][1]
    destination=HERE/'bosonic-kinematics';destination.mkdir(exist_ok=True)
    with gzip.open(destination/'exact-source.json.gz','wt') as f:json.dump(dict(labels=labels,rows=[dict(constant=c.pair(),entries=[[j,v.pair()] for j,v in entries.items()],tag=tag) for (entries,c),tag in zip(rows,row_tags)]),f,separators=(',',':'))
    with gzip.open(destination/'exact-affine-map.json.gz','wt') as f:json.dump([dict(offset=c.pair(),entries=[[j,v.pair()] for j,v in terms.items()]) for c,terms in affine],f,separators=(',',':'))
    report=dict(passed=True,scope='Complete X/P kinematic sub-block through level 8 inside the full BFSS model',complete_full_BFSS_model=False,full_step1_complete=False,coefficient_field='Q (embedded in Q(sqrt(2)))',SO9_dimension=9,pairing_basis_independence_reason='Invariant pairings of at most eight vector indices are independent in dimension nine',complex_single_trace_moments=sum(len(pairings(len(w))) for w in words),complex_outer_product_lifts=len(lifted),original_real_variables=len(labels),original_real_rows=len(rows),exact_rank=global_rank,free_real_variables=len(labels)-global_rank,all_original_rows_replayed_exactly=True,all_component_rank_lower_and_upper_bounds_exact=True,CCR_XP_real='1/2',CCR_PX_real='-1/2',XP_imaginary_part_remains_free=True,no_thermal_stationarity_on_trajectory=True,no_Gauss_or_ground_state_constraints=True,no_equality_row_scaling=True,no_small_coefficient_trimming=True,no_external_moment_set_to_zero=True,components=len(components),maximum_component_variables=max(map(len,components.values())),seconds=time.time()-START,component_audits=reports)
    (destination/'audit.json').write_text(json.dumps(report,indent=2));print(json.dumps({k:v for k,v in report.items() if k!='component_audits'},indent=2))
if __name__=='__main__':main()
