"""Exact Q(sqrt(2)) row reduction by a faithful rational block embedding."""
from fractions import Fraction as F


def block_entries(rows,columns):
    position={c:i for i,c in enumerate(columns)}
    for i,row in enumerate(rows):
        for column,(a,b) in row.items():
            j=position[column]
            if a:
                yield 2*i,2*j,a
                yield 2*i+1,2*j+1,a
            if b:
                yield 2*i,2*j+1,2*b
                yield 2*i+1,2*j,b


def unpack(matrix,rational_rank,columns):
    assert rational_rank%2==0,'A faithful quadratic row space has even rational rank'
    out=[]
    for i in range(rational_rank//2):
        row={}
        for j,c in enumerate(columns):
            a=F(str(matrix[2*i,2*j]));b=F(str(matrix[2*i+1,2*j]))
            assert F(str(matrix[2*i+1,2*j+1]))==a
            assert F(str(matrix[2*i,2*j+1]))==2*b,'Faithful field-block replay'
            if a or b:row[c]=(a,b)
        assert row
        out.append(row)
    return out


def result_parts(result):
    if isinstance(result,tuple):
        matrix=next(v for v in result if hasattr(v,'nrows'))
        rank=int(next(v for v in result if not hasattr(v,'nrows')))
        return matrix,rank
    raise TypeError('Expected the pinned python-flint rref matrix/rank result')


def modular_candidate_rows(rows,columns,primes=None):
    """A tentative cheap row subset; exact replay must certify its full span."""
    from flint import nmod_mat
    from finite_field import sqrt_mod,prime32
    for prime in primes or range(1000033,1001057,8):
        if not prime32(prime):continue
        try:root=sqrt_mod(2,prime)
        except (ValueError,AssertionError):continue
        if root is None:continue
        try:
            def embed(q):
                a,b=q
                if a.denominator%prime==0 or b.denominator%prime==0:raise ZeroDivisionError
                return int((a.numerator*pow(int(a.denominator),-1,prime)+root*b.numerator*pow(int(b.denominator),-1,prime))%prime)
            a=nmod_mat([[embed(row.get(c,(F(0),F(0)))) for c in columns] for row in rows],prime)
            reduced,rank=result_parts(a.transpose().rref())
            chosen=[next(j for j in range(len(rows)) if reduced[i,j]) for i in range(rank)]
            return chosen,dict(Used=True,Prime=prime,TentativeRank=rank,SelectedInputRows=chosen)
        except ZeroDivisionError:continue
    return list(range(len(rows))),dict(Used=False,Reason='No usable screening prime')


def exact_rref(rows,threads=1,screening_primes=None,replay_batch_size=32):
    from flint import fmpq,fmpq_mat,nmod_mat,ctx
    columns=sorted({c for row in rows for c in row});m=len(rows);n=len(columns)
    if not n:return [],dict(Passed=True,Rank=0,AllInputRowsReplayed=True)
    if hasattr(ctx,'threads'):ctx.threads=max(1,int(threads))
    def build(data,cols):
        a=fmpq_mat(2*len(data),2*len(cols))
        for i,j,value in block_entries(data,cols):a[i,j]=fmpq(str(value))
        return a
    selected,screen=(modular_candidate_rows(rows,columns,screening_primes) if m>=64 or screening_primes is not None
                     else (list(range(m)),dict(Used=False,Reason='Small exact system')))
    if not selected:selected=list(range(m));screen['EmptyModularSubsetRejected']=True
    reduced,rank=result_parts(build([rows[i] for i in selected],columns).rref())
    basis=unpack(reduced,rank,columns);pivots=[min(row) for row in basis]
    assert replay_batch_size>=1
    def replay_all(basis,pivots):
        # Keep the exact basis once; bound the original/coordinate matrices
        # by a row batch, rather than duplicating the full input matrix.
        right=build(basis,columns)
        for start in range(0,m,replay_batch_size):
            chunk=rows[start:start+replay_batch_size]
            coordinates=[{p:row[p] for p in pivots if p in row} for row in chunk]
            if build(coordinates,pivots)*right!=build(chunk,columns):return False
        return True
    replayed=replay_all(basis,pivots)
    if not replayed:
        # A bad prime can lose rank. It cannot remove a characteristic-zero
        # equation: reject the proposed subset and use the exact full system.
        screen['ExactFallbackRequired']=True
        reduced,rank=result_parts(build(rows,columns).rref());basis=unpack(reduced,rank,columns);pivots=[min(row) for row in basis]
        replayed=replay_all(basis,pivots)
    else:screen['ExactFallbackRequired']=False
    assert all(row[p]==(F(1),F(0)) for row,p in zip(basis,pivots))
    assert all(not other.get(p,(0,0))[0] and not other.get(p,(0,0))[1]
               for i,p in enumerate(pivots) for j,other in enumerate(basis) if i!=j)
    # Exact upper-rank certificate: A = A[:, pivots] * R, replayed for all
    # input equations through the faithful rational representation.
    assert replayed,'All input rows must replay in the new exact row span'
    # Independent lower-rank certificate: a nonzero modular minor of the
    # original rows. Failed primes are skipped; they never lower exact rank.
    from finite_field import sqrt_mod,prime32
    lower=None
    for prime in range(1000033,1001057,8):
        if not prime32(prime):continue
        try:root=sqrt_mod(2,prime)
        except (ValueError,AssertionError):continue
        if root is None:continue
        try:
            def embed(q):
                a,b=q
                if a.denominator%prime==0 or b.denominator%prime==0:raise ZeroDivisionError
                return (a.numerator*pow(a.denominator,-1,prime)+root*b.numerator*pow(b.denominator,-1,prime))%prime
            values=[[embed(row.get(p,(F(0),F(0)))) for row in rows] for p in pivots]
            rr,modrank=result_parts(nmod_mat(values,prime).rref())
            if modrank!=len(basis):continue
            chosen=[next(j for j in range(m) if rr[i,j]) for i in range(modrank)]
            minor=nmod_mat([[embed(rows[i].get(p,(F(0),F(0)))) for p in pivots] for i in chosen],prime)
            determinant=int(minor.det());assert determinant
            lower=dict(Prime=prime,SquareRoot2=root,InputRows=chosen,PivotCoordinates=pivots,Determinant=determinant)
            break
        except ZeroDivisionError:continue
    assert lower is not None,'The exact lower-rank minor has not yet been certified'
    return basis,dict(Passed=True,Rank=len(basis),FaithfulRationalRank=rank,InputRows=m,Columns=n,ModularRowPrefilter=screen,
        AllInputRowsReplayed=True,NonzeroOriginalInputMinor=lower,NoFloatingPointArithmetic=True,
        OriginalInputReplayBatchSize=replay_batch_size,OriginalInputFullMatrixKeptForReplay=False)
