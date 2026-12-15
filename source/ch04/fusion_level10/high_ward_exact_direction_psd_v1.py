"""Exact singular LDL over Q(sqrt(2)); no tolerance changes a pivot sign."""
def add(x,y):return x[0]+y[0],x[1]+y[1]
def neg(x):return -x[0],-x[1]
def mul(x,y):return x[0]*y[0]+2*x[1]*y[1],x[0]*y[1]+x[1]*y[0]
def div(x,y):
    d=y[0]*y[0]-2*y[1]*y[1]
    assert d
    return (x[0]*y[0]-2*x[1]*y[1])/d,(x[1]*y[0]-x[0]*y[1])/d
def sign(x):
    a,b=x
    if not a:return (b>0)-(b<0)
    if not b:return (a>0)-(a<0)
    if a>0 and b>0:return 1
    if a<0 and b<0:return -1
    d=a*a-2*b*b;assert d
    return ((d>0)-(d<0))*(1 if a>0 else -1)
def serial(x):return [str(x[0]),str(x[1])]
def exact_psd(matrix):
    n=len(matrix)
    if not n:return dict(PositiveSemidefiniteCertified=True,ExactLDLFactorizationReplayed=True,Method='exact-empty-matrix')
    zero=matrix[0][0][0]*0;z=(zero,zero);one=(zero+1,zero)
    assert all(matrix[i][j]==matrix[j][i] for i in range(n) for j in range(i))
    a=[row[:] for row in matrix];l=[[z]*n for _ in range(n)];d=[z]*n;positive=[];zeros=[]
    for i in range(n):l[i][i]=one
    for k in range(n):
        pivot=a[k][k];s=sign(pivot)
        if s<0:return dict(PositiveSemidefiniteCertified=False,NegativeDirectionCertified=True,Method='exact-negative-Schur-pivot',Pivot=k,PivotExact=serial(pivot))
        if not s:
            other=next((j for j in range(k+1,n) if a[j][k]!=z),None)
            if other is not None:return dict(PositiveSemidefiniteCertified=False,NegativeDirectionCertified=True,Method='exact-negative-two-by-two-Schur-minor',Indices=[k,other],OffDiagonalExact=serial(a[other][k]))
            zeros.append(k);continue
        positive.append(k);d[k]=pivot
        for i in range(k+1,n):l[i][k]=div(a[i][k],pivot)
        for i in range(k+1,n):
            for j in range(i,n):a[i][j]=a[j][i]=add(a[i][j],neg(mul(l[i][k],a[k][j])))
    for i in range(n):
        for j in range(i,n):
            value=z
            for k in positive:value=add(value,mul(mul(l[i][k],d[k]),l[j][k]))
            assert value==matrix[i][j],'Exact singular LDL factorization did not replay'
    return dict(PositiveSemidefiniteCertified=True,NegativeDirectionCertified=False,StrictPositiveDefinite=len(positive)==n,Method='exact-Qsqrt2-LDL-with-zero-Schur-pivots',Rank=len(positive),ZeroSchurPivots=zeros,ExactLDLFactorizationReplayed=True,ExactPositivePivots=[serial(d[k]) for k in positive],SparseExactL=[[i,k,serial(l[i][k])] for i in range(n) for k in positive if i!=k and l[i][k]!=z])
