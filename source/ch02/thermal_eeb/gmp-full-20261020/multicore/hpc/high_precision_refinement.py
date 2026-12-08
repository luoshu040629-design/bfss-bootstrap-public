"""Flexible GMRES with high-precision residuals and a float preconditioner.

The preconditioner never decides acceptance. Every returned correction is
checked against the supplied high-precision matrix, and the caller must still
audit all original equations and cones. No coefficients are truncated here.
"""
import gmpy2 as g
import numpy as np


def retained_transpose_solve(rows, rhs, pivot_rows, pivot_columns, records_path,
                             bits=700, report=None):
    """Reconstruct A=L U from retained elimination rows, then solve A^T x=b.

    The stored U has unit diagonal and was generated at high precision. L is
    rebuilt from the original coefficients, with no new rank decisions. All
    residuals are recomputed from those original coefficients.
    """
    import gzip, heapq, json
    from pathlib import Path
    path=Path(records_path)
    provenance=json.loads((path.parent/'elimination-completed.json').read_text())
    if list(map(int,pivot_rows)) != provenance['pivot_rows']:
        raise ValueError('Retained elimination row order differs from source')
    with g.local_context(g.context(),precision=bits):
        zero=g.mpfr(0)
        index={int(j):i for i,j in enumerate(pivot_columns)}
        A=[{int(j):g.mpfr(str(v)) for j,v in row} for row in rows]
        b=[g.mpfr(str(v)) for v in rhs]
        U=[]
        with gzip.open(path,'rt') as stream:
            for k,line in enumerate(stream):
                column,constant,terms=json.loads(line)
                if column != int(pivot_columns[k]):
                    raise ValueError('Retained elimination column order differs')
                rest={index[int(j)]:g.mpfr(v) for j,v in terms if int(j) in index}
                if any(j<=k for j in rest):
                    raise ValueError('Retained upper factor is not triangular')
                U.append(rest)
        if len(U)!=len(A):raise ValueError('Incomplete retained factor')
        L=[];factor_error=zero
        for k,source in enumerate(A):
            row=source.copy();lower={}
            heap=[j for j in row if j<k];heapq.heapify(heap)
            while heap:
                j=heapq.heappop(heap);v=row.pop(j,zero)
                if not v:continue
                lower[j]=v
                for q,a in U[j].items():
                    old=row.get(q,zero);new=old+v*a
                    if new:
                        row[q]=new
                        if not old and q<k:heapq.heappush(heap,q)
                    else:row.pop(q,None)
            diagonal=row.pop(k,zero)
            if not diagonal:raise ArithmeticError('Zero retained pivot')
            error=max((abs(row.get(j,zero)+diagonal*U[k].get(j,zero))
                       for j in set(row)|set(U[k])),default=zero)
            factor_error=max(factor_error,error)
            L.append((diagonal,lower))
            if report and (k+1)%2000==0:
                report(dict(factored=k+1,total=len(A),factor_error=str(factor_error)))
        def solve(v):
            q=v.copy()
            for k,rest in enumerate(U):
                for j,a in rest.items():q[j]+=a*q[k]
            x=[zero]*len(q)
            for k in range(len(q)-1,-1,-1):
                diagonal,lower=L[k];x[k]=q[k]/diagonal
                for j,a in lower.items():q[j]-=a*x[k]
            return x
        x=[zero]*len(b);r=b.copy();history=[]
        for iteration in range(4):
            correction=solve(r);x=[a+v for a,v in zip(x,correction)]
            r=b.copy()
            for k,row in enumerate(A):
                for j,a in row.items():r[j]-=a*x[k]
            error=max(map(abs,r),default=zero);history.append(str(error))
            if report:report(dict(iteration=iteration,verified_max_residual=str(error),
                                  maximum_multiplier=str(max(map(abs,x)))))
            if error<g.mpfr('1e-65'):break
        digits=int(bits*.30103)+3
        return [format(v,f'.{digits}g') for v in x],history


def fgmres(rows, rhs, precondition, tolerance='1e-50', restart=24,
           cycles=3, bits=512, report=None):
    """Solve A x = rhs from x=0. rows are sparse (column, value) lists."""
    with g.local_context(g.context(), precision=bits):
        zero = g.mpfr(0)
        A = [[(int(j), g.mpfr(str(v))) for j, v in row] for row in rows]
        b = [g.mpfr(str(v)) for v in rhs]
        n = len(b)
        assert len(A) == n
        tol = g.mpfr(tolerance)
        dot = lambda a, b: sum((u*v for u, v in zip(a, b)), zero)
        norm = lambda v: g.sqrt(dot(v, v))
        matvec = lambda v: [sum((a*v[j] for j, a in row), zero) for row in A]
        maximum = lambda v: max(map(abs, v), default=zero)
        x = [zero]*n
        r = b.copy()
        history = []
        for cycle in range(cycles):
            error = maximum(r)
            if error <= tol:
                break
            beta = norm(r)
            V = [[v/beta for v in r]]
            Z, rotations, H = [], [], []
            eta = [beta] + [zero]*restart
            for k in range(restart):
                z = precondition(np.array([float(v) for v in V[k]]))
                z = [g.mpfr(format(float(v), '.17g')) for v in z]
                if not all(g.is_finite(v) for v in z):
                    raise ArithmeticError('Nonfinite preconditioner output')
                Z.append(z)
                w = matvec(z)
                h = [zero]*(k+2)
                # Reorthogonalization is needed for ill-conditioned systems.
                for _ in range(2):
                    for j in range(k+1):
                        q = dot(V[j], w)
                        h[j] += q
                        w = [a-q*v for a, v in zip(w, V[j])]
                h[k+1] = norm(w)
                breakdown = h[k+1] == 0
                if not breakdown:
                    V.append([v/h[k+1] for v in w])
                for j, (c, s) in enumerate(rotations):
                    h[j], h[j+1] = c*h[j]+s*h[j+1], -s*h[j]+c*h[j+1]
                length = g.sqrt(h[k]*h[k]+h[k+1]*h[k+1])
                if length == 0:
                    break
                c, s = h[k]/length, h[k+1]/length
                rotations.append((c, s))
                h[k], h[k+1] = length, zero
                H.append(h)
                eta[k+1] = -s*eta[k]
                eta[k] *= c
                estimate = abs(eta[k+1])
                if report:
                    report(dict(cycle=cycle, iteration=k+1,
                                estimated_l2_residual=str(estimate)))
                if estimate <= tol or breakdown:
                    break
            m = len(H)
            if not m:
                break
            y = [zero]*m
            for i in range(m-1, -1, -1):
                y[i] = (eta[i]-sum((H[j][i]*y[j] for j in range(i+1, m)), zero))/H[i][i]
            for j, coefficient in enumerate(y):
                x = [a+coefficient*v for a, v in zip(x, Z[j])]
            r = [a-v for a, v in zip(b, matvec(x))]
            history.append(str(maximum(r)))
            if report:
                report(dict(cycle=cycle, verified_max_residual=history[-1]))
        digits = int(bits*0.30103)+3
        return [format(v, f'.{digits}g') for v in x], history
