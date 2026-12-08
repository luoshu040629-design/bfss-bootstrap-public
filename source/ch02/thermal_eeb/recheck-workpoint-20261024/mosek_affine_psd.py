"""MOSEK primal affine PSD model, using row-major triangular source arrays."""
import numpy as np
import mosek


def assemble(task, matrix, constant, dimensions, objective):
    """Minimize objective @ u with unpack(constant + matrix @ u) PSD.

    MOSEK's svec uses column-major lower triangles and sqrt(2) on the
    off-diagonals. Source triangular arrays use row-major, without factors.
    The returned map is also used to undo that convention for dual weights.
    """
    order, factors = [], []
    offset = 0
    for n in dimensions:
        order.extend(offset + i*(i+1)//2+j for j in range(n) for i in range(j,n))
        factors.extend(1. if i == j else np.sqrt(2.) for j in range(n) for i in range(j,n))
        offset += n*(n+1)//2
    order, factors = np.array(order, dtype=int), np.array(factors)
    assert offset == matrix.shape[0] == len(constant)
    transformed = matrix.tocsr()[order].multiply(factors[:,None]).tocoo()
    nvar = matrix.shape[1]
    task.appendvars(nvar)
    task.putvarboundlist(list(range(nvar)), [mosek.boundkey.fr]*nvar, [0.]*nvar, [0.]*nvar)
    task.putclist(list(range(nvar)), np.asarray(objective).tolist())
    task.appendafes(offset)
    task.putafefentrylist(transformed.row.tolist(), transformed.col.tolist(), transformed.data.tolist())
    task.putafeglist(list(range(offset)), (np.asarray(constant)[order]*factors).tolist())
    offset = 0
    for n in dimensions:
        size = n*(n+1)//2
        domain = task.appendsvecpsdconedomain(size)
        task.appendacc(domain, list(range(offset, offset+size)), None)
        offset += size
    return order, factors


def recover(task, mapping, dimensions):
    order, factors = mapping
    u = np.asarray(task.getxx(mosek.soltype.itr))
    doty = np.concatenate([task.getaccdoty(mosek.soltype.itr,b) for b in range(len(dimensions))])
    weights = np.empty_like(doty)
    weights[order] = factors*doty
    return u, weights
