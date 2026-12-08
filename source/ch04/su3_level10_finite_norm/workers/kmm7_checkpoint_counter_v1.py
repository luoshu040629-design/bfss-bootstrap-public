"""Match a resumed first row to one unique saved iteration, never a generation."""
from decimal import Decimal as D, localcontext


def match_offset(first, candidates):
    matches = set()
    with localcontext() as ctx:
        ctx.prec = 200
        def near(a, b):
            a, b = D(str(a)), D(str(b))
            return a.is_finite() and b.is_finite() and abs(a-b) <= D('1e-140') + D('1e-18')*abs(b)
        for row in candidates:
            n, initial = int(row['iteration']), int(first['iteration'])
            if all(near(first[k], row[k]) for k in ['P-err', 'D-err']):
                matches.add(n-initial)
            if all(near(first[k], D(str(row[k]))*(1-D(str(row[s]))))
                   for k,s in [('P-err','P-step'),('D-err','D-step')]):
                matches.add(n+1-initial)
    if len(matches) != 1:
        raise ValueError('checkpoint iteration offset is not uniquely verified: '+repr(sorted(matches)))
    return next(iter(matches))
