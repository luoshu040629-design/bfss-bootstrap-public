"""Field-content scope for exact row actions and star-product Ward sources."""


def action_grades(grade,third=False):
    x,p,f=grade;out=set()
    if x:out.add((x-1,p,f+1))
    if p:out.add((x+1,p-1,f+1))
    if f:out.update([(x,p+1,f-1),(x+2,p,f-1)])
    if third and p>=2 and f:out.add((x,p-2,f-1))
    return out


def gram_bracket_grades(left,right):
    """Include contacts inside the source star product as well as its Q bracket."""
    source=set()
    for xp in range(min(left[0],right[1])+1):
        for px in range(min(left[1],right[0])+1):
            for ff in range(min(left[2],right[2])+1):
                source.add((left[0]+right[0]-xp-px,left[1]+right[1]-xp-px,
                            left[2]+right[2]-2*ff))
    return set().union(*(action_grades(g,third=True) for g in source))


def star_product_grades(left,right):
    """All contact grades of one half, before cancellation in a Ward sum."""
    return {(left[0]+right[0]-xp-px,left[1]+right[1]-xp-px,left[2]+right[2]-2*ff)
            for xp in range(min(left[0],right[1])+1)
            for px in range(min(left[1],right[0])+1)
            for ff in range(min(left[2],right[2])+1)}
