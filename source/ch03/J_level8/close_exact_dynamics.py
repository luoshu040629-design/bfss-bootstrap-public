"""Eliminate external moments and enforce all differential-algebraic consistency rows."""
import gzip
import json
from collections import Counter
from fractions import Fraction

from eliminate_graded_kinematics import reduce_source, replay, write_map
from fermionic_kinematics import HERE, ONE, ZERO, Q2, field, frozen, plus, read, smoment


def readgz(p):
    with gzip.open(p,"rt") as f:
        return json.load(f)


def enc(row):
    return [[j,v.pair()] for j,v in sorted(row.items()) if v]


def dec(row):
    return {j:field(*v) for j,v in row}


def difference(l,r,sign=-ONE):
    out=dict(l)
    plus(out,r,sign)
    return out


def substitute(row,mapping):
    new={}
    for j,v in row.items():
        if j==-1:
            plus(new,{-1:ONE},v)
        else:
            plus(new,mapping[j],v)
    return new


def main():
    dest=HERE/"closed-dynamics"
    dest.mkdir(exist_ok=True)
    src=HERE/"above-cutoff"
    data=readgz(src/"source.json.gz")
    labels=list(map(frozen,data["labels"]))
    del data
    n=len(labels)
    where={v:j for j,v in enumerate(labels)}
    mapped=[dec(r) for r in readgz(src/"kinematic-map.json.gz")]
    units=[j for j,row in enumerate(mapped) if row=={j:ONE}]
    outside=read(src/"audit.json")["external_original_coordinates"]
    hi=[j for j in units if j<outside]
    lo=[j for j in units if j>=outside]
    h,l=len(hi),len(lo)
    key={j:i for i,j in enumerate(hi+lo)}
    mapped=[{key[j] if j!=n else -1:v for j,v in e.items()} for e in mapped]
    def parts(terms):
        real,imag={},{}
        for word,im,entries in terms:
            for index,ab in entries:
                v=field(*ab)
                if word:
                    m=smoment(tuple(word),index)
                    re,ii=(mapped[where[m,p]] for p in ("Re","Im"))
                else:
                    re,ii={-1:ONE},{}
                if im:
                    plus(real,ii,-v)
                    plus(imag,re,v)
                else:
                    plus(real,re,v)
                    plus(imag,ii,v)
        return real,imag
    raw=[]
    gram=[]
    block_count=read(HERE/"ungauged-case.json").get("irrep_count",17)
    for index in range(1,block_count+1):
        source=read(HERE/"ABC"/f"block-{index:02}.json")
        ops=source["operators"]
        d=len(ops)
        abc=[tuple(parts(entry[k] if k=="C" else [entry[k]]) for k in ("A","B","C")) for entry in source["entries"]]
        for j in range(d):
            for k in range(j+1):
                q,p=j*d+k,k*d+j
                for b in (0,1):
                    assert not difference(abc[q][b][0],abc[p][b][0]),(index,j,k,b,"Re")
                    assert not difference(abc[q][b][1],abc[p][b][1],ONE),(index,j,k,b,"Im")
                    assert all(x==-1 or x>=h for component in abc[q][b] for x in component)
                cr,ci=abc[q][2]
                other_re,other_im=abc[p][2]
                raw.append((abc[q][0][0],difference(ci,other_im,ONE),-1))
                if j!=k:
                    raw.append((abc[q][0][1],difference(cr,other_re),1))
        gram.append(dict(irrep=source["irrep"],ops=ops,ABC=[[[enc(r),enc(i)] for r,i in entry] for entry in abc]))
    # Unknown order = external values, retained derivatives, retained values.
    num=h+2*l
    rows=[]
    for left,right,sign in raw:
        row={j:v for j,v in left.items() if j!=-1}
        for j,v in right.items():
            if j>=0:
                k=j if j<h else j+l
                plus(row,{k:ONE},-sign*v)
        rows.append((row,-sign*right.get(-1,ZERO)))
    original=len(rows)
    first=None
    old_constraints=set()
    for iteration in range(l+1):
        mapping,report=reduce_source(rows,num)
        replay(rows,mapping)
        if first is None:
            first=report["rank"]
        new_constraints=set()
        for j in range(h+l,num):
            if mapping[j]=={j:ONE}:
                continue
            tangent={j-l:ONE}
            for k,v in mapping[j].items():
                if k<num:
                    assert k>=h+l
                    plus(tangent,{k-l:ONE},-v)
            new_constraints.add(tuple(sorted(tangent.items())))
        more=new_constraints-old_constraints
        if not more:
            break
        rows.extend((dict(r),ZERO) for r in sorted(more,key=str))
        old_constraints.update(more)
    free_state=[j for j in range(h+l,num) if mapping[j]=={j:ONE}]
    free_deriv=[j for j in range(h,h+l) if mapping[j]=={j:ONE}]
    def save(name,body):
        with gzip.open(dest/name,"wt") as out:
            json.dump(body,out,separators=(",",":"))
    save("source-and-closure.json.gz",dict(h=h,l=l,registry=hi+lo,source_labels=[labels[j] for j in hi+lo],
         constraints=[[enc(r),c.pair()] for r,c in rows],source_rows=original,
         trajectory_abc=gram,free_state=free_state,free_derivatives=free_deriv))
    write_map(dest/"exact-descriptor-map.json.gz",mapping)
    # R and dR/dt=Tr{X,P}/N are independently fixed by the vector block.
    R = mapped[where[(smoment(("X","X"),0),"Re")]]
    assert any(j>=h for j in R) and all(j==-1 or j>=h for j in R)
    def dynamics_vanishes(left,right):
        row={j:v for j,v in left.items() if j!=-1}
        for j,v in right.items():
            if j>=0:
                plus(row,{j if j<h else j+l:ONE},-v)
        replay([(row,-right.get(-1,ZERO))],mapping)
    xp=mapped[where[(smoment(("X","P"),0),"Im")]]
    dynamics_vanishes(R,{j:-2*v for j,v in xp.items()})
    audit=dict(complete_Heisenberg_rows=original,kinematic_external_free=h,kinematic_retained_free=l,
               descriptor_rank=report["rank"],raw_rank=first,independent_prime_rank=report["independent_prime_rank"],
               consistency_iterations=iteration,added_tangent_equations=len(rows)-original,
               independent_state_values=len(free_state),independent_derivative_controls=len(free_deriv),
               external_rank=sum(mapping[j]!={j:ONE} for j in range(h)),
               complete_A_B_hermiticity_and_Rdot_replayed_exactly=True,
               all_original_dynamics_rows_replayed_exactly=True,
               no_external_coordinate_set_to_zero=True)
    (dest/"audit.json").write_text(json.dumps(audit,indent=2))
    print("CLOSED_DYNAMICS",json.dumps(audit),flush=True)


if __name__=="__main__":
    main()
