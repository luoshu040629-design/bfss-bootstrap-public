"""Find and verify positive combinations of non-coordinate quadratic tests."""
import argparse
import json
from build_radial_sdp import read,readgz,savegz,kernel
from close_exact_dynamics import dec,enc,substitute
from eliminate_graded_kinematics import reduce_source,replay
from fermionic_kinematics import HERE,ONE,ZERO,Q2,plus
from recession_faces import positive,positive_relation


def propose_vectors(path):
    if not path.exists():return {}
    import sys
    sys.path.append("D:/CodexRuns/bfss-level8-static/python-mosek11/Lib/site-packages")
    import numpy as np
    from scipy.linalg import qr
    from fractions import Fraction
    prop={}
    records=readgz(path)
    largest=max(max(map(abs,r["packed"])) for r in records)
    for r in records:
        keep=r["keep"]
        n=len(keep)
        X=np.zeros((n,n))
        ix=0
        for j in range(n):
            for i in range(j,n):
                X[i,j]=X[j,i]=r["packed"][ix]
                ix+=1
        eig,U=np.linalg.eigh(X)
        extra=set()
        for tol in (1e-5,1e-7,1e-9):
            B=U[:,eig>largest*tol]
            rank=B.shape[1]
            if not 0<rank<n:continue
            order=qr(B.T,pivoting=True,mode="economic")[2][:rank]
            basis=np.linalg.solve(B[order].T,B.T).T
            basis_set=[]
            for vec in basis.T:
                u=[]
                for z,j in zip(vec,keep):
                    v=Fraction(float(z)).limit_denominator(24)
                    w=Fraction(float(z)/2**.5).limit_denominator(24)
                    a=abs(z-float(v));b=abs(z-2**.5*float(w))
                    if min(a,b)>1e-4:break
                    t=Q2(str(v)) if a<=b else Q2(0,str(w))
                    if t:u.append((j,t))
                else:
                    if u:
                        basis_set.append(dict(u))
                        extra.add(tuple(u))
            for i,v in enumerate(basis_set):
                for w in basis_set[:i]:
                    for sign in (ONE,-ONE):
                        out=dict(v)
                        plus(out,w,sign)
                        extra.add(tuple(sorted(out.items())))
        prop[r["source"]]=extra
    print("FARKAS_CANDIDATE_VECTORS",sum(map(len,prop.values())),flush=True)
    return prop

def main(base):
    dest=base/"recession"
    a=read(dest/"faces.json")
    old=readgz(dest/"chart.json.gz")
    rows=[(dec(r),Q2(*v)) for r,v in old["rows"]]
    m=read(base/"reduced/manifest.json")
    original=[]
    for b in m["cones"]:
        mat=list(map(dec,readgz(base/"reduced"/b["file"])["rows"]))
        for r in mat:r.pop(-1,None)
        original.append(mat)
    extra=[]
    proposals=propose_vectors(dest/"farkas-proposal.json.gz")
    chart=[dec(r) for r in old["chart"]]
    free_ids=old["free"]
    assert free_ids==[j for j,r in enumerate(chart) if r=={j:ONE}]
    for it in range(30):
        shapes=[]
        forms=[]
        uses={}
        bykey={}
        for idx,(record,hp) in enumerate(zip(a["cones"],original)):
            d=record["order"]
            prev=record["keep"]
            if not prev:
                shapes.append(([],[],[]))
                continue
            hp=[substitute(r,chart) for r in hp]
            mat=[[hp[max(i,j)*(max(i,j)+1)//2+min(i,j)] for j in range(d)] for i in range(d)]
            subset=[[mat[i][j] for j in prev] for i in prev]
            free,_=kernel([subset])
            keep=[i for j,i in enumerate(prev) if j not in free]
            shapes.append((mat,keep,hp))
            def prepare(test):
                form={}
                for i,w in test:
                    for j,v in test:plus(form,mat[i][j],w*v)
                if not form:
                    uses.setdefault(-1,[]).append((idx,test,ONE))
                    return
                p=form[min(form)]
                if not positive(p):p=-p
                key=tuple(sorted((j,v/p) for j,v in form.items()))
                if key not in bykey:
                    bykey[key]=len(forms)
                    forms.append(dict(key))
                uses.setdefault(bykey[key],[]).append((idx,test,p))
            for i in keep:prepare([(i,ONE)])
            for guess in proposals.get(idx,()):prepare(guess)
            for k,i in enumerate(keep):
                for j in keep[:k]:
                    if not mat[i][j]:continue
                    for s in (-2,-1,1,2):
                        prepare([(i,ONE),(j,Q2(s))])
        cert=positive_relation(forms)
        selected=set(cert)|({-1} if -1 in uses else set())
        new=set()
        for jj in selected:
            for idx,u,_ in uses[jj]:
                mat,_,_=shapes[idx]
                for line in mat:
                    row={}
                    for i,x in u:plus(row,line[i],x)
                    if row:new.add(tuple(sorted(row.items())))
        print("PSD_QUADRATIC_FORMS",it,len(forms),len(cert),len(new),len(free_ids),flush=True)
        if not new:break
        proof=[]
        for j,v in cert.items():
            idx,u,p=uses[j][0]
            proof.append([idx,[[i,x.pair()] for i,x in u],(v/p).pair()])
        extra.append(dict(rows_before=len(rows),exact_positive_relation=proof))
        added=[(dict(r),ZERO) for r in sorted(new,key=str)]
        rows.extend(added)
        positions={j:i for i,j in enumerate(free_ids)}
        compact=[({positions[j]:v for j,v in r.items()},c) for r,c in added]
        delta,rank=reduce_source(compact,len(free_ids))
        replay(compact,delta)
        substitution={j:{free_ids[k]:v for k,v in r.items()} for j,r in zip(free_ids,delta)}
        chart=[substitute(r,substitution) for r in chart]
        free_ids=[j for j in free_ids if chart[j]=={j:ONE}]
        assert len(free_ids)==rank["free"]
    else:raise ArithmeticError("Quadratic-form closure unfinished")
    replay(rows,chart)
    for idx,(b,hp) in enumerate(zip(a["cones"],original)):
        d=b["order"]
        shape=[substitute(r,chart) for r in hp]
        mat=[[shape[max(i,j)*(max(i,j)+1)//2+min(i,j)] for j in range(d)] for i in range(d)]
        free,vec=kernel([mat])
        b["keep"]=[j for j in range(d) if j not in free]
        b["kernel"]=[enc(v) for v in vec]
        savegz(dest/f"direction-{idx:03}.json.gz",dict(d=len(b["keep"]),
                   rows=[enc(mat[i][j]) for k,i in enumerate(b["keep"]) for j in b["keep"][:k+1]]))
    a.setdefault("extra_positive_form_proofs",[]).extend(extra)
    a["free"]=len(free_ids)
    savegz(dest/"chart.json.gz",dict(chart=[enc(v) for v in chart],rows=[[enc(r),c.pair()] for r,c in rows],
           free=[j for j,t in enumerate(chart) if t=={j:ONE}]))
    (dest/"faces.json").write_text(json.dumps(a,indent=2))

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("model")
    main(HERE/p.parse_args().model)
