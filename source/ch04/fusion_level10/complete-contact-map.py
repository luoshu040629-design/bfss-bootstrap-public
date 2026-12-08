"""Exact full canonical contraction operator in reduced multiplicity spaces.

The derivative recouplings are exact re-expressions of the same PBW rows.
The positive gauge is extended to new local intertwiners without changing
any existing row, representation-component metric, or moment coordinate.
"""
import datetime,hashlib,importlib.util,json,math,time,traceback
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
R=Path(__file__).resolve().parent
def module(name,file):
    s=importlib.util.spec_from_file_location(name,R/file);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
Q=module('q4','exact-q4-v2.py');G=module('gauge','materialize-radical-gauge-v2.py');P=module('proof','prove-radical-gauge.py')
IM=(F(0),F(0),F(1),F(0))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(name,d):
    p=R/name;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def report(stage,**kw):save('complete-contact-map-progress.json',dict(Stage=stage,Time=datetime.datetime.now().isoformat(),**kw))

def apply_exact(groups,matrices):
    out=defaultdict(dict)
    for g in groups:
        source=matrices.get(g['SourceBlock'],{})
        if not source:continue
        cols={}
        for field,entries in g['Fields'].items():
            c=defaultdict(list)
            for (i,j),q in entries.items():c[j].append((i,q))
            cols[field]=c
        target=out[g['TargetBlock']];weight=F(g['Weight'])
        for lf,rf,factor in [('psi','psi',Q.ONE),('X','P',IM),('P','X',Q.neg(IM))]:
            if lf not in cols or rf not in cols:continue
            a,b=cols[lf],cols[rf]
            for (p,q),v in source.items():
                z=Q.scale(Q.mul(factor,v),weight)
                for i,di in a[p]:
                    for j,dj in b[q]:
                        term=Q.mul(Q.mul(Q.conj(di),z),dj)
                        target[i,j]=Q.add(target.get((i,j),Q.ZERO),term)
    return {b:{ij:z for ij,z in m.items() if any(z)} for b,m in out.items() if any(any(z) for z in m.values())}

def main():
    started=time.monotonic();cfg=json.loads((R/'complete-contact-map-config.json').read_text())
    for n,h in cfg['Sources'].items():assert sha(R/n)==h,('source hash',n)
    maps={};checked=0
    try:
        gr=json.loads((R/'radical-gauge-result.json').read_text());assert gr['Passed'] and sha(R/'exact-radical-gauge.json')==gr['OutputSHA256']
        gauge=json.loads((R/'exact-radical-gauge.json').read_text())
        profiles={(x['Group'],tuple(x['Irrep'])):x['SquareClasses'] for x in gauge['RepresentationComponentProfiles']}
        chi={(x['ID'],x['Multiplicity']):x['SquareClass'] for x in gauge['LocalVertexProfiles']}
        rows={sid:[x['PrimeFactors'] for x in rr] for sid,rr in gauge['Sectors'].items()}
        new=json.loads((R/'all-derivative-plan.json').read_text())['MissingVertices'];newproof=[]
        for v in new:
            d,cat=P.packet('vertex',v['ID']);ha,hb,hc=[profiles[v['Group'],tuple(v[k])] for k in ('A','B','C')]
            def bits(ps):return sum(1<<p for p in ps if p!=2)
            aa,bb,cc=[list(map(bits,hh)) for hh in (ha,hb,hc)]
            for mu,a in d['Arrays'].items():
                classes={cat[k-1]^aa[j-1]^bb[l-1]^cc[i-1] for (i,j,l),k in a['Entries']}
                assert len(classes)==1,('new vertex must have one compatible square class',v['ID'],mu,classes)
                ps=P.primes(next(iter(classes)));chi[v['ID'],int(mu)]=ps
                # Independently replay the exact sign and squared magnitude of
                # every coefficient after the proposed positive rescaling.
                for (i,j,l),k in a['Entries']:
                    Q.from_surd(G.convert(d['Catalog'][k-1],[ha[j-1],hb[l-1]],[hc[i-1],ps]));checked+=1
                newproof.append(dict(ID=v['ID'],Multiplicity=int(mu),SquareClass=ps,Entries=len(a['Entries']),EncodedSHA256=sha(R/'encoded-vertices'/(v['ID']+'.json'))))
            report('proving-additional-local-gauges',Vertices=len(newproof),ExactCGEntries=checked)
        plan=json.loads((R/'gram-contraction-plan.json').read_text());blocks=plan['Blocks'];lookup={}
        for bi,b in enumerate(blocks):
            for ri,r in enumerate(b['Rows']):lookup[r['SectorID'],r['SectorRow']]=(bi,ri)
        er=json.loads((R/'export-complete-derivatives-result.json').read_text());assert er['Passed'] and sha(R/'encoded-derivative-index.json')==er['IndexSHA256']
        artifacts=json.loads((R/'encoded-derivative-index.json').read_text())['Artifacts'];fieldcounts=defaultdict(int);entrieschecked=0
        for num,item in enumerate(artifacts):
            assert item['Passed'] and sha(R/item['Path'])==item['OutputSHA256']
            d=json.loads((R/item['Path']).read_text());assert d['ExactEncodingReplay'] and d['ExactOriginalPathReplay']
            sid=d['ID'];field=d['Field'];bi,_=lookup[sid,0];rr=rows[sid]
            assert len(rr)==d['PBWRows'];fieldcounts[field]+=len(rr)
            if d['Primitive']:
                pb,pi=lookup['vacuum',0];key=(bi,pb,'primitive','primitive',1,1)
                g=maps.setdefault(key,dict(TargetBlock=bi,SourceBlock=pb,ColorVertex=key[2],SpinVertex=key[3],ColorMultiplicity=1,SpinMultiplicity=1,Weight='1',Fields={}))
                assert field not in g['Fields'];g['Fields'][field]={(lookup[sid,0][1],pi):Q.ONE};entrieschecked+=1
                continue
            for rec in d['Records']:
                pre=rec['PrefixSectorID'];pb,_=lookup[pre,0];pr=rows[pre];cv,sv=rec['ColorVertexID'],rec['SpinVertexID'];cm,sm=rec['ColorMultiplicity'],rec['SpinMultiplicity'];cc,ss=chi[cv,cm],chi[sv,sm]
                key=(bi,pb,cv,sv,cm,sm);weight=str(F(1,math.prod(cc)*math.prod(ss)))
                g=maps.setdefault(key,dict(TargetBlock=bi,SourceBlock=pb,ColorVertex=cv,SpinVertex=sv,ColorMultiplicity=cm,SpinMultiplicity=sm,Weight=weight,Fields={}))
                assert g['Weight']==weight;out=g['Fields'].setdefault(field,{})
                for (i,j),k in d['Arrays'][rec['CoefficientArray']]['Entries']:
                    z=Q.scale(Q.from_surd(G.convert(d['Catalog'][k-1],[pr[j-1],cc,ss],[rr[i-1]])),F(d['Count']))
                    ij=lookup[sid,i-1][1],lookup[pre,j-1][1];assert ij not in out,('duplicate derivative coefficient',key,field,ij)
                    out[ij]=z;entrieschecked+=1
            if num%25==0:report('materializing-all-reduced-derivatives',Tasks=num+1,ExactDerivativeEntries=entrieschecked)
        groups=list(maps.values())
        # Compare every fermion derivative to the previously independently
        # tested terminal-Clifford map, including exact multiplicities.
        fr=json.loads((R/'fermion-contact-map-v2-result.json').read_text());assert fr['Passed'] and sha(R/'fermion-contact-map-v2-exact.json')==fr['OutputSHA256']
        old=json.loads((R/'fermion-contact-map-v2-exact.json').read_text())['Groups'];matched=set()
        for g in old:
            key=tuple(g[k] for k in ('TargetBlock','SourceBlock','ColorVertex','SpinVertex','ColorMultiplicity','SpinMultiplicity'))
            assert maps[key]['Weight']==g['Weight'] and maps[key]['Fields']['psi']=={tuple(ij):Q.parse(q) for ij,q in g['Entries']},('Clifford derivative regression',key)
            matched.add(key)
        assert matched=={k for k,g in maps.items() if 'psi' in g['Fields']}
        # Test ALL full-contraction constants against closed original fusion
        # networks, not against any derivative or finite-field evaluation.
        cr=json.loads((R/'constant-gram-result.json').read_text());assert cr['Passed'] and sha(R/'constant-Gram-exact.json')==cr['OutputSHA256']
        const=json.loads((R/'constant-Gram-exact.json').read_text());cat=[Q.parse(q) for q in const['Catalog']]
        vb,vr=lookup['vacuum',0];current={vb:{(vr,vr):Q.ONE}};total={vb:{(vr,vr):Q.ONE}}
        orders=[]
        for order in range(1,4):
            current=apply_exact(groups,current);orders.append(sum(map(len,current.values())))
            for b,m in current.items():
                target=total.setdefault(b,{})
                for ij,z in m.items():target[ij]=Q.add(target.get(ij,Q.ZERO),Q.scale(z,F(1,6**order*math.factorial(order))))
            report('independent-exact-constant-replay',Order=order,NonzeroEntries=orders[-1])
        assert not apply_exact(groups,current),'fourth full canonical contraction must vanish for the constant source'
        replay=0
        for bi,b in enumerate(blocks):
            reference={(ij[0]-1,ij[1]-1):cat[k-1] for ij,k in const['Arrays'][b['ID']]['Entries']};actual=total.get(bi,{})
            for i in range(b['Order']):
                for j in range(b['Order']):
                    assert actual.get((i,j),Q.ZERO)==reference.get((i,j),Q.ZERO),('full quantum constant replay',bi,i,j,Q.serial(actual.get((i,j),Q.ZERO)),Q.serial(reference.get((i,j),Q.ZERO)))
                    replay+=1
        packed=[dict(g,Fields={f:[[ij,Q.serial(q)] for ij,q in sorted(entries.items())] for f,entries in g['Fields'].items()},Shape=[blocks[g['TargetBlock']]['Order'],blocks[g['SourceBlock']]['Order']]) for g in groups]
        save('complete-contact-map-exact.json',dict(Schema='SU3-L10-full-canonical-contraction-v1',Groups=packed,NewVertexGauges=newproof,Blocks=353,Rows=4963,
            CoefficientOrder=['1','sqrt2','i','i sqrt2'],Hbar='1/3',Convention='C(M)=sum w (conj(Dpsi) M Dpsi^T + i conj(DX) M DP^T - i conj(DP) M DX^T); Mquantum=exp(C/6) Mleading',
            PositiveRowGaugeSHA256=gr['OutputSHA256'],DerivativeIndexSHA256=er['IndexSHA256'],Sources=cfg['Sources']))
        save('complete-contact-map-result.json',dict(Passed=True,Tasks=len(artifacts),Groups=len(groups),FieldRows=dict(fieldcounts),ExactCGEntries=checked,ExactDerivativeEntries=entrieschecked,
            CliffordGroupsCompared=len(matched),ExactConstantEntriesCompared=replay,ConstantContractionOrderEntries=orders,NewVertexGauges=len(newproof),
            OutputSHA256=sha(R/'complete-contact-map-exact.json'),Seconds=time.monotonic()-started,FullCanonicalContactOperator=True,CompleteLevel10Pencil=False,SDPStarted=False))
    except Exception:
        save('complete-contact-map-result.json',dict(Passed=False,Error=traceback.format_exc(),Groups=len(maps),ExactCGEntries=checked));raise
if __name__=='__main__':main()
