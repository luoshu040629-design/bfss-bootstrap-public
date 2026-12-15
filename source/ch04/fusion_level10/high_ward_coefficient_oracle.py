"""Exact coefficient access to frozen PBW rows and leading Gram invariants.

This evaluates requested coefficients by reversing the frozen recursion.
It does not evaluate at floating points or expand complete high-degree rows.
All scalar products use the stored Hermitian component metric and 1/dim.
"""
import itertools,json
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction

EMPTY=((),(),())

@lru_cache(maxsize=20000)
def partitions(mon,left_grade):
    choices=[]
    for sequence,n in zip(mon,left_grade):
        parts=[]
        for selected in sorted(set(itertools.combinations(sequence,n))):
            rest=list(sequence)
            for index in selected:rest.remove(index)
            parts.append((selected,tuple(rest)))
        choices.append(parts)
    out=[]
    for packet in itertools.product(*choices):
        left=tuple(p[0] for p in packet);right=tuple(p[1] for p in packet)
        sign=(-1)**sum(a>b for a in left[2] for b in right[2])
        out.append((left,right,sign))
    return tuple(out)

class CoefficientOracle:
    def __init__(self,kernel,ward):
        self.kernel=kernel;self.sym=kernel.symbols;self.Q=kernel.legacy.S.Q
        self.W=ward;self.root=kernel.root;self.edges={};self.primitives={};self.reverse={}
        data=json.loads((self.root/'original-representations.json').read_text())
        original={x['Name']:x for x in data['Representations']}
        for rec in self.sym.primitive['PrimitiveRepresentations']:
            rows=self.sym.array_rows(self.sym.primitive,rec['Name'])
            weights=original[rec['Name']]['Weights'];out=[]
            for i in range(self.sym.primitive['Arrays'][rec['Name']]['Shape'][0]):
                ww={tuple(weights[j]) for j,q in rows[i] if any(q)}
                assert len(ww)==1
                out.append(next(iter(ww)))
            self.primitives[rec['Group'],tuple(rec['Irrep'])]=tuple(out)
        self.primitives['color',(0,0)]=((0,0),)
        self.primitives['spin',(0,0,0,0)]=((0,0,0,0),)
        # Choose an acyclic derivation of each representation's weights from
        # primitive profiles, using metadata before opening any large vertex.
        vertices=json.loads((self.root/'fusion-plan.json').read_text())['Vertices']
        known=set(self.primitives)
        while True:
            old=len(known)
            for v in vertices:
                ka,kb,kc=[(v['Group'],tuple(v[s])) for s in ['A','B','C']]
                if kc not in known and ka in known and kb in known:
                    self.edges[kc]=(v['ID'],ka,kb);known.add(kc)
            if len(known)==old:break
        assert all((v['Group'],tuple(v['C'])) in known for v in vertices)
        for field in ['X','P','psi']:
            rev=defaultdict(list)
            for ci in range(8):
                for si in range(16 if field=='psi' else 9):
                    for index,q in self.sym.primitive_terms(field,ci,si):
                        rev[index].append((ci,si,q))
                        mon=list(EMPTY);mon[['X','P','psi'].index(field)]=(index,)
                        cw=self.rep_weight('color',(1,1),ci)
                        sw=self.rep_weight('spin',(0,0,0,1) if field=='psi' else (1,0,0,0),si)
                        assert self.weight(tuple(mon))==cw+sw,'Primitive Cartan conventions differ'
            self.reverse[field]=rev

    @lru_cache(maxsize=30000)
    def rep_weight(self,group,rep,index):
        key=group,rep
        if key in self.primitives:return self.primitives[key][index]
        vertex,ka,kb=self.edges[key]
        entries=self.sym.vertex_component(vertex,1,index)
        assert entries,('Empty component of complete frozen intertwiner',key,index)
        a,b,q=entries[0]
        return tuple(x+y for x,y in zip(self.rep_weight(*ka,a),self.rep_weight(*kb,b)))

    @lru_cache(maxsize=2000)
    def weight_indices(self,group,rep,weight):
        if (group,rep) in self.primitives:n=len(self.primitives[group,rep])
        else:n=self.sym.vertex(self.edges[group,rep][0])['Dimensions'][0]
        return tuple(i for i in range(n) if self.rep_weight(group,rep,i)==weight)

    @lru_cache(maxsize=250000)
    def weight(self,mon):return self.W.B.weight_of(mon)

    @lru_cache(maxsize=10000)
    def columns(self,sid,array):
        rows=self.sym.array_rows(self.sym.sector(sid),array);cols=defaultdict(list)
        for row,entries in rows.items():
            for previous,q in entries:cols[previous].append((row,q))
        return dict(cols)

    @lru_cache(maxsize=150000)
    def prefix_components(self,sid,record_index,ci,si,physical):
        d=self.sym.sector(sid);rec=d['Records'][record_index]
        field='psi' if d['Grade'][2] else 'P' if d['Grade'][1] else 'X'
        cc=defaultdict(list);ss=defaultdict(list)
        for pc,ec,q in self.sym.vertex_component(rec['ColorVertexID'],rec['ColorMultiplicity'],ci):cc[ec].append((pc,q))
        for ps,es,q in self.sym.vertex_component(rec['SpinVertexID'],rec['SpinMultiplicity'],si):ss[es].append((ps,q))
        out=defaultdict(lambda:self.Q.ZERO)
        for ec,es,q in self.reverse[field].get(physical,[]):
            for pc,c in cc[ec]:
                for ps,s in ss[es]:
                    key=pc,ps;out[key]=self.Q.add(out[key],self.Q.mul(q,self.Q.mul(c,s)))
        return tuple((pc,ps,q) for (pc,ps),q in out.items() if any(q))

    @lru_cache(maxsize=150000)
    def component(self,sid,ci,si,mon):
        if sid=='vacuum':return ((0,self.Q.ONE),) if mon==EMPTY and ci==si==0 else ()
        d=self.sym.sector(sid)
        if list(map(len,mon))!=d['Grade']:return ()
        expected=self.rep_weight('color',tuple(d['Color']),ci)+self.rep_weight('spin',tuple(d['Spin']),si)
        if self.weight(mon)!=expected:return ()
        if d['BaseField'] is not None:
            group=['X','P','psi'].index(d['BaseField']);index=mon[group][0]
            q=self.Q.ZERO
            for i,z in self.sym.primitive_terms(d['BaseField'],ci,si):
                if i==index:q=self.Q.add(q,z)
            return ((0,q),) if any(q) else ()
        group=2 if d['Grade'][2] else 1 if d['Grade'][1] else 0
        out={}
        for ri,rec in enumerate(d['Records']):
            cols=self.columns(sid,rec['CoefficientArray'])
            for physical in set(mon[group]):
                previous=list(mon);seq=list(mon[group]);seq.remove(physical);previous[group]=tuple(seq)
                sign=(-1)**sum(i>physical for i in seq) if group==2 else 1
                for pc,ps,factor in self.prefix_components(sid,ri,ci,si,physical):
                    prev=self.component(rec['PrefixSectorID'],pc,ps,tuple(previous))
                    for pr,q in prev:
                        value=self.Q.scale(self.Q.mul(factor,q),sign)
                        for row,a in cols.get(pr,[]):
                            z=self.Q.add(out.get(row,self.Q.ZERO),self.Q.mul(a,value))
                            if any(z):out[row]=z
                            else:out.pop(row,None)
        return tuple(sorted(out.items()))

    @lru_cache(maxsize=100000)
    def dagger_preimage(self,mon):
        first=self.W.dagger({mon:self.Q.ONE});assert len(first)==1
        preimage=next(iter(first));second=self.W.dagger({preimage:self.Q.ONE})
        assert set(second)=={mon}
        return preimage,second[mon]

    def coefficient(self,sid,row,ci,si,mon,dagger=False):
        factor=self.Q.ONE
        if dagger:mon,factor=self.dagger_preimage(mon)
        q=dict(self.component(sid,ci,si,mon)).get(row,self.Q.ZERO)
        return self.Q.mul(factor,self.Q.conj(q)) if dagger else q

    def leading_entry(self,block,left,right,mon):
        if any(self.weight(mon)):return self.Q.ZERO
        if tuple(a+b for a,b in zip(left['Grade'],right['Grade']))!=tuple(map(len,mon)):return self.Q.ZERO
        if left['SectorID']=='vacuum' and right['SectorID']=='vacuum':return self.Q.ONE if mon==EMPTY else self.Q.ZERO
        sid=right['SectorID'] if left['SectorID']=='vacuum' else left['SectorID']
        metric=self.sym.sector(sid)['OutputComponentMetricFactors'];out=self.Q.ZERO
        for lm,rm,sign in partitions(mon,tuple(left['Grade'])):
            weight=tuple(-i for i in self.weight(lm))
            cc=self.weight_indices('color',tuple(block['Color']),weight[:2])
            ss=self.weight_indices('spin',tuple(block['Spin']),weight[2:])
            for ci in cc:
                for si in ss:
                    a=self.coefficient(left['SectorID'],left['SectorRow'],ci,si,lm,dagger=True)
                    if not any(a):continue
                    b=self.coefficient(right['SectorID'],right['SectorRow'],ci,si,rm)
                    scale=Fraction(sign*metric['Color'][ci]*metric['Spin'][si],block['RepresentationDimension'])
                    out=self.Q.add(out,self.Q.scale(self.Q.mul(a,b),scale))
        return out
