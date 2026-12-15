"""Coefficient access to CG(right x Q -> left) spinor multipliers.

This uses the physical adjoint and the stored positive Hermitian metric,
matching high_ward_generator_input_canary. It evaluates all multiplicity
rows together and does not expand the multiplier polynomial.
"""
import json
from functools import lru_cache
try:
    from .high_ward_coefficient_oracle import partitions
except ImportError:
    from high_ward_coefficient_oracle import partitions


class SourceOracle:
    def __init__(self,oracle,channel,vertices=None,selected_pairs=None):
        self.O=oracle;self.Q=oracle.Q;self.W=oracle.W;self.sym=oracle.sym
        self.channel=channel;self.left=channel['LeftSector'];self.right=channel['RightSector']
        self.selected_pairs=None if selected_pairs is None else frozenset(selected_pairs)
        self.left_rows=None if self.selected_pairs is None else tuple(sorted({p[0] for p in self.selected_pairs}))
        self.right_rows=None if self.selected_pairs is None else tuple(sorted({p[1] for p in self.selected_pairs}))
        self.relabel=channel.get('LeftSpeciesRelabel')
        if self.relabel not in (None,{'X':'P'}):
            raise ValueError('Unsupported species relabel')
        def metadata(sid):
            return {'Grade':[0,0,0],'PBWRows':1,
                    'OutputComponentMetricFactors':{'Color':[1],'Spin':[1]}} if sid=='vacuum' else self.sym.sector(sid)
        self.lmeta=metadata(self.left);self.rmeta=metadata(self.right)
        self.left_grade=tuple(self.lmeta['Grade'])
        if self.relabel:
            assert self.left_grade==(4,0,0)
            self.left_grade=(0,4,0)
        self.grade=tuple(a+b for a,b in zip(self.left_grade,self.rmeta['Grade']))
        assert channel['LeftColor']==channel['RightColor']
        self.vertices={} if vertices is None else dict(vertices)
        required=('spin',tuple(channel['RightSpin']),(0,0,0,1),tuple(channel['LeftSpin']))
        self.reverse_vertex=None
        available=getattr(self.sym,'_audited_available_vertices',None)
        force=bool(channel.get('ForceReverseIntertwiner'))
        reverse=('spin',tuple(channel['LeftSpin']),(0,0,0,1),tuple(channel['RightSpin']))
        if force or (available is not None and self.vertices.get(required) not in available):
            try:from .high_ward_dual_source_cg import enabled
            except ImportError:from high_ward_dual_source_cg import enabled
            if self.vertices.get(reverse) in (available or set()) and (force or enabled()):
                self.reverse_vertex=self.vertices[reverse];return
        if required in self.vertices and not force:
            return
        for name in ['fusion-plan.json','ward-fusion-plan.json','all-derivative-plan.json','full-ward-exception-fusion-plan.json']:
            p=oracle.root/name
            if p.is_file():
                for v in json.loads(p.read_text()).get('Vertices',[]):
                    self.vertices.setdefault((v['Group'],tuple(v['A']),tuple(v['B']),tuple(v['C'])),v['ID'])

    @lru_cache(maxsize=20000)
    def coupling(self,left_index,alpha):
        if self.reverse_vertex is not None:
            try:from .high_ward_dual_source_cg import reverse_coupling
            except ImportError:from high_ward_dual_source_cg import reverse_coupling
            return reverse_coupling(self,left_index,alpha)
        rs=tuple(self.channel['RightSpin']);ls=tuple(self.channel['LeftSpin'])
        if rs==(0,0,0,0):
            assert ls==(0,0,0,1)
            return ((0,self.Q.ONE),) if left_index==alpha else ()
        key=('spin',rs,(0,0,0,1),ls)
        if key not in self.vertices:
            raise ValueError('Missing source vertex; an audited overlay is required')
        return tuple((ri,q) for ri,a,q in self.sym.vertex_component(self.vertices[key],1,left_index) if a==alpha)

    def vector(self,sid,ci,si,mon,dagger=False,relabel=False,rows=None):
        if relabel:
            if mon[0] or mon[2]:return ()
            mon=(mon[1],(),())
        factor=self.Q.ONE
        if dagger:mon,factor=self.O.dagger_preimage(mon)
        vector=self.O.component(sid,ci,si,mon) if rows is None else self.O.component_rows(sid,ci,si,mon,rows)
        if dagger:return tuple((row,self.Q.mul(factor,self.Q.conj(q))) for row,q in vector)
        return vector

    @lru_cache(maxsize=150000)
    def coefficients(self,alpha,mon):
        if tuple(map(len,mon))!=self.grade:return ()
        metric=self.lmeta['OutputComponentMetricFactors'];out={}
        for lm,rm,sign in partitions(mon,self.left_grade):
            weight=tuple(-i for i in self.O.weight(lm))
            colors=self.O.weight_indices('color',tuple(self.channel['LeftColor']),weight[:2])
            spins=self.O.weight_indices('spin',tuple(self.channel['LeftSpin']),weight[2:])
            for li in spins:
                for ri,c in self.coupling(li,alpha):
                    for ci in colors:
                        left=self.vector(self.left,ci,li,lm,dagger=True,relabel=bool(self.relabel),rows=self.left_rows)
                        if not left:continue
                        right=self.vector(self.right,ci,ri,rm,rows=self.right_rows)
                        factor=self.Q.scale(c,sign*metric['Color'][ci]*metric['Spin'][li])
                        for lr,a in left:
                            for rr,b in right:
                                key=(lr,rr)
                                if self.selected_pairs is not None and key not in self.selected_pairs:continue
                                q=self.Q.mul(factor,self.Q.mul(a,b))
                                value=self.Q.add(out.get(key,self.Q.ZERO),q)
                                if any(value):out[key]=value
                                else:out.pop(key,None)
        return tuple(sorted(out.items()))

    def bracket_coefficient(self,generators,output,reverse):
        result={}
        for alpha,generator in enumerate(generators):
            functional=reverse(generator,output,self.grade,self.W)
            for mon,q in functional.items():
                for key,a in self.coefficients(alpha,mon):
                    value=self.Q.add(result.get(key,self.Q.ZERO),self.Q.mul(q,a))
                    if any(value):result[key]=value
                    else:result.pop(key,None)
        return result
