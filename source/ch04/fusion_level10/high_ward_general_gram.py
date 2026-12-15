"""Exact Gram transport for arbitrary equal-color, opposite-parity row sectors.

For C: R_B x Q -> R_A, project both local Q actions into the cached
highest-weight row spaces. Actual component metrics and normalized Gram
traces supply the factors d_B/h_B(beta) and d_A. No SU(2) phase is assumed.
Only Stage-A rows of weight <=9 are admitted by this constructor.
"""
import gzip,hashlib,json,multiprocessing,os
from fractions import Fraction as F
from pathlib import Path
try:
    from .high_ward_gram_scope import action_grades,gram_bracket_grades
except ImportError:
    from high_ward_gram_scope import action_grades,gram_bracket_grades
RIGHT_STATE=None


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def highest_weight(group,rep):
    if group=='color':return tuple(rep)
    a,b,c,d=rep
    return (2*(a+b+c)+d,2*(b+c)+d,2*c+d,d)


def solve_row(row):
    engine,sector,ci,coupling,basis=RIGHT_STATE
    value={}
    for ri,alpha,c in coupling:
        poly=engine.sym.component(sector['ID'],row,ci,ri)
        engine.add(value,engine.actions[alpha].apply(poly),c)
    value=engine.W.P.clean(value)
    return row,engine.solve(basis,value)


class GramTransport:
    def __init__(self,kernel,ward,oracle,progress=lambda *a,**k:None,cache_directory=None,projection_mode='local-coefficients'):
        try:from .high_ward_row_action import RowSuperderivation
        except ImportError:from high_ward_row_action import RowSuperderivation
        self.kernel=kernel;self.root=kernel.root;self.W=ward;self.Q=oracle.Q;self.oracle=oracle;self.sym=kernel.symbols
        self.progress=progress;self.manifest=json.loads((self.root/'projection-manifest.json').read_text())
        self.sectors=self.manifest['Sectors'];self.by_id={s['ID']:s for s in self.sectors}
        self.blocks=json.loads((self.root/'gram-contraction-plan.json').read_text())['Blocks']
        self.generators=[kernel.generator('Q',0,i) for i in range(16)]
        self.actions=[RowSuperderivation(g,ward) for g in self.generators]
        self.vertices={}
        for name in ['fusion-plan.json','ward-fusion-plan.json','all-derivative-plan.json','full-ward-exception-fusion-plan.json']:
            path=self.root/name
            if path.exists():
                for v in json.loads(path.read_text()).get('Vertices',[]):
                    self.vertices[v['Group'],tuple(v['A']),tuple(v['B']),tuple(v['C'])]=v['ID']
        self.available_vertices={Path(p).stem for p in self.sym.index if 'vertices/' in p}
        self.overlay_proof=None
        for label in ['vertex-reuse-encode-v2','vertex-encode-v1']:
            folder=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))/(label+'-complete')
            if (folder/'result.json').is_file():
                try:from .high_ward_vertex_overlay import install
                except ImportError:from high_ward_vertex_overlay import install
                overlay=install(self.sym,folder);self.vertices.update(overlay['Vertices'])
                self.available_vertices.update(overlay['Vertices'].values());self.overlay_proof=overlay;break
        self.sym._audited_available_vertices=set(self.available_vertices)
        self.cache_directory=Path(cache_directory) if cache_directory is not None else None
        if self.cache_directory:self.cache_directory.mkdir(parents=True,exist_ok=True)
        self.cache_fingerprint=hashlib.sha256(json.dumps(dict(Code=sha(__file__),
            LocalProjection=sha(Path(__file__).with_name('high_ward_local_action_projection.py')),
            Q=sha(self.root/'physical-ward-coordinate-Q.json'),Gauge=sha(self.root/'rational-gauge-v2-index.json'),
            WardVertices=sha(self.root/'ward-rational-vertices-index.json'),
            Overlay=(self.overlay_proof or {}).get('IndexSHA256')),sort_keys=True).encode()).hexdigest()
        assert projection_mode in ('expanded','local-coefficients');self.projection_mode=projection_mode
        self.local_projection=None
        if projection_mode=='local-coefficients':
            try:from .high_ward_local_action_projection import LocalActionProjection
            except ImportError:from high_ward_local_action_projection import LocalActionProjection
            self.local_projection=LocalActionProjection(self)

    def cached_action(self,kind,source,other_spin,vertex,compute):
        if self.cache_directory is None:return compute()
        import fcntl
        key=dict(Kind=kind,Source=source['ID'],OtherSpin=list(other_spin),Vertex=vertex,
                 ProjectionMode=self.projection_mode,Fingerprint=self.cache_fingerprint)
        tag=hashlib.sha256(json.dumps(key,sort_keys=True).encode()).hexdigest()
        path=self.cache_directory/(tag+'.json')
        with (self.cache_directory/(tag+'.lock')).open('a') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX)
            if path.exists():
                data=json.loads(path.read_text());assert data['Key']==key and data['ExactActionIdentityCertified']
                coefficients=[[self.Q.parse(q) for q in row] for row in data['Coefficients']]
                for proof in data.get('Certificates',[]):
                    offsets=proof['TargetOffsets']
                    full=[[self.Q.parse(q) for q in row] for row in proof['FullSolution']] if 'FullSolution' in proof else coefficients
                    equations=[(row,rhs) for row,rhs in zip(proof['Matrix'],proof['RHS'])]
                    equations.extend((p['Values'],p['RHS']) for p in proof['ProbeRecords'])
                    for row,rhs in equations:
                        for i,c in enumerate(full):
                            value=self.Q.ZERO
                            for j,q in zip(offsets,row):value=self.Q.add(value,self.Q.mul(self.Q.parse(q),c[j]))
                            assert value==self.Q.parse(rhs[i]),'Cached local projection replay'
                    for small,large in proof.get('ExtractedOutputMap',[]):
                        assert all(row[small]==big[large] for row,big in zip(coefficients,full))
                self.progress('reusing-completed-reduced-action',Kind=kind,SectorID=source['ID'])
                return coefficients
            before=len(self.local_projection.proofs) if self.local_projection else 0
            result=compute();data=dict(Key=key,ExactActionIdentityCertified=True,
                AllPolynomialCoefficientsReplayed=self.projection_mode=='expanded',
                Certificates=self.local_projection.proofs[before:] if self.local_projection else [],
                Coefficients=[[self.Q.serial(q) for q in row] for row in result])
            temp=path.with_name(path.name+'.tmp');temp.write_text(json.dumps(data,separators=(',',':')));temp.replace(path)
            return result

    def add(self,out,poly,c):
        for mon,q in poly.items():self.W.P.addto(out,mon,self.Q.mul(c,q))

    def solve(self,basis,poly):
        if not basis:
            assert not poly,'Missing cached action image; do not silently discard it'
            return []
        coefficients,proof=self.kernel.legacy.S.solve_and_replay(basis,poly)
        return coefficients

    def sector(self,grade,color,spin):
        return next(s for s in self.sectors if s['Grade']==list(grade) and s['Color']==list(color) and s['Spin']==list(spin))

    def hw(self,group,rep):
        indices=self.oracle.weight_indices(group,tuple(rep),highest_weight(group,rep))
        assert len(indices)==1,('Unique highest component',group,rep,indices)
        return indices[0]

    def targets(self,source,spin):
        grades=action_grades(source['Grade'])
        return [(s,i) for s in self.sectors if tuple(s['Grade']) in grades and s['Color']==source['Color']
                and s['Spin']==list(spin) for i in range(s['ExpectedRows'])]

    def weighted_targets(self,source,desired,weight,desired_component):
        """Use complete cached weight spaces only in grades contributing to the desired Gram block."""
        grades={tuple(s['Grade']) for s,i in desired};full=[]
        dominant=sorted(map(abs,weight),reverse=True)
        for s in self.sectors:
            if tuple(s['Grade']) not in grades or s['Color']!=source['Color']:continue
            hw=highest_weight('spin',s['Spin'])
            if any(sum(dominant[:k])>sum(hw[:k]) for k in range(1,5)):continue
            for si in self.oracle.weight_indices('spin',tuple(s['Spin']),tuple(weight)):
                full.extend((s,row,si) for row in range(s['ExpectedRows']))
        positions={(s['ID'],row,si):i for i,(s,row,si) in enumerate(full)}
        selected=[positions[s['ID'],row,desired_component] for s,row in desired]
        return full,selected

    def component_action_maps(self,left,right):
        """Avoid an unavailable CG by exact weight-space decomposition and Schur projection.

        At most one invariant coupling occurs in R_B x spinor -> R_A.
        A nonzero projected local action selects that invariant component.
        If all compatible components vanish, the whole channel Ward action
        vanishes. No absent coupling is assigned zero without this check.
        """
        assert self.local_projection is not None
        ls,rs=tuple(left['Spin']),tuple(right['Spin']);ci=self.hw('color',left['Color']);ell=self.hw('spin',ls)
        lw=self.oracle.rep_weight('spin',ls,ell);lo=self.targets(left,rs);ro=self.targets(right,ls)
        options=[]
        for alpha in range(16):
            qw=self.oracle.rep_weight('spin',(0,0,0,1),alpha);rw=tuple(a-b for a,b in zip(lw,qw))
            for ri in self.oracle.weight_indices('spin',rs,rw):options.append((ri,alpha,rw))
        assert options,'A planned spinor channel has no compatible weight components'
        rhw=self.hw('spin',rs);options.sort(key=lambda t:(t[0]!=rhw,t[0],t[1]))
        def project(source,terms,desired,weight,component,dagger):
            targets,selected=self.weighted_targets(source,desired,weight,component)
            before=len(self.local_projection.proofs)
            full=self.local_projection.project(source,ci,terms,targets,None,dagger=dagger,
                membership='complete-Cartan-weight-space')
            result=[[row[j] for j in selected] for row in full]
            for proof in self.local_projection.proofs[before:]:
                proof['FullSolution']=[[self.Q.serial(q) for q in row] for row in full]
                proof['ExtractedOutputMap']=list(enumerate(selected))
                proof['OtherIrreducibleComponentsRemovedByExactSchurOrthogonality']=True
            return result
        for tested,(ri,alpha,rw) in enumerate(options,1):
            ident='component-'+hashlib.sha256(json.dumps([ls,rs,ell,ri,alpha]).encode()).hexdigest()
            lmap=self.cached_action('left',left,rs,ident,
                lambda:project(left,[(ell,alpha,self.Q.ONE)],lo,rw,ri,True))
            rmap=self.cached_action('right',right,ls,ident,
                lambda:project(right,[(ri,alpha,self.Q.ONE)],ro,lw,ell,False))
            nonzero=any(any(q) for row in lmap+rmap for q in row)
            if nonzero or tested==len(options):
                return dict(Left=lmap,Right=rmap,LeftTargets=lo,RightTargets=ro,Beta=ri,
                    LeftComponent=ell,Alpha=alpha,VertexID=ident,ComponentWard=True,
                    InvariantComponentSelectedByNonzeroAction=nonzero,
                    AllCompatibleComponentsCheckedZero=not nonzero,CompatibleComponentsTested=tested,
                    AllActionPolynomialCoefficientsReplayed=False,ExactActionIdentityCertified=True,
                    ProjectionMode='complete-Cartan-weight-space-and-Schur-projection')

    def action_maps(self,left,right,workers=1):
        from ward_scope import weight
        assert left['Color']==right['Color'] and left['Grade'][2]%2==0 and right['Grade'][2]%2==1
        assert weight(left['Grade'])<=9 and weight(right['Grade'])<=9
        ls,rs=tuple(left['Spin']),tuple(right['Spin']);ci=self.hw('color',left['Color'])
        lh=self.hw('spin',ls);beta=self.hw('spin',rs)
        vertex=self.vertices['spin',rs,(0,0,0,1),ls]
        right_coupling=self.sym.vertex_component(vertex,1,lh)
        metric=self.sym.sector(left['ID'])['OutputComponentMetricFactors']['Spin']
        # Reverse the actual CG map with the actual left component metric.
        # K_beta = sum_(ell,alpha) h_A(ell) C_(beta,alpha)^ell delta_Qalpha(A_ell^dagger).
        indices=set();bw=self.oracle.rep_weight('spin',rs,beta)
        for alpha in range(16):
            qw=self.oracle.rep_weight('spin',(0,0,0,1),alpha)
            indices.update(self.oracle.weight_indices('spin',ls,tuple(a+b for a,b in zip(bw,qw))))
        left_coupling=[]
        for li in sorted(indices):
            for ri,alpha,c in self.sym.vertex_component(vertex,1,li):
                if ri==beta:left_coupling.append((li,alpha,self.Q.scale(c,F(metric[li]))))
        lo=self.targets(left,rs);ro=self.targets(right,ls)
        def left_map():
            if self.local_projection:
                return self.local_projection.project(left,ci,left_coupling,lo,beta,dagger=True)
            lp=[self.W.dagger(self.sym.component(s['ID'],i,ci,beta)) for s,i in lo];result=[]
            for row in range(left['ExpectedRows']):
                self.progress('left-reduced-action',Row=row,Rows=left['ExpectedRows'])
                value={}
                for li,alpha,c in left_coupling:
                    poly=self.W.dagger(self.sym.component(left['ID'],row,ci,li))
                    self.add(value,self.actions[alpha].apply(poly),c)
                result.append(self.solve(lp,self.W.P.clean(value)))
            return result
        def right_map():
            if self.local_projection:
                return self.local_projection.project(right,ci,right_coupling,ro,lh)
            global RIGHT_STATE
            rp=[self.sym.component(s['ID'],i,ci,lh) for s,i in ro]
            RIGHT_STATE=self,right,ci,right_coupling,rp;result=[None]*right['ExpectedRows']
            if workers==1:
                for row,coefficients in map(solve_row,range(len(result))):
                    result[row]=coefficients;self.progress('right-reduced-action',Completed=sum(r is not None for r in result),Rows=len(result))
            else:
                with multiprocessing.get_context('fork').Pool(min(workers,len(result))) as pool:
                    for row,coefficients in pool.imap_unordered(solve_row,range(len(result)),chunksize=1):
                        result[row]=coefficients;self.progress('right-reduced-action',Completed=sum(r is not None for r in result),Rows=len(result))
            RIGHT_STATE=None
            return result
        lmap=self.cached_action('left',left,rs,vertex,left_map)
        rmap=self.cached_action('right',right,ls,vertex,right_map)
        return dict(Left=lmap,Right=rmap,LeftTargets=lo,RightTargets=ro,Beta=beta,
            VertexID=vertex,AllActionPolynomialCoefficientsReplayed=self.projection_mode=='expanded',
            ExactActionIdentityCertified=True,ProjectionMode=self.projection_mode)

    def raw_rows(self,left,right,maps):
        Q=self.Q
        def block(sector):
            return next(i for i,b in enumerate(self.blocks) if b['Color']==sector['Color'] and b['Spin']==sector['Spin'])
        ab,bb=block(left),block(right)
        def location(b,sector,row):
            return next(i for i,r in enumerate(self.blocks[b]['Rows']) if r['SectorID']==sector['ID'] and r['SectorRow']==row)
        ai=[location(ab,left,i) for i in range(left['ExpectedRows'])]
        bi=[location(bb,right,i) for i in range(right['ExpectedRows'])]
        li=[location(bb,s,i) for s,i in maps['LeftTargets']]
        ri=[location(ab,s,i) for s,i in maps['RightTargets']]
        wanted={ab:{(a,r) for a in ai for r in ri},bb:{(l,b) for l in li for b in bi}}
        path=self.root/'full-generation-20261130/contact-repair-v2/original-Gram-packets/index.json'
        index=json.loads(path.read_text());assert index['Passed'] and index['AllSourceRecordsReplayed']
        values={};proofs=[]
        for b,locations in wanted.items():
            artifact=next(r for r in index['Artifacts'] if r['BlockIndex']==b)
            source=self.root/artifact['Path'];assert sha(source)==artifact['SHA256']
            for ij in locations:values[b,ij]={}
            with gzip.open(source,'rt') as stream:
                assert json.loads(next(stream))['BlockIndex']==b
                for line in stream:
                    record=json.loads(line)
                    for i,j,c in record['Entries']:
                        if (i,j) in locations:values[b,(i,j)][record['Coordinate']]=Q.parse(c)
            proofs.append(dict(Block=b,Path=str(source),SHA256=artifact['SHA256']))
        hs=self.sym.sector(right['ID'])['OutputComponentMetricFactors']['Spin']
        lf=F(self.blocks[bb]['RepresentationDimension'],hs[maps['Beta']])
        rf=F(self.blocks[ab]['RepresentationDimension'])
        if maps.get('ComponentWard'):
            ah=self.sym.sector(left['ID'])['OutputComponentMetricFactors']['Spin']
            lf=F(1,hs[maps['Beta']]);rf=F(1,ah[maps['LeftComponent']])
        rows=[]
        for i,a in enumerate(ai):
            for j,b in enumerate(bi):
                result={}
                for k,c in enumerate(maps['Left'][i]):
                    if not any(c):continue
                    for coordinate,z in values[bb,(li[k],b)].items():
                        value=Q.add(result.get(coordinate,Q.ZERO),Q.scale(Q.mul(c,z),lf))
                        if any(value):result[coordinate]=value
                        else:result.pop(coordinate,None)
                for k,c in enumerate(maps['Right'][j]):
                    if not any(c):continue
                    for coordinate,z in values[ab,(a,ri[k])].items():
                        value=Q.add(result.get(coordinate,Q.ZERO),Q.scale(Q.mul(c,z),rf))
                        if any(value):result[coordinate]=value
                        else:result.pop(coordinate,None)
                rows.append(result)
        chart=json.loads((self.root/'full-generation-20261130/contact-repair-v2/assembled-gram-ward-index.json').read_text())
        grades={c['CoordinateOffset']+i:tuple(c['Grade']) for c in chart['Cases'] for i in range(c['RealMoments'])}
        allowed=gram_bracket_grades(left['Grade'],right['Grade'])
        assert all(grades[j] in allowed for row in rows for j in row),'Unexpected contact coordinate'
        return rows,dict(PacketProofs=proofs,LeftTraceFactor=str(lf),RightTraceFactor=str(rf),
            AllQuantumContactsIncluded=True,NoGlobalCoefficientMinorBuilt=True,
            FiniteRowAdmissionAndJointNullEliminationStillRequired=True)

    def real_rows(self,rows):
        return [[[j,[str(v) for v in q[p:p+2]]] for j,q in sorted(row.items()) if any(q[p:p+2])]
                for row in rows for p in (0,2)]
