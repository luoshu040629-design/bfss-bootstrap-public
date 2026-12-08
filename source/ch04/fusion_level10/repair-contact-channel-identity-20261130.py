"""Unify primitive derivatives with exactly identical trivial-prefix CG channels.

Keep all source artifacts immutable. Check every CG component in the same
positive gauge, preserve all derivative coefficients, and replay the four
independently evaluated primitive Ward identities before releasing a new map.
"""
import copy,datetime,hashlib,importlib.util,json,os,time,traceback
from fractions import Fraction
from pathlib import Path
R=Path(__file__).resolve().parent;D=R/'full-generation-20261130';P=D/'global-Ward';started=time.monotonic()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def module(n,p):
 s=importlib.util.spec_from_file_location(n,R/p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
def save(p,d):
 t=p.with_name(p.name+'.%d.tmp'%os.getpid());t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def report(stage,**kw):save(P/'contact-channel-progress.json',dict(Stage=stage,Time=datetime.datetime.now().isoformat(),Seconds=time.monotonic()-started,JobID=os.environ.get('SLURM_JOB_ID'),**kw))
try:
 cfg=read(D/'global-Ward-contact-channel-config.json')
 for n,h in cfg['Sources'].items():assert sha(R/n)==h,n
 T=module('contacts','complete-contact-map.py');Q=T.Q;G=T.G
 rec=read(R/'complete-contact-map-result.json');assert rec['Passed'] and sha(R/'complete-contact-map-exact.json')==rec['OutputSHA256'];old=read(R/'complete-contact-map-exact.json');data=copy.deepcopy(old);groups=data['Groups'];blocks=read(R/'gram-contraction-plan.json')['Blocks'];gauge=read(R/'exact-radical-gauge.json');profiles={(x['Group'],tuple(x['Irrep'])):x['SquareClasses'] for x in gauge['RepresentationComponentProfiles']};chi={(x['ID'],x['Multiplicity']):x['SquareClass'] for x in gauge['LocalVertexProfiles']}
 for x in old['NewVertexGauges']:chi[x['ID'],x['Multiplicity']]=x['SquareClass']
 vertices={v['ID']:v for v in read(R/'fusion-plan.json')['Vertices']+read(R/'all-derivative-plan.json')['MissingVertices']};proof=[]
 primitive=[g for g in groups if g['ColorVertex']=='primitive'];assert len(primitive)==2
 for g in primitive:
  source=blocks[g['SourceBlock']];target=blocks[g['TargetBlock']];assert source['Color']==[0,0] and source['Spin']==[0,0,0,0]
  partners=[h for h in groups if h['TargetBlock']==g['TargetBlock'] and h['SourceBlock']==g['SourceBlock'] and h['ColorVertex']!='primitive'];assert len(partners)==1;h=partners[0];assert h['Weight']==g['Weight']=='1';componentchecks=0;vproof=[]
  for group,tag in [('color','Color'),('spin','Spin')]:
   key=h[tag+'Vertex'];mu=h[tag+'Multiplicity'];v=vertices[key];assert v['A']==source[tag] and v['B']==target[tag] and v['C']==target[tag] and mu==1
   packet,_=T.P.packet('vertex',key);ha,hb,hc=[profiles[group,tuple(v[k])] for k in ('A','B','C')];assert len(ha)==1;arr=packet['Arrays'][str(mu)];assert arr['Shape']==[len(hc),1,len(hb)] and len(hc)==len(hb);actual={}
   for (i,j,k),catalog in arr['Entries']:
    q=Q.from_surd(G.convert(packet['Catalog'][catalog-1],[ha[j-1],hb[k-1]],[hc[i-1],chi[key,mu]]));actual[i-1,j-1,k-1]=q;componentchecks+=1
   assert actual=={(i,0,i):Q.ONE for i in range(len(hc))},('identity CG mismatch',key)
   vproof.append(dict(Vertex=key,EncodedSHA256=sha(R/'encoded-vertices'/(key+'.json')),EveryComponentEqualsIdentity=True,Dimension=len(hc)))
  inserted=[]
  for field,entries in g['Fields'].items():
   dest=h['Fields'].setdefault(field,[]);locations={tuple(ij) for ij,q in dest}
   for ij,q in entries:assert tuple(ij) not in locations;dest.append([ij,q]);inserted.append(dict(Field=field,Location=ij,Coefficient=q))
   dest.sort(key=lambda x:x[0])
  groups.remove(g);proof.append(dict(TargetBlock=target['ID'],SourceBlock=source['ID'],VerifiedVertices=vproof,ExactCGComponents=componentchecks,InsertedDerivativeEntries=inserted))
 report('identity-channels-merged',MergedPrimitiveGroups=len(proof))
 # Multiset equality ensures no derivative data are removed or altered.
 def derivatives(gs):return sorted((g['TargetBlock'],g['SourceBlock'],f,tuple(ij),tuple(q)) for g in gs for f,entries in g['Fields'].items() for ij,q in entries)
 assert derivatives(groups)==derivatives(old['Groups'])
 unpack=[dict(g,Fields={f:{tuple(ij):Q.parse(q) for ij,q in entries} for f,entries in g['Fields'].items()}) for g in groups]
 low=read(R/'full-low-weight-real-form.json');locations=low['OriginalEntryOrder'];bi=next(i for i,b in enumerate(blocks) if b['ID']=='block-089');checks=[];corrected={}
 for grade in [(2,0,0),(0,2,0)]:
  moment=next(g for g in low['Groups'] if tuple(g['Grade'])==grade);assert moment['RealMoments']==1;leading={}
  for k,q in zip(moment['LeadingEntryIndices'],moment['LeadingCoefficients'][0]):
   b,i,j=locations[k];z=Q.parse(q)
   if any(z):leading.setdefault(b,{})[i,j]=z
  total=copy.deepcopy(leading);term=leading
  for order in range(1,4):
   term=T.apply_exact(unpack,term);term={b:{ij:Q.scale(q,Fraction(1,6*order)) for ij,q in es.items()} for b,es in term.items()}
   for b,es in term.items():
    dest=total.setdefault(b,{})
    for ij,q in es.items():dest[ij]=Q.add(dest.get(ij,Q.ZERO),q)
  assert not T.apply_exact(unpack,term);corrected[grade]=total
  report('corrected-primitive-moment-contacts',Grade=grade)
 conflict=read(P/'conflict-block089-inputs.json');rowlookup={(r['SectorID'],r['SectorRow']):i for i,r in enumerate(blocks[bi]['Rows'])}
 for family,li,grade in [('Gauss',0,(2,0,0)),('Gauss',1,(0,2,0)),('J',0,(2,0,0)),('J',1,(0,2,0))]:
  independent=read(P/('primitive-Ward-%s-%d.json'%(family,li)));assert independent['DirectZero'] and independent['OriginalComponentsReplayed']==[[0,0],[3,4]];source=next(s for s in conflict['Sources'] if s['Path']==independent['SourcePath']);assert sha(R/source['Path'])==source['SHA256'];value=Q.ZERO
  for r in source['Metadata']['Coordinates']:
   j=rowlookup[r['SectorID'],r['SectorRow']];value=Q.add(value,Q.mul(corrected[grade].get(bi,{}).get((li,j),Q.ZERO),Q.parse(r['Coefficient'])))
  assert value==Q.ZERO,('corrected primitive Ward identity',family,li,Q.serial(value));checks.append(dict(Family=family,PrimitiveRow=li,DirectOriginalPolynomialZero=True,CorrectedGramCoefficient=Q.serial(value),OriginalCoordinate=independent['AssembledGramCoefficients'][0][0],PreviouslyIncorrectCoefficient=independent['AssembledGramCoefficients'][0][1],Passed=True))
 data.update(Schema='SU3-L10-full-canonical-contraction-v2-identity-channel',PreviousMapSHA256=rec['OutputSHA256'],IdentityChannelProof=proof,AllDerivativeEntriesPreserved=True,PrimitiveWardChecks=checks)
 path=D/'complete-contact-map-v2-exact.json';save(path,data);result=dict(Passed=True,GroupsBefore=len(old['Groups']),GroupsAfter=len(groups),MergedPrimitiveGroups=len(proof),AllDerivativeEntriesPreserved=True,ExactIdentityCGProof=proof,PrimitiveWardChecks=checks,OutputPath=str(path.relative_to(R)),OutputSHA256=sha(path),NeedsFullPencilAndWardRebuild=True,ExistingAlgebraCertificatesNotApplicableToRepairedModel=True,Seconds=time.monotonic()-started);save(P/'contact-channel-result.json',result);print(json.dumps(result))
except Exception:save(P/'contact-channel-error.json',dict(Passed=False,Error=traceback.format_exc(),Seconds=time.monotonic()-started));raise
