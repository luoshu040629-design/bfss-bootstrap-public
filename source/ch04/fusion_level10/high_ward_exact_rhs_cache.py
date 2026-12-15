"""One exact native RHS sweep, reused by every CRT prime and full replay.

Cached data are exact four-part coefficients, never finite-field guesses.
All original columns and holdout probes retain the original audit contract.
"""
import hashlib,json,sqlite3
from pathlib import Path

class ExactRHSDiskCache:
 def __init__(self,path,identity):
  self.path=Path(path);self.path.parent.mkdir(parents=True,exist_ok=True)
  self.db=sqlite3.connect(str(self.path));self.db.execute('PRAGMA journal_mode=WAL');self.db.execute('PRAGMA synchronous=FULL')
  self.db.execute('CREATE TABLE IF NOT EXISTS metadata (id INTEGER PRIMARY KEY, identity TEXT NOT NULL)')
  self.db.execute('CREATE TABLE IF NOT EXISTS probes (monomial TEXT PRIMARY KEY, coefficients TEXT NOT NULL, sha256 TEXT NOT NULL)')
  text=json.dumps(identity,sort_keys=True,separators=(',',':'));old=self.db.execute('SELECT identity FROM metadata WHERE id=1').fetchone()
  if old is None:self.db.execute('INSERT INTO metadata VALUES (1,?)',(text,));self.db.commit()
  elif old[0]!=text:
   self.db.close();raise AssertionError('Exact RHS cache belongs to another immutable source/target selection')
  self.identity_hash=hashlib.sha256(text.encode()).hexdigest()
 @staticmethod
 def key(mon):return json.dumps(mon,separators=(',',':'))
 def get(self,mon,Q):
  row=self.db.execute('SELECT coefficients,sha256 FROM probes WHERE monomial=?',(self.key(mon),)).fetchone()
  if row is None:return None
  text,digest=row;assert hashlib.sha256(text.encode()).hexdigest()==digest,'Incomplete exact RHS cache record'
  return [Q.parse(q) for q in json.loads(text)]
 def put(self,mon,values):
  text=json.dumps([[str(x) for x in q] for q in values],separators=(',',':'));digest=hashlib.sha256(text.encode()).hexdigest()
  self.db.execute('INSERT OR IGNORE INTO probes VALUES (?,?,?)',(self.key(mon),text,digest));self.db.commit()
  old=self.db.execute('SELECT sha256 FROM probes WHERE monomial=?',(self.key(mon),)).fetchone();assert old[0]==digest,'A retained exact probe changed'
 def close(self):self.db.close()

class ExactRHSReuse:
 def __init__(self,function,states,workers,progress,known_exact=None):
  self.function=function;self.states=states;self.workers=workers;self.progress=progress;self.values=dict(known_exact or {});self.ready=False;self.proof={}
  self.targets=list(dict.fromkeys(m for s in states for m in s['Probes']+s['Extra']))
  identity=dict(Algorithm='native-Q4-all-original-RHS-v1',Sources=function.selected,Grade=function.grade,Targets=self.targets,
   TargetProofs=[s.get('Proof') for s in states],ProbeLookupEnabled=getattr(function,'probe_lookup',False),TypedFrozenCoefficients=getattr(function,'typed_coefficients',False),SourceSHA256=getattr(function,'rhs_cache_source_identity',{}))
  self.identity=identity
 def ensure(self):
  if self.ready:return self.values
  import os,time
  try:
   from .high_ward_modular_boundary_batch import parallel_values
   from .high_ward_modular_left import ModularBoundaryFactory
   from .high_ward_native_q4 import regression
  except ImportError:
   from high_ward_modular_boundary_batch import parallel_values
   from high_ward_modular_left import ModularBoundaryFactory
   from high_ward_native_q4 import regression
  started=time.monotonic();Q=self.function.Q;native,native_proof=regression(Q);cache=None;loaded=0
  root=os.environ.get('WARD_OUTPUT_ROOT')
  if root:
   cache=ExactRHSDiskCache(Path(root)/'exact-rhs-cache.sqlite3',self.identity)
   for mon in self.targets:
    if mon in self.values:continue
    old=cache.get(mon,Q)
    if old is not None:self.values[mon]=old;loaded+=1
  missing=[m for m in self.targets if m not in self.values]
  try:
   if missing:
    current=ModularBoundaryFactory(self.function)(native)
    def retain(mon,row):
     if cache:cache.put(mon,row)
    found=parallel_values(current,missing,self.workers,self.progress,'exact-native-RHS-once-for-all-CRT-primes',on_result=retain)
    for mon,row in found.items():self.values[mon]=[Q.parse([str(x) for x in q]) for q in row]
    current.O.clear()
   assert all(len(self.values[m])==len(self.function.selected) for m in self.targets)
   self.proof=dict(Enabled=True,ExactNativeRHSComputedOnce=True,AllOriginalSourcesAndHoldoutsRetained=True,
    CoefficientProbes=len(self.targets),NewCoefficientProbes=len(missing),ResumedCoefficientProbes=loaded,
    NativeArithmeticProof=native_proof,ExactRHSSweepSeconds=time.monotonic()-started,
    DiskCacheIdentitySHA256=cache.identity_hash if cache else None,DiskCachePath=str(cache.path) if cache else None,
    CoefficientsAreExact=True,RandomizedAuditUsed=False,AllOriginalExactProjectionEquationsStillRequired=True)
   self.serial_values={mon:[tuple(str(x) for x in q) for q in row] for mon,row in self.values.items()}
   self.proof['ModularEmbeddingUsesCanonicalStringKeys']=True
   self.ready=True;return self.values
  finally:
   if cache:cache.close()
 def modular(self,field,selected=None):
  values=self.ensure();indices=range(len(self.function.selected)) if selected is None else selected
  serialized=getattr(self,'serial_values',values)
  return [[[field.parse(serialized[mon][i]) for mon in state['Probes']] for i in indices] for state in self.states]
 def exact(self):
  values=self.ensure();return [[[values[mon][i] for mon in state['Probes']] for i in range(len(self.function.selected))] for state in self.states]
