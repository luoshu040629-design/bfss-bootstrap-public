"""Durable finite-field probes, explicitly distinct from exact RHS data."""
import hashlib,json,sqlite3
from pathlib import Path
class ModularRHSCache:
 def __init__(self,path,identity,field):
  self.field=field;self.path=Path(path);self.path.parent.mkdir(parents=True,exist_ok=True);self.db=sqlite3.connect(str(self.path))
  self.db.execute('PRAGMA journal_mode=WAL');self.db.execute('PRAGMA synchronous=FULL')
  self.db.execute('CREATE TABLE IF NOT EXISTS metadata (id INTEGER PRIMARY KEY, identity TEXT NOT NULL)')
  self.db.execute('CREATE TABLE IF NOT EXISTS probes (monomial TEXT PRIMARY KEY, basis_parts TEXT NOT NULL, sha256 TEXT NOT NULL)')
  identity=dict(identity,Prime=field.p,SquareRoot2=field.root2,SquareRootMinusOne=field.imaginary,ExactCoefficientCache=False)
  text=json.dumps(identity,sort_keys=True,separators=(',',':'));old=self.db.execute('SELECT identity FROM metadata WHERE id=1').fetchone()
  if old is None:self.db.execute('INSERT INTO metadata VALUES (1,?)',(text,));self.db.commit()
  elif old[0]!=text:self.db.close();raise AssertionError('Finite-field cache identity mismatch')
  self.identity_hash=hashlib.sha256(text.encode()).hexdigest()
 @staticmethod
 def key(mon):return json.dumps(mon,separators=(',',':'))
 def get(self,mon):
  row=self.db.execute('SELECT basis_parts,sha256 FROM probes WHERE monomial=?',(self.key(mon),)).fetchone()
  if row is None:return None
  text,digest=row;assert hashlib.sha256(text.encode()).hexdigest()==digest
  return [self.field.parse(q) for q in json.loads(text)]
 def put(self,mon,values):
  # Store coefficients of 1,sqrt(2),i,i*sqrt(2), not the four evaluations.
  text=json.dumps([list(self.field.coefficients(q)) for q in values],separators=(',',':'));digest=hashlib.sha256(text.encode()).hexdigest()
  self.db.execute('INSERT OR IGNORE INTO probes VALUES (?,?,?)',(self.key(mon),text,digest));self.db.commit()
  assert self.db.execute('SELECT sha256 FROM probes WHERE monomial=?',(self.key(mon),)).fetchone()[0]==digest
 def close(self):self.db.close()
