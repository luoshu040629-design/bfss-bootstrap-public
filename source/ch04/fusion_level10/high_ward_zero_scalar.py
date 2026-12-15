"""Skip scalar target grades only with a pinned exact character certificate."""
import hashlib,json
from pathlib import Path

def certified_zero_scalar_grade(root,grade):
 root=Path(root);path=root/'common-moment-character-inventory.json'
 receipt=root/'moment-character-production-result.json'
 if not path.is_file() or not receipt.is_file():return None
 raw=path.read_bytes();digest=hashlib.sha256(raw).hexdigest();proof=json.loads(receipt.read_text())
 assert proof['Passed'] and proof['OutputSHA256']==digest,'Scalar character certificate hash mismatch'
 data=json.loads(raw);assert data['Passed'] and data['WardRelationsApplied'] is False
 matches=[row for row in data['Grades'] if row['Grade']==list(grade)]
 assert len(matches)<=1,'Ambiguous character grade'
 if not matches or matches[0]['SingletMoments']!=0:return None
 return dict(Grade=list(grade),SingletMoments=0,ExactPBWCharacter=True,
  CharacterInventoryPath=str(path),CharacterInventorySHA256=digest,
  ProductionReceiptSHA256=hashlib.sha256(receipt.read_bytes()).hexdigest(),
  NoUndefinedMomentAssignedZero=True)
