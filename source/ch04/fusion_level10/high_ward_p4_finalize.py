"""Resume the streaming writer from preserved, fully audited exact buckets."""
import hashlib,json,os
from pathlib import Path
import high_ward_audit_inplace as A

def main():
 marker=A.read(A.H/'p4-audit16-v3-submission.json')
 assert A.OWN==Path(marker['OutputRoot'])
 audited_code=Path(marker['Source'])/'high_ward_audit_inplace.py'
 oldrun=A.sha(audited_code)+':17331436'
 previous=A.read(A.OWN/'safe-to-finalize.json')
 assert previous['Run']==oldrun and previous['Stage']=='ready'
 summed=[A.read(A.OWN/('summed-%02d.json'%i)) for i in range(A.N)]
 assert summed==previous['VerifiedSummationReceipts']
 proofs=[A.read(A.OWN/('validated-%02d.json'%i)) for i in range(A.N)]
 assert all(d['Run']==oldrun and d['Passed'] and d['CompletedRoots']==6 and
            d['AllRaisingResidualsExactlyZero'] for d in proofs)
 assert sum(d['CartanWeightChecks'] for d in proofs)==sum(d['File']['Terms'] for d in summed)
 for d in summed:
  assert d['Passed'] and A.sha(Path(d['File']['Path']))==d['File']['SHA256']
 original=A.read(A.H/'p4-parallel-submission-v2.json')
 target=Path(original['OutputRoot']);manifest=A.read(target/'manifest.json')
 assert A.sha(Path(original['Source'])/'high_ward_p4_parallel.py')==manifest['InputHashes']['Code']
 previous=dict(previous,ResumedCompletedInvarianceAudit=True,AuditedCodeSHA256=A.sha(audited_code),
               ResumeCodeSHA256=A.sha(Path(__file__)),NoAlgebraicCheckSkipped=True)
 A.finalize(target,manifest,summed,proofs,previous)
if __name__=='__main__':main()
