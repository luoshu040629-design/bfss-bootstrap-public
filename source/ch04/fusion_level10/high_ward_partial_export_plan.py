"""Deterministic complete block coverage, balanced by input size and order."""
import hashlib,json
def owns(i,part,parts):return i%parts==part
def coordinate_hash(coords):return hashlib.sha256(json.dumps(sorted(coords),separators=(',',':')).encode()).hexdigest()
def make_groups(records,reused=(142,),shards=32):
 by_id={r['BlockIndex']:r for r in records};assert len(by_id)==len(records)
 assert all(isinstance(k,int) and k>=0 for k in by_id) and shards>0
 reused=set(reused);assert reused<=set(by_id)
 pending=[r for r in records if r['BlockIndex'] not in reused];assert pending
 groups=[[] for _ in range(min(shards,len(pending)))];loads=[0]*len(groups)
 def cost(r):
  order=r.get('Order',r.get('SolverOrder'));assert order>=1
  return r['Bytes']+10000*order*(order+1)//2
 for rec in sorted(pending,key=lambda r:(-cost(r),r['BlockIndex'])):
  i=min(range(len(groups)),key=lambda j:(loads[j],j));groups[i].append(rec['BlockIndex']);loads[i]+=cost(rec)
 flat=[i for group in groups for i in group];assert len(flat)==len(set(flat)) and set(flat)==set(by_id)-reused
 return groups,loads
