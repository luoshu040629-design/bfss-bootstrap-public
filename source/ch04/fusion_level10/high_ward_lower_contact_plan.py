"""Complete low-source Ward span needed by d=19 product-source pruning."""
try:
 from .high_ward_multiplier_plan import channels
 from .high_ward_gram_scope import star_product_grades
 from .ward_scope import weight
except ImportError:
 from high_ward_multiplier_plan import channels
 from high_ward_gram_scope import star_product_grades
 from ward_scope import weight

def build(manifest,upper_plan):
 by={}
 for s in manifest['Sectors']:by.setdefault(tuple(s['Grade']),[]).append(s)
 lower=set()
 for stage in upper_plan['Stages']:
  if stage['Stage']!='B-boundary-action':continue
  lower.update(g for g in star_product_grades(stage['LeftGrade'],stage['RightGrade']) if weight(g)<19 and g[2]%2)
 assert lower=={(5,0,1),(3,1,1),(1,2,1),(2,0,3),(0,1,3),(2,0,1),(0,1,1)}
 records=[]
 for grade in sorted(lower):
  options=[]
  for left in by:
   right=tuple(a-b for a,b in zip(grade,left))
   if min(right)<0 or right not in by or left[2]%2 or right[2]%2!=1 or max(weight(left),weight(right))>9:continue
   cs=channels(by[left],by[right])
   if cs:options.append((sum(c['SourceRows'] for c in cs),left,right,cs))
  assert options,('A complete cached-row split is required for every residual source grade',grade)
  count,left,right,cs=min(options,key=lambda x:(x[0],x[1],x[2]))
  records.append(dict(Stage='A-existing-Gram',Grade=list(grade),Weight=weight(grade),LeftGrade=list(left),RightGrade=list(right),Channels=cs,SpanningRowProducts=count,
    CompleteSpanReason='surjective species-wise PBW multiplication and complete covariant row sectors'))
 return dict(Passed=True,Stages=records,LowerSourceGrades=[list(g) for g in sorted(lower)],StandaloneHProduction='disabled-derived',
   IncludesAllPotentialD19ProductSourceContactGrades=True,EquationsGenerated=False,OldLowerWardSpanAssumed=False)
