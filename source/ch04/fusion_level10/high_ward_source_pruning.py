"""Admit source pruning only with a full-rank minor and lower-source closure."""
try:from .high_ward_gram_scope import star_product_grades
except ImportError:from high_ward_gram_scope import star_product_grades
def admission(left,right,rank,dimension,lower_ward_span_certified=False):
 grade=tuple(a+b for a,b in zip(left,right));weight=lambda g:2*g[0]+4*g[1]+3*g[2]
 grades=star_product_grades(left,right);top=weight(grade)
 assert all((top-weight(g))%6==0 for g in grades)
 lower=sorted(g for g in grades if weight(g)<top);contacts=bool(lower)
 complete=rank==dimension
 allowed=complete and (not contacts or lower_ward_span_certified)
 return dict(Passed=True,Grade=grade,TopWeight=top,LowerContactGrades=lower,
   MaximumLowerWeight=max(map(weight,lower),default=None),ContactsStrictlyAbsent=not contacts,
   ModularRank=rank,CharacterUpperBound=dimension,CompleteLeadingSourceBasis=complete,
   LowerWardSpanCertified=lower_ward_span_certified,SourcePruningCertified=allowed,
   UnselectedSourcesMayBeSkipped=allowed,ConjugatePruningCertified=False,
   Reason=('full source basis and strictly no star contacts' if allowed and not contacts else
           'full source basis and certified lower Ward span' if allowed else
           'more independent coefficient probes or source columns required' if not complete else
           'lower-contact Ward span must be certified or explicitly retained'))
