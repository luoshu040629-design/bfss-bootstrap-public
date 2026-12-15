import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent/'local-pydeps'))
from flint import fmpq as F,fmpq_mat as M
from high_ward_gram_entry_chart_v1 import build,forward,backward,inverse_transpose,dyadic_upper_power,transform_rows
from high_ward_dual_repair_math_v1 import add,mul

def main():
 # B=[[1,4 sqrt(2)],[3 sqrt(2),5]] includes the symmetric trace factor2.
 support=[dict(I=0,J=1,Coefficients=[[1,['1/2','0']],[2,['0','2']]]),dict(I=0,J=0,Coefficients=[[1,['0','3']],[2,['5','0']]])]
 c=build(support,F,M);x=[(F(7,3),F(2,5)),(F(-9,11),F(1,13))];y=forward(c,x,F,M)
 assert y==[add(x[0],mul((F(0),F(4)),x[1])),add(mul((F(0),F(3)),x[0]),mul((F(5),F(0)),x[1]))]
 assert backward(c,y,F,M)==x
 rho=[(F(3,7),F(1,2)),(F(5,8),F(-2,3))];new=inverse_transpose(c,rho,F,M)
 dot=lambda a,b:(sum((mul(u,v)[0] for u,v in zip(a,b)),F(0)),sum((mul(u,v)[1] for u,v in zip(a,b)),F(0)))
 assert dot(rho,x)==dot(new,y)
 rows=[{0:(F(1,3),F(-2,7)),1:(F(3,5),F(2,11)),2:(F(-4,9),F(1,17))},{2:(F(1),F(0))},{}]
 anchor=[(F(4),F(-1,3)),(F(-5),F(2,7))];powers=[3,-5];converted=transform_rows(c,rows,anchor,powers,F,M)
 z=[(F(-1,19),F(2,13)),(F(3,23),F(4,29))]
 physical=[add(a,b) for a,b in zip(anchor,backward(c,[(a*F(2)**p,b*F(2)**p) for (a,b),p in zip(z,powers)],F,M))]
 def evaluate(row,values):
  value=row.get(0,(F(0),F(0)))
  for k,q in row.items():
   if k:value=add(value,mul(q,values[k-1]))
  return value
 assert all(evaluate(row,physical)==evaluate(newrow,z) for row,newrow in zip(rows,converted))
 for value in [(F(0),F(0)),(F(1,16),F(0)),(F(-5),F(2,3)),(F(2)**100,F(0))]:
  p=dyadic_upper_power(value,F);assert F(2)**p>=abs(value[0])+2*abs(value[1])
 try:build([support[0],support[0]],F,M)
 except (ZeroDivisionError,ValueError):pass
 else:raise AssertionError('Singular chart accepted')
 print('Gram chart: exact mixed-radical inverse, symmetric factors, adjoint pairing, dyadic scales and singular rejection passed')
if __name__=='__main__':main()
