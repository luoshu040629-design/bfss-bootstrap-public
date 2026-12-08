(* Exact polynomials in the prescribed radius and inverse temperature.
   Each term is {radiusPower,betaPower,squarefreeRadicand,numerator,denominator}. *)
encodeParametric[c_]:=encodeParametric[c]=Module[{rules},
 check[PolynomialQ[c,{assemblyX2,thermalBeta}],"polynomial dependence on prescribed parameters",c];
 rules=CoefficientRules[Expand[c],{assemblyX2,thermalBeta}];
 Flatten[Map[Function[rule,Map[Join[First[rule],#]&,encodeRadical[Last[rule]]]],rules],1]];
parametricJSONRow[r_,meta_:<||>]:=Join[meta,<|"Indices"->r["Indices"],
 "Coefficients"->(encodeParametric/@r["Coefficients"]),"Constant"->encodeParametric[r["Constant"]]|>];
