plusRoot=DirectoryName[$InputFileName];baseAssembly=DirectoryName[plusRoot]<>"/largeN-level10-model-assembly-20261125-v1";
Get[baseAssembly<>"/assembly-common.wl"];Get[baseAssembly<>"/export-common.wl"];
oldNativeVariables=nativeVariables;
catalog=Import[plusRoot<>"/inventory/moment-channels.wxf","WXF"];
nativeVariables=moment[#["Word"],#["Channel"]]&/@catalog;
check[Length[nativeVariables]===73154&&Length[DeleteDuplicates[nativeVariables]]===73154&&Take[nativeVariables,61541]===oldNativeVariables,"complete extension with unchanged native10 coordinate prefix"];
coordinateIndex=AssociationThread[nativeVariables->Range[Length[nativeVariables]]];
polynomialRow[expression_]:=Module[{p,vars,rules,constant=0,monomials={},coefficients={},powers,indices,reconstructed,degree},
 p=Expand[expression/.fixedRules];check[exact[p],"exact polynomial expression"];
 vars=DeleteDuplicates[Cases[p,_BFSSGroundStateBootstrap`Private`bfssMoment,{0,Infinity}]];
 check[AllTrue[vars,KeyExistsQ[coordinateIndex,#]&],"polynomial variables belong to complete 10+ catalog"];
 check[PolynomialQ[p,vars],"polynomial in native moments"];
 rules=CoefficientRules[p,vars];
 Do[powers=First[rule];check[Total[powers]<=2&&coefficientQ[Last[rule]],"exact degree-two polynomial with symbolic x2"];
  If[Total[powers]===0,constant+=Last[rule],indices=Flatten[MapThread[ConstantArray,{Lookup[coordinateIndex,vars],powers}]];AppendTo[monomials,indices];AppendTo[coefficients,Last[rule]]],{rule,rules}];
 reconstructed=constant+Total[MapThread[#1(Times@@nativeVariables[[#2]])&,{coefficients,monomials}]];
 check[Expand[p-reconstructed]===0,"exact polynomial reconstruction without discarded products"];
 degree=Max[Append[Length/@monomials,0]];
 <|"Constant"->constant,"Monomials"->monomials,"Coefficients"->coefficients,"Degree"->degree|>
];
