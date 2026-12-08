root=DirectoryName[$InputFileName];
level=ToExpression[Environment["BFSS_LEVEL"]];
stem="ungauged-bfss-level"<>ToString[level]<>"-x2-0p4117468457181111";
data=Get[FileNameJoin[{root,stem<>"-vector-eeb-primal.wl"}]];
vars=data["StaticPrimalVariables"];
red=Import[FileNameJoin[{root,"reduction-L"<>ToString[level]<>".json"}],"RawJSON"];
rules=Map[Function[r,vars[[r["index"]]]->(r["constant"]+Total[r["coefficients"] vars[[r["free"]]]])],red["rules"]];
free=Complement[vars,First/@rules];
mats=N[data["StaticPSDExpressions"]/.rules,MachinePrecision];
eqCA=CoefficientArrays[N[data["StaticEqualityExpressions"]/.rules,MachinePrecision],free];
res=Max[0.,Max[Abs[Flatten[Normal[#]]]]&/@eqCA];
Put[<|"Level"->level,"Beta"->2.,"Temperature"->0.5,"BetaDependentKMSIncluded"->True,
"X2PerDirection"->0.4117468457181111,"Rules"->rules,"FreeVariables"->free,"ReducedPSDExpressions"->mats,
"Status"->"blockwise-solved","MaximumBlockResidual"->res,"OriginalCoordinateEqualityResidual"->res,"ReductionMethod"->"row-scaled SVD rank and pivoted-QR affine solve"|>,
FileNameJoin[{root,stem<>"-static-reduced-primal.wl"}]];
Print["APPLIED L",level," free ",Length[free]," residual ",res," dims ",Length/@mats];
Quit[];
