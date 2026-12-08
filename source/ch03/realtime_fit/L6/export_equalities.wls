root=DirectoryName[$InputFileName];
level=ToExpression[Environment["BFSS_LEVEL"]];
stem="ungauged-bfss-level"<>ToString[level]<>"-x2-0p4117468457181111";
data=Get[FileNameJoin[{root,stem<>"-all-irrep-eeb-primal.wl"}]];
vars=data["StaticPrimalVariables"];
ca=CoefficientArrays[data["StaticEqualityExpressions"],vars];
If[Length[ca]=!=2,Quit[2]];
a=N[ca[[2]],MachinePrecision]; b=-N[Normal[ca[[1]]],MachinePrecision];
Export[FileNameJoin[{root,"equalities-L"<>ToString[level]<>".json"}],
 <|"shape"->Dimensions[a],"positions"->a["NonzeroPositions"],"values"->a["NonzeroValues"],"b"->b|>,"RawJSON"];
Print["EXPORTED ",Dimensions[a]," nnz ",Length[a["NonzeroValues"]]];
Quit[];
