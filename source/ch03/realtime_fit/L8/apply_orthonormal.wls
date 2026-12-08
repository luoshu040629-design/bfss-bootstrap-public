root=DirectoryName[$InputFileName];stem="ungauged-bfss-level8-x2-0p4117468457181111";
data=Get[FileNameJoin[{root,stem<>"-complete-eeb-primal.wl"}]];vars=data["StaticPrimalVariables"];
red=Import[FileNameJoin[{root,"orthonormal-reduction-L8.json"}],"RawJSON"];
free=Table[Symbol["bfssReduced8$"<>ToString[i]],{i,red["free_count"]}];
rules=Map[Function[r,vars[[r["index"]]]->(r["constant"]+Total[r["coefficients"] free[[r["free"]]]])],red["rules"]];
mats=N[data["StaticPSDExpressions"]/.Dispatch[rules],MachinePrecision];
eqCA=CoefficientArrays[N[data["StaticEqualityExpressions"]/.Dispatch[rules],MachinePrecision],free];
res=Max[0.,Max[Abs[Flatten[Normal[#]]]]&/@eqCA];
Put[<|"Level"->8,"Beta"->2.,"Temperature"->0.5,"X2PerDirection"->0.4117468457181111,
 "Rules"->rules,"FreeVariables"->free,"ReducedPSDExpressions"->mats,"Status"->"blockwise-solved",
 "MaximumBlockResidual"->res,"OriginalCoordinateEqualityResidual"->res,
 "ReductionMethod"->"floating block SVD orthonormal coordinates with every original row replayed"|>,
 FileNameJoin[{root,stem<>"-complete-eeb-static-reduced-primal.wl"}]];
Print["ORTHONORMAL_APPLIED free=",Length[free]," original map residual=",res];Quit[];
