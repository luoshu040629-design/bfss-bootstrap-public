(* Align freshly generated exact tensors to the retained convention by
   signed permutations only. This changes no invariant subspace. *)
$HistoryLength=0;$MaxExtraPrecision=10000;
taskRoot=DirectoryName[$InputFileName];root=taskRoot<>"/full-exact-20261019";
Get[Nest[DirectoryName,DirectoryName[$InputFileName],3]<>"/source/common/static_wolfram/BFSSGroundStateBootstrap.wl"];
paths=FileNames["inv-*.wxf",root<>"/tensors"];
records={};transforms=<||>;
Do[
 prior="D:/CodexRuns/bfss-energy-20261008/precise-tensors/"<>FileNameTake[path];
 If[!FileExistsQ[prior],prior="D:/CodexRuns/bfss-energy-eeb-fullspace-20261017/precise-tensors/"<>FileNameTake[path]];
 If[!FileExistsQ[prior],Print["NO_PRIOR ",FileNameTake[path]];Continue[]];
 a=Import[path,"WXF"];b=Import[prior,"WXF"];dims=Dimensions[a];
 If[dims=!=Dimensions[b],Print["DIMENSION_MISMATCH"];Quit[60]];
 ar=ArrayReshape[a,{First[dims],Times@@Rest[dims]}];br=ArrayReshape[b,Dimensions[ar]];
 perm={};signs={};errors={};
 Do[target=br[[q]];pos=First@First@target["NonzeroPositions"];
  candidates=Reap[Do[Do[
   If[Abs[N[phase ar[[j,pos]]-target[[pos]],30]]>10^-60,Continue[]];
   diff=N[phase ar[[j]],80]-target;err=Max[0,Abs[diff["NonzeroValues"]]];
   If[NumberQ[err]&&err<10^-60,Sow[{j,phase,err}]],{phase,{1,-1,I,-I}}],{j,First[dims]}]][[2]];
  If[Length[candidates]!=1||Length[First[candidates]]!=1,Print["BASIS_NOT_SIGNED_PERMUTATION ",FileNameTake[path]," ",q];Quit[61]];
  hit=First@First[candidates];AppendTo[perm,hit[[1]]];AppendTo[signs,hit[[2]]];AppendTo[errors,hit[[3]]],{q,First[dims]}];
 If[Sort[perm]=!=Range[First[dims]],Quit[62]];
 AssociateTo[transforms,FileBaseName[path]-><|"Permutation"->perm,"Phases"->signs|>];
 AppendTo[records,<|"Tensor"->FileNameTake[path],"SignedPermutation"->True,"Permutation"->perm,"Phases"->(ToString[#,InputForm]&/@signs),"MaximumRegressionError"->N[Max[errors],16]|>];
 Print["ALIGNED ",FileNameTake[path]," ",InputForm[perm]," ",InputForm[signs]],{path,paths}];
Export[root<>"/basis-alignment.wxf",transforms,"WXF"];
Export[root<>"/basis-alignment.json",<|"Passed"->True,"Scope"->"Generated tensor convention audit; exact signed permutations only","Tensors"->records|>,"RawJSON"];Quit[];
