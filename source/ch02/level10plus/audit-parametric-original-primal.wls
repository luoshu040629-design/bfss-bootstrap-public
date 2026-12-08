$HistoryLength=0;$MaxExtraThreads=0;
Get[DirectoryName[$InputFileName]<>"/next-common.wl"];
rank=ToExpression[Environment["SLURM_ARRAY_TASK_ID"]];case=Environment["BFSS_AUDIT_CASE"];attempt=Environment["BFSS_AUDIT_ATTEMPT"];direction=Environment["BFSS_SOLVE_DIRECTION"];
check[AllTrue[{case,attempt},StringQ[#]&&StringMatchQ[#,RegularExpression["[a-z0-9_-]+"]]&]&&MemberQ[{"lower","upper"},direction],"safe audit case"];
solverRoot=plusRoot<>"/next/sdp-runs/"<>case<>"/"<>attempt<>"/"<>direction;auditRoot=solverRoot<>"/original-audit";threshold=1/10^7;
workingPrecision=If[192<=rank<222,If[Environment["BFSS_AUDIT_PRECISION"]==="800",800,600],360];
If[Environment["BFSS_AUDIT_PRECISION"]==="800",auditRoot=auditRoot<>"/precision-crosscheck"];If[!DirectoryQ[auditRoot],CreateDirectory[auditRoot,CreateIntermediateDirectories->True]];
Get[baseAssembly<>"/native-psd-certificate.wl"];
parseDecimal[s_String]:=Module[{parts,mantissa,exponent,decimal,places,integer},
 check[StringMatchQ[s,RegularExpression["[+-]?[0-9]+(\\.[0-9]*)?([eE][+-]?[0-9]+)?"]],"finite solver decimal syntax"];
 parts=StringSplit[ToLowerCase[s],"e"];mantissa=First[parts];exponent=If[Length[parts]===2,ToExpression[Last[parts]],0];decimal=StringPosition[mantissa,"."];places=If[decimal==={},0,StringLength[mantissa]-decimal[[1,1]]];integer=ToExpression[StringReplace[mantissa,"."->""]];N[integer 10^(exponent-places),workingPrecision]];
maxAbs[v_]:=Max[Append[Abs[Flatten[{v}]],0]];finite[v_]:=AllTrue[Flatten[{v}],NumericQ]&&FreeQ[v,Indeterminate|_DirectedInfinity];
started=AbsoluteTime[];
outcome=Catch[MemoryConstrained[
 inputPath=solverRoot<>"/original-coordinate-values.json";input=Import[inputPath,"RawJSON"];check[input["Indices"]===Range[146308]&&Length[input["Values"]]===146308&&TrueQ[input["AllOriginalCoordinatesReconstructed"]],"complete native10+ coordinate vector"];
 point=Import[plusRoot<>"/next/sdp-cases/"<>case<>"/result.json","RawJSON"];xValue=Divide@@point["X2ExactRational"];y=parseDecimal/@input["Values"];native=y[[1;;;;2]]+I y[[2;;;;2]];check[finite[native],"finite original complex moments"];
 report=<|"Rank"->rank,"Direction"->direction,"Case"->case,"SourceID"->l9SourceID,"OriginalCoordinateValuesSHA256"->FileHash[inputPath,"SHA256","HexString"],"AbsoluteThreshold"->"1e-7","WorkingPrecisionDigits"->workingPrecision,"IsOuterRelaxationSolverInput"->input["IsOuterRelaxation"]|>;
 Which[rank<192,
  If[rank<128,path=baseAssembly<>"/audit/shard-"<>IntegerString[rank,10,3]<>".wxf";receipt=Import[baseAssembly<>"/audit/result-"<>IntegerString[rank,10,3]<>".json","RawJSON"],
   stem=plusRoot<>"/next/audit/shard-"<>IntegerString[rank-128,10,3];path=stem<>".wxf";receipt=Import[stem<>"-result.json","RawJSON"]];
  check[TrueQ[receipt["Passed"]]&&FileHash[path,"SHA256","HexString"]===receipt["ShardSHA256"],"original equation shard seal"];source=Import[path,"WXF"];rows=Select[source["Rows"],#["Kind"]=!="psd"&];
  residuals=Table[N[(row["Constant"]/.assemblyX2->xValue)+If[rank<128,(row["Coefficients"]/.assemblyX2->xValue).native[[row["Indices"]]],Total[MapThread[#1(Times@@native[[#2]])&,{row["Coefficients"]/.assemblyX2->xValue,row["Monomials"]}]]],workingPrecision],{row,rows}];
  error=maxAbs[residuals];report=Join[report,<|"Scope"->If[rank<128,"original native affine equations","original native polynomial equations including all moment products"],"OriginalComplexEquationRows"->Length[rows],"MaximumAbsoluteResidual"->ToString[N[error,30],InputForm]|>];
  check[finite[residuals]&&TrueQ[error<=threshold],"original native equation threshold",error],
 rank<222,
  block=rank-191;stem=plusRoot<>"/next/gram/block-"<>IntegerString[block,10,2];receipt=Import[stem<>"-result.json","RawJSON"];check[TrueQ[receipt["Passed"]]&&FileHash[stem<>".wxf","SHA256","HexString"]===receipt["BlockWXFSHA256"],"original unsymmetrized Gram seal"];source=Import[stem<>".wxf","WXF"];
  rules=Dispatch[Join[{moment[{}]->1},Thread[nativeVariables->native]]];gram=N[source["OriginalUnsymmetrizedMatrix"]/.rules,workingPrecision];check[finite[gram],"finite original Gram"];
  asymmetry=maxAbs[gram-ConjugateTranspose[gram]];psd=l9NativePSDCheck[gram,threshold,workingPrecision];report=Join[report,<|"Scope"->"original unsymmetrized complex Gram block","Block"->block,"Dimension"->Length[gram],"MaximumAbsoluteHermiticityResidual"->ToString[N[asymmetry,30],InputForm],"PSDBackwardErrorCheck"->psd,"PSDCheckerSHA256"->FileHash[baseAssembly<>"/native-psd-certificate.wl","SHA256","HexString"]|>];
  check[TrueQ[asymmetry<=threshold&&psd["Passed"]],"original Gram Hermiticity and PSD thresholds",{asymmetry,psd}],
 rank===222,
  source=Import[baseAssembly<>"/equations/global.wxf","WXF"];residuals=Table[N[(row["Constant"]/.assemblyX2->xValue)+(row["Coefficients"]/.assemblyX2->xValue).native[[row["Indices"]]],workingPrecision],{row,source["Rows"]}];AppendTo[residuals,Im[native[[source["PPMomentIndex"]]]]];
  prescribed={{moment[{"X","X"}],xValue},{moment[{"X","P"}],1/2},{moment[{"P","X"}],-1/2},{moment[{"Psi","Psi"}],1/2}};residuals=Join[residuals,(native[[coordinateIndex[#[[1]]]]]-#[[2]]&)/@prescribed];error=maxAbs[residuals];
  report=Join[report,<|"Scope"->"native global identities and prescribed moments","MaximumAbsoluteResidual"->ToString[N[error,30],InputForm],"OriginalObjectiveK"->ToString[N[-Re[native[[source["PPMomentIndex"]]]]/2,40],InputForm]|>];check[finite[residuals]&&TrueQ[error<=threshold],"original global equation threshold",error],
 True,check[False,"valid audit rank"]];
 report=Join[report,<|"Passed"->True,"Seconds"->AbsoluteTime[]-started|>];True,8 1024^3,<|"Check"->"original native audit memory budget"|>],assemblyFailure];
If[!TrueQ[outcome],report=Join[If[AssociationQ[report],report,<||>],<|"Passed"->False,"Failure"->outcome|>]];
l9Atomic[auditRoot<>"/primal-"<>IntegerString[rank,10,3]<>".json",report,"RawJSON"];Quit[If[TrueQ[outcome],0,92]];
