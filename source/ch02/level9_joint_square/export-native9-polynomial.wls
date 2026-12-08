$HistoryLength=0;$MaxExtraThreads=0;
assemblyRoot=DirectoryName[$InputFileName];Get[assemblyRoot<>"/assembly-common.wl"];Get[assemblyRoot<>"/export-common.wl"];Get[assemblyRoot<>"/exact-radical-export.wl"];
sourceRoot=runsRoot<>"/largeN-level10-model-assembly-20261125-v1";
referenceRoot=runsRoot<>"/largeN-native9-x0p356-20261126-v1";
projection=Import[referenceRoot<>"/reduction/native9-projection-preflight/result.json","RawJSON"];
check[TrueQ[projection["Passed"]]&&TrueQ[projection["ProjectionSurjectivityProved"]],"native9 source selection"];
taskIndex=Import[inventoryRoot<>"/task-index.json","RawJSON"];
eligible=Association[(#->True)&/@Lookup[Select[taskIndex,!TrueQ[#["NewAbove9"]]&],"LegacyTaskID"]];
rank=ToExpression[Environment["SLURM_PROCID"]];stem=assemblyRoot<>"/poly/part-"<>IntegerString[rank,10,3];started=AbsoluteTime[];
rows=0;coneRows=0;affected={};constantDegree=0;coefficientDegree=0;
status[s_] := l9Atomic[stem<>"-status.json",<|"Stage"->s,"Rows"->rows,"ConeRows"->coneRows,"Seconds"->AbsoluteTime[]-started|>,"RawJSON"];
polynomialRow[r_,meta_:<||>] := Module[{d,terms,indices,coefficients,c,active},
 check[PolynomialQ[r["Constant"],assemblyX2]&&AllTrue[r["Coefficients"],PolynomialQ[#,assemblyX2]&],"polynomial exact source"];
 constantDegree=Max[constantDegree,Exponent[r["Constant"],assemblyX2]];
 coefficientDegree=Max[coefficientDegree,Sequence@@(Exponent[#,assemblyX2]&/@r["Coefficients"])];
 check[constantDegree<=2&&coefficientDegree<=1,"quadratic constants and linear moment coefficients"];
 active=Pick[r["Indices"],(!FreeQ[#,assemblyX2]&/@r["Coefficients"]),True];affected=Union[affected,active];
 terms=Table[coefficients=Coefficient[#,assemblyX2,d]&/@r["Coefficients"];active=Select[Range[Length[coefficients]],coefficients[[#]]=!=0&];indices=r["Indices"][[active]];coefficients=coefficients[[active]];c=Coefficient[r["Constant"],assemblyX2,d];
   If[c===0&&indices==={},Nothing,{d,exactJSONRow[<|"Constant"->c,"Indices"->indices,"Coefficients"->coefficients|>]}],{d,0,2}];
 If[terms==={},Null,Join[meta,<|"Powers"->terms|>]]];
emit[r_,meta_:<||>] := Module[{d=polynomialRow[r,meta]},If[d=!=Null,jsonLine[stream,d];rows++;If[Mod[rows,128]==0,status["exporting"]]]];
emitCone[r_,i_,j_] := Module[{d=polynomialRow[r,<|"I"->i,"J"->j|>]},If[d=!=Null,jsonLine[cone,d];coneRows++]];
outcome=Catch[MemoryConstrained[
 status["loading"];stream=OpenWrite[stem<>"-equations.jsonl.tmp"];input="";inputSHA="";blockSize=0;
 If[rank<128,
  sourceStem=sourceRoot<>"/audit/shard-"<>IntegerString[rank,10,3];input=sourceStem<>".wxf";report=Import[sourceRoot<>"/audit/result-"<>IntegerString[rank,10,3]<>".json","RawJSON"];
  check[TrueQ[report["Passed"]]&&FileHash[input,"SHA256","HexString"]===report["ShardSHA256"],"symbolic native shard source hash"];
  source=Import[input,"WXF"];check[l9Key[source["Rows"]]===report["NativeRowsHash"],"native row source identity"];
  Do[If[row["Kind"]=!="psd"&&KeyExistsQ[eligible,row["TaskID"]],Do[emit[realAffine[row,imag],Join[KeyTake[row,{"TaskID","Kind","Ordinal"}],<|"Component"->If[imag,"imaginary","real"]|>]],{imag,{False,True}}]],{row,source["Rows"]}],
  If[rank<156,
   block=rank-127;keep=projection["KeptOriginalComplexGramIndices"][ToString[block]];
   If[keep=!={},
    input=sourceRoot<>"/gram/block-"<>IntegerString[block,10,2]<>".wxf";report=Import[sourceRoot<>"/gram/block-"<>IntegerString[block,10,2]<>"-result.json","RawJSON"];
    check[TrueQ[report["Passed"]]&&FileHash[input,"SHA256","HexString"]===report["BlockWXFSHA256"],"symbolic Gram source hash"];source=Import[input,"WXF"];
    affine=source["ParametricComplexAffineEntries"][[keep,keep]];n=Length[keep];blockSize=2n;
    re=Map[realAffine,affine,{2}];im=Map[realAffine[#,True]&,affine,{2}];
    cone=OpenWrite[stem<>"-cone.jsonl.tmp"];jsonLine[cone,<|"OriginalBlock"->block,"Dimension"->2n,"KeptOriginalComplexIndices"->keep,"ExactPolynomialCoefficients"->True|>];
    Do[If[i<j,emit[combineRows[{{1,re[[i,j]]},{-1,re[[j,i]]}}],<|"Kind"->"GramHermiticity","Block"->block,"I"->keep[[i]],"J"->keep[[j]],"Component"->"real"|>]];
       If[i<=j,emit[combineRows[{{1,im[[i,j]]},{1,im[[j,i]]}}],<|"Kind"->"GramHermiticity","Block"->block,"I"->keep[[i]],"J"->keep[[j]],"Component"->"imaginary"|>];
         h=combineRows[{{1/2,re[[i,j]]},{1/2,re[[j,i]]}}];emitCone[h,i,j];emitCone[h,n+i,n+j]];
       h=combineRows[{{-1/2,im[[i,j]]},{1/2,im[[j,i]]}}];emitCone[h,i,n+j],{i,n},{j,n}];
    Close[cone];RenameFile[stem<>"-cone.jsonl.tmp",stem<>"-cone.jsonl",OverwriteTarget->True]],
   input=sourceRoot<>"/equations/global.wxf";source=Import[input,"WXF"];check[source["SourceID"]===l9SourceID,"global source"];
   Do[Do[emit[realAffine[row,imag],Join[KeyTake[row,{"TaskID","Kind","Ordinal"}],<|"Component"->If[imag,"imaginary","real"]|>]],{imag,{False,True}}],{row,source["Rows"]}];
   emit[<|"Constant"->0,"Indices"->{2 source["PPMomentIndex"]},"Coefficients"->{1}|>,<|"Kind"->"objective-reality"|>];
   l9Atomic[assemblyRoot<>"/poly/objective.json",polynomialRow[realAffine[source["NativeObjectiveAffineRow"]],<|"Expression"->"K=-PP/2"|>],"RawJSON"]]];
 Close[stream];RenameFile[stem<>"-equations.jsonl.tmp",stem<>"-equations.jsonl",OverwriteTarget->True];
 result=<|"Passed"->True,"Rank"->rank,"Rows"->rows,"ConeRows"->coneRows,"ConeDimension"->blockSize,"MaximumConstantDegree"->constantDegree,"MaximumCoefficientDegree"->coefficientDegree,"AffectedOriginalCoordinates"->affected,"InputPath"->input,"InputSHA256"->If[input==="",Null,FileHash[input,"SHA256","HexString"]],"EquationsSHA256"->FileHash[stem<>"-equations.jsonl","SHA256","HexString"],"ConeSHA256"->If[blockSize==0,Null,FileHash[stem<>"-cone.jsonl","SHA256","HexString"]],"AlgorithmSHA256"->FileHash[$InputFileName,"SHA256","HexString"],"ExactSymbolicSourceReplayed"->True,"NoFloatingCoefficients"->True,"Seconds"->AbsoluteTime[]-started|>;
 l9Atomic[stem<>"-result.json",result,"RawJSON"];status["complete"];True,
 6 1024^3,<|"Check"->"native9 polynomial export memory limit"|>],assemblyFailure];
If[!TrueQ[outcome],l9Atomic[stem<>"-error.json",<|"Passed"->False,"Failure"->outcome|>,"RawJSON"]];Quit[If[TrueQ[outcome],0,97]];
