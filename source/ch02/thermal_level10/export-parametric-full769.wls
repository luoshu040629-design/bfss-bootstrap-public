(* Full 769-source EEB; C high moments are eliminated by audited consistency equations. *)
$HistoryLength=0;$MaxExtraThreads=0;
thermalRoot=DirectoryName[$InputFileName];runRoot=DirectoryName[thermalRoot];
assemblyRoot=runRoot<>"/largeN-level10-model-assembly-20261125-v1";
Get[assemblyRoot<>"/assembly-common.wl"];Get[assemblyRoot<>"/export-common.wl"];Get[assemblyRoot<>"/exact-radical-export.wl"];
Get[thermalRoot<>"/parametric-encoding.wl"];
pointIndex=0;point=<|"temperature"->"parameter","temperature_exact"->"parameter","radius_exact"->"parameter"|>;
radius=assemblyX2;temperature=1/thermalBeta;beta=thermalBeta;
fixedRow[row_]:=row;
stem=thermalRoot<>"/parametric-full769";directory=stem<>"/reduction/exact";
If[!DirectoryQ[directory],CreateDirectory[directory,CreateIntermediateDirectories->True]];
started=AbsoluteTime[];rows=0;allRows=0;terms=0;records={};nextCoordinate=159999;groups={};
l9Atomic[path_,value_,format_]:=Module[{tmp=path<>".tmp-"<>$MachineName<>"-"<>ToString[$ProcessID]<>"-"<>CreateUUID[]},If[Export[tmp,value,format]===$Failed,Return[$Failed]];RenameFile[tmp,path,OverwriteTarget->True];path];
progress[d_]:=l9Atomic[stem<>"/parametric-progress.json",Join[<|"Point"->pointIndex,"Seconds"->AbsoluteTime[]-started,"Rows"->allRows+rows,"PeakBytes"->MaxMemoryUsed[],"Scope"->"769-source EEB with exact projected C definitions"|>,d],"RawJSON"];
emit[row_,meta_:<||>]:=Module[{rr=fixedRow[row]},If[rr["Constant"]===0&&rr["Coefficients"]==={},Return[Null]];
 jsonLine[stream,parametricJSONRow[rr,meta]];rows++;terms+=Length[rr["Indices"]]];
finish[path_,kind_]:=Module[{result},Close[stream];RenameFile[path<>".tmp",path,OverwriteTarget->True];
 result=<|"Passed"->True,"Rows"->rows,"Terms"->terms,"ExactJSONLSHA256"->FileHash[path,"SHA256","HexString"],"Kind"->kind,"Unscaled"->True|>;
 l9Atomic[StringReplace[path,".jsonl"->"-result.json"],result,"RawJSON"];AppendTo[records,Join[<|"Path"->path|>,result]];allRows+=rows;rows=0;terms=0];
Get[thermalRoot<>"/complex-affine.wl"];
projection=Import[thermalRoot<>"/thermal-c-projection/result.json","RawJSON"];
check[TrueQ[projection["Passed"]]&&TrueQ[projection["ReadyForEEBAssembly"]]&&projection["RowsWithNonlinearProducts"]===0,"complete affine C projection"];
zeroGate=Import[thermalRoot<>"/thermal-c-projection/C-exact-zero-coordinates.json","RawJSON"];
check[TrueQ[zeroGate["Passed"]]&&zeroGate["ProjectionResultSHA256"]===FileHash[thermalRoot<>"/thermal-c-projection/result.json","SHA256","HexString"],"exact C zero-coordinate proof"];
cCatalog=Import[thermalRoot<>"/thermal-c-projection/C-coordinate-catalog.json","RawJSON"];
check[zeroGate["CCoordinateCatalogSHA256"]===FileHash[thermalRoot<>"/thermal-c-projection/C-coordinate-catalog.json","SHA256","HexString"],"C coordinate catalog hash"];
cStart=cCatalog["OriginalMomentRealCoordinateCount"];zeroC=AssociationThread[zeroGate["ZeroCompactCCoordinates"]->True];
fullC[block_,dimension_]:=Module[{matrix=cxZero[dimension],j,row},
 Do[j=123082+item["Index"]-cStart;row=If[KeyExistsQ[zeroC,j],emptyRow,unitRow[j]];
  If[item["Part"]==="real",matrix[[1,item["I"],item["J"]]]=matrix[[1,item["J"],item["I"]]]=row,
   matrix[[2,item["I"],item["J"]]]=row;matrix[[2,item["J"],item["I"]]]=If[KeyExistsQ[zeroC,j],emptyRow,unitRow[j,-1]]],
  {item,Select[cCatalog["Coordinates"],#["Block"]===block&]}];matrix];

nodes={0,(6-Sqrt[6])/10,(6+Sqrt[6])/10};weights={1/9,(16+Sqrt[6])/36,(16-Sqrt[6])/36};
inverseW3=18(16+Sqrt[6])/125;inverseNodes={0,(6+Sqrt[6])/3,(6-Sqrt[6])/3};
outcome=Catch[MemoryConstrained[
 check[TrueQ[Import[thermalRoot<>"/energy-canary-result.json","RawJSON"]["Passed"]],"energy normalization exact gate"];
 Do[q=Import[thermalRoot<>"/native-gram/block-"<>IntegerString[b,10,2]<>".wxf","WXF"];
  ops=q["Specification"]["Operators"];ss=Range[Length[ops]];
  n=Length[ss];If[n===0,Continue[]];progress[<|"Stage"->"assembling EEB (m,k)=(3,3)","Block"->b,"Sources"->n|>];
  a=cxFromAffine[q["ParametricComplexAffineEntries"][[ss,ss]]];
  bPath=thermalRoot<>"/dagger-blocks/block-"<>IntegerString[b,10,2]<>".wxf";
  bProof=Import[thermalRoot<>"/dagger-blocks/block-"<>IntegerString[b,10,2]<>"-result.json","RawJSON"];
  check[TrueQ[bProof["Passed"]]&&FileHash[bPath,"SHA256","HexString"]===bProof["SHA256"],"exact B-from-A block proof",b];
  bRecord=Import[bPath,"WXF"];
  check[bRecord["SourceID"]===l9SourceID&&bRecord["Operators"]===ops&&bRecord["Hash"]===l9Key[{bRecord["Dagger"],bRecord["B"]}]&&bRecord["AHash"]===l9Key[q["OriginalUnsymmetrizedMatrix"]],"B-from-A source and exact hash",b];
  bb=cxFromAffine[Map[affineRow,bRecord["B"],{2}]];cc=fullC[b,n];
  zz=Table[cxAux[n],{3}];tt=Table[cxAux[n],{2}];
  AppendTo[tt,cxPlus[{{-beta inverseW3/8,cc},{-weights[[1]]inverseW3,tt[[1]]},{-weights[[2]]inverseW3,tt[[2]]}}]];
  zero=cxZero[n];chain=Prepend[zz,bb];
  cones=Join[{a,bb},Table[cxBlock[{{chain[[h]],chain[[h+1]]},{chain[[h+1]],a}}],{h,3}],
   Table[If[h===1,cxBlock[{{cxPlus[{{1,zz[[3]]},{-1,a},{-1,tt[[h]]}}],zero},{zero,a}}],
    cxBlock[{{cxPlus[{{1,zz[[3]]},{-1,a},{-1,tt[[h]]}}],cxPlus[{{-1,tt[[h]]}}]},
      {cxPlus[{{-1,tt[[h]]}}],cxPlus[{{inverseNodes[[h]],a},{-1,tt[[h]]}}]}}]],{h,3}]];
  path=directory<>"/eeb-"<>IntegerString[b,10,2]<>".jsonl";stream=OpenWrite[path<>".tmp"];
  cxAdjointRows[a,<|"Kind"->"EEBAHermiticity","Block"->b|>];cxAdjointRows[bb,<|"Kind"->"EEBBHermiticity","Block"->b|>];cxAdjointRows[cc,<|"Kind"->"StationarityCHermiticity","Block"->b|>];
  identity=Select[Range[n],ops[[ss[[#]],"Word"]]==={}&];deletions=ConstantArray[{},8];
  Do[u=UnitVector[2n,identityIndex]-UnitVector[2n,n+identityIndex];v=UnitVector[2n,identityIndex];
   exposure=Table[combineRows[Join[Table[{2^(h-1),cxQuadratic[cones[[h+2]],u][[part]]},{h,3}],
     Table[{8weights[[h]],cxQuadratic[cones[[h+5]],v][[part]]},{h,3}]]],{part,2}];
   check[AllTrue[fixedRow/@exposure,#["Constant"]===0&&#["Coefficients"]==={}&],"exact positive identity exposure",b];
   Do[cxKernelRows[cones[[h+2]],u,<|"Kind"->"EEBIdentityKernel","Block"->b,"Cone"->h+2|>];AppendTo[deletions[[h+2]],identityIndex],{h,3}];
   Do[cxKernelRows[cones[[h+5]],v,<|"Kind"->"EEBIdentityKernel","Block"->b,"Cone"->h+5|>];AppendTo[deletions[[h+5]],identityIndex],{h,3}],{identityIndex,identity}];
  finish[path,"EEB-adjoint-stationarity-and-implied-kernel-equalities"];
  Do[path=directory<>"/eeb-"<>IntegerString[b,10,2]<>"-cone-"<>ToString[h]<>".jsonl";
   cxExportCone[cones[[h]],path,<|"Block"->b,"EEBCone"->h,"RadauM"->3,"RootK"->3,"SourceCount"->n|>,deletions[[h]]],{h,8}];
  AppendTo[groups,<|"Block"->b,"Sources"->n,"OriginalIndices"->ss,"AuxiliaryCoordinates"->5n^2,"IdentityIndices"->identity|>];
  Clear[q,bRecord,a,bb,cc,zz,tt,cones,chain],{b,28}];
 check[Total[Lookup[groups,"Sources"]]===769&&Length[groups]===28,"complete 769-source thermal model"];
 check[nextCoordinate===159999+5 36917,"Hermitian auxiliary coordinate accounting"];
 cRowsPath=projection["AffineConsistencyPath"];
 check[FileHash[cRowsPath,"SHA256","HexString"]===projection["AffineConsistencySHA256"],"complete exact C consistency rows"];
 AppendTo[records,<|"Path"->cRowsPath,"Passed"->True,"Rows"->projection["ConsistencyRows"],"ExactJSONLSHA256"->projection["AffineConsistencySHA256"],"Kind"->"C-definition-consistency","Unscaled"->True|>];
 allRows+=projection["ConsistencyRows"];
 obs=Import[thermalRoot<>"/thermal-observables.wxf","WXF"]["Observables"];
 path=directory<>"/global.jsonl";stream=OpenWrite[path<>".tmp"];
 Do[emit[realAffine[affineRow[obs[key]],True],<|"Kind"->"objective-reality","Observable"->key|>],{key,{"Kinetic","Potential","FermionicEnergy","TotalEnergy"}}];
 Do[emit[realAffine[affineRow[obs["Virial"]],imaginary],<|"Kind"->"thermal-virial","Component"->imaginary|>],{imaginary,{False,True}}];finish[path,"thermal-virial-and-energy-reality"];
 Do[l9Atomic[directory<>"/objective-"<>key<>".json",parametricJSONRow[fixedRow[realAffine[affineRow[obs[key]]]],<|"Observable"->key,"Directions"->{"minimize","maximize"}|>],"RawJSON"],{key,{"BosonicEnergy","FermionicEnergy","TotalEnergy"}}];
 path=directory<>"/energy-positive-cone.jsonl";stream=OpenWrite[path<>".tmp"];jsonLine[stream,<|"Schema"->"BFSSExactRadicalCone-v1","Dimension"->1,"IndexBase"->1|>];
 emit[realAffine[affineRow[obs["TotalEnergy"]]],<|"I"->1,"J"->1|>];finish[path,"nonnegative-total-energy"];
 l9Atomic[stem<>"/parametric-result.json",<|"Passed"->True,"Point"->point,"EEBSources"->769,"StaticSources"->769,"Full769EEBComplete"->True,"InterimBaselineOnly"->False,"CDefinitionProjectionSHA256"->zeroGate["ProjectionResultSHA256"],"HighMomentsEliminatedExactly"->True,"NoIndependentProductCoordinates"->True,
  "CoefficientEncoding"->"radiusPower,betaPower,radicand,numerator,denominator","RadiusAndBetaRemainParameters"->True,"Variables"->nextCoordinate,"Groups"->groups,"Records"->records,"RadauM"->3,"RootK"->3,"EqualityScaling"->False,"NoGroundConstraints"->True,"Seconds"->AbsoluteTime[]-started,"PeakBytes"->MaxMemoryUsed[]|>,"RawJSON"];True,
 12 1024^3,<|"Check"->"baseline EEB export memory budget"|>],assemblyFailure];
If[!TrueQ[outcome],progress[<|"Stage"->"failed","Failure"->outcome|>];Quit[49]];
progress[<|"Stage"->"completed"|>];Quit[];
