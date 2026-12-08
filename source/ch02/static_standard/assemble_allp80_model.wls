(* Assemble the same physical groups with recomputed high-order kinematics.
   Numerical Q/PSD caches are promoted, not claimed to gain source precision. *)
$HistoryLength=0;$MaxExtraPrecision=10000;
source="C:/Users/HUAWEI/Documents/Codex/2026-07-26/jie/output/bfss";
base="D:/CodexRuns/bfss-level8-static";
out="D:/CodexRuns/bfss-static-original-repair-20261008";
precision=80;x=917/1250;tag="0p7336";
Get[FileNameJoin[{source,"BFSSGroundStateBootstrap.wl"}]];
kin=Get[FileNameJoin[{source,"thermal-kinematic-level8-system.wl"}]];
q=Import[FileNameJoin[{out,"q-level8-p80-recompiled.wxf"}],"WXF"];
gauss=Get[FileNameJoin[{source,"gauss-level8-noqward-checkpoint.wl"}]];
original=Get[FileNameJoin[{base,"bfss-adjoint-gap-level8-x2-"<>tag<>"-primal-exact-cache.wl"}]];
records=Values[Import[FileNameJoin[{out,"all-precise-kinematics-p80.wxf"}],"WXF"]];
If[Length[q]=!=207 || Length[records]<21,Print["INCOMPLETE_SOURCE_REPAIR"];Quit[2]];
isAffected[expr_]:=!FreeQ[expr,
 BFSSGroundStateBootstrap`Private`bfssMoment[w_List,k_]/;
 MemberQ[{{2,3},{2,4},{2,5},{4,1},{4,2}},{Count[w,"Psi"],Count[w,"X"|"P"]}]];
remaining=Select[kin["Expressions"],!isAffected[#]&];
oldAffected=Length[kin["Expressions"]]-Length[remaining];
residuals[eqs_]:=DeleteCases[Flatten[eqs/.Equal->Subtract],0|True];
replacement=residuals[Join[Lookup[records,"Cyclicity"],Lookup[records,"Hermiticity"]]]/.
 kin["XMoment"]->kin["XParameter"];
(* Remove only p80 arithmetic noise far below the independently tested
   permutation closure threshold, never historical 1e-7 coefficients. *)
replacement=Chop[replacement,10^-65];
newKin=Join[remaining,replacement];
vars=original["Variables"];nm=Length[kin["Variables"]];
rules=Join[Thread[kin["Variables"]->Take[vars,nm]+I Take[vars,-nm]],
 {kin["XMoment"]->x,kin["XParameter"]->x}];
all=DeleteDuplicates@Join[newKin,residuals[gauss["Equations"]],
 residuals[DeleteCases[DeleteDuplicates@Flatten[Values[q][[All,"Equations"]]],True]],
 residuals[{BFSSGroundStateBootstrap`BFSSZeroEnergyEquation[],
 BFSSGroundStateBootstrap`BFSSYukawaEquation[]}]];
(* Numeric tensor contractions can apply N to symbolic moment channel
   identifiers. Restore only identifiers that equal integers at source
   precision, before matching the original-coordinate substitution rules. *)
channelValues=Cases[all,HoldPattern[BFSSGroundStateBootstrap`Private`bfssMoment[w_List,k_Real]]:>k,Infinity];
If[Length[channelValues]>0 && Max[Abs[channelValues-Round[channelValues]]]>=10^-60,Print["NONINTEGER_CHANNEL_IDENTIFIER"];Quit[5]];
all=all/.HoldPattern[BFSSGroundStateBootstrap`Private`bfssMoment[w_List,k_Real]]:>BFSSGroundStateBootstrap`Private`bfssMoment[w,Round[k]];
all=all/.HoldPattern[h_[k_Real]]/;SymbolName[h]==="bfssX8PairingMoment" && Abs[k-Round[k]]<10^-60:>h[Round[k]];
all=all/.r_Real:>SetPrecision[r,precision];
mapped=all/.rules;
unresolved=DeleteDuplicates[Cases[mapped,HoldPattern[BFSSGroundStateBootstrap`Private`bfssMoment[__]],Infinity]];
If[Length[unresolved]>0,Print["UNMAPPED_ORIGINAL_MOMENTS ",Length[unresolved]," ",InputForm[Take[unresolved,UpTo[5]]]];Quit[6]];
real=ComplexExpand[Re[#]]&/@mapped;
imag=ComplexExpand[Im[#]]&/@mapped;
expressions=DeleteCases[Chop[Join[real,imag],10^-65],0];
ca=CoefficientArrays[expressions,vars];
If[Length[ca]=!=2,Print["NONAFFINE_REPAIR"];Quit[3]];
a=N[ca[[2]],precision];c=N[Normal[ca[[1]]],precision];
If[!VectorQ[c,NumericQ] || !And@@(NumericQ/@Most[ArrayRules[a]][[All,2]]),Print["NONNUMERIC_ASSEMBLED_COEFFICIENTS"];Quit[7]];
manifest=Import["D:/CodexRuns/bfss-static-near07-20261008/q8-raw-x2-0p7336-native-primal-model.json","RawJSON"];
g=SetPrecision[Import[manifest["PSDGradientPath"],"MatrixMarket"],precision];
f=SetPrecision[Flatten[Import[manifest["PSDCenterPath"],"CSV"]],precision];
dimensions=manifest["PSDBlockDimensions"];
prefix=FileNameJoin[{out,"q8-allp80-"<>tag}];
Get[out<>"/P80NumericExport.wl"];
matrixExport=p80WriteMatrixMarket[prefix<>"-equality.mtx",a];
constantExport=p80WriteVector[prefix<>"-constant.csv",c];
If[matrixExport===$Failed || constantExport===$Failed,Quit[4]];
CopyFile[manifest["PSDGradientPath"],prefix<>"-psd-gradient.mtx",OverwriteTarget->True];
CopyFile[manifest["PSDCenterPath"],prefix<>"-psd-center.csv",OverwriteTarget->True];
Export[prefix<>"-model.wxf",<|"EqualityMatrix"->a,"EqualityConstant"->c,
 "PSDGradient"->g,"PSDCenter"->f,"Variables"->vars,
 "PSDBlockDimensions"->dimensions,"X2"->x,
 "EqualityExpressions"->expressions|>,"WXF"];
report=<|"Status"->"assembled-recomputed-kinematics-requires-validation",
 "X2"->N[x],"OriginalVariableCount"->Length[vars],
 "EqualityRowCount"->Length[c],"OriginalEqualityRowCount"->17512,
 "QWardWordCount"->Length[q],"QWardEquationCount"->Total[Length[#Equations]&/@Values[q]],
 "AllOriginalPSDConesRetained"->True,"PSDBlockDimensions"->dimensions,
 "RecomputedKinematicWordCount"->Length[records],"ReplacedKinematicExpressionCount"->oldAffected,
 "ReplacementExpressionCount"->Length[replacement],
 "QSourceRecompiledAt80Digits"->True,"PSDSourcePrecisionUnchanged"->True,"NoRationalElimination"->True,
 "RecomputedCoefficientArithmeticZeroCutoff"->10^-65,
 "WorkingPrecision"->precision,"Accepted"->False|>;
report=Join[report,<|"RestoredIntegerMomentChannelOccurrences"->Length[channelValues],"UnmappedOriginalMomentCount"->Length[unresolved],"AllAssembledCoefficientsNumeric"->True|>];
Export[prefix<>"-assembly-report.json",report,"RawJSON"];
Print[InputForm[report]];Quit[];
