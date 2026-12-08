$HistoryLength=0;$MaxExtraThreads=0;Get[DirectoryName[$InputFileName]<>"/next-common.wl"];
block=1+ToExpression[Environment["SLURM_ARRAY_TASK_ID"]];case=Environment["BFSS_AUDIT_CASE"];attempt=Environment["BFSS_AUDIT_ATTEMPT"];direction=Environment["BFSS_SOLVE_DIRECTION"];
check[AllTrue[{case,attempt},StringQ[#]&&StringMatchQ[#,RegularExpression["[a-z0-9_-]+"]]&]&&MemberQ[{"lower","upper"},direction]&&1<=block<=31,"safe dual audit request"];
auditRoot=plusRoot<>"/next/sdp-runs/"<>case<>"/"<>attempt<>"/"<>direction<>"/original-audit";Get[baseAssembly<>"/native-psd-certificate.wl"];workingPrecision=If[Environment["BFSS_AUDIT_PRECISION"]==="800",800,600];threshold=1/10^7;
reportRoot=If[workingPrecision===800,auditRoot<>"/dual-precision-crosscheck",auditRoot];If[!DirectoryQ[reportRoot],CreateDirectory[reportRoot,CreateIntermediateDirectories->True]];
parseDecimal[s_String]:=Module[{parts,mantissa,exponent,decimal,places,integer},check[StringMatchQ[s,RegularExpression["[+-]?[0-9]+(\\.[0-9]*)?([eE][+-]?[0-9]+)?"]],"finite dual decimal syntax"];parts=StringSplit[ToLowerCase[s],"e"];mantissa=First[parts];exponent=If[Length[parts]===2,ToExpression[Last[parts]],0];decimal=StringPosition[mantissa,"."];places=If[decimal==={},0,StringLength[mantissa]-decimal[[1,1]]];integer=ToExpression[StringReplace[mantissa,"."->""]];N[integer 10^(exponent-places),workingPrecision]];
started=AbsoluteTime[];inputPath=auditRoot<>"/dual-block-"<>IntegerString[block,10,2]<>".json";
outcome=Catch[MemoryConstrained[
 input=Import[inputPath,"RawJSON"];check[TrueQ[input["Passed"]]&&input["Block"]===block,"dual contractions passed"];matrix=Map[parseDecimal,input["DualReducedMatrix"],{2}];n=Length[matrix];
 psd=If[n===0,<|"Passed"->True,"Dimension"->0|>,l9NativePSDCheck[matrix,threshold,workingPrecision]];
 report=<|"Passed"->TrueQ[psd["Passed"]],"Direction"->direction,"Case"->case,"Block"->block,"PSDBackwardErrorCheck"->psd,"OriginalDualBlockSHA256"->FileHash[inputPath,"SHA256","HexString"],"PSDCheckerSHA256"->FileHash[baseAssembly<>"/native-psd-certificate.wl","SHA256","HexString"],"AbsoluteThreshold"->"1e-7","WorkingPrecisionDigits"->workingPrecision,"Seconds"->AbsoluteTime[]-started|>;
 check[TrueQ[psd["Passed"]],"dual cone positive semidefiniteness",psd];True,8 1024^3,<|"Check"->"dual PSD audit memory budget"|>],assemblyFailure];
If[!TrueQ[outcome],report=Join[If[AssociationQ[report],report,<||>],<|"Passed"->False,"Failure"->outcome|>]];l9Atomic[reportRoot<>"/dual-PSD-"<>IntegerString[block,10,2]<>".json",report,"RawJSON"];Quit[If[TrueQ[outcome],0,95]];
