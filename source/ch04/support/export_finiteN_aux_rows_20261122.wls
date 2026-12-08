$HistoryLength=0;
out=Environment["BFSS_FIXED_OUT"];wardMode=Environment["BFSS_FIXED_STAGE"]==="ward";
k=FileNameJoin[{out,If[wardMode,"exact-ward","exact-kinematics"]}];
If[!FileExistsQ[k<>"/completed.json"],Quit[3]];
original=Import[Environment["BFSS_SOURCE_WXF"],"WXF"];
vars=original["Variables"];rules=original["Rules"];Clear[original];
If[wardMode,
 blocks=Import[#,"WXF"]&/@Sort[FileNames["ward-*.wxf",k]];
 groups=Lookup[blocks,"Equations"];lengths=Length/@groups;
 If[Length[groups]=!=207||!FreeQ[groups,_Real],Quit[4]];
 rows=Flatten[groups]/.rules;range=44648+Range[Length[rows]];ids=Join[range,Length[rows]+range];
 Export[k<>"/ward-test-basis.json",MapThread[<|"word"->#1,"component_tests"->#2,"old_nontrivial_rows"->#3|>&,
    {Lookup[blocks,"Word"],lengths,Lookup[blocks,"ArchivedRows"]}],"RawJSON"],
 blocks=Import[#,"WXF"]&/@Sort[FileNames["structure-*.wxf",k]];
gauge=Import[#,"WXF"]&/@Sort[FileNames["gauge-*.wxf",k]];
groups={Flatten[Lookup[blocks,"Cyclicity"]],Flatten[Lookup[blocks,"Hermiticity"]],Flatten[Lookup[gauge,"Expressions"]]};
If[(Length/@groups)=!={6167,4375,39}||!FreeQ[groups,_Real],Print["invalid exact group lengths or coefficients"];Quit[4]];
rows=Join@@groups/.rules;
If[!FreeQ[rows,_BFSSFiniteNBootstrap`Private`bfssFiniteMoment],Print["unmapped finite moment"];Quit[5]];
 range=Range[Length[rows]]; ids=Join[range,14619+range]];
If[!FreeQ[rows,_BFSSFiniteNBootstrap`Private`bfssFiniteMoment],Print["unmapped finite moment"];Quit[5]];
rows=Join[ComplexExpand[Re[#]]&/@rows,ComplexExpand[Im[#]]&/@rows];
Clear[groups,blocks,gauge]; tags=<||>;values={};
tag[v_] := Module[{key=BinarySerialize[v],i},If[KeyExistsQ[tags,key],Return[tags[key]]];i=Length[tags]+1;AssociateTo[tags,key->i];AppendTo[values,ToString[v,InputForm]];i];
For[lo=1,lo<=Length[rows],lo+=256,hi=Min[lo+255,Length[rows]];items=rows[[lo;;hi]];
 a=CoefficientArrays[items,vars];If[Length[a]>2,Print["nonlinear source"];Quit[6]];
 pos=If[Length[a]==2,a[[2]]["NonzeroPositions"],{}];coef=If[Length[a]==2,a[[2]]["NonzeroValues"],{}];
 constants=Normal[a[[1]]];If[!FreeQ[{constants,coef},_Real]||!VectorQ[Join[constants,coef],NumericQ],Print["inexact or nonnumeric source"];Quit[7]];
 Export[k<>"/rows-"<>IntegerString[lo,10,5]<>".json",<|"ids"->ids[[lo;;hi]],"constant"->(tag/@constants),"positions"->pos,"values"->(tag/@coef)|>,"RawJSON","Compact"->True];
];
Export[k<>"/scalar-dictionary.json",values,"RawJSON","Compact"->True];
Export[k<>"/rows-ready.json",<|"original_row_ids"->Length[ids],"fixed_N"->ToExpression[Environment["BFSS_PHYSICAL_N"]],"source_radius_row_separate"->44647,
 "all_scalar_coefficients_exact"->True,"distinct_coefficients"->Length[tags]|>,"RawJSON"];Print["exported ",Length[ids]," exact real rows"];Quit[0];
