out=DirectoryName[$InputFileName];key=Environment["BFSS_AUDIT_KEY"];
z=Import[FileNameJoin[{out,"replay-rt-"<>key<>".json"}],"RawJSON"];
high[x_]:=SetPrecision[x,50];t=high[z["time"]];part=z["part"];sign=z["sign"];
names=Import[FileNameJoin[{out,"variable-names-L8.json"}],"RawJSON"];vars=ToExpression/@names;
rules=Dispatch[Thread[vars->high[z["values"]]]];
layout=Import[FileNameJoin[{out,"layout-L8.json"}],"RawJSON"];
model=Get[FileNameJoin[{out,"ungauged-bfss-level8-x2-0p4117468457181111-complete-eeb-primal.wl"}]];
rows=Table[desc=layout["DynamicBlocks"][[i]];code=StringRiffle[ToString/@desc["Irrep"],"-"];
 Import[FileNameJoin[{out,"dynamic-block-"<>code<>If[TrueQ[desc["Legacy6"]],"-legacy6",""]<>".wxf"}],"WXF"]["Rows"],{i,27}];
realify[m_]:=Module[{re,im,r},re=ComplexExpand[Re[m]];im=ComplexExpand[Im[m]];r=ArrayFlatten[{{re,-im},{im,re}}];(r+Transpose[r])/2];
terminal={};
Do[base=row["TerminalBase"];sgn=row["TerminalSign"];
 If[TrueQ[row["TargetBlock"]]&&part==="imag",n=row["Dimension"];mr=ConstantArray[0,{2n,2n}];mr[[n+1,1]]=1/2;mr[[1,n+1]]=1/2;
  mi=ConstantArray[0,{2n,2n}];mi[[n+1,1]]=1/(2I);mi[[1,n+1]]=-1/(2I);
  tr=Flatten[realify[mr]];ti=Flatten[realify[mi]];base=Expand[base-2bfssFullEnd$3 tr+2bfssFullEnd$4 ti];sgn=-ti];
 AppendTo[terminal,high[base]+sign high[sgn]],{row,rows}];
terminalResidual=Max[0.,Abs[Flatten[terminal/.rules]]];
dynamicMatrices=Flatten[Table[MapThread[high[#1]+high[#2]/t&,{row["BernsteinBase"],row["BernsteinInverse"]}],{row,rows}],1];
endpoint=realify[{{bfssFullEnd$1,bfssFullEnd$3+I bfssFullEnd$4},{bfssFullEnd$3-I bfssFullEnd$4,bfssFullEnd$2}}];
y=Map[ToExpression,Import[FileNameJoin[{out,"static-dual-layout-L8.json"}],"RawJSON"],{3}];
mats=Join[dynamicMatrices,{high[endpoint]},high[y]];
eigs=Table[value=N[mats[[i]]/.rules,40];v=Min[Re[Eigenvalues[value]]];
 If[Mod[i,20]===0,Print["PSD_REPLAY ",i,"/",Length[mats]]];v,{i,Length[mats]}];
ell=SelectFirst[vars,StringStartsQ[SymbolName[#],"bfssFullEll$"]&];
boundary=Total[high[Lookup[rows,"Boundary"]]/.rules]-9high[0.4117468457181111]((bfssFullEnd$1+bfssFullEnd$2)/.rules);
integral=Total[high[Lookup[rows,"StaticIntegral"]]/.rules];
trace[a_,b_]:=Total[Flatten[a Transpose[b]]];
identity=Expand[boundary-t integral-(ell/.rules)-Total[MapThread[trace,{(high[y]/.rules),high[model["StaticPSDExpressions"]]}]]];
identity-=Total[high[z["original_static_multipliers"]] high[model["StaticEqualityExpressions"]]];
ca=CoefficientArrays[{Expand[identity]},model["StaticPrimalVariables"]];identityResidual=Max[0.,Abs[Flatten[Normal/@ca]]];
result=<|"Key"->key,"Time"->N[t],"Component"->part,"Sign"->sign,
 "CertificateSHA256"->z["certificate_sha256"],
 "OriginalTerminalEqualityResidual"->N[terminalResidual],"OriginalStaticIdentityCoefficientResidual"->N[identityResidual],
 "MaximumPSDViolation"->N[Max[0,-Min[eigs]]],"PSDCount"->Length[mats],"ArithmeticPrecision"->50,
 "OriginalSymbolicModelUsed"->True,"Bound"->N[sign(ell/.rules)/9],
 "Passed"->(terminalResidual<=10^-8&&identityResidual<=10^-8&&Min[eigs]>-10^-7)|>;
Export[FileNameJoin[{out,key<>"-independent-wl-audit.json"}],result,"RawJSON"];Print[InputForm[result]];
If[!TrueQ[result["Passed"]],Quit[2]];Quit[];
