(* Reuse temperature-independent Gram/tensor contractions. Only entropy
   equalities contain EEB T1/T2 auxiliaries. t1/4+3t2/4+beta*C/2=0
   is changed from beta0 to beta by t1,t2 -> beta0/beta times t1,t2
   in those equalities ONLY. PSD lifts remain unchanged. *)
src=DirectoryName[$InputFileName];
out=DirectoryName[$InputFileName];
level=ToExpression[Environment["BFSS_LEVEL"]]; beta=2.; x2=0.4117468457181111;
stem="ungauged-bfss-level"<>ToString[level]<>"-x2-0p4117468457181111";
file=FileNameJoin[{src,stem<>"-all-irrep-eeb-primal.wl"}];
data=Get[file];
If[!TrueQ[data["Gauged"]===False]||!TrueQ[data["Beta"]==1]||!TrueQ[data["AllIrrepEEBIncluded"]],Quit[2]];
vars=data["StaticPrimalVariables"];
tvars=Select[vars,Function[v,Or@@(StringContainsQ[SymbolName[v],#]&/@{"EEBT1$","EEBT2$"})]];
If[tvars==={},Print["NO ENTROPY AUXILIARIES"];Quit[2]];
old=data["StaticEqualityExpressions"];
new=Expand[old/.Thread[tvars->(data["Beta"]/beta)tvars]];
changed=Count[MapThread[!TrueQ[Expand[#1-#2]===0]&,{new,old}],True];
xx=ComplexExpand[Re[data["ComplexVectorMomentMatrix"][[1,1]]]];
new=DeleteCases[Join[new,{xx-9 x2}],0|0.];
audit=<|"BetaOld"->data["Beta"],"BetaNew"->beta,"TVariables"->Length[tvars],"ChangedEqualities"->changed,
"X2ExplicitEquality"->ToString[InputForm[xx-9 x2]],"PSDUnchanged"->True,"SourceSHA256"->FileHash[file,"SHA256","HexString"]|>;
data=Join[data,<|"Beta"->beta,"Temperature"->1/beta,"X2Input"->x2,"StaticEqualityExpressions"->new,
"TemperatureUpdateAudit"->audit,"Qualification"->"Ungauged beta=2 all-irrep EEB; x2 externally fixed to a gauged MC extrapolation at T=0.5, without asserting ensemble equivalence."|>];
Put[data,FileNameJoin[{out,stem<>"-all-irrep-eeb-primal.wl"}]];
Export[FileNameJoin[{out,"beta-update-L"<>ToString[level]<>".json"}],audit,"RawJSON"];
Print[audit];Quit[];
