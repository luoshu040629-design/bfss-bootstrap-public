(* Portable exact sparse coefficient dictionary, never decimal rationals. *)
$HistoryLength=0;$MaxExtraPrecision=10000;
taskRoot=DirectoryName[$InputFileName];root=taskRoot<>"/full-exact-20261019";
dest=root<>"/data";If[!DirectoryQ[dest],CreateDirectory[dest]];
stage[s_,extra_:<||>]:=(Print[s," ",InputForm[extra]];Export[root<>"/export-progress.json",Join[<|"Stage"->s,"Updated"->DateString["ISODateTime"],"MemoryBytes"->MemoryInUse[]|>,extra],"RawJSON"]);
d=Import[root<>"/model.wxf","WXF"];If[!TrueQ[d["SourceExact"]],Quit[50]];
vars=d["Variables"];nv=Length[vars];varIndex=AssociationThread[vars,Range[nv]];
eqCount=Length[d["Equalities"]];dims=Length/@d["PSD"];
MapIndexed[(sourceEq[1+256(First[#2]-1)]=#1;Null)&,Partition[d["Equalities"],256,256,1,{}]];
MapIndexed[(sourcePSD[First[#2]]=#1;Null)&,d["PSD"]];d=KeyDrop[d,{"Equalities","PSD"}];
alphabet=<||>;coefficients={};
cid[v_]:=Module[{key=ToString[v,InputForm],id},
 If[KeyExistsQ[alphabet,key],Return[alphabet[key]]];
 If[!NumericQ[v]||!FreeQ[v,_Real]||!TrueQ[Im[v]==0],Print["INVALID_EXACT_COEFFICIENT ",InputForm[v]];Quit[51]];
 id=Length[coefficients];AppendTo[coefficients,key];AssociateTo[alphabet,key->id];id];
pack[e_]:=Module[{local,ca,pos,indices,entries={}},
 local=DeleteDuplicates@Cases[e,s_Symbol/;KeyExistsQ[varIndex,s],Infinity];
 ca=If[Length[local]>0,CoefficientArrays[Flatten[{e}],local],{SparseArray[Flatten[{e}]]}];
 If[Length[ca]>2,Print["NONLINEAR_FIXED_RADIUS_MODEL"];Quit[52]];
 entries=MapThread[{First[#1]-1,-1,cid[#2]}&,{ca[[1]]["NonzeroPositions"],ca[[1]]["NonzeroValues"]}];
 If[Length[ca]==2,pos=ca[[2]]["NonzeroPositions"];indices=Lookup[varIndex,local];
  entries=Join[entries,MapThread[{#1[[1]]-1,indices[[#1[[2]]]]-1,cid[#2]}&,{pos,ca[[2]]["NonzeroValues"]}]];
 <|"rows"->Length[ca[[1]]],"columns"->nv,"entries"->entries|>];
save[name_,e_]:=(Export[dest<>"/"<>name,pack[e],"RawJSON"];stage["exported",<|"File"->name,"CoefficientAlphabet"->Length[coefficients]|>]);
eqfiles={};Do[name="eq-"<>IntegerString[k,10,5]<>".json";AppendTo[eqfiles,name];save[name,sourceEq[k]],{k,1,eqCount,256}];
lower[m_]:=Join@@MapIndexed[Take[#1,First[#2]]&,m];
psdfiles={};Do[name="psd-"<>IntegerString[k,10,3]<>".json";AppendTo[psdfiles,name];save[name,lower[sourcePSD[k]]],{k,Length[dims]}];
save["observables.json",{d["Energy"],d["Kinetic"],d["Potential"],d["Fermion"]}];
Export[dest<>"/coefficients.json",coefficients,"RawJSON"];
Export[dest<>"/manifest.json",<|"Schema"->"exact-algebraic-sparse-v1","Source"->root<>"/model.wxf","SourceExact"->True,
 "Variables"->nv,"PhysicalVariables"->d["PhysicalVariables"],"Labels"->d["VariableLabels"],"EqualityRows"->eqCount,
 "EqualityFiles"->eqfiles,"PSDFiles"->psdfiles,"Dimensions"->dims,"Channels"->139,"Groups"->33,"Cones"->292,
 "Temperature"->"1/2","Radius"->"3707/9000","RadauM"->3,"RootK"->3,"AllOriginalPSDRetained"->True,
 "IdentityExposureIncluded"->True,"GaussIncluded"->False,"GroundStateWardIncluded"->False,"ZeroTemperatureCPSDIncluded"->False|>,"RawJSON"];
stage["completed"];Quit[];
