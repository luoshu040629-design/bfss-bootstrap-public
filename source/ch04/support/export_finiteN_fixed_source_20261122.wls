$HistoryLength=0;
source=Environment["BFSS_SOURCE_WXF"];
out=Environment["BFSS_FIXED_OUT"];
target=ToExpression[Environment["BFSS_TARGET"]];
expectedN=ToExpression[Environment["BFSS_N"]];
If[!StringQ[source]||!FileExistsQ[source]||!StringQ[out],Quit[1]];
sourceDir=FileNameJoin[{out,"source"}]; gramDir=FileNameJoin[{out,"exact-gram"}];
If[!DirectoryQ[sourceDir],CreateDirectory[sourceDir,CreateIntermediateDirectories->True]];
If[!DirectoryQ[gramDir],CreateDirectory[gramDir,CreateIntermediateDirectories->True]];
status[phase_,attrs_:<||>]:=Print[Join[<|"phase"->phase,"time"->DateString["ISODateTime"]|>,attrs]];
fail[s_]:=(status["error",<|"detail"->s|>];Quit[2]);
status["reading original WXF",<|"source"->source,"N"->expectedN,"target"->ToString[target,InputForm]|>];
original=Import[source,"WXF"];
If[!AssociationQ[original]||original["N"] =!= expectedN||original["X2"] =!= 2/5,fail["source identity"]];
vars=original["Variables"];eqs=original["Equalities"];raw=original["RawGram"];obj=original["Objective"];
If[Length[vars]=!=8750||Length[eqs]=!=44648||Length[raw]=!=38,fail["source dimensions"]];
If[!MatchQ[Expand[eqs[[-2]]+2/5],_Symbol]||!MemberQ[vars,Expand[eqs[[-2]]+2/5]],fail["radius row"]];
eqs[[-2]]=Expand[eqs[[-2]]+2/5-target];
coeffs=<||>;dictionary={};realIds=<||>;realTable=<||>;
realId[r_Real]:=Module[{key=BinarySerialize[r],i},If[KeyExistsQ[realIds,key],Return[realIds[key]]];i=Length[realIds]+1;AssociateTo[realIds,key->i];AssociateTo[realTable,i->r];i];
protect[r_Real]:=realWrapper[realId[r]];protect[r_]:=r;
protectNumbers[expr_]:=expr/.{z_Complex/;Precision[z]=!=Infinity:>protect[Re[z]]+I protect[Im[z]],r_Real:>protect[r]};
identifier[v_]:=Module[{key,i,kind,label,unwrapped},key=BinarySerialize[v];If[KeyExistsQ[coeffs,key],Return[coeffs[key]]];unwrapped=If[Head[v]===realWrapper,v/.realWrapper[id_Integer]:>realTable[id],v];kind=If[Head[v]===realWrapper,"approximate",If[IntegerQ[v]||Head[v]===Rational,"rational","exact-other"]];label=ToString[unwrapped,InputForm];i=Length[coeffs]+1;AssociateTo[coeffs,key->i];Sow[{i,kind,label},"sourceCoefficients"];i];
section[dir_,name_,exprs_List,start_,sourceTag_]:=Module[{lo,hi,items,ca,positions,values,records,path,local},
 Do[hi=Min[lo+255,Length[exprs]];items=exprs[[lo;;hi]];
  ca=CoefficientArrays[protectNumbers[items],vars];If[Length[ca]>2,fail["nonlinear source"]];
  positions=If[Length[ca]==2,ca[[2]]["NonzeroPositions"],{}];values=If[Length[ca]==2,ca[[2]]["NonzeroValues"],{}];
  local=Reap[records=<|"offset"->lo-1,"rows"->Length[items],"constant"->(identifier/@Normal[ca[[1]]]),"positions"->positions,"values"->(identifier/@values),"raw_exact"->(FreeQ[#,_Real]&&FreeQ[#,_Complex?(Precision[#]=!=Infinity&)]&/@items)|>,"sourceCoefficients"];
  dictionary=Join[dictionary,Flatten[local[[2]],1]];path=FileNameJoin[{dir,name<>"-"<>IntegerString[lo,10,5]<>".json"}];Export[path,records,"RawJSON","Compact"->True];If[Mod[lo-1,4096]==0,status[sourceTag,<|"offset"->lo-1,"coefficients"->Length[coeffs]|>]],{lo,1,Length[exprs],256}]];
section[sourceDir,"eq",eqs,0,"equalities"];
Export[FileNameJoin[{sourceDir,"coefficients-after-eq.json"}],dictionary,"RawJSON","Compact"->True];
Export[FileNameJoin[{sourceDir,"eq-ready.json"}],<|"rows"->Length[eqs],"vars"->Length[vars],"radius"->ToString[target,InputForm],"radius_row"->Length[eqs]-1,"source"->source|>,"RawJSON"];
section[sourceDir,"objective",{obj},0,"objective"];
(* The full lower triangle is retained for exact pencil compilation. The antisymmetry equations are
   added to the affine source exactly as in the audited N=8 pipeline. *)
gcoeffs=<||>;gdictionary={};gRealIds=<||>;gRealTable=<||>;
gRealId[r_Real]:=Module[{key=BinarySerialize[r],i},If[KeyExistsQ[gRealIds,key],Return[gRealIds[key]]];i=Length[gRealIds]+1;AssociateTo[gRealIds,key->i];AssociateTo[gRealTable,i->r];i];
gprotect[r_Real]:=gRealWrapper[gRealId[r]];gprotect[r_]:=r;gprotectNumbers[e_]:=e/.{z_Complex/;Precision[z]=!=Infinity:>gprotect[Re[z]]+I gprotect[Im[z]],r_Real:>gprotect[r]};
gidentifier[v_]:=Module[{key,i,unwrapped},key=BinarySerialize[v];If[KeyExistsQ[gcoeffs,key],Return[gcoeffs[key]]];unwrapped=If[Head[v]===gRealWrapper,v/.gRealWrapper[id_Integer]:>gRealTable[id],v];i=Length[gcoeffs]+1;AssociateTo[gcoeffs,key->i];Sow[ToString[unwrapped,InputForm],"gSourceCoefficients"];i];
gsection[name_,rows_,start_]:=Module[{lo,hi,ca,pp,v,h,local},Do[hi=Min[lo+255,Length[rows]];ca=CoefficientArrays[gprotectNumbers[rows[[lo;;hi]]],vars];If[Length[ca]>2,fail["nonlinear Gram source"]];pp=If[Length[ca]==2,ca[[2]]["NonzeroPositions"],{}];v=If[Length[ca]==2,ca[[2]]["NonzeroValues"],{}];h=Normal[ca[[1]]];local=Reap[Export[FileNameJoin[{gramDir,name<>"-"<>IntegerString[lo,10,5]<>".json"}],<|"ids"->(start+Range[lo,hi]),"constant"->(gidentifier/@h),"positions"->pp,"values"->(gidentifier/@v)|>,"RawJSON","Compact"->True],"gSourceCoefficients"];gdictionary=Join[gdictionary,Flatten[local[[2]],1]];If[Mod[lo-1,4096]==0,status["gram",<|"offset"->lo-1,"coefficients"->Length[gcoeffs]|>]],{lo,1,Length[rows],256}]];
rawRows=Flatten[(#-Transpose[#])&/@raw];If[Length[rawRows]=!=15408,fail["Gram antisymmetry count"]];
(* The exact Gram source is already archived in exact-gram.  It is independent of
   the radius and is copied separately, avoiding a duplicate 160 MB export. *)
gsection["symrows",rawRows,29238];packed=Flatten[Table[Flatten[Table[m[[i,j]],{i,Length[m]},{j,i}]],{m,raw}]];gsection["packed",packed,0];
Export[FileNameJoin[{gramDir,"scalar-dictionary.json"}],gdictionary,"RawJSON","Compact"->True];
Export[FileNameJoin[{gramDir,"rows-ready.json"}],<|"physical_dimensions"->(Length/@raw),"symmetry_rows"->Length[rawRows],"lower_triangle_entries"->Length[packed],"packing"->"original lower triangle, row-major","all_scalar_coefficients_exact"->True,"congruence_scaling"->False|>,"RawJSON"];
Export[FileNameJoin[{sourceDir,"coefficients.json"}],dictionary,"RawJSON","Compact"->True];
Export[FileNameJoin[{out,"source-manifest.json"}],<|"source"->source,"N"->expectedN,"x2"->ToString[target,InputForm],"rows"->Length[eqs],"vars"->Length[vars],"dimensions"->(Length/@raw),"gram_entries"->Length[packed],"gram_packing"->"original lower triangle, row-major, no scaling","literal_reals_protected_before_sparse_assembly"->True|>,"RawJSON"];
status["complete",<|"rows"->Length[eqs],"variables"->Length[vars],"gram_entries"->Length[packed]|>];Quit[0];
