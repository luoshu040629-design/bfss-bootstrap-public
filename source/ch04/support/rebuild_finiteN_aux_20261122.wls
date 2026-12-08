(* Rebuild finite-N rows on the native component selectors, at the fixed radius.
   The archived floating components are not used as tensor entries. *)
expectedN=ToExpression[Environment["BFSS_PHYSICAL_N"]]; fixedDir = Environment["BFSS_FIXED_OUT"];
legacyDir = Environment["BFSS_LEGACY_DIR"];
symbolicDir = "D:/CodexRuns/bfss-level8-static/special-q-output-bases";
Get[legacyDir<>"/component_context.wls"];
wardMode = Environment["BFSS_FIXED_STAGE"]==="ward";
gramMode = Environment["BFSS_FIXED_STAGE"]==="gram";
fixedK = FileNameJoin[{fixedDir,Which[wardMode,"exact-ward",gramMode,"exact-gram",True,"exact-kinematics"]}];
If[!DirectoryQ[fixedK],CreateDirectory[fixedK]];
progress[tag_,info_:<||>] := Print[Join[<|"phase"->tag,"time"->DateString["ISODateTime"]|>,info]];
require[test_,msg_] := If[!TrueQ[test],progress["failed",<|"detail"->msg|>];Quit[2]];
selector[ns_,nv_] := selector[ns,nv]=Import[legacyDir<>"/kinematics/components-"<>ToString[ns]<>"s"<>ToString[nv]<>"v.wxf","WXF"]["Coordinates"];
Clear[coordsFor,values];
coordsFor[{}] = {{}};
axisOrder[fields_] := Join[Flatten@Position[fields,"Psi"],Flatten@Position[fields,"X"|"P"]];
coordsFor[fields_] := With[{ns=Count[fields,"Psi"],ord=Ordering[axisOrder[fields]]},
 (#[[ord]]&)/@selector[ns,Length[fields]-ns]];
canonicalColumns[fields_,coords_] := Module[{ns=Count[fields,"Psi"],ord=axisOrder[fields]},
 flatIndex[#[[ord]],componentDims[canonicalWord[ns,Length[fields]-ns]]]&/@coords];
structs=Import[legacyDir<>"/structures.wxf","WXF"];
bases=Select[BFSSGroundStateBootstrap`BFSSWords[5],BFSSGroundStateBootstrap`BFSSInvariantMultiplicity[#]>0&];
nativeRows[st_] := With[{c=coordsFor[Flatten[st]]},
 {Flatten[Table[cyclicRows[st,ti,c],{ti,Length[st]}]],hermitianRows[st,c]}];
If[wardMode,Get[FileNameJoin[{DirectoryName[$InputFileName],"n8_fixed_ward_basis_20261120.wl"}]]];
If[gramMode,Get[FileNameJoin[{DirectoryName[$InputFileName],"n8_fixed_gram_basis_20261120.wl"}]]];
requested=<||>;
values[{},c_] := {ConstantArray[1,Length[c]]};
values[fields_,c_] := Module[{ns=Count[fields,"Psi"],nv,key,cols},
 nv=Length[fields]-ns;key=ToString[{ns,nv},InputForm];cols=canonicalColumns[fields,c];
 AssociateTo[requested,key->Union[Lookup[requested,key,{}],cols]];
 ConstantArray[0,{Length[selector[ns,nv]],Length[c]}]];
requestFile=fixedK<>"/requested.wxf";
If[FileExistsQ[requestFile],requested=Import[requestFile,"WXF"],
 progress["collecting native tensor coordinates",<|"structures"->Length[structs]|>];
 Which[gramMode,Do[progress["collecting Gram irrep",<|"irrep_block"->groupIndexNative|>];visitGram[groupIndexNative,True],{groupIndexNative,Length[gramArchive]}],
   wardMode,
   Do[wardRows[w],{w,wardWords}];
   Do[If[!MemberQ[{{2,6},{4,3}},g],values[canonicalWord@@g,wardSelect@@g]],
    {g,DeleteDuplicates[({Count[#,"Psi"],Length[#]-Count[#,"Psi"]}& /@ (Prepend[#,"Psi"]& /@wardWords))]}],
   True,Do[nativeRows[st],{st,structs}];Do[gaugeRows[b],{b,bases}]];
 Export[requestFile,requested,"WXF"]];
samplePoly[poly_,cols_,dims_] := Module[{terms,heads,coeff,rad,indices,idx,table},
 require[FreeQ[poly,_Real],"an inexact polynomial"];
 terms=If[Head[poly]===Plus,List@@poly,{poly}];heads=Sort[DeleteDuplicates[Head/@Variables[poly]]];
 require[Length[heads]===Length[dims],"polynomial axes"];
 rad=radices[dims];
 indices=(Last/@SortBy[Cases[#,h_Symbol[i_Integer]/;MemberQ[heads,h]:>{h,i},Infinity],First])&/@terms;
 idx=(1+(#-1).rad)&/@indices;require[DuplicateFreeQ[idx],"duplicate polynomial component"];
 coeff=terms/.h_[i_Integer]:>1;require[VectorQ[coeff,NumericQ],"symbolic coefficients"];
 table=AssociationThread[idx,coeff];Lookup[table,cols,0]];
tables=<||>;indicesByFamily=<||>;
Do[
 {ns,nv}=ToExpression[key];cols=requested[key];dims=componentDims[canonicalWord[ns,nv]];
 familyName=StringJoin[ConstantArray["s",ns],ConstantArray["v",nv]];
 cache=fixedK<>"/components-"<>familyName<>".wxf";
 nChannel=Length[selector[ns,nv]];
 If[FileExistsQ[cache], saved=Import[cache,"WXF"];require[saved["columns"]===cols,"cached columns"];V=saved["matrix"],
   progress["extracting exact tensor components",<|"family"->familyName,"columns"->Length[cols],"channels"->nChannel|>];
   V=Which[
    {ns,nv}==={0,8},pairingValues[coordinates[#,dims]&/@cols],
    ns===6&&nv===0,Table[rr=Import["D:/CodexRuns/bfss-level8-static/psi6-symbolic-checkpoints/basis-channel-"<>IntegerString[ch,10,2]<>".wxf","WXF"];
      Flatten[rr][[cols]]//Normal,{ch,nChannel}],
    ns===4&&MemberQ[{1,2},nv],rr=Import["D:/CodexRuns/bfss-level8plus-cross-psd-20261012/entries/exact-4s"<>ToString[nv]<>"v.wxf","WXF"];
      Normal[ArrayReshape[rr,{nChannel,Times@@dims}][[All,cols]]],
    ns===2&&MemberQ[{3,4,5},nv],
      Table[poly=Import[symbolicDir<>"/"<>familyName<>"/channel-"<>IntegerString[ch,10,3]<>".wxf","WXF"];
        samplePoly[poly,cols,dims],{ch,nChannel}],
    True,rr=BFSSGroundStateBootstrap`BFSSInvariantTensorBasis[canonicalWord[ns,nv]];
      Normal[ArrayReshape[rr,{nChannel,Times@@dims}][[All,cols]]]];
   require[Dimensions[V]==={nChannel,Length[cols]}&&FreeQ[V,_Real],"exact component matrix "<>familyName];
   Export[cache,<|"columns"->cols,"matrix"->V|>,"WXF"];Clear[rr,poly]];
 AssociateTo[tables,key->V];AssociateTo[indicesByFamily,key->AssociationThread[cols,Range[Length[cols]]]];
 ,{key,Keys[requested]}];
Clear[values];values[{},c_]:={ConstantArray[1,Length[c]]};
values[fields_,c_] := Module[{ns=Count[fields,"Psi"],family,idx},
 family=ToString[{ns,Length[fields]-ns},InputForm];idx=Lookup[indicesByFamily[family],canonicalColumns[fields,c]];
 require[FreeQ[idx,_Missing],"uncollected tensor components"];tables[family][[All,idx]]];
If[gramMode,
 Do[progress["recompiling Gram irrep",<|"irrep_block"->groupIndexNative|>];visitGram[groupIndexNative,False],{groupIndexNative,Length[gramArchive]}];
 Export[fixedK<>"/completed.json",<|"complex_irrep_blocks"->Length[gramArchive],"physical_gram_blocks"->2 Length[gramArchive],
   "Hermitian_irrep_metric_checks"->gramProof,"exact_tensor_components"->True|>,"RawJSON"];progress["complete"];Quit[0]];
If[wardMode,
 selectorChecks=verifyWardSelectors[];
 Do[path=fixedK<>"/ward-"<>IntegerString[i,10,4]<>".wxf";
  If[!FileExistsQ[path],rs=wardRows[wardWords[[i]]];
   require[FreeQ[rs,_Real],"inexact component Ward tensor"];
   Export[path,<|"Word"->wardWords[[i]],"Equations"->rs,"ArchivedRows"->wardOldLengths[[i]]|>,"WXF"]];
  If[Mod[i,25]==0,progress["exact Ward words",<|"completed"->i,"total"->Length[wardWords]|>]],{i,Length[wardWords]}];
 Export[fixedK<>"/completed.json",<|"words"->Length[wardWords],"archived_complex_rows"->Total[wardOldLengths],
   "component_selector_checks"->selectorChecks,"exact_sources_only"->True|>,"RawJSON"];progress["complete"];Quit[0]];
Do[
 path=fixedK<>"/structure-"<>IntegerString[i,10,4]<>".wxf";
 If[!FileExistsQ[path],
  rs=nativeRows[structs[[i]]]/.invN2->1/(expectedN^2);
  require[FreeQ[rs,_Real],"inexact kinematic row"];
  Export[path,<|"Structure"->structs[[i]],"Cyclicity"->rs[[1]],"Hermiticity"->rs[[2]]|>,"WXF"]];
 If[Mod[i,100]==0,progress["exact structures",<|"completed"->i,"total"->Length[structs]|>]],
 {i,Length[structs]}];
Do[
 path=fixedK<>"/gauge-"<>IntegerString[i,10,3]<>".wxf";If[!FileExistsQ[path],
 rs=gaugeRows[bases[[i]]]/.invN2->1/(expectedN^2);require[FreeQ[rs,_Real],"inexact Gauss row"];
 Export[path,<|"Base"->bases[[i]],"Expressions"->rs|>,"WXF"]],{i,Length[bases]}];
Export[fixedK<>"/completed.json",<|"N"->8,"structures"->Length[structs],"gauge_words"->Length[bases],
 "families"->Length[requested],"component_counts"->Map[Length,requested],
 "exact_sources_only"->True|>,"RawJSON"];progress["complete"];Quit[0];
