(* Same complete thermal constraints, exact source, fixed T and radius. *)
$HistoryLength=0;$MaxExtraPrecision=10000;
taskRoot=DirectoryName[$InputFileName];root=taskRoot<>"/full-exact-20261019";
Get[Nest[DirectoryName,DirectoryName[$InputFileName],3]<>"/source/common/static_wolfram/BFSSGroundStateBootstrap.wl"];
stage[s_,extra_:<||>]:=(Print[s," ",InputForm[extra]];Export[root<>"/assembly-progress.json",Join[<|"Stage"->s,"Updated"->DateString["ISODateTime"],"MemoryBytes"->MemoryInUse[]|>,extra],"RawJSON"]);
blocks=Table[path=root<>"/blocks/full-"<>ToString[b]<>"/ABC.wxf";If[!FileExistsQ[path],Print["MISSING_EXACT_BLOCK ",b];Quit[40]];
 q=Import[path,"WXF"];If[!TrueQ[q["Audit"]["SourceExact"]],Quit[41]];q,{b,17}];
oldRoot="D:/CodexRuns/bfss-energy-20261008";
oldGrams=Import[oldRoot<>"/precise-grams-L8.wxf","WXF"];
oldDyn=Import[oldRoot<>"/precise-dynamics-L8.wxf","WXF"]["Blocks"];
old6=Values[Get["D:/CodexRuns/bfss-level6-corrected-20261006/psd-level6-checkpoint.wl"]];
ir[b_]:=First[b["Operators"]]["Irrep"];
find[rep_]:=First@FirstPosition[ir/@blocks,rep];
operatorMap[big_,small_]:=Flatten[FirstPosition[big,#]&/@small];
If[Total[Length[#["Operators"]]&/@blocks]!=139,Quit[42]];
Do[If[blocks[[b,"Operators"]]=!=oldGrams[[b,"Operators"]],Print["OPERATOR_COVERAGE_MISMATCH ",b];Quit[43]],{b,17}];
words=Select[Rest[BFSSWords[8]],BFSSInvariantMultiplicity[#]>0&];
words=Union[words,Import["D:/CodexRuns/bfss-energy-eeb-fullspace-20261017/degree9-kinematics/words.json","RawJSON"]];
kin=Flatten[Table[path=root<>"/kinematics/word-"<>StringRiffle[w,"-"]<>".wxf";
 If[!FileExistsQ[path],Print["MISSING_EXACT_WORD ",w];Quit[44]];
 q=Import[path,"WXF"];If[!TrueQ[q["Exact"]],Quit[45]];q["Expressions"],{w,words}]];
lowRules={BFSSGroundStateBootstrap`Private`bfssMoment[{"X","X"},1]->3707/9000,
 BFSSGroundStateBootstrap`Private`bfssMoment[{"X","P"},1]->1/2,
 BFSSGroundStateBootstrap`Private`bfssMoment[{"P","X"},1]->-1/2,
 BFSSGroundStateBootstrap`Private`bfssMoment[{"Psi","Psi"},1]->1/2};
If[!TrueQ[Import[taskRoot<>"/exact-loworder-audit.json","RawJSON"]["Passed"]],Quit[46]];
blocks=blocks/.lowRules;kin=kin/.lowRules;
moments=DeleteDuplicates@Cases[{blocks,kin},_BFSSGroundStateBootstrap`Private`bfssMoment|_bfssX8PairingMoment,Infinity];
nm=Length[moments];re=Table[Symbol["exactRe$"<>ToString[j]],{j,nm}];im=Table[Symbol["exactIm$"<>ToString[j]],{j,nm}];vars=Join[re,im];
labels=Join[("Re:"<>ToString[#,InputForm]&/@moments),("Im:"<>ToString[#,InputForm]&/@moments)];
rules=Dispatch[Thread[moments->re+I im]];
tr[e_]:=ComplexExpand[Re[e/.rules]];ti[e_]:=ComplexExpand[Im[e/.rules]];
zero[e_]:=DeleteCases[Join[tr/@Flatten[{e}],ti/@Flatten[{e}]],0];
rf[e_]:=Module[{r,s,q},r=Map[tr,e,{2}];s=Map[ti,e,{2}];q=ArrayFlatten[{{r,-s},{s,r}}];Expand[(q+Transpose[q])/2]];
newHermitian[prefix_,n_]:=Module[{r,s,new},
 r=Table[If[i<=j,Symbol[prefix<>"R"<>ToString[i]<>"$"<>ToString[j]],Symbol[prefix<>"R"<>ToString[j]<>"$"<>ToString[i]]],{i,n},{j,n}];
 s=Table[Which[i==j,0,i<j,Symbol[prefix<>"I"<>ToString[i]<>"$"<>ToString[j]],True,-Symbol[prefix<>"I"<>ToString[j]<>"$"<>ToString[i]]],{i,n},{j,n}];
 new=Join[Flatten[Table[r[[i,j]],{i,n},{j,i,n}]],Flatten[Table[s[[i,j]],{i,n},{j,i+1,n}]]];
 vars=Join[vars,new];labels=Join[labels,("Aux:"<>ToString[#,InputForm]&/@new)];r+I s];
eq=zero[kin];cones={};inventory={};exposure={};
nodes={0,(6-Sqrt[6])/10,(6+Sqrt[6])/10};weights={1/9,(16+Sqrt[6])/36,(16-Sqrt[6])/36};
addStatic[b_,indices_]:=Module[{a=b["A"][[indices,indices]]},eq=Join[eq,zero[a-ConjugateTranspose[a]]];AppendTo[cones,rf[a]]];
addEEB[b_,ss_,level_,space_]:=Module[{a,bb,c,n,zz,tt,zchain,group,prefix,start,ids,u,v,ex,witness,faceRows},
 a=b["A"][[ss,ss]];bb=b["B"][[ss,ss]];c=b["C"][[ss,ss]];n=Length[ss];
 eq=Join[eq,zero[a-ConjugateTranspose[a]],zero[bb-ConjugateTranspose[bb]],zero[c-ConjugateTranspose[c]]];
 prefix="ExactG"<>ToString[Length[inventory]+1];
 zz=Table[newHermitian[prefix<>"Z"<>ToString[h]<>"$",n],{h,3}];
 tt=Table[newHermitian[prefix<>"T"<>ToString[h]<>"$",n],{h,2}];
 AppendTo[tt,(-2c/8-weights[[1]]tt[[1]]-weights[[2]]tt[[2]])/weights[[3]]];
 zchain=Prepend[zz,bb];start=Length[cones]+1;
 group=Join[{a,bb},Table[ArrayFlatten[{{zchain[[h]],zchain[[h+1]]},{zchain[[h+1]],a}}],{h,3}],
  Table[If[h==1,ArrayFlatten[{{Last[zz]-a-tt[[h]],0a},{0a,a}}],
   ArrayFlatten[{{Last[zz]-a-tt[[h]],-tt[[h]]},{-tt[[h]],a/nodes[[h]]-tt[[h]]}}]],{h,3}]];
 (* Positive exposure of the identity channel gives exact null equations.
    Original PSD matrices remain in the model. *)
 ids=Select[Range[n],TrueQ[tr[a[[#,#]]]==1]&&TrueQ[tr[bb[[#,#]]]==1]&&TrueQ[tr[c[[#,#]]]==0]&];
 Do[u=UnitVector[2n,id]-UnitVector[2n,n+id];v=UnitVector[2n,id];
  ex=Expand[Sum[2^(h-1)u.group[[h+2]].u,{h,3}]+8Sum[weights[[h]]v.group[[h+5]].v,{h,3}]];
  If[!TrueQ[FullSimplify[tr[ex]]==0]||!TrueQ[FullSimplify[ti[ex]]==0],Print["IDENTITY_EXPOSURE_FAILED"];Quit[47]];
  faceRows=Join[Flatten[Table[group[[h+2]].u,{h,3}]],Flatten[Table[group[[h+5]].v,{h,3}]]];
  eq=Join[eq,zero[faceRows]];
  AppendTo[exposure,<|"Group"->Length[inventory]+1,"Identity"->id,"ExactPositiveExposure"->True,"AllOriginalPSDRetained"->True|>],{id,ids}];
 cones=Join[cones,rf/@group];
 AppendTo[inventory,<|"Level"->level,"Space"->space,"Irrep"->ir[b],"Sources"->n,"Operators"->b["Operators"][[ss]],"PSDIndices"->Range[start,start+7]|>];
 stage["exact-EEB-assembled",KeyDrop[Last[inventory],"Operators"]]];
(* Reproduce original order: level8 static and nested EEB, then level6,
   then all 139 sources. Operators determine all subset maps. *)
Do[addStatic[b,Range[Length[b["Operators"]]]],{b,blocks}];
g8=Prepend[Select[oldDyn,Length[#["SourceIndices"]]>0&&!(ir[#]==={1,0,0,0}&&Length[#["SourceIndices"]]==2)&],Join[SelectFirst[oldDyn,ir[#]==={1,0,0,0}&],<|"SourceIndices"->{1,2}|>]];
Do[addEEB[blocks[[find[ir[d]]]],d["SourceIndices"],8,"nested"],{d,g8}];
Do[b=blocks[[find[ir[g]]]];om=operatorMap[b["Operators"],g["Operators"]];addStatic[b,om],{g,old6}];
fw=<|"X"->1,"P"->2,"Psi"->3/2|>;ww[w_]:=Total[Lookup[fw,w]];
g6=Select[old6,AnyTrue[#["Operators"],ww[#["Word"]]<=2&]&];
g6=Prepend[Select[g6,ir[#]=!={1,0,0,0}&],SelectFirst[g6,ir[#]==={1,0,0,0}&]];
Do[b=blocks[[find[ir[g]]]];ss=Select[g["Operators"],ww[#["Word"]]<=2&];om=operatorMap[b["Operators"],ss];addEEB[b,om,6,"nested"],{g,g6}];
Do[addEEB[b,Range[Length[b["Operators"]]],8,"full"],{b,blocks}];
kinetic=-9BFSSGroundStateBootstrap`Private`bfssMoment[{"P","P"},1]/2;
ag=blocks[[find[{0,1,0,0}]]];ai=First@FirstPosition[Lookup[ag["Operators"],"Word"],{"X","X"}];potential=ag["A"][[ai,ai]]/2;
vc=Expand[blocks[[find[{1,0,0,0}],"C"]][[1,2]]];
vm=DeleteDuplicates@Cases[vc,_BFSSGroundStateBootstrap`Private`bfssMoment,Infinity];
bos=vc/.Thread[Select[vm,!FreeQ[#,"Psi"]&]->0];fermion=vc-bos;
eq=Join[eq,zero[-2kinetic+4potential+fermion],zero[bos-4potential],{ti[kinetic],ti[potential],ti[fermion]}];
energy=tr[kinetic+potential+fermion];eq=DeleteDuplicates[DeleteCases[Expand[eq],0]];
If[Length[cones]!=291||Length[inventory]!=33,Print["INCOMPLETE_INVENTORY ",{Length[cones],Length[inventory]}];Quit[48]];
AppendTo[cones,{{energy}}];
If[!FreeQ[{eq,cones,energy},_Real],Print["INEXACT_FINAL_SOURCE"];Quit[49]];
Export[root<>"/model.wxf",<|"Variables"->vars,"VariableLabels"->labels,"Equalities"->eq,"PSD"->cones,"Energy"->energy,
 "Kinetic"->tr[kinetic],"Potential"->tr[potential],"Fermion"->tr[fermion],"Inventory"->inventory,"Exposure"->exposure,
 "Temperature"->1/2,"Radius"->3707/9000,"SourceExact"->True,"PhysicalVariables"->2nm,"LowRules"->lowRules|>,"WXF"];
Export[root<>"/assembly-audit.json",<|"Passed"->True,"SourceExact"->True,"Channels"->139,"Groups"->33,"Cones"->292,
 "Variables"->Length[vars],"PhysicalVariables"->2nm,"EqualityRows"->Length[eq],"WordCount"->Length[words],"LowMomentExactProof"->taskRoot<>"/exact-loworder-audit.json",
 "RadauM"->3,"RootK"->3,"InvertibleRadauCongruence"->True,"AllOriginalPSDRetained"->True,"Exposure"->exposure|>,"RawJSON"];
stage["completed"];Quit[];
