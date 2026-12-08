(* Independent exact low-order thermal identities; no decimal rationalization. *)
$HistoryLength=0;$MaxExtraPrecision=10000;
root=DirectoryName[$InputFileName];
Get[Nest[DirectoryName,DirectoryName[$InputFileName],3]<>"/source/common/static_wolfram/BFSSGroundStateBootstrap.wl"];
stage[s_]:=(Print[s];Export[root<>"/exact-loworder-progress.json",<|"Stage"->s,"MemoryBytes"->MemoryInUse[],"Updated"->DateString["ISODateTime"]|>,"RawJSON"]);
Clear[exactInvariant];
exactInvariant[reps_List]:=exactInvariant[reps]=Block[
 {Global`a,Global`b,Global`c,Global`d,Global`e,Global`f,Global`g,Global`h,Global`i,Global`j,Global`k,Global`l,Global`m,Global`n,Global`o,Global`p,Global`q,Global`r,Global`s,Global`t,Global`u,Global`v,Global`w,Global`x,Global`y,Global`z},
 Module[{polys,heads,dims,formalDims,ordering,groups,tensor},
 polys=GroupMath`Invariants[GroupMath`SO9,reps,GroupMath`NormalizeAndSymmetrize->False];
 If[!FreeQ[polys,_Real],Print["INEXACT_POLYNOMIAL"];Quit[2]];
 heads=Sort[DeleteDuplicates[Cases[polys,h_Symbol[i_Integer]:>h,Infinity]]];
 dims=GroupMath`DimR[GroupMath`SO9,#]&/@reps;
 formalDims=Table[Max[Cases[polys,h_[i_Integer]/;h===head:>i,Infinity]],{head,heads}];
 If[formalDims=!=dims,ordering=Ordering[Table[{-dims[[q]],reps[[q]],False,q},{q,Length[reps]}]];
  If[formalDims=!=dims[[ordering]],Print["BAD_ORDER ",InputForm[{reps,formalDims,dims}]];Quit[3]];
  polys=polys/.Thread[heads->heads[[ordering]]]];
 groups=Table[Select[Variables[polys],Head[#]===h&],{h,heads}];
 tensor=Table[Module[{terms,indices,coefs},terms=If[Head[p]===Plus,List@@p,{p}];
   indices=Function[t,Table[First@Cases[t,h_[i_Integer]/;h===heads[[j]]:>i,Infinity],{j,Length[heads]}]]/@terms;
   coefs=terms/.Thread[Flatten[groups]->1];
   ArrayReshape[SparseArray[MapThread[Rule,{indices,coefs}],dims],{Times@@dims}]],{p,polys}];
 ArrayReshape[SparseArray[tensor],Prepend[dims,Length[polys]]]
 ]];
repOf["X"|"P"]={1,0,0,0};repOf["Psi"]={0,0,0,1};
BFSSGroundStateBootstrap`BFSSInvariantTensorBasis[fields_List]:=exactInvariant[repOf/@fields];
Clear[BFSSGroundStateBootstrap`Private`irrepCGCached];
BFSSGroundStateBootstrap`Private`irrepCGCached[word_List,rep_List]:=exactInvariant[Prepend[repOf/@word,rep]];
mv[w_]:=BFSSGroundStateBootstrap`Private`momentVector[w];
moment[w_,i_:1]:=BFSSGroundStateBootstrap`Private`bfssMoment[w,i];
op[w_,ir_,k_:1]:=<|"Word"->w,"Irrep"->ir,"Occurrence"->k|>;
entry[a_,b_]:=BFSSGroundStateBootstrap`Private`positivityEntry[a,b];
vec={1,0,0,0};spin={0,0,0,1};vo={op[{"X"},vec],op[{"P"},vec]};
stage["exact-vector-Gram-and-Hamiltonian"];
aa=Table[entry[a,b],{a,vo},{b,vo}];
force=Get["C:/Users/HUAWEI/Documents/Codex/2026-07-26/jie/output/bfss/bfss-vector-force-channels.wl"];
cp[a_]:=-Sum[force["XXXCoefficients"][[k]]entry[a,op[{"X","X","X"},vec,k]],{k,3}]-First[force["PsiPsiCoefficient"]]entry[a,op[{"Psi","Psi"},vec]];
cc=Table[{entry[a,Last[vo]],cp[a]},{a,vo}];
(* One-fermion Hamiltonian action from the exact Clifford invariant. *)
gamma=BFSSGroundStateBootstrap`Private`physicalGammaOneCached[];
cg=BFSSGroundStateBootstrap`Private`irrepCGCached[{"Psi"},spin][[1]];
metric=BFSSGroundStateBootstrap`Private`invariantMetric["Psi"];
direct[fields_,right_]:=Module[{basis,bb,lr,rr},
 basis=BFSSInvariantTensorBasis[fields];bb=ArrayReshape[basis,{Length[basis],16,144}];
 lr=ArrayReshape[cg,{16,16}];rr=ArrayReshape[right,{16,144}];
 Table[Total[Flatten[(Conjugate[lr].(Transpose[metric].bb[[q]]))rr]],{q,Length[bb]}].mv[fields]];
cf=direct[{"Psi","X","Psi"},gamma]-direct[{"Psi","Psi","X"},Transpose[gamma,{1,3,2}]];
stage["exact-cyclicity-and-Hermiticity"];
words=Select[Rest[BFSSWords[5]],BFSSInvariantMultiplicity[#]>0&];
eqc=DeleteCases[Flatten[BFSSGroundStateBootstrap`Private`cyclicityEquationForWord/@words]/.Equal->Subtract,True|0];
(* Reproduce the source's linear word-reversal identities. Actual adjoint
   conditions are imposed separately on the raw A and C matrices below. *)
eqh=DeleteCases[Flatten[BFSSGroundStateBootstrap`Private`hermiticityEquationForWord/@words]/.Equal->Subtract,True|0];
moments=DeleteDuplicates@Cases[{eqc,eqh,aa,cc,cf},_BFSSGroundStateBootstrap`Private`bfssMoment,Infinity];
nr=Array[er,Length[moments]];ni=Array[ei,Length[moments]];
rules=Thread[moments->nr+I ni];vars=Join[nr,ni];
tr[e_]:=ComplexExpand[Re[e/.rules]];ti[e_]:=ComplexExpand[Im[e/.rules]];
extra={moment[{"X","X"}]-exactRadius,moment[{"X","P"}]+moment[{"P","X"}],cc[[1,2]]-cc[[2,1]]};
rawAdjoint=Flatten[{ComplexExpand[(aa/.rules)-ConjugateTranspose[aa/.rules]],ComplexExpand[(cc/.rules)-ConjugateTranspose[cc/.rules]]}];
eq=DeleteDuplicates@DeleteCases[Join[tr/@eqc,ti/@eqc,tr/@eqh,ti/@eqh,tr/@extra,ti/@extra,
 ComplexExpand[Re[#]]&/@rawAdjoint,ComplexExpand[Im[#]]&/@rawAdjoint,{ti[cf]}],0];
If[!FreeQ[{eq,aa,cc,cf},_Real],Print["INEXACT_RESULT"];Quit[4]];
stage["exact-linear-elimination"];
ca=CoefficientArrays[eq,vars];aug=ArrayFlatten[{{Normal[ca[[2]]],Transpose[{Normal[ca[[1]]]}]}}];
rr=RowReduce[aug];piv=Table[If[AllTrue[row,TrueQ[#==0]&],0,First@FirstPosition[row,x_/;!TrueQ[x==0],Missing[],{1},Heads->False]],{row,rr}];
If[MemberQ[piv,Length[vars]+1],Print["EXACT_IDENTITY_CONTRADICTION"];Quit[5]];
sol=MapThread[If[#2==0,Nothing,vars[[#2]]->-Last[#1]-Sum[If[j==#2,0,#1[[j]]vars[[j]]],{j,Length[vars]}]]&,{rr,piv}];
reduce[e_]:=FullSimplify[tr[e]/.sol];
values=<|"A"->Map[reduce,aa,{2}],"C"->Map[reduce,cc,{2}],"FermionC"->reduce[cf],
 "Kinetic"->reduce[-9moment[{"P","P"}]/2],"FermionEnergy"->reduce[144I moment[{"X","Psi","Psi"}]]|>;
pot=entry[op[{"X","X"},{0,1,0,0}],op[{"X","X"},{0,1,0,0}]]/2;
values=Join[values,<|"Potential"->reduce[pot],"FermionA"->reduce[entry[op[{"Psi"},spin],op[{"Psi"},spin]]]|>];
physicalRules=Solve[{values["Kinetic"]==physicalK,values["FermionEnergy"]==physicalF},
 {er[38],ei[8]}][[1]];
physical=Map[FullSimplify[#/.physicalRules]&,values];
expected=<|"A"->{{9exactRadius,9/2},{9/2,2physicalK}},
 "C"->{{9/2,2physicalK},{2physicalK,72exactRadius}},"FermionC"->-2physicalF,
 "Kinetic"->physicalK,"FermionEnergy"->physicalF,"Potential"->physicalK/2-physicalF/4,"FermionA"->8|>;
exactChecks=AssociationMap[TrueQ[FullSimplify[physical[#]==expected[#]]]&,Keys[expected]];
If[!And@@Values[exactChecks],Print["PHYSICAL_IDENTITY_CHECK_FAILED ",InputForm[physical]," ",InputForm[exactChecks]];Quit[7]];
If[!And@@(TrueQ[#==0]&/@FullSimplify[eq/.sol]),Print["ELIMINATION_REPLAY_FAILED"];Quit[6]];
(* Compare independently regenerated expressions with the source tensors
   used by the original nested level-6 model, before numerical elimination. *)
sourceRoot="D:/CodexRuns/bfss-energy-20261008";
sg=Import[sourceRoot<>"/precise-grams-L8.wxf","WXF"]/.v_Real:>Rationalize[v,0];
sd=Import[sourceRoot<>"/precise-dynamics-L8.wxf","WXF"]["Blocks"]/.v_Real:>Rationalize[v,0];
svg=SelectFirst[sg,First[#["Operators"]]["Irrep"]===vec&];
svd=SelectFirst[sd,First[#["Operators"]]["Irrep"]===vec&];
sfg=SelectFirst[sg,First[#["Operators"]]["Irrep"]===spin&];
sfd=SelectFirst[sd,First[#["Operators"]]["Irrep"]===spin&];
diff=Flatten[{aa-svg["Matrix"][[1;;2,1;;2]],cc-svg["Matrix"][[1;;2,All]].svd["Generator"][[All,1;;2]],
 cf-First[sfg["Matrix"]].sfd["Generator"][[All,1]]}];
diffca=CoefficientArrays[diff,moments];sourceError=Max[0,Abs[Flatten[Normal/@diffca]]];
If[!NumberQ[sourceError]||sourceError>10^-60,Print["SOURCE_REGRESSION_FAILED ",sourceError];Quit[8]];
(* Portable exact rows, so an independent Python process can replay the
   identity reduction without running GroupMath or Wolfram. Radius stays a
   symbolic coordinate; no temperature/radius rounding enters this export. *)
portableVars=Append[vars,exactRadius];
exactRows[expr_]:=Module[{a=CoefficientArrays[Flatten[{expr}],portableVars],rows},
 If[Length[a]>2,Print["NONLINEAR_LOW_ORDER_EXPORT"];Quit[9]];
 rows=MapThread[Prepend,{Normal[a[[2]]],Normal[a[[1]]]}];
 Map[StringReplace[ToString[#,InputForm]," "->""]&,rows,{2}]];
rawObservables=Join[Flatten[aa],Flatten[cc],{cf,-9moment[{"P","P"}]/2,
 144I moment[{"X","Psi","Psi"}],pot,entry[op[{"Psi"},spin],op[{"Psi"},spin]]}];
Export[root<>"/exact-loworder-linear.json",<|"CoefficientField"->"Q","Variables"->(ToString[#,InputForm]&/@portableVars),
 "RadiusColumnZeroBased"->Length[vars],"Equalities"->exactRows[eq],"ObservableRows"->exactRows[tr/@rawObservables],
 "ObservableOrder"->{"A11","A12","A21","A22","C11","C12","C21","C22","Cf","K","F","V","Af"}|>,"RawJSON"];
Export[root<>"/exact-loworder.wxf",<|"Moments"->moments,"Variables"->vars,"Rules"->rules,"Equalities"->eq,"Solution"->sol,"Reduced"->values,"Exact"->True|>,"WXF"];
Export[root<>"/exact-loworder-values.txt",ToString[values,InputForm],"Text"];
Export[root<>"/exact-loworder-audit.json",<|"Passed"->True,"ExactPolynomialInvariants"->True,
 "NoDecimalRationalization"->True,"NoCoefficientCutoff"->True,"Equalities"->Length[eq],
 "Variables"->Length[vars],"EqualityReplayExact"->True,"PhysicalIdentityChecks"->exactChecks,
 "OriginalLowOrderSourceCoefficientDifference"->N[sourceError,16],"OriginalSourceRegressionPassed"->True,
 "EnergyIdentity"->"E = 3 K / 2 + 3 F / 4","SpinorIdentity"->"C_psi = -2 F",
 "VectorA"->{{"9 r","9/2"},{"9/2","2 K"}},"VectorC"->{{"9/2","2 K"},{"2 K","72 r"}},
 "Scope"->"Exact low-order subsystem; full 139-channel coefficient regeneration not claimed"|>,"RawJSON"];
Print["EXACT_LOW_ORDER ",InputForm[values]];stage["completed"];Quit[];
