Begin["GroupMath`Private`"];
Options[bfssBranchInvariants]=Options[GroupMath`Invariants];
bfssBranchInvariants[groupOriginal_,rOriginalIn_,OptionsPattern[]]:=Module[{rOriginalIn2,distFieds,distFiedsOriginal,auxOrderingReps, orderingReps,orderingRepsInv,nSinglet,rOriginal,ruleToRepositionReps,result,variables,tensors,pU1s,pNonU1s,hyperchargesSum,group,r,cjs,cjsOriginal,rotationToTheSymbols,variablesToRotate,rotationRules,aux4,aux5,aux6,cjsFcts,cjsTable,orthogonalizeSnGenerators},

rOriginalIn2=SimpleRepInputConversion[groupOriginal,#]&/@rOriginalIn;

(* Option allows to conjugate the representations given as input. By default, no conjugation is done *)
cjs=If[OptionValue[Conjugations]==={},ConstantArray[False,Length[rOriginalIn2]],OptionValue[Conjugations]];
distFieds=If[OptionValue[DistinguishFields]===False, Position[DeleteDuplicates[MapThread[List,{rOriginalIn2,cjs}]],#][[1,1]]&/@MapThread[List,{rOriginalIn2,cjs}],OptionValue[DistinguishFields]];

(* cjsTable contains the conjugation information for each field AND each gauge factor group. This feature is useful to deal with the Lorentz group *)
If[!IsSimpleGroupQ[groupOriginal],
cjsFcts=If[OptionValue[FactorGroupExtraConjugation]==={},ConstantArray[False,Length[groupOriginal]],OptionValue[FactorGroupExtraConjugation]],
cjsFcts=If[OptionValue[FactorGroupExtraConjugation]==={},False,OptionValue[FactorGroupExtraConjugation]];
];
If[!IsSimpleGroupQ[groupOriginal],
cjsTable=Table[i==j,{i,cjs},{j,cjsFcts}],
cjsTable=Flatten[Table[i==cjsFcts,{i,cjs}]];
];


(* [TAG-A] Make sure that providing a permutation of the input reps does not lead to a different result (ie, introduction of phases) appart from a trivial change of letter *)
(* Sorts according to {-<dimension of rep>, <Dynkin coefficients of rep>, <conjugated?>, <position of rep as given by the user>}, *)
If[IsSimpleGroupQ[groupOriginal],
auxOrderingReps=Table[{-DimR[groupOriginal,rOriginalIn2[[i]]],rOriginalIn2[[i]],cjs[[i]],i},{i,Length[rOriginalIn2]}];,
auxOrderingReps=Table[{-Times@@DimR[groupOriginal,rOriginalIn2[[i]]],rOriginalIn2[[i]],i},{i,Length[rOriginalIn2]}];
];

orderingReps=Ordering[auxOrderingReps];
orderingRepsInv=Table[Position[orderingReps,i][[1,1]],{i,Length[rOriginalIn2]}];
ruleToRepositionReps=Table[ToExpression[FromCharacterCode[96+i]]->ToExpression[FromCharacterCode[96+orderingReps[[i]]]],{i,Length[rOriginalIn2]}];
rOriginal=rOriginalIn2[[orderingReps]];
cjsOriginal=cjs;
distFiedsOriginal=distFieds;
cjs=cjs[[orderingReps]];
distFieds=distFieds[[orderingReps]];
(* rOriginal=rOriginalIn2; *)


(* Deal with U1's *)
If[groupOriginal===ConstantArray[U1,Length[groupOriginal]]&&E^(I FullSimplify[Sum[rOriginal[[i]]If[cjs[[i]],-1,1],{i,Length[rOriginal]}]])===If[Length[groupOriginal]==0,1,ConstantArray[1,Length[groupOriginal]]],result={Product[ToExpression[FromCharacterCode[96+i]],{i,Length[rOriginal]}]};variables=Table[{ToExpression[FromCharacterCode[96+i]]},{i,Length[rOriginal]}];Goto[end\[UnderBracket]part\[UnderBracket]of\[UnderBracket]Invariants]];
If[groupOriginal===ConstantArray[U1,Length[groupOriginal]]&&E^(I FullSimplify[Sum[rOriginal[[i]]If[cjs[[i]],-1,1],{i,Length[rOriginal]}]])!=1,result={};variables={};Goto[end\[UnderBracket]part\[UnderBracket]of\[UnderBracket]Invariants]];

(* Remove U1s and hypercharges *)
pU1s=Flatten[Position[groupOriginal,U1]];
pNonU1s=Flatten[Position[groupOriginal,x_/;x!=U1,{1}]];
hyperchargesSum=FullSimplify[Sum[rOriginal[[i,pU1s]]If[cjs[[i]],-1,1],{i,Length[rOriginal]}]];
If[!(E^(I hyperchargesSum)===0hyperchargesSum+1),result={};variables={};Goto[end\[UnderBracket]part\[UnderBracket]of\[UnderBracket]Invariants]];
group=groupOriginal[[pNonU1s]];
r=rOriginal[[All,pNonU1s]];
(* /Deal with U1's *)

InvariantsAux[otherStuff_,cm_,reps_,conjs_]:=Module[{aux1,aux1c,aux2,aux3,prov,trueReps,i1,j1},

If[Length[reps]==3,

aux1=Invariants3Mod[cm,reps,conjs];
aux1=(aux1//Normal)/.{a->ToExpression[FromCharacterCode[97+Length[otherStuff]]],b->ToExpression[FromCharacterCode[98+Length[otherStuff]]],c->ToExpression[FromCharacterCode[99+Length[otherStuff]]]};

aux2=otherStuff[[1]];
Do[
aux2=Flatten[Expand[otherStuff[[i1]] /.aux2],1];
,{i1,2,Length[otherStuff]}];

aux2=Flatten[Expand[aux1/.aux2]];
AppendTo[result,aux2];
Return[];
];

trueReps=Table[If[conjs[[i1]],ConjugateIrrep[cm,reps[[i1]]],reps[[i1]]],{i1,Length[reps]}];
aux1=ReduceRepProduct[cm,{trueReps[[1]],trueReps[[2]]}][[1;;-1,1]];
aux1=ConjugateIrrep[cm,#]&/@aux1;

aux2=ReduceRepProduct[cm,trueReps[[3;;-1]]][[1;;-1,1]];

aux1=Intersection[aux1,aux2];

Do[
If[Length[otherStuff]<Length[Global`$BFSSBranchPrefix]&&i1=!=Global`$BFSSBranchPrefix[[Length[otherStuff]+1]],Continue[]];
aux2=(IrrepInProductOLD[cm,Append[reps[[1;;2]],aux1[[i1]]],Conjugations->Append[conjs[[1;;2]],True]] //Normal )/.{a->ToExpression[FromCharacterCode[96+Length[otherStuff]+1]],b->ToExpression[FromCharacterCode[96+Length[otherStuff]+2]]};
aux3=Flatten[Array[ToExpression[FromCharacterCode[96+Length[otherStuff]+2]],DimR[cm,aux1[[i1]]]]];
aux2=(MapThread[Rule,{aux3,#}])&/@aux2;

InvariantsAux[Append[otherStuff,aux2],cm,Prepend[reps[[3;;-1]],aux1[[i1]]],Prepend[conjs[[3;;-1]],True]];
,{i1,Length[aux1]}];
];

result={};

Piecewise[
{{InvariantsAux[{},group,r,cjs],Length[r]>3},
{result=Invariants3Mod[group,r,cjs],Length[r]==3},
{result=InvariantsOld[group,r[[1]],r[[2]],!(cjs[[1]]==cjs[[2]])],Length[r]==2},
{result=InvariantsOld[group,r[[1]],cjs[[1]]],Length[r]==1}
}];

(* BasisRotation - DO IT HERE: a[i]\[Rule] ..., b[i]\[Rule]..., etc *)
(* Be careful about conjugations cjs! *)
(* Be careful about how the transformation of a or a^T or a^* *)
(* THINK: do we need to apply BasisRotation here? Can't it be 'above' when Lagrangian is generated? *)

(* OptionValue[BasisRotation] *)

result=Flatten[result];
(*
result=result/.ruleToRepositionReps; cjs=cjsOriginal;(* restore ordering of reps [Update: no need to do it here; see below]*)

If[OptionValue[BasisRotation]=!=Null&&Length[result]>0,
rotationToTheSymbols=Conjugate[OptionValue[BasisRotation]];
Do[
If[cjs[[i]],rotationToTheSymbols[[i]]=Conjugate[rotationToTheSymbols[[i]]]];
,{i,Length[cjs]}];

variablesToRotate=Table[Flatten[Array[ToExpression[FromCharacterCode[96+i]],DimR[group,r[[i]]]]],{i,Length[r]}];
rotationRules={};
Do[
rotationRules=Join[rotationRules,MapThread[Rule,{variablesToRotate[[i]],rotationToTheSymbols[[i]].variablesToRotate[[i]]}]];
,{i,Length[r]}];
result=Expand[result/.rotationRules];
];
*)
variables=Sort/@Sort[Gather[Variables[result],Head[#1]==Head[#2]&],OrderedQ[{#1[[1]],#2[[1]]}]&];





Label[end\[UnderBracket]part\[UnderBracket]of\[UnderBracket]Invariants];

(* Low-memory extension used by the BFSS Level-8 Ward compiler.  With both
   normalization/symmetrization and TensorForm disabled, result already is
   the requested invariant-polynomial basis.  The upstream implementation
   nevertheless converts it to a rank-n coefficient tensor and immediately
   converts it back, which is prohibitive for six SO(9) spinors (16^6). *)
If[!OptionValue[TensorForm]&&OptionValue[NormalizeAndSymmetrize]===False,
result=Expand[result/.ruleToRepositionReps];
Return[result];
];

(* Extract the tensor form of the result *)
tensors=CoefficientArrays[result,Flatten[variables]];
aux4=Length/@variables;
aux5=Accumulate[aux4]-aux4+1;
tensors=tensors[[-1,All,Table[aux5[[i]];;Accumulate[aux4][[i]],{i,Length[variables]}]/.List->Sequence]];

If[tensors=!={}&&OptionValue[NormalizeAndSymmetrize]=!=False,
(* Normalized the invariants *)
orthogonalizeSnGenerators=If[OptionValue[NormalizeAndSymmetrize]==="SnNonOrthogonal",True,False];
tensors=NormalizeInvariants[groupOriginal,Table[If[!cjs[[i]],rOriginal[[i]] ,ConjugateIrrep[groupOriginal,rOriginal[[i]]]],{i,Length[rOriginalIn2]}],tensors];
(* Symmetrize the invariants in a standard way (as given by PermutationSymmetryOfInvariants/SnIrrepGenerators) *)
tensors=SymmetrizeInvariants[groupOriginal,rOriginal,tensors,cjs,DistinguishFields->distFieds,OrthogonalizeGenerators->orthogonalizeSnGenerators];
tensors=FixSignOfInvariants[tensors];
];
If[!OptionValue[TensorForm],result=Expand[Fold[#1 . #2&,tensors,Reverse[variables]]]];

(* [Start] Restore ordering of representations which was changed in [TAG-A] *)

If[!OptionValue[TensorForm],result=result/.ruleToRepositionReps];

If[tensors=!={}&&OptionValue[TensorForm], (* otherwise, there is no need to do anything else *)
tensors=Transpose[tensors,Prepend[1+orderingReps,1]];
variables=variables[[orderingRepsInv]]/.ruleToRepositionReps;
];
If[tensors=!={}&&OptionValue[NormalizeAndSymmetrize],
$GroupMath\[UnderBracket]Invariants\[UnderBracket]Symmetries[[1]]=$GroupMath\[UnderBracket]Invariants\[UnderBracket]Symmetries[[1]]/.MapThread[Rule,{Range[Length[rOriginalIn2]],orderingReps}];
];
(* [End] Restore ordering of representations which was changed in [TAG-A] *)
If[!OptionValue[TensorForm],Return[result],Return[{tensors,variables}]];

]


(* ::Input::Initialization:: *)
End[];
