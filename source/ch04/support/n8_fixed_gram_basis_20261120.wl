(* On a singlet state the two open irrep indices form an invariant Hermitian
   pairing. Schur's lemma, with the explicitly checked identity metric in the
   target irrep, makes its trace dim(R) times any one diagonal component. *)
gramArchive=Import[legacyDir<>"/color-gram.wxf","WXF"];
gramCGDir="D:/CodexRuns/bfss-level8plus-symbolic-optimized-20261012/psd-integer-contractions";
gramPsiLayout=Import[gramCGDir<>"/layout.json","RawJSON"];
gramMetric[{}]=SparseArray[{{1,1}->1},{1,1}];
gramMetric[w_]:=gramMetric[w]=If[Length[w]===1,metric[First[w]],KroneckerProduct@@(metric/@w)];
gramCanon[reps_] := gramCanon[reps]=Module[{t,dims},
 (* GroupMath builds temporary field vectors with global heads a,b,c,... .
    A loop index with an own value must not change those polynomial axes. *)
 t=Block[{Global`a,Global`b,Global`c,Global`d,Global`e,Global`f,Global`g,Global`h},
   First@GroupMath`Invariants[GroupMath`SO9,reps,GroupMath`TensorForm->True,GroupMath`NormalizeAndSymmetrize->False]];
 dims=GroupMath`DimR[GroupMath`SO9,#]&/@reps;
 require[Rest[Dimensions[t]]===dims,{"canonical CG axes",dims,Dimensions[t]}];t];
gramCG[w_,rep_] := gramCG[w,rep]=Module[{reps,ord,t,expect},
 reps=Prepend[BFSSGroundStateBootstrap`Private`fieldRep/@w,rep];
 expect=Prepend[componentDims[w],GroupMath`DimR[GroupMath`SO9,rep]];
 t=Which[w==={},SparseArray[{{1,1}->1},{1,1}],w===ConstantArray["Psi",3],
  Import[gramCGDir<>"/cg-block-"<>ToString[First[Select[gramPsiLayout,#["Irrep"]===rep&]]["Block"]]<>".wxf","WXF"],
  True,ord=Ordering[reps];Transpose[gramCanon[reps[[ord]]],Prepend[ord+1,1]]];
 require[Rest[Dimensions[t]]===expect,{"native CG axes",w,rep,Dimensions[t],expect}];t];
gramRows[w_,rep_,occ_]:=gramRows[w,rep,occ]=Module[{c,dim},
 c=gramCG[w,rep][[occ]];dim=First[Dimensions[c]];
 require[FreeQ[SparseArray[c]["NonzeroValues"],_Real],"inexact Clebsch-Gordan map"];
 ArrayReshape[c,{dim,Times@@componentDims[w]}]];
gramProof=<||>;
gramCheck[rep_,m_] := Module[{h,n,key=ToString[rep,InputForm]},
 If[KeyExistsQ[gramProof,key],Return[Null]];
 h=SparseArray[m.ConjugateTranspose[m]];n=Length[h];
 require[TrueQ[FullSimplify[h[[1,1]]>0]]&&TrueQ[FullSimplify[Total[Abs[h["NonzeroValues"]]]-n h[[1,1]]]==0]&&
    And@@(TrueQ[RootReduce[#-h[[1,1]]]==0]&/@Diagonal[h])&&
    AllTrue[h["NonzeroPositions"],First[#]===Last[#]&],"target Hermitian form not a positive multiple of identity"];
 AssociateTo[gramProof,key-><|"dimension"->n,"exact_scalar_metric"->ToString[h[[1,1]],InputForm]|>]];
gramWeights[wl_,wr_,rep_,il_,ir_]:=gramWeights[wl,wr,rep,il,ir]=Module[
 {l=gramRows[wl,rep,il],r=gramRows[wr,rep,ir],d,countsL,countsR,h,left,right,cp,cv,pair,coords,weights},
 d=Length[l];require[Length[r]===d,{"irrep dimensions",wl,wr,rep,il,ir,Dimensions[l],Dimensions[r]}];gramCheck[rep,l];
 countsL=Counts[First/@l["NonzeroPositions"]];countsR=Counts[First/@r["NonzeroPositions"]];
 h=First@Ordering[Table[Lookup[countsL,i,0] Lookup[countsR,i,0],{i,d}],1];
 left=SparseArray[Conjugate[l[[h]]].Transpose[gramMetric[wl]]];right=SparseArray[r[[h]]];
 cp[m_,w_]:=If[w==={},{{}},coordinates[#,componentDims[w]]&/@Flatten[m["NonzeroPositions"]]];
 coords=Flatten[Table[Join[Reverse[a],b],{a,cp[left,wl]},{b,cp[right,wr]}],1];
 weights=d Flatten[Outer[Times,left["NonzeroValues"],right["NonzeroValues"]]];
 require[Length[coords]===Length[weights]&&Length[coords]>0,"empty Gram component"];{coords,weights}];
gramCoeffs[opL_,opR_] := Module[{wl=opL["Word"],wr=opR["Word"],rep=opL["Irrep"],word,c,w},
 {c,w}=gramWeights[wl/."P"->"X",wr/."P"->"X",rep,opL["Occurrence"],opR["Occurrence"]];
 word=Join[Reverse[wl],wr];(-1)^Count[wl,"P"] values[word,c].w];
gramPair[base_,i_,j_,collect_] := Module[{ops=base["Operators"],full,sing,adj,conjugated,probe,u,v,word,st,co,make,part,c,w,key,ns},
 full=base["FullTraceMatrix"][[i,j]];sing=base["SingletMatrix"][[i,j]];adj=base["AdjointMatrix"][[i,j]];
 If[FreeQ[{full,sing,adj},_Real],Return[{sing,adj}]];
 probe=If[FreeQ[full,_BFSSFiniteNBootstrap`Private`bfssFiniteMoment],sing,full];
 conjugated=!FreeQ[probe,_Conjugate];
 If[conjugated,require[FreeQ[probe/._Conjugate->0,_BFSSFiniteNBootstrap`Private`bfssFiniteMoment],"mixed direct/conjugate source"]];
 {u,v}=If[conjugated,ops[[{j,i}]],ops[[{i,j}]]];
 word=Join[Reverse[u["Word"]],v["Word"]];
 If[collect,If[word=!={},
   {c,w}=gramWeights[u["Word"]/."P"->"X",v["Word"]/."P"->"X",u["Irrep"],u["Occurrence"],v["Occurrence"]];
   ns=Count[word,"Psi"];key=ToString[{ns,Length[word]-ns},InputForm];
   AssociateTo[requested,key->Union[Lookup[requested,key,{}],canonicalColumns[word,c]]]];Return[Null]];
 co=gramCoeffs[u,v];st=DeleteCases[{Reverse[u["Word"]],v["Word"]},{}];
 make[structure_]:=Which[AnyTrue[structure,Length[#]===1&],0,structure==={},First[co],True,
   Sum[co[[ch]] BFSSFiniteNBootstrap`Private`bfssFiniteMoment[structure,ch],{ch,Length[co]}]];
 part={make[st],make[DeleteCases[{word},{}]]-make[st]};
 If[conjugated,Conjugate[part],part]];
visitGram[b_,collect_]:=Module[{base=gramArchive[[b]],n,parts},
 n=Length[base["Operators"]];parts=Table[gramPair[base,i,j,collect],{i,n},{j,n}];
 If[!collect,Export[fixedK<>"/gram-"<>IntegerString[b,10,2]<>".wxf",<|"singlet"->parts[[All,All,1]],
       "adjoint"->parts[[All,All,2]],"operators"->base["Operators"]|>,"WXF"]]];
