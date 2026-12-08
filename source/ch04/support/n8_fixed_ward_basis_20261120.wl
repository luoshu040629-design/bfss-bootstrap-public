(* Evaluate the open spinor Ward tensor at an exactly unisolvent set of component
   coordinates. Vanishing of this invariant tensor is invariant under a change
   of basis of the Ward tests; output moment coordinates remain unchanged. *)
wardAtlas="C:/Users/HUAWEI/Documents/Codex/2026-11-18/bfss-equal-time-eeb-level6-level8/work/exact-step1/atlas";
wardOld=Import["D:/CodexRuns/bfss-static-original-repair-20261008/q-level8-p80-recompiled.wxf","WXF"];
wardWords=Lookup[Values[wardOld],"Word"];
wardOldLengths=Length[DeleteCases[Flatten[{#}],True]]&/@Lookup[Values[wardOld],"Equations"];
require[Length[wardWords]===207&&Total[wardOldLengths]===4036,"original Q inventory"];
Clear[wardOld];
wardSelect[ns_,nv_] := wardSelect[ns,nv]=If[MemberQ[{{2,6},{4,3}},{ns,nv}],
 Import[wardAtlas<>"/"<>StringJoin[ConstantArray["s",ns],ConstantArray["v",nv]]<>".json","RawJSON"]["coordinate_selectors"],
 selector[ns,nv]];
wardLocal[field_] := wardLocal[field]=Module[{terms=BFSSGroundStateBootstrap`Private`susyReplacementTerms[field],replacement,dims,oldDim,inv,m,row},
 oldDim=If[field==="Psi",16,9];
 inv=KroneckerProduct[BFSSGroundStateBootstrap`Private`inverseInvariantMetricCached["Psi"],
   BFSSGroundStateBootstrap`Private`inverseInvariantMetricCached[field]];
 Table[replacement=group[[1,2]];dims=componentDims[replacement];
   m=inv.ArrayReshape[Total[(#[[1]] #[[3]])& /@ group],{16 oldDim,Times@@dims}];
   require[FreeQ[m["NonzeroValues"],_Real],"inexact SUSY variation tensor"];
   {replacement,Table[row=SparseArray[m[[j]]];MapThread[List,{coordinates[#,dims]&/@Flatten[row["NonzeroPositions"]],row["NonzeroValues"]}],{j,16 oldDim}]},
  {group,GatherBy[terms,#[[2]]&]}]];
wardRows[word_] := Module[{input=Prepend[word,"Psi"],ns,coords,old,dim,rep,lookup,query,flat,newWord,
      begin,endPositions,coeff,points,mat,mp,v,n,loc,signed,total,ptr,weight,idx},
 ns=Count[input,"Psi"];coords=(#[[Ordering[axisOrder[input]]]]&)/@wardSelect[ns,Length[input]-ns];n=Length[coords];
 total=ConstantArray[0,n];
 Do[old=word[[pos]];dim=If[old==="Psi",16,9];signed=(-1)^Count[Take[word,pos-1],"Psi"];
  Do[{rep,lookup}=loc;newWord=Join[Take[word,pos-1],rep,Drop[word,pos]];
   If[BFSSGroundStateBootstrap`BFSSInvariantMultiplicity[newWord]>0,
    query=Table[Table[{Join[Take[Rest[c],pos-1],term[[1]],Drop[Rest[c],pos]],term[[2]]},
            {term,lookup[[dim(c[[1]]-1)+c[[pos+1]]]]}],{c,coords}];
    flat=Join@@query;
    If[Length[flat]>0,
     points=DeleteDuplicates[flat[[All,1]]];idx=AssociationThread[ToString[#,InputForm]&/@points,Range[Length[points]]];
     weight=Flatten[Table[({i,idx[ToString[#[[1]],InputForm]]}->#[[2]])&/@query[[i]],{i,n}],1];
     mat=SparseArray[weight,{n,Length[points]}];
     v=values[newWord,points];
     total=total+signed (mat.Transpose[v]).mv[{newWord}];
    ]],
   {loc,wardLocal[old]}],{pos,Length[word]}];Expand[total]];
verifyWardSelectors[] := Module[{groups=DeleteDuplicates[({Count[#,"Psi"],Length[#]-Count[#,"Psi"]}& /@ (Prepend[#,"Psi"]& /@wardWords))],checks={},name,cc,c,field,aa,l,inv,dat,rank},
 Do[name=StringJoin[ConstantArray["s",g[[1]]],ConstantArray["v",g[[2]]]]; c=wardSelect@@g;
   If[MemberQ[{{2,6},{4,3}},g],
    dat=Import[wardAtlas<>"/"<>name<>".json","RawJSON"];
    require[Length[c]===dat["rank"]&&Dimensions[dat["component_inverse_Qsqrt2"]]==={Length[c],Length[c],2},"missing exact high source chart"];
    AppendTo[checks,<|"family"->name,"rank"->Length[c],"basis_source"->wardAtlas<>"/"<>name<>".json","sha256"->FileHash[wardAtlas<>"/"<>name<>".json","SHA256","HexString"]|>],
    field=canonicalWord@@g;aa=values[field,c];rank=MatrixRank[aa];
    require[FreeQ[aa,_Real]&&rank===Length[c]&&Dimensions[aa]==={rank,rank},"singular exact Ward component evaluation"];
    AppendTo[checks,<|"family"->name,"rank"->rank,"square_evaluation_rank_exact"->True|>]
   ],{g,groups}];checks];
