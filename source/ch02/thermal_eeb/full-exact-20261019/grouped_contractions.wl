(* Same native arithmetic and tensors, but shared products are evaluated once.
   Only one permuted basis and one product are retained at a time. *)
ClearAll[contractionLayout,contractionOperand,makeContractionGroups,groupedContractionRules];
contractionLayout[s_]:=Module[{fields=s["Fields"],positions},
 positions=Join[Flatten@Position[fields,"Psi"],Flatten@Position[fields,"X"|"P"]];
 {s["Order"][[positions]],s["LeftDimension"],s["RightDimension"]}
];
contractionOperand[s_]:=If[s["LeftDimension"]<=s["RightDimension"],s["RightRows"],s["LeftCovariant"]];
makeContractionGroups[specs_,metadata_:None]:=Module[{layouts,groups,meta},
 layouts=GatherBy[Keys[specs],contractionLayout[specs[#]]&];
 If[AssociationQ[metadata],
  meta=Association[(#["Key"]->#)&/@metadata["Specs"]];
  If[!AllTrue[Keys[specs],KeyExistsQ[meta,#]&],Print["CONTRACTION_METADATA_KEYS_FAILED"];Abort[]];
  groups=Table[GatherBy[layout,Function[key,With[{s=specs[key]},
     meta[key][If[s["LeftDimension"]<=s["RightDimension"],"RightRows","LeftCovariant"]]["sha256"]]]],{layout,layouts}],
  groups=Table[GatherBy[layout,Hash[contractionOperand[specs[#]],"SHA256"]&],{layout,layouts}]];
 (* A hash only locates candidates; actual expression equality is mandatory. *)
 If[!And@@Flatten[Table[With[{first=contractionOperand[specs[First[group]]]},
    SameQ[first,contractionOperand[specs[#]]]&/@group],{layout,groups},{group,layout}]],
   Print["CONTRACTION_GROUP_IDENTITY_FAILED"];Abort[]];
 groups
];
groupedContractionRules[specs_,groups_,canonical_,q_Integer]:=Module[
 {rules={},s,layout,bmat,product,lc,rr,coefficient,leftSmall},
 Do[
  s=specs[First[First[layoutGroups]]];layout=contractionLayout[s];
  bmat=ArrayReshape[Transpose[canonical,First[layout]],Rest[layout]];
  leftSmall=s["LeftDimension"]<=s["RightDimension"];
  Do[
   s=specs[First[group]];
   product=If[leftSmall,bmat.Transpose[s["RightRows"]],s["LeftCovariant"].bmat];
   Do[s=specs[key];lc=s["LeftCovariant"];rr=s["RightRows"];
    coefficient=If[leftSmall,Total[Flatten[Transpose[lc]product]],Total[Flatten[product rr]]];
    AppendTo[rules,deferredCoefficient[ToExpression[key],q]->coefficient],{key,group}];
   Clear[product],{group,layoutGroups}];
  Clear[bmat],{layoutGroups,groups}];
 rules
];
