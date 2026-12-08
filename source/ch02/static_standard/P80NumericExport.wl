(* Explicit decimal exports. Canonical p80 matrices remain in WXF; these
   MatrixMarket files provide floating-point pivot/preconditioner inputs. *)
ClearAll[p80Decimal,p80WriteMatrixMarket,p80WriteVector];
p80Decimal[v_]:=StringReplace[ToString[FortranForm[N[v,72]]],WhitespaceCharacter..->""];
p80WriteMatrixMarket[path_,matrix_]:=Module[{dims,entries,imag,s,tmp},
 dims=Dimensions[matrix];entries=Most[ArrayRules[SparseArray[matrix]]];
 If[Length[dims]=!=2 || !And@@(NumericQ[Last[#]]&/@entries),Print["NONNUMERIC_MATRIX_EXPORT ",path];Return[$Failed]];
 imag=Max[Append[Abs[Im[Last[#]]]&/@entries,0]];
 If[!(imag<10^-65),Print["NONREAL_MATRIX_EXPORT ",path," ",imag];Return[$Failed]];
 tmp=path<>".tmp";s=OpenWrite[tmp,CharacterEncoding->"ASCII"];
 WriteString[s,"%%MatrixMarket matrix coordinate real general\n",ToString[dims[[1]]]," ",ToString[dims[[2]]]," ",ToString[Length[entries]],"\n"];
 Do[WriteString[s,ToString[entry[[1,1]]]," ",ToString[entry[[1,2]]]," ",p80Decimal[Re[entry[[2]]]],"\n"],{entry,entries}];
 Close[s];RenameFile[tmp,path,OverwriteTarget->True];path
];
p80WriteVector[path_,vector_]:=Module[{s,tmp},
 If[!VectorQ[vector,NumericQ] || !(Max[Append[Abs[Im[vector]],0]]<10^-65),Print["NONREAL_VECTOR_EXPORT ",path];Return[$Failed]];
 tmp=path<>".tmp";s=OpenWrite[tmp,CharacterEncoding->"ASCII"];
 Do[WriteString[s,p80Decimal[Re[value]],"\n"],{value,vector}];Close[s];RenameFile[tmp,path,OverwriteTarget->True];path
];
