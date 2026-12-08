(* Extend the existing ungauged vector EEB model to every cutoff-safe irrep source. *)
root = DirectoryName[DirectoryName[$InputFileName]];
out = "D:/CodexRuns/bfss-realtime-ungauged-radius-20261204/L8";
level = With[{s = Environment["BFSS_LEVEL"]}, If[StringQ[s], ToExpression[s], 7]];
x2 = With[{s = Environment["BFSS_X2"]}, If[StringQ[s], ToExpression[s], 0.392614717122667]];
If[!MemberQ[{6, 7, 8}, level], Print["ALL_EEB_ABORT: level must be 6, 7 or 8"]; Quit[2]];
tag[x_] := StringReplace[ToString[InputForm[N[x]]], {"." -> "p", "-" -> "m"}];
stem = "ungauged-bfss-level" <> ToString[level] <> "-x2-" <> tag[x2];
Get["C:/Users/HUAWEI/Documents/Codex/2026-07-26/jie/output/bfss/BFSSGroundStateBootstrap.wl"];
base = Get[FileNameJoin[{out, stem <> "-vector-eeb-primal.wl"}]];
kin = Get[FileNameJoin[{out, "thermal-kinematic-level" <> ToString[level] <> "-system.wl"}]];
psd = Get[FileNameJoin[{out, "psd-level" <> ToString[level] <> "-checkpoint.wl"}]];
dynamics = Get[FileNameJoin[{out, "bfss-all-irrep-dynamics-level" <> ToString[level] <> ".wl"}]];
If[Environment["BFSS_EEB_DIAGNOSTIC"] === "1",
  Put[<|"Status" -> "inputs-loaded", "Level" -> level|>,
    FileNameJoin[{out, stem <> "-all-irrep-eeb-diagnostic.wl"}]]];
legacyVectorEEB = level == 6 &&
  TrueQ[base["ConditionalOnFixedX2"]] &&
  KeyExistsQ[base, "VectorMomentMatrix"] &&
  KeyExistsQ[base, "ComplexVectorMomentMatrix"];
If[!TrueQ[dynamics["Status"] === "passed"] ||
   !TrueQ[base["Level"] === level] ||
   !TrueQ[base["Gauged"] === False] ||
   !TrueQ[base["Beta"] == 1] ||
   !(TrueQ[base["ChargedVectorEEBIncluded"]] || legacyVectorEEB),
  Print["ALL_EEB_ABORT: invalid ungauged input or dynamics"]; Quit[2]];

momentCount = Length[kin["Variables"]];
baseVars = base["StaticPrimalVariables"];
momentRules = Join[Thread[kin["Variables"] ->
    Take[baseVars, momentCount] + I Take[baseVars, {momentCount + 1, 2 momentCount}]],
  {kin["XMoment"] -> x2, kin["XParameter"] -> x2}];
toReal[expr_] := Chop[N[ComplexExpand[Re[expr /. momentRules]], 16], 10^-10];
toImag[expr_] := Chop[N[ComplexExpand[Im[expr /. momentRules]], 16], 10^-10];
realify[m_] := Module[{re = Map[toReal, m, {2}], im = Map[toImag, m, {2}], r},
  r = ArrayFlatten[{{re, -im}, {im, re}}];
  Chop[N[(r + Transpose[r])/2, 16], 10^-10]];
zeroEquations[m_] := DeleteCases[Join[
  Thread[Flatten[Map[toReal, m, {2}]] == 0],
  Thread[Flatten[Map[toImag, m, {2}]] == 0]], True];
newSymmetricMatrix[prefix_, n_] := Module[{u, vars},
  u = Table[Unique[prefix], {n}, {n}];
  vars = Flatten@Table[u[[i, j]], {i, n}, {j, i, n}];
  {Table[If[i <= j, u[[i, j]], u[[j, i]]], {i, n}, {j, n}], vars}];

(* B_ij = <O_j O_i^dagger>. The invariant tensor is the same contraction
   as in positivityEntry, but its color-word order is j, reverse(i). *)
reverseEntry[left_, right_] := Module[
  {wordL = left["Word"], wordR = right["Word"], rep = left["Irrep"],
   cgL, cgR, nL, nR, dimsL, dimsR, pL, pR, leftRows, rightRows,
   fields, basis, order, basisCurrent, basisMatrices, metric, projected,
   coefficients, sign},
  If[rep =!= right["Irrep"], Return[0]];
  cgL = BFSSGroundStateBootstrap`Private`irrepCGCached[wordL, rep][[left["Occurrence"]]];
  cgR = BFSSGroundStateBootstrap`Private`irrepCGCached[wordR, rep][[right["Occurrence"]]];
  nL = Length[wordL]; nR = Length[wordR];
  dimsL = Rest[Dimensions[cgL]]; dimsR = Rest[Dimensions[cgR]];
  pL = Times @@ dimsL; pR = Times @@ dimsR;
  leftRows = ArrayReshape[cgL, {First[Dimensions[cgL]], pL}];
  rightRows = ArrayReshape[cgR, {First[Dimensions[cgR]], pR}];
  fields = Join[wordR, Reverse[wordL]];
  sign = (-1)^Count[wordL, "P"];
  If[fields === {}, Return[sign First@Flatten[ConjugateTranspose[leftRows] . rightRows]]];
  basis = BFSSGroundStateBootstrap`BFSSInvariantTensorBasis[fields];
  order = Join[Range[nL + 1, nL + nR], Reverse@Range[nL]];
  basisCurrent = If[Length[fields] > 1,
    Transpose[basis, Prepend[order + 1, 1]], basis];
  If[Rest[Dimensions[basisCurrent]] =!= Join[dimsL, dimsR],
    Print["ALL_EEB_ABORT: reverse tensor axes mismatch left=",
      InputForm[wordL], " right=", InputForm[wordR], " got=",
      InputForm[Dimensions[basisCurrent]], " fields=", InputForm[fields],
      " basis=",
      InputForm[Dimensions[basis]], " order=", InputForm[order],
      " expected=", InputForm[Join[dimsL, dimsR]]]; Quit[3]];
  basisMatrices = ArrayReshape[basisCurrent,
    {First[Dimensions[basisCurrent]], pL, pR}];
  metric = Which[nL == 0, SparseArray[{{1, 1} -> 1}, {1, 1}],
    nL == 1, BFSSGroundStateBootstrap`Private`invariantMetric[First[wordL]],
    True, KroneckerProduct @@
      (BFSSGroundStateBootstrap`Private`invariantMetric /@ wordL)];
  coefficients = Together@Table[
    projected = Conjugate[leftRows] . (Transpose[metric] . basisMatrices[[q]]);
    Total[Flatten[projected rightRows]], {q, First[Dimensions[basisMatrices]]}];
  Together[sign coefficients . Table[
    BFSSGroundStateBootstrap`Private`bfssMoment[fields, q],
    {q, Length[coefficients]}]]];

fieldDimension["Psi"] = 16;
fieldDimension["X" | "P"] = 9;
sourceOperators = DeleteDuplicatesBy[
  Flatten[(#["Operators"][[#["SourceIndices"]]] &) /@
    dynamics["Blocks"], 1],
  {#["Word"], #["Irrep"]} &];
Do[
  cgDims = Dimensions[
    BFSSGroundStateBootstrap`Private`irrepCGCached[
      op["Word"], op["Irrep"]]];
  If[Drop[cgDims, 2] =!= (fieldDimension /@ op["Word"]),
    Print["ALL_EEB_ABORT: malformed source CG word=",
      InputForm[op["Word"]], " irrep=", InputForm[op["Irrep"]],
      " dimensions=", InputForm[cgDims]]; Quit[3]],
  {op, sourceOperators}];
reverseFields = DeleteDuplicates@Flatten[Table[
  With[{words = block["Operators"][[block["SourceIndices"], "Word"]]},
    Flatten[Table[Join[words[[j]], Reverse[words[[i]]]],
      {i, Length[words]}, {j, Length[words]}], 1]],
  {block, dynamics["Blocks"]}], 1];
reverseFields = Reverse@SortBy[reverseFields, {Length, ToString[InputForm[#]] &}];
Do[
  If[fields =!= {},
    dims = Rest[Dimensions[
      BFSSGroundStateBootstrap`BFSSInvariantTensorBasis[fields]]];
    If[dims =!= (fieldDimension /@ fields),
      Print["ALL_EEB_ABORT: malformed invariant basis fields=",
        InputForm[fields], " dimensions=", InputForm[dims]]; Quit[3]]],
  {fields, reverseFields}];
Print["ALL_EEB_BASIS_CHECK count=", Length[reverseFields]];

irrepOf[entry_] := If[KeyExistsQ[entry, "Irrep"], entry["Irrep"],
  First[entry["Operators"]]["Irrep"]];
blockByRep = Association[(ToString[irrepOf[#], InputForm] -> #) & /@ Values[psd]];
vector = SelectFirst[dynamics["Blocks"], #["Irrep"] === {1, 0, 0, 0} &];
vectorOps = vector["Operators"];
vectorSource = vector["SourceIndices"];
If[Length[vectorSource] < 2 || Take[vectorSource, 2] =!= {1, 2},
  Put[<|"Status" -> "vector-source-mismatch", "SourceIndices" -> vectorSource|>,
    FileNameJoin[{out, stem <> "-all-irrep-eeb-diagnostic.wl"}]];
  Print["ALL_EEB_ABORT: vector source basis changed"]; Quit[2]];
vectorLegacySource = Take[vectorSource, 2];
vectorA = blockByRep[ToString[vector["Irrep"], InputForm]]["Matrix"][[
  vectorLegacySource, vectorLegacySource]];
vectorB = Table[reverseEntry[vectorOps[[vectorLegacySource[[i]]]],
    vectorOps[[vectorLegacySource[[j]]]]], {i, 2}, {j, 2}];
legacyB = {{vectorA[[1, 1]], -vectorA[[2, 1]]},
  {-vectorA[[1, 2]], vectorA[[2, 2]]}};
legacyReduced = Get[FileNameJoin[{out, stem <> "-static-reduced-primal.wl"}]];
vectorDifference = vectorB - legacyB;
vectorRegression = Chop[Expand[
  Join[Flatten[Map[toReal, vectorDifference, {2}]],
    Flatten[Map[toImag, vectorDifference, {2}]]] /.
    legacyReduced["Rules"]], 10^-8];
If[!And @@ (TrueQ[# === 0] & /@ vectorRegression),
  Put[<|"Status" -> "vector-reverse-mismatch",
    "Difference" -> vectorRegression|>,
    FileNameJoin[{out, stem <> "-all-irrep-eeb-diagnostic.wl"}]];
  Print["ALL_EEB_ABORT: reversed vector Gram disagrees with legacy EEB"];
  Quit[2]];
If[Environment["BFSS_EEB_DIAGNOSTIC"] === "1",
  Put[<|"Status" -> "vector-regression-passed", "Level" -> level|>,
    FileNameJoin[{out, stem <> "-all-irrep-eeb-diagnostic.wl"}]]];
extraEqs = {}; extraPSD = {}; extraVars = {}; inventories = {}; gramAudits = {};
Do[
  rep = block["Irrep"];
  source = block["SourceIndices"];
  If[source === {} ||
     (rep === {1, 0, 0, 0} && Length[source] == 2), Continue[]];
  key = ToString[rep, InputForm];
  If[!KeyExistsQ[blockByRep, key] ||
     block["Operators"] =!= blockByRep[key]["Operators"],
    Print["ALL_EEB_ABORT: PSD/dynamics mismatch: ", InputForm[rep]]; Quit[2]];
  ops = block["Operators"];
  m = blockByRep[key]["Matrix"];
  d = block["Generator"];
  aa = m[[source, source]];
  bb = Table[reverseEntry[ops[[source[[i]]]], ops[[source[[j]]]]],
    {i, Length[source]}, {j, Length[source]}];
  
  targets=Union[source,Select[Range[Length[ops]],Max[Abs[d[[#]]]]>10^-10&]];
  sourceGram=m[[source,All]];
  Do[If[source[[ii]]>jj,
    fresh=BFSSGroundStateBootstrap`Private`positivityEntry[ops[[source[[ii]]]],ops[[jj]]];
    diff=fresh-m[[source[[ii]],jj]];
    extraConsistency=zeroEquations[{{diff}}];AppendTo[extraEqs,extraConsistency];
    sourceGram[[ii,jj]]=fresh;
    AppendTo[gramAudits,<|"Irrep"->rep,"Row"->source[[ii]],"Column"->jj,
     "AddedEqualityCount"->Length[extraConsistency]|>];
    Print["DIRECT_GRAM_CHECK ",InputForm[rep]," ",source[[ii]]," ",jj," rows=",Length[extraConsistency]]],
    {ii,Length[source]},{jj,targets}];
  cc = sourceGram . d;
  AppendTo[extraEqs, zeroEquations[bb - ConjugateTranspose[bb]]];
  AppendTo[extraEqs, zeroEquations[cc - ConjugateTranspose[cc]]];
  a = realify[aa]; b = realify[bb]; c = realify[cc];
  n = Length[a];
  {t1, tv1} = newSymmetricMatrix["bfssAllEEBT1$", n];
  {t2, tv2} = newSymmetricMatrix["bfssAllEEBT2$", n];
  {z1, zv1} = newSymmetricMatrix["bfssAllEEBZ1$", n];
  {z2, zv2} = newSymmetricMatrix["bfssAllEEBZ2$", n];
  extraVars = Join[extraVars, tv1, tv2, zv1, zv2];
  AppendTo[extraEqs, Thread[Flatten[z1 - b] == 0]];
  AppendTo[extraEqs, Thread[Flatten[t1/4 + 3 t2/4 + c/2] == 0]];
  lifts = {ArrayFlatten[{{z1, z2}, {z2, a}}],
    ArrayFlatten[{{z2 - a - t1, 0 t1}, {0 t1, a}}],
    ArrayFlatten[{{z2 - a - t2, -Sqrt[2/3] t2},
      {-Sqrt[2/3] t2, a - (2/3) t2}}]};
  extraPSD = Join[extraPSD, {a, b}, lifts];
  AppendTo[inventories, <|"Irrep" -> rep, "Sources" -> Length[source],
    "RealOrder" -> n, "LiftOrders" -> (Length /@ lifts)|>];
  Print["ALL_EEB_BLOCK irrep=", InputForm[rep], " sources=", Length[source],
    " coneOrders=", InputForm[Join[{n, n}, Length /@ lifts]]],
  {block, dynamics["Blocks"]}];

newEqs = DeleteCases[Chop[(Flatten[extraEqs] /. Equal -> Subtract), 10^-9], 0];
result = Join[base, <|
  "StaticPrimalVariables" -> Join[baseVars, extraVars],
  "StaticEqualityExpressions" -> Join[base["StaticEqualityExpressions"], newEqs],
  "StaticPSDExpressions" -> Join[base["StaticPSDExpressions"], extraPSD],
  "AllIrrepEEBIncluded" -> True,
  "AllIrrepEEBInventory" -> inventories,
  "AllIrrepEEBSourceCount" -> dynamics["SourceCount"],
  "AllIrrepEEBModel" -> "vector EEB plus full cutoff-safe irrep EEB",
  "Qualification" -> "Ungauged beta=1 thermal affine SDP with matrix-log EEB on every cutoff-safe source irrep; no Euclidean KMS endpoint trajectory."
|>];
outputFile = FileNameJoin[{out, stem <>
  If[Environment["BFSS_EEB_AUDIT_ONLY"] === "1",
    "-all-irrep-eeb-primal-current-audit.wl", "-all-irrep-eeb-primal.wl"]}];
Put[result, outputFile];
Export[FileNameJoin[{out,"direct-source-gram-consistency.json"}],gramAudits,"RawJSON"];
Print["ALL_EEB_COMPLETE level=", level, " sourceCount=",
  result["AllIrrepEEBSourceCount"], " variables=",
  Length[result["StaticPrimalVariables"]], " equalities=",
  Length[result["StaticEqualityExpressions"]], " PSD=",
  Length[result["StaticPSDExpressions"]], " file=", outputFile];
Quit[];
