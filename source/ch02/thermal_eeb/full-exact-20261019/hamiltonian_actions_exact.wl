fieldLevel = <|"X" -> 1, "P" -> 2, "Psi" -> 3/2|>;
wordLevel[word_] := Total[Lookup[fieldLevel, word]];
opKey[word_, occurrence_] := StringRiffle[word, "/"] <> "#" <>
  ToString[occurrence];
fieldDim[field_] := If[field === "Psi", 16, 9];
vec = {1, 0, 0, 0};

(* The local Hamiltonian action is expressed in the same occurrence basis
   used for the equal-time PSD blocks. *)
xxxCG = N[BFSSGroundStateBootstrap`Private`irrepCGCached[{"X", "X", "X"}, vec], Infinity];
psiPsiCG = N[BFSSGroundStateBootstrap`Private`irrepCGCached[{"Psi", "Psi"}, vec], Infinity];
localXXX = -Total[MapThread[#1 #2 &, {force["XXXCoefficients"], xxxCG}]];
localPsiPsi = -First[force["PsiPsiCoefficient"]] First[psiPsiCG];
gammaOne = N[BFSSGroundStateBootstrap`Private`physicalGammaOneCached[], Infinity];
localActions = <|
  "X" -> {{1, {"P"},
    BFSSGroundStateBootstrap`Private`invariantMetric["X"]}},
  "P" -> {{1, {"X", "X", "X"}, localXXX},
          {1, {"Psi", "Psi"}, localPsiPsi}},
  "Psi" -> {{1, {"X", "Psi"}, gammaOne},
            {-1, {"Psi", "X"}, Transpose[gammaOne, {1, 3, 2}]}}
|>;

localVariationTensor[cg_, word_, position_, replacement_, localTensor_] :=
 Module[{dimR, oldDim, otherPositions, otherDims, newDims, order, array,
   localRows, pieces, currentTags, finalTags, outputOrder, stacked},
  dimR = Dimensions[cg][[1]];
  oldDim = fieldDim[word[[position]]];
  otherPositions = DeleteCases[Range[Length[word]], position];
  otherDims = fieldDim /@ word[[otherPositions]];
  newDims = fieldDim /@ replacement;
  order = Join[{1, position + 1},
    DeleteCases[Range[2, Length[word] + 1], position + 1]];
  array = ArrayReshape[BFSSGroundStateBootstrap`Private`permuteTensorAxes[cg, order],
    {dimR, oldDim, Times @@ otherDims}];
  localRows = N[BFSSGroundStateBootstrap`Private`inverseInvariantMetricCached[word[[position]]], Infinity] .
    ArrayReshape[localTensor, {oldDim, Times @@ newDims}];
  pieces = Table[Transpose[array[[r]]] . localRows, {r, dimR}];
  stacked = ArrayReshape[pieces, Join[{dimR}, otherDims, newDims]];
  currentTags = Join[("old" -> #) & /@ otherPositions,
    ("new" -> #) & /@ Range[Length[replacement]]];
  finalTags = Join[("old" -> #) & /@ Range[position - 1],
    ("new" -> #) & /@ Range[Length[replacement]],
    ("old" -> #) & /@ Range[position + 1, Length[word]]];
  outputOrder = Prepend[
    Flatten[FirstPosition[currentTags, #] & /@ finalTags] + 1, 1];
  If[Length[outputOrder] > 1,
    BFSSGroundStateBootstrap`Private`permuteTensorAxes[stacked, outputOrder],
    stacked]
];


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
