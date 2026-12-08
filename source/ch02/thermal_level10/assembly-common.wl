$HistoryLength = 0; $MaxExtraThreads = 0;
assemblyRoot = DirectoryName[$InputFileName];
runsRoot = DirectoryName[assemblyRoot];
fullRoot = runsRoot <> "/largeN-level10-full-core-20261118-v1";
entryRoot = Environment["BFSS_ASSEMBLY_ENTRY_ROOT"];
If[!StringQ[entryRoot], entryRoot = fullRoot <> "/entries"];
inventoryRoot = runsRoot <> "/largeN-level10-prepare-20261117-v1/inventory";
frozenCommon=Environment["BFSS_FROZEN_COMMON"];
Get[If[StringQ[frozenCommon],frozenCommon,fullRoot<>"/frozen/common.wl"]];
expectedSource = "f7c31fbd646769eebb4d548d21811b1173257b960d1c6b70a1baadbedd3343e5";
Clear[assemblyFailure];
check[condition_, label_, details_: Null] := If[!TrueQ[condition],
  Throw[<|"Check" -> label, "Details" -> ToString[Short[details, 4], InputForm]|>, assemblyFailure]];
check[l9SourceID === expectedSource, "frozen source fingerprint"];
exact[value_] := FreeQ[value, _Real | $Failed | $Aborted | _Failure | _Missing | Indeterminate | _DirectedInfinity];
moment[word_, channel_: 1] := BFSSGroundStateBootstrap`Private`bfssMoment[word, channel];
catalog = Import[inventoryRoot <> "/moment-channels.wxf", "WXF"];
nativeVariables = moment[#["Word"], #["Channel"]] & /@ catalog;
check[Length[nativeVariables] === 61541 && Length[DeleteDuplicates[nativeVariables]] === 61541, "native coordinate catalog"];
coordinateIndex = AssociationThread[nativeVariables -> Range[Length[nativeVariables]]];
fixedRules = {moment[{}] -> 1, moment[{"X", "X"}] -> assemblyX2,
  moment[{"X", "P"}] -> 1/2, moment[{"P", "X"}] -> -1/2,
  moment[{"Psi", "Psi"}] -> 1/2};
coefficientQ[c_] := PolynomialQ[c, assemblyX2] &&
  AllTrue[CoefficientList[c, assemblyX2], NumericQ[#] && exact[#] &];
residual[True] := 0;
residual[e_Equal] := e[[1]] - e[[2]];
affineRow[expression_] := Module[{p, vars, rules, c = 0, indices = {}, coefficients = {}, powers, position, reconstructed},
  p = Expand[expression /. fixedRules];
  check[exact[p], "exact scalar expression", p];
  vars = DeleteDuplicates[Cases[p, _BFSSGroundStateBootstrap`Private`bfssMoment, {0, Infinity}]];
  check[AllTrue[vars, KeyExistsQ[coordinateIndex, #] &], "all moments in frozen catalog", vars];
  If[vars === {},
    check[coefficientQ[p], "exact constant coefficient polynomial in real x2", p];
    Return[<|"Constant" -> p, "Indices" -> {}, "Coefficients" -> {}|>]];
  check[PolynomialQ[p, vars], "polynomial in native moments", p];
  rules = CoefficientRules[p, vars];
  Do[powers = First[rule]; check[Total[powers] <= 1, "affine after prescribed low moment substitutions", p];
    check[coefficientQ[Last[rule]], "exact coefficient polynomial in real x2", Last[rule]];
    If[Total[powers] === 0, c += Last[rule],
      position = First[FirstPosition[powers, 1]];
      AppendTo[indices, coordinateIndex[vars[[position]]]]; AppendTo[coefficients, Last[rule]]], {rule, rules}];
  reconstructed = c + coefficients . nativeVariables[[indices]];
  check[Expand[p - reconstructed] === 0, "exact affine reconstruction", p];
  <|"Constant" -> c, "Indices" -> indices, "Coefficients" -> coefficients|>
];
realAffine[row_, imaginary_: False] := Module[{a, b, c, indices, coefficients, nonzero},
  a = ComplexExpand[Re[row["Coefficients"]]];
  b = ComplexExpand[Im[row["Coefficients"]]];
  c = ComplexExpand[If[imaginary, Im[row["Constant"]], Re[row["Constant"]]]];
  indices = Flatten[Transpose[{2 row["Indices"] - 1, 2 row["Indices"]}]];
  coefficients = Flatten[Transpose[If[imaginary, {b, a}, {a, -b}]]];
  nonzero = Select[Range[Length[coefficients]], coefficients[[#]] =!= 0 &];
  <|"Constant" -> c, "Indices" -> indices[[nonzero]], "Coefficients" -> coefficients[[nonzero]]|>
];
rowExpression[row_, variables_] := row["Constant"] + row["Coefficients"] . variables[[row["Indices"]]];
