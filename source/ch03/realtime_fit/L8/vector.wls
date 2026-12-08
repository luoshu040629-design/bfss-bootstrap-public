(* Conditional higher-level thermal BFSS spectrahedron.  From level 7 onward
   large-N cyclicity contains factorized products x2*m_a.  Fixing x2 in an
   outer scan makes every inner problem affine and keeps it an SDP. *)

root = DirectoryName[$InputFileName];
levelSetting = Quiet@Environment["BFSS_LEVEL"];
x2Setting = Quiet@Environment["BFSS_X2"];
betaSetting = Quiet@Environment["BFSS_BETA"];
gaussSetting = Quiet@Environment["BFSS_GAUSS"];
level = If[StringQ[levelSetting], ToExpression[levelSetting], 7];
x2Value = If[StringQ[x2Setting], ToExpression[x2Setting], 0.3];
beta = If[StringQ[betaSetting], ToExpression[betaSetting], 1.];
If[!NumericQ[beta] || beta <= 0, Print["BFSS_STATIC_ABORT: invalid beta"]; Quit[2]];
includeGauss = TrueQ[gaussSetting === "1"];
(* A physical gauged thermal trace contains the projector
     P_phys = Integral dU U.
   Ordinary (untwisted) KMS/EEB is therefore valid only for gauge-invariant
   operators.  The vector pair {X_I,P_I} is adjoint-valued, so its old EEB
   block must not be used merely because Gauss equations were appended.
   Until holonomy/character moments are added, the gauged branch keeps the
   universally valid A,B positivity, Gauss law, stationarity and dynamics,
   but omits the charged-sector Radau matrix-log cone. *)
physicalGauged = includeGauss;
modelStem = If[physicalGauged, "gauged-physical-bfss", "ungauged-bfss"];
tag[x_] := StringReplace[ToString[InputForm[N[x]]],
  {"." -> "p", "-" -> "m"}];
betaSuffix = If[beta == 1, "", "-beta" <> tag[beta]];

kin = Get[FileNameJoin[{root,
  "thermal-kinematic-level" <> ToString[level] <> "-system.wl"}]];
psd = Get[FileNameJoin[{root,
  "psd-level" <> ToString[level] <> "-checkpoint.wl"}]];
force = Get[FileNameJoin[{root, "bfss-vector-force-channels.wl"}]];
If[includeGauss,
  Get[FileNameJoin[{root, "BFSSGroundStateBootstrap.wl"}]]];

moments = kin["Variables"];
xMoment = kin["XMoment"];
xParameter = kin["XParameter"];
nMoments = Length[moments];
reVars = Table[Unique["bfssHEEBRe$"], {nMoments}];
imVars = Table[Unique["bfssHEEBIm$"], {nMoments}];
momentVars = Join[reVars, imVars];
momentRules = Join[Thread[moments -> reVars + I imVars],
  {xMoment -> x2Value, xParameter -> x2Value}];

toReal[expr_] := Chop[N[ComplexExpand[Re[expr /. momentRules]], 16], 10^-10];
toImag[expr_] := Chop[N[ComplexExpand[Im[expr /. momentRules]], 16], 10^-10];
toRealExact[expr_] := ComplexExpand[Re[expr /. momentRules]];
toImagExact[expr_] := ComplexExpand[Im[expr /. momentRules]];
realify[m_] := Module[{re, im, r},
  re = Map[toReal, m, {2}]; im = Map[toImag, m, {2}];
  r = ArrayFlatten[{{re, -im}, {im, re}}];
  Chop[N[(r + Transpose[r])/2, 16], 10^-10]
];
complexZeroEquations[m_] := DeleteCases[
  Join[Thread[Flatten[Map[toReal, m, {2}]] == 0],
       Thread[Flatten[Map[toImag, m, {2}]] == 0]], True];
psdCone[m_] := VectorGreaterEqual[{m, 0},
  {"SemidefiniteCone", Length[m]}];

kinematicEqualities = DeleteCases[
  Join[Thread[(toRealExact /@ kin["Expressions"]) == 0],
       Thread[(toImagExact /@ kin["Expressions"]) == 0]], True];

(* In the ordinary thermal ensemble the zero-temperature Q-Ward equations
   are not valid.  For the gauged theory Gauss-law insertions remain exact,
   so add precisely those equations and never read the Q-Ward cache. *)
gaussResiduals = If[includeGauss,
  Module[{cacheFile, cachedEquations},
    cacheFile = FileNameJoin[{root, "gauss-level" <> ToString[level] <>
       "-noqward-checkpoint.wl"}];
    cachedEquations = If[FileExistsQ[cacheFile],
      Get[cacheFile]["Equations"], BFSSGaugeEquations[level]];
    DeleteCases[(cachedEquations /. Equal -> Subtract), 0 | True]],
  {}];
gaussEqualities = DeleteCases[
  Join[Thread[(toRealExact /@ gaussResiduals) == 0],
       Thread[(toImagExact /@ gaussResiduals) == 0]], True];

(* Checkpoints created by different builders use either expression keys or
   their InputForm strings.  Select by the stored irrep metadata so the
   physics does not depend on that serialization detail. *)
vectorData = SelectFirst[Values[psd],
  Lookup[#, "Irrep", Lookup[First[#["Operators"]], "Irrep",
     Missing["NoIrrep"]]] === {1, 0, 0, 0} &,
  Missing["NoVectorBlock"]];
If[MissingQ[vectorData],
  Print["BFSS_STATIC_ABORT: SO(9) vector PSD block not found"]; Quit[2]];
vectorBlock = vectorData["Matrix"];
nVector = Length[vectorBlock];
(* Exact closed action of [H,.] on the source columns X and Ptilde. *)
dVector = ConstantArray[0, {nVector, 2}];
dVector[[2, 1]] = 1;
dVector[[3, 2]] = -First[force["PsiPsiCoefficient"]];
dVector[[4 ;; 6, 2]] = -force["XXXCoefficients"];

aComplex = vectorBlock[[1 ;; 2, 1 ;; 2]];
bComplex = {{aComplex[[1, 1]], -aComplex[[2, 1]]},
  {-aComplex[[1, 2]], aComplex[[2, 2]]}};
cComplex = vectorBlock[[1 ;; 2, All]].dVector;
stationarityEqualities = Join[
  complexZeroEquations[cComplex-ConjugateTranspose[cComplex]],
  complexZeroEquations[{{
    BFSSGroundStateBootstrap`Private`bfssMoment[{"X", "P"}, 1] +
    BFSSGroundStateBootstrap`Private`bfssMoment[{"P", "X"}, 1]
  }}]];

a = realify[aComplex]; b = realify[bComplex]; c = realify[cComplex];
fullBlocks = realify[#["Matrix"]] & /@ Values[psd];

newSymmetricMatrix[prefix_, n_] := Module[{u, vars},
  u = Table[Unique[prefix], {n}, {n}];
  vars = Flatten@Table[u[[i, j]], {i, n}, {j, i, n}];
  {Table[If[i <= j, u[[i, j]], u[[j, i]]], {i, n}, {j, n}], vars}
];

nKMS = Length[a];
{t1, t1Vars} = newSymmetricMatrix["bfssHEEBT1$", nKMS];
{t2, t2Vars} = newSymmetricMatrix["bfssHEEBT2$", nKMS];
{z1, z1Vars} = newSymmetricMatrix["bfssHEEBZ1$", nKMS];
{z2, z2Vars} = newSymmetricMatrix["bfssHEEBZ2$", nKMS];
auxVars = Join[t1Vars, t2Vars, z1Vars, z2Vars];
radauNodes = {0., 2./3.}; radauWeights = {1./4., 3./4.};
zeroEq = Thread[Flatten[z1-b] == 0];
entropyEq = Thread[Flatten[
  radauWeights[[1]] t1+radauWeights[[2]] t2+(beta/2) c] == 0];
sqrtBlock = ArrayFlatten[{{z1, z2}, {z2, a}}];
radauBlock[t_, node_] := ArrayFlatten[
  {{z2-a-t, -Sqrt[node] t}, {-Sqrt[node] t, a-node t}}];

chargedEEBEqualities = If[physicalGauged, {}, Join[zeroEq, entropyEq]];
chargedEEBBlocks = If[physicalGauged, {},
  {sqrtBlock, radauBlock[t1, radauNodes[[1]]],
   radauBlock[t2, radauNodes[[2]]]}];

staticEqualityExpressions = DeleteCases[Chop[
  (Join[kinematicEqualities, gaussEqualities, stationarityEqualities,
      chargedEEBEqualities] /.
    Equal -> Subtract), 10^-9], 0];
staticPSDExpressions = Join[fullBlocks,
  {a, b}, chargedEEBBlocks];
allVars = If[physicalGauged, momentVars, Join[momentVars, auxVars]];

name = modelStem <> "-level" <> ToString[level] <> "-x2-" <>
  tag[x2Value] <> betaSuffix <> "-vector-eeb-primal.wl";
Put[<|
  "Level" -> level, "Beta" -> beta, "X2PerDirection" -> x2Value,
  "Gauged" -> includeGauss, "GaussEquationCount" -> Length[gaussEqualities],
  "ZeroTemperatureQWardIncluded" -> False,
  "GaugeProjectionTreatment" -> If[physicalGauged,
    "physical projector; charged ordinary KMS/EEB omitted",
    "no gauge projection"],
  "ChargedVectorEEBIncluded" -> !physicalGauged,
  "HolonomyCharacterMomentsIncluded" -> False,
  "TargetInterpretation" -> If[physicalGauged,
    "temporal-gauge representative of the Wilson-line bilocal",
    "ungauged adjoint bilocal"],
  "StaticPrimalVariables" -> allVars,
  "StaticEqualityExpressions" -> staticEqualityExpressions,
  "StaticPSDExpressions" -> staticPSDExpressions,
  "VectorMomentMatrix" -> realify[vectorBlock],
  "ComplexVectorMomentMatrix" -> (vectorBlock /. momentRules),
  "CommutatorGenerator" -> dVector,
  "Qualification" -> If[includeGauss,
    "Physical gauged thermal affine SDP at fixed x2; Gauss retained, zero-temperature Q-Ward excluded, and ordinary charged-sector KMS/EEB omitted. A holonomy-character extension is required to restore twisted charged KMS.",
    "Ungauged thermal affine SDP at fixed x2; zero-temperature Q-Ward excluded."]
|>, FileNameJoin[{root, name}]];

Print["prepared level=", level, " x2=", x2Value,
  " gauged=", includeGauss, " gaussEqualities=", Length[gaussEqualities],
  " moments=", Length[momentVars],
  " equalities=", Length[staticEqualityExpressions],
  " PSD dimensions=", InputForm[Length /@ staticPSDExpressions],
  " vector dimension=", nVector];
Quit[];
