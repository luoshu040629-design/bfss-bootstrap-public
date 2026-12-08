(* ::Package:: *)

BeginPackage["BFSSUngaugedKMSBootstrap`"];

BFSSUngaugedKMSData::usage =
  "BFSSUngaugedKMSData[level,beta] constructs the kinematic moment and SO(9)-reduced PSD data for the ungauged SU(N) BFSS thermal problem. It deliberately omits Gauss-law and zero-temperature SUSY Ward equations.";
BFSSUngaugedVectorChannel::usage =
  "BFSSUngaugedVectorChannel[level] returns the SO(9)-vector operator block relevant for tr X_I(t) X_I(0).";
BFSSUngaugedDynamicClosureReport::usage =
  "BFSSUngaugedDynamicClosureReport[level] reports whether the retained vector basis contains the one-step Hamiltonian images of X and P.";
BFSSUngaugedKMSFeasibility::usage =
  "BFSSUngaugedKMSFeasibility[level,x2] solves the equal-time outer SDP at fixed <tr X_I X_I>=x2. This is a kinematic prerequisite, not yet a real-time bound.";

Begin["`Private`"];

$bfssDirectory = DirectoryName[$InputFileName];
Get[FileNameJoin[{$bfssDirectory, "BFSSGroundStateBootstrap.wl"}]];

toResidual[e_Equal] := Together[Subtract @@ List @@ e];
toResidual[e_] := Together[e];

realifyMatrix[m_] := Module[{re, im},
  re = ComplexExpand[Re[m]];
  im = ComplexExpand[Im[m]];
  If[And @@ (PossibleZeroQ /@ Flatten[im]), re,
    ArrayFlatten[{{re, -im}, {im, re}}]]
];

BFSSUngaugedKMSData[level_?NumericQ, beta_: 1] := Module[
  {vars, cyclicity, hermiticity, blocks},
  vars = BFSSGroundStateBootstrap`BFSSMomentVariables[level];
  cyclicity = BFSSGroundStateBootstrap`BFSSCyclicityEquations[level];
  hermiticity = BFSSGroundStateBootstrap`BFSSHermiticityEquations[level];
  blocks = BFSSGroundStateBootstrap`BFSSPositivityBlocks[level];
  <|
    "Model" -> "ungauged SU(N) BFSS (large-N single-trace outer relaxation)",
    "Level" -> level,
    "Beta" -> beta,
    "MomentVariables" -> vars,
    "CyclicityEquations" -> cyclicity,
    "HermiticityEquations" -> hermiticity,
    "PositivityBlocks" -> blocks,
    "ExcludedConstraints" -> {
      "Gauss law (not imposed in the ungauged model)",
      "ground-state Q Ward identities",
      "zero-energy identity",
      "ground-state Yukawa identity"
    },
    "IRQualification" ->
      "At zero mass the flat directions make the normalized Gibbs trace non-trace-class. A physical KMS solve therefore needs an IR prescription (mass/BMN deformation or a metastable-sector condition)."
  |>
];

BFSSUngaugedVectorChannel[level_?NumericQ] := Module[{blocks, key},
  blocks = BFSSGroundStateBootstrap`BFSSPositivityBlocks[level];
  key = SelectFirst[Keys[blocks], # === {1, 0, 0, 0} &, Missing["NotFound"]];
  If[MissingQ[key], Return[$Failed]];
  blocks[key]
];

BFSSUngaugedDynamicClosureReport[level_?NumericQ] := Module[
  {block, words, requiredForDX, requiredForDP, presentDX, presentDP},
  block = BFSSUngaugedVectorChannel[level];
  If[block === $Failed, Return[$Failed]];
  words = block["Operators"][[All, "Word"]];
  requiredForDX = {{"P"}};
  requiredForDP = {{"Psi", "Psi"}, {"X", "X", "X"}};
  presentDX = And @@ (MemberQ[words, #] & /@ requiredForDX);
  presentDP = And @@ (MemberQ[words, #] & /@ requiredForDP);
  <|
    "Level" -> level,
    "VectorOperators" -> words,
    "ContainsDXImage" -> presentDX,
    "ContainsDPChannels" -> presentDP,
    "StrictXPCorrelatorStartingLevel" -> 6,
    "DynamicallyAdmissible" -> TrueQ[presentDX && presentDP],
    "Explanation" -> If[TrueQ[presentDX && presentDP],
      "The vector block contains P, the vector fermion bilinear, and all vector occurrences of XXX needed by D X and D P.",
      "The Hamiltonian image of P leaves this vector basis; a projected L=4 evolution would not be a rigorous BFSS bootstrap."
    ]
  |>
];

Options[BFSSUngaugedKMSFeasibility] = {Method -> "MOSEK"};

BFSSUngaugedKMSFeasibility[level_?NumericQ, x2_?NumericQ,
    OptionsPattern[]] := Module[
  {data, vars, eq, solutionRules, free, matrices, xMoment, sdpVars,
   replaceRules, psd, constraints, result},
  data = BFSSUngaugedKMSData[level, 1];
  vars = data["MomentVariables"];
  eq = DeleteCases[
    toResidual /@ Join[data["CyclicityEquations"],
      data["HermiticityEquations"]], 0];
  solutionRules = If[eq === {}, {}, First@Solve[Thread[eq == 0], vars]];
  free = Complement[vars, First /@ solutionRules];
  matrices = ((#Matrix /. solutionRules) &) /@
    Values[data["PositivityBlocks"]];
  xMoment = 9 BFSSGroundStateBootstrap`Private`bfssMoment[{"X", "X"}, 1] /.
    solutionRules;
  (* Plain symbols are essential here: N[coord[2],p] changes the exact
     argument 2 into 2., so the variables in the cone would no longer match
     the declared optimization-variable list. *)
  sdpVars = Table[Unique["bfssUngaugedKMSCoordinate$"], {Length[free]}];
  replaceRules = Thread[free -> sdpVars];
  matrices = N[realifyMatrix[Together[# /. replaceRules]], 16] & /@ matrices;
  xMoment = N[Together[xMoment /. replaceRules], 16];
  psd[m_] := VectorGreaterEqual[{(m + Transpose[m])/2, 0},
    {"SemidefiniteCone", Length[m]}];
  constraints = DeleteCases[Join[{xMoment == x2}, psd /@ matrices], True];
  result = Quiet@SemidefiniteOptimization[0., constraints, sdpVars,
    Method -> OptionValue[Method]];
  <|
    "Level" -> level,
    "FixedX2" -> x2,
    "Feasible" -> MatchQ[result, {(_Rule) ...}],
    "SolverResultHead" -> Head[result],
    "SolverResultPreview" -> ToString[Short[InputForm[result], 3]],
    "NumberOfMoments" -> Length[vars],
    "NumberOfFreeCoordinates" -> Length[free],
    "PSDBlockDimensions" -> (Length /@ matrices),
    "DynamicClosure" -> BFSSUngaugedDynamicClosureReport[level],
    "Qualification" ->
      "Equal-time kinematic outer SDP only; no KMS/EEB or real-time claim is made by this function."
  |>
];

End[];
EndPackage[];
