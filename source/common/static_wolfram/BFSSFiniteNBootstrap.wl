(* ::Package:: *)

BeginPackage["BFSSFiniteNBootstrap`"];

BFSSFiniteNTraceStructures::usage =
  "BFSSFiniteNTraceStructures[level,maxTraces] lists normalized multi-trace word structures needed at finite N.";
BFSSFiniteNMomentVariables::usage =
  "BFSSFiniteNMomentVariables[level,maxTraces] lists independent finite-N multi-trace SO(9)-invariant moments.";
BFSSFiniteNCyclicityEquations::usage =
  "BFSSFiniteNCyclicityEquations[N,level,maxTraces] generates exact finite-N cyclic reordering equations, including split and join terms.";
BFSSFiniteNHermiticityEquations::usage =
  "BFSSFiniteNHermiticityEquations[level,maxTraces] generates dagger/reversal equations for multi-trace moments.";
BFSSFiniteNTraceIdentityEquations::usage =
  "BFSSFiniteNTraceIdentityEquations[2,level] generates the normalized GL(2) fundamental trace identities in commuting pure-X and pure-P sectors.";
BFSSFiniteNPositivityBlocks::usage =
  "BFSSFiniteNPositivityBlocks[N,level] returns SO(9)-resolved color-singlet and color-adjoint PSD blocks.";
BFSSFiniteNSingleTraceEquations::usage =
  "BFSSFiniteNSingleTraceEquations[N,level] lifts the BFSS zero-energy, Yukawa, Gauss, and Q-Ward equations to finite-N single-trace moments.";
BFSSFiniteNBootstrapData::usage =
  "BFSSFiniteNBootstrapData[N,level] constructs the finite-N moment variables, linear equations, and PSD blocks without invoking an SDP solver.";
BFSSFiniteNLevel4AtX2::usage =
  "BFSSFiniteNLevel4AtX2[N,x2] solves the validated finite-N Level-4 kinematic SDP at fixed <tr X^2>=x2.";
BFSSFiniteNKinematicData::usage =
  "BFSSFiniteNKinematicData[N,level] builds finite-N cyclicity, Hermiticity, optional GL(2) trace identities, zero-energy/Yukawa relations, Gauss law, Q-Ward equations, and color-resolved PSD blocks.";
BFSSFiniteNKinematicAtX2::usage =
  "BFSSFiniteNKinematicAtX2[N,level,x2] solves the finite-N kinematic hierarchy at fixed <tr X^2>=x2; set \"IncludeTraceIdentities\"->False only for the weaker experimental relaxation.";
BFSSFiniteNClearCache::usage =
  "BFSSFiniteNClearCache[] releases cached finite-N kinematic data used by repeated scans.";

Begin["`Private`"];

$finiteNPackageDirectory = DirectoryName[$InputFileName];
$finiteNKinematicDataCache = <||>;
$finiteNCommonKinematicCache = <||>;
$finiteNLinearReductionCache = <||>;
$finiteNPositivityBlockCache = <||>;
$finiteNNumericSVDReductionCache = <||>;
$finiteNTraceStructureCache = <||>;
$finiteMomentVectorCache = <||>;
$finiteMomentTensorCache = <||>;
$finiteInvariantMetricCache = <||>;
$finiteTensorProjectionCache = <||>;
$finiteNKinematicDiskCacheFormat = "v1";

(* Progress reporting is deliberately side-effect-only.  A failed callback
   must never affect the equations or the SDP assembled below. *)
ClearAll[finiteProgressNotify];
finiteProgressNotify[callback_, stage_String, completed_?NumericQ,
   total_?NumericQ, message_String : "", extra_Association : <||>] :=
 Module[{event},
  If[callback === None, Return[Null]];
  event = Join[<|
      "Stage" -> stage,
      "StageCompleted" -> completed,
      "StageTotal" -> total,
      "StageFraction" -> If[TrueQ[total > 0], N[completed/total], 0.],
      "UpdatedAt" -> DateString[{"ISODate", " ", "Time"}],
      "Message" -> message|>, extra];
  Quiet@Check[callback[event], Null];
  Null
];

BFSSFiniteNClearCache[] := (
  $finiteNKinematicDataCache = <||>;
  $finiteNCommonKinematicCache = <||>;
  $finiteNLinearReductionCache = <||>;
  $finiteNPositivityBlockCache = <||>;
  $finiteNNumericSVDReductionCache = <||>;
  $finiteNTraceStructureCache = <||>;
  $finiteMomentVectorCache = <||>;
  $finiteMomentTensorCache = <||>;
  $finiteInvariantMetricCache = <||>;
  $finiteTensorProjectionCache = <||>;
  ClearSystemCache[];
  Null);

(* The first finite-N Level-7 build is expensive, while a failed numerical
   reduction should be repairable without rebuilding its symbolic equations.
   Persist only completed kinematic data; the in-memory cache remains the
   fast path within a scan. *)
ClearAll[finiteKinematicDiskCacheFile, finiteKinematicDiskCacheValidQ];
finiteKinematicDiskCacheFile[nColor_Integer?Positive, level_?NumericQ,
   includeTraceIdentities_] := FileNameJoin[{$finiteNPackageDirectory,
    "finite-n" <> ToString[nColor] <> "-level" <> ToString[level] <>
     If[TrueQ[includeTraceIdentities], "-with-trace-identities-",
       "-no-trace-identities-"] <> $finiteNKinematicDiskCacheFormat <>
     "-kinematic-data.wl"}];

finiteKinematicDiskCacheValidQ[data_, nColor_, level_,
   includeTraceIdentities_] := AssociationQ[data] &&
  Lookup[data, "N", Missing["N"]] === nColor &&
  Lookup[data, "Level", Missing["Level"]] === level &&
  Lookup[data, "TraceIdentityMode", Missing["TraceIdentityMode"]] ===
   If[TrueQ[includeTraceIdentities], "GL2CommutingPureXP",
    "OmittedWithIdentityOnlySeedsRemoved"];

(* Trace structures, Hermiticity equations and the realified positivity
   operator basis are independent of the color rank.  Persist them separately
   from the N-dependent cyclic/Gauss/Ward data so the first N=3 build can be
   reused by N=4 and N=8 processes as well. *)
ClearAll[finiteCommonKinematicDiskCacheFile,
  finiteCommonKinematicDiskCacheValidQ];
finiteCommonKinematicDiskCacheFile[level_?NumericQ,
   includeTraceIdentitySeeds_] := FileNameJoin[{$finiteNPackageDirectory,
    "finite-n-level" <> ToString[level] <>
     If[TrueQ[includeTraceIdentitySeeds], "-with-trace-identities-",
       "-no-trace-identities-"] <> $finiteNKinematicDiskCacheFormat <>
     "-common-kinematic-data.wl"}];

finiteCommonKinematicDiskCacheValidQ[data_, level_,
   includeTraceIdentitySeeds_] := AssociationQ[data] &&
  Lookup[data, "Level", Missing["Level"]] === level &&
  Lookup[data, "IncludeTraceIdentitySeeds",
    Missing["IncludeTraceIdentitySeeds"]] ===
   TrueQ[includeTraceIdentitySeeds] &&
  And @@ (KeyExistsQ[data, #] & /@
     {"MaxTraces", "TraceStructures", "HermiticityEquations",
      "PositivityBlocks"});

If[!MemberQ[$Packages, "BFSSGroundStateBootstrap`"],
  Get[FileNameJoin[{DirectoryName[$InputFileName],
    "BFSSGroundStateBootstrap.wl"}]]
];

ClearAll[bfssFiniteMoment];

fieldLevel = BFSSGroundStateBootstrap`BFSSFieldLevel;
fieldParity[field_] := Boole[field === "Psi"];

allWords[level_?NumericQ] := Module[{alphabet, maxLength},
  alphabet = {"X", "P", "Psi"};
  maxLength = Floor[level];
  Select[
    Flatten[Table[Tuples[alphabet, n], {n, 1, maxLength}], 1],
    Total[fieldLevel /@ #] <= level &]
];

traceLevel[trace_List] := Total[fieldLevel /@ trace];
structureLevel[structure_List] := Total[traceLevel /@ structure];

(* The BFSS large-N paper uses tr=Tr/N.  Therefore an empty trace equals
   one, and a one-letter trace vanishes because every color matrix is
   traceless. *)
normalizeStructure[structure_List] := DeleteCases[structure, {}];
tracelessZeroQ[structure_List] := AnyTrue[structure, Length[#] == 1 &];

finiteStructureCacheKey[structure_] := ToString[InputForm[structure]];

finiteMomentVector[structure0_List] := Module[
  {structure, fields, multiplicity, cacheKey, result},
  structure = normalizeStructure[structure0];
  cacheKey = finiteStructureCacheKey[structure];
  If[KeyExistsQ[$finiteMomentVectorCache, cacheKey],
    Return[$finiteMomentVectorCache[cacheKey]]];
  If[tracelessZeroQ[structure], Return[{0}]];
  fields = Flatten[structure];
  If[fields === {}, Return[{1}]];
  multiplicity = BFSSGroundStateBootstrap`BFSSInvariantMultiplicity[fields];
  If[multiplicity == 0, Return[{0}]];
  result = Table[bfssFiniteMoment[structure, channel], {channel, multiplicity}];
  AssociateTo[$finiteMomentVectorCache, cacheKey -> result];
  result
];

finiteMomentTensor[structure0_List] := Module[
  {structure, fields, basis, vars, cacheKey, result},
  structure = normalizeStructure[structure0];
  cacheKey = finiteStructureCacheKey[structure];
  If[KeyExistsQ[$finiteMomentTensorCache, cacheKey],
    Return[$finiteMomentTensorCache[cacheKey]]];
  If[tracelessZeroQ[structure], Return[0]];
  fields = Flatten[structure];
  If[fields === {}, Return[1]];
  If[BFSSGroundStateBootstrap`BFSSInvariantMultiplicity[fields] == 0,
    Return[0]];
  basis = BFSSGroundStateBootstrap`BFSSInvariantTensorBasis[fields];
  vars = finiteMomentVector[structure];
  result = Total[MapThread[#1 #2 &, {vars, basis}]];
  AssociateTo[$finiteMomentTensorCache, cacheKey -> result];
  result
];

projectInvariantTensor[tensor_, fields_List] := Module[
  {basis, rows, row, gram},
  If[fields === {}, Return[{tensor}]];
  basis = BFSSGroundStateBootstrap`BFSSInvariantTensorBasis[fields];
  (* Flatten explicitly.  ArrayReshape can remain unevaluated when a sparse
     invariant tensor is multiplied by a symbolic multi-trace moment, which
     would make Thread produce tensor-valued rather than scalar equations. *)
  rows = (Flatten[Normal[#]] &) /@ Normal[basis];
  row = {Flatten[Normal[tensor]]};
  gram = rows . ConjugateTranspose[rows];
  Flatten@Together[row . ConjugateTranspose[rows] . Inverse[gram]]
];

finiteTensorProjectionData[fields_List] := Module[{cacheKey, basis, rows,
   data},
  cacheKey = finiteStructureCacheKey[fields];
  If[KeyExistsQ[$finiteTensorProjectionCache, cacheKey],
    Return[$finiteTensorProjectionCache[cacheKey]]];
  basis = BFSSGroundStateBootstrap`BFSSInvariantTensorBasis[fields];
  rows = ArrayReshape[basis,
    {First@Dimensions[basis], Times @@ Rest@Dimensions[basis]}];
  data = <|"Rows" -> rows, "ConjugateRows" -> ConjugateTranspose[rows],
    "InverseGram" -> Inverse[rows . ConjugateTranspose[rows]],
    "FlatDimension" -> Times @@ Rest@Dimensions[basis]|>;
  AssociateTo[$finiteTensorProjectionCache, cacheKey -> data];
  data
];

finiteTensorCoefficientVector[tensor_, fields_List] := Module[{data, row},
  If[fields === {}, Return[{tensor}]];
  data = finiteTensorProjectionData[fields];
  row = ArrayReshape[tensor, {1, data["FlatDimension"]}];
  Flatten@Together[row . data["ConjugateRows"] . data["InverseGram"]]
];

ClearAll[permuteToLabelOrder];
permuteToLabelOrder[tensor_, currentLabels_List] :=
  If[TrueQ[tensor === 0] || Length[currentLabels] <= 1, tensor,
    (* currentLabels records the original labels carried by the grouped
       tensor axes.  BFSSGroundStateBootstrap`Private`permuteTensorAxes
       expects an output-order list and applies Ordering internally, so pass
       Ordering[currentLabels] here.  Applying Transpose[...,Ordering[...]]
       directly reverses the convention and mixes SO(9) invariant channels
       starting at four-letter words such as XXXP.  Do not use AtomQ here:
       SparseArray is an atomic Wolfram expression even though it carries
       several tensor axes. *)
    BFSSGroundStateBootstrap`Private`permuteTensorAxes[
      tensor, Ordering[currentLabels]]];

ClearAll[zeroTensorQ];
zeroTensorQ[tensor_] := TrueQ[tensor === 0] || And @@
  (TrueQ[Together[#] === 0] & /@ Flatten[Normal[tensor]]);

metricFor[field : ("X" | "P" | "Psi")] := Module[{cacheKey, basisField},
  cacheKey = If[field === "Psi", "Psi", "Boson"];
  If[KeyExistsQ[$finiteInvariantMetricCache, cacheKey],
    Return[$finiteInvariantMetricCache[cacheKey]]];
  basisField = If[field === "Psi", "Psi", "X"];
  AssociateTo[$finiteInvariantMetricCache, cacheKey ->
    First@BFSSGroundStateBootstrap`BFSSInvariantTensorBasis[
      {basisField, basisField}]];
  $finiteInvariantMetricCache[cacheKey]
];

canonicalPair["X", "P"] := {1, "X"};
canonicalPair["P", "X"] := {-1, "X"};
canonicalPair["Psi", "Psi"] := {1, "Psi"};
canonicalPair[_, _] := {0, None};

validStructureQ[structure0_List, level_, rmax_Integer] := Module[
  {structure = normalizeStructure[structure0], fields},
  fields = Flatten[structure];
  structure =!= {} && Length[structure] <= rmax &&
    !tracelessZeroQ[structure] && structureLevel[structure] <= level &&
    EvenQ[Count[fields, "Psi"]] &&
    BFSSGroundStateBootstrap`BFSSInvariantMultiplicity[fields] > 0
];

structureDescendants[structure_List] := Module[
  {out = {}, trace, before, after, pair, left, right},
  AppendTo[out, Reverse[Reverse /@ structure]];
  Do[
    trace = structure[[traceIndex]];
    before = Take[structure, traceIndex - 1];
    after = Drop[structure, traceIndex];
    If[Length[trace] >= 2,
      AppendTo[out, ReplacePart[structure, traceIndex -> RotateLeft[trace]]];
      Do[
        pair = canonicalPair[First[trace], trace[[j]]];
        If[First[pair] =!= 0,
          left = Take[trace, {2, j - 1}];
          right = If[j < Length[trace], Take[trace, {j + 1, Length[trace]}], {}];
          AppendTo[out, normalizeStructure@Join[before, {left, right}, after]];
          AppendTo[out, normalizeStructure@Join[before,
            {Join[left, right]}, after]]
        ],
        {j, 2, Length[trace]}]
    ],
    {traceIndex, Length[structure]}];
  DeleteDuplicates[out]
];

BFSSFiniteNTraceStructures[level_?NumericQ, maxTraces_: Automatic,
   includeTraceIdentitySeeds_: True, progressCallback_: None] :=
 Module[{rmax, seeds, blocks, operators, group, left, right, frontier,
   descendants, known, pureTraces, tripleSeeds, closureIteration, cacheKey},
  rmax = Replace[maxTraces, Automatic :> Max[1, Floor[level/2]]];
  cacheKey = {level, rmax, TrueQ[includeTraceIdentitySeeds]};
  If[KeyExistsQ[$finiteNTraceStructureCache, cacheKey],
    finiteProgressNotify[progressCallback, "trace-structures-cache", 1, 1,
      "Reused cached finite-N multi-trace structures",
      <|"TraceStructureCount" ->
        Length[$finiteNTraceStructureCache[cacheKey]]|>];
    Return[$finiteNTraceStructureCache[cacheKey]]];
  finiteProgressNotify[progressCallback, "trace-seeds", 0, 4,
    "Enumerating finite-N seed structures"];
  seeds = ({#} &) /@ Select[Rest@BFSSGroundStateBootstrap`BFSSWords[level],
    Length[#] >= 2 &&
      BFSSGroundStateBootstrap`BFSSInvariantMultiplicity[#] > 0 &];
  finiteProgressNotify[progressCallback, "trace-seeds", 1, 4,
    "Enumerated invariant word seeds"];
  blocks = Values@BFSSFiniteNPositivityBlocks[2, level, progressCallback];
  finiteProgressNotify[progressCallback, "trace-seeds", 2, 4,
    "Collected finite-N positivity operator seeds"];
  Do[
    operators = group["Operators"];
    Do[
      left = operators[[i, "Word"]]; right = operators[[j, "Word"]];
      AppendTo[seeds, normalizeStructure@{Join[Reverse[left], right]}];
      AppendTo[seeds, normalizeStructure@{Reverse[left], right}],
      {i, Length[operators]}, {j, Length[operators]}],
    {group, blocks}];
  (* The m=1 color blocks below naturally seed one- and two-trace moments.
     For GL(2), the fundamental trace relation starts with three traces, so
     seed the pure commuting X and P sectors explicitly.  One-letter traces
     are omitted because BFSS matrices are traceless. *)
  If[TrueQ[includeTraceIdentitySeeds] && rmax >= 3,
    pureTraces = Flatten[Table[
      Table[ConstantArray[field, length],
        {length, 2, Floor[level/fieldLevel[field]]}],
      {field, {"X", "P"}}], 1];
    tripleSeeds = Select[Tuples[pureTraces, 3],
      Length[DeleteDuplicates[Flatten[#]]] == 1 &&
        structureLevel[#] <= level &];
    seeds = Join[seeds, tripleSeeds]
  ];
  finiteProgressNotify[progressCallback, "trace-seeds", 3, 4,
    "Added optional trace-identity seeds"];
  known = DeleteDuplicates@Select[seeds,
    validStructureQ[#, level, rmax] &];
  frontier = known;
  closureIteration = 0;
  While[frontier =!= {},
    closureIteration++;
    finiteProgressNotify[progressCallback, "trace-closure", closureIteration,
      Max[closureIteration + 1, 2],
      "Expanding trace descendants; known structures=" <> ToString[Length[known]]];
    descendants = DeleteDuplicates@Flatten[
      structureDescendants /@ frontier, 1];
    descendants = Select[descendants,
      validStructureQ[#, level, rmax] && !MemberQ[known, #] &];
    known = Join[known, descendants];
    frontier = descendants
  ];
  finiteProgressNotify[progressCallback, "trace-structures", 1, 1,
    "Constructed finite-N multi-trace structures",
    <|"TraceStructureCount" -> Length[known],
      "TraceClosureIterations" -> closureIteration|>];
  AssociateTo[$finiteNTraceStructureCache, cacheKey -> known];
  known
];

BFSSFiniteNMomentVariables[level_?NumericQ, maxTraces_: Automatic] :=
  DeleteDuplicates@Cases[
    finiteMomentVector /@
      BFSSFiniteNTraceStructures[level, maxTraces],
    _bfssFiniteMoment, Infinity];

globalTracePositions[structure_List] := Module[{lengths, starts},
  lengths = Length /@ structure;
  starts = Most@FoldList[Plus, 1, lengths];
  MapThread[Range[#1, #1 + #2 - 1] &, {starts, lengths}]
];

finiteCyclicCorrectionTensorInQ[q_, structure_List,
  traceIndex_Integer] := Module[
  {trace, positions, allPositions, n, first, pFirst, total = 0,
   pair, coefficient, metricType, left, right, splitStructure,
   joinedStructure, splitTensor, joinedTensor, remainingLabels,
   grouped, groupedLabels, sign, before, after},
  trace = structure[[traceIndex]];
  n = Length[trace];
  If[n < 2, Return[0]];
  positions = globalTracePositions[structure];
  allPositions = Flatten[positions];
  first = First[trace];
  pFirst = fieldParity[first];
  before = Take[structure, traceIndex - 1];
  after = Drop[structure, traceIndex];
  Do[
    pair = canonicalPair[first, trace[[j]]];
    coefficient = First[pair];
    metricType = Last[pair];
    If[coefficient =!= 0,
      left = Take[trace, {2, j - 1}];
      right = If[j < n, Take[trace, {j + 1, n}], {}];
      splitStructure = Join[before, {left, right}, after];
      joinedStructure = Join[before, {Join[left, right]}, after];
      splitTensor = finiteMomentTensor[splitStructure];
      joinedTensor = finiteMomentTensor[joinedStructure];
      sign = (-1)^(pFirst Count[left, "Psi"]);
      remainingLabels = DeleteCases[allPositions,
        positions[[traceIndex, 1]] | positions[[traceIndex, j]]];
      grouped = TensorProduct[metricFor[metricType],
        splitTensor - q joinedTensor];
      groupedLabels = Join[
        {positions[[traceIndex, 1]], positions[[traceIndex, j]]},
        remainingLabels];
      total = total + coefficient sign
        permuteToLabelOrder[grouped, groupedLabels]
    ],
    {j, 2, n}];
  total
];

finiteCyclicCorrectionTensor[nColor_Integer?Positive, structure_List,
  traceIndex_Integer] := finiteCyclicCorrectionTensorInQ[
  1/nColor^2, structure, traceIndex];

(* Return the cyclicity left-hand sides in a symbolic q=1/N^2 form.  This
   lets a paired finite-N worker substitute several ranks after a single
   tensor projection. *)
finiteCyclicityAffineInQForTrace[structure_List, traceIndex_Integer] :=
 Module[{trace, n, positions, segment, rotatedTrace, rotatedStructure,
   perm, cyclicSign, correction, correctionRotated, fields, rotatedFields,
   crossing, correctionCoefficients, q},
  trace = structure[[traceIndex]];
  n = Length[trace];
  If[n < 2, Return[{None, {}}]];
  positions = globalTracePositions[structure];
  segment = positions[[traceIndex]];
  rotatedTrace = RotateLeft[trace];
  rotatedStructure = ReplacePart[structure, traceIndex -> rotatedTrace];
  fields = Flatten[structure];
  perm = Range[Length[fields]];
  perm[[segment]] = RotateLeft[segment];
  rotatedFields = fields[[perm]];
  crossing = BFSSGroundStateBootstrap`BFSSCrossingMatrix[fields, perm];
  cyclicSign = (-1)^(fieldParity[First[trace]] *
    Count[Rest[trace], "Psi"]);
  q = Unique["bfssFiniteInvN2$"];
  correction = finiteCyclicCorrectionTensorInQ[q, structure, traceIndex];
  correctionCoefficients = If[zeroTensorQ[correction],
    ConstantArray[0,
      BFSSGroundStateBootstrap`BFSSInvariantMultiplicity[rotatedFields]],
    correctionRotated =
      BFSSGroundStateBootstrap`Private`permuteTensorAxes[correction, perm];
    finiteTensorCoefficientVector[correctionRotated, rotatedFields]
  ];
  {q, Together[
    Transpose[crossing] . finiteMomentVector[structure] -
    cyclicSign finiteMomentVector[rotatedStructure] -
    correctionCoefficients]}
];

finiteCyclicityForTrace[nColor_Integer?Positive, structure_List,
  traceIndex_Integer] := Module[
  {trace, n, positions, segment, rotatedTrace, rotatedStructure,
   perm, cyclicSign, correction, correctionRotated, fields, rotatedFields,
   crossing, correctionCoefficients},
  trace = structure[[traceIndex]];
  n = Length[trace];
  If[n < 2, Return[{}]];
  positions = globalTracePositions[structure];
  segment = positions[[traceIndex]];
  rotatedTrace = RotateLeft[trace];
  rotatedStructure = ReplacePart[structure, traceIndex -> rotatedTrace];
  fields = Flatten[structure];
  perm = Range[Length[fields]];
  perm[[segment]] = RotateLeft[segment];
  rotatedFields = fields[[perm]];
  crossing = BFSSGroundStateBootstrap`BFSSCrossingMatrix[fields, perm];
  cyclicSign = (-1)^(fieldParity[First[trace]] *
    Count[Rest[trace], "Psi"]);
  correction = finiteCyclicCorrectionTensor[nColor, structure, traceIndex];
  correctionCoefficients = If[zeroTensorQ[correction],
    ConstantArray[0,
      BFSSGroundStateBootstrap`BFSSInvariantMultiplicity[rotatedFields]],
    correctionRotated =
      BFSSGroundStateBootstrap`Private`permuteTensorAxes[correction, perm];
    finiteTensorCoefficientVector[correctionRotated, rotatedFields]
  ];
  DeleteCases[Thread[Together[
    Transpose[crossing] . finiteMomentVector[structure] -
    cyclicSign finiteMomentVector[rotatedStructure] -
    correctionCoefficients] == 0], True]
];

BFSSFiniteNCyclicityEquations[nColor_Integer?Positive, level_?NumericQ,
   maxTraces_: Automatic, includeTraceIdentitySeeds_: True,
   progressCallback_: None] :=
 Module[{structures, tasks, groups, task},
  structures = BFSSFiniteNTraceStructures[level, maxTraces,
    includeTraceIdentitySeeds, progressCallback];
  tasks = Flatten[Table[{structureIndex, traceIndex},
      {structureIndex, Length[structures]},
      {traceIndex, Length[structures[[structureIndex]]]}], 1];
  finiteProgressNotify[progressCallback, "cyclicity", 0, Length[tasks],
    "Generating finite-N cyclicity equations"];
  groups = Table[
    task = tasks[[taskIndex]];
    With[{equations = finiteCyclicityForTrace[nColor,
        structures[[task[[1]]]], task[[2]]]},
      finiteProgressNotify[progressCallback, "cyclicity", taskIndex,
        Length[tasks], "Generated finite-N cyclicity equation group",
        <|"TraceStructureIndex" -> task[[1]],
          "TraceIndex" -> task[[2]]|>];
      equations],
    {taskIndex, Length[tasks]}];
  DeleteDuplicates@Flatten[groups]
];

finiteHermiticityForStructure[structure_List] := Module[
  {daggerStructure, fields, perm, crossing, sign},
  fields = Flatten[structure];
  daggerStructure = Reverse[Reverse /@ structure];
  perm = Reverse@Range[Length[fields]];
  crossing = BFSSGroundStateBootstrap`BFSSCrossingMatrix[fields, perm];
  sign = (-1)^Count[fields, "P"];
  DeleteCases[Thread[Together[
    Transpose[crossing] . finiteMomentVector[structure] -
    sign finiteMomentVector[daggerStructure]] == 0], True]
];

BFSSFiniteNHermiticityEquations[level_?NumericQ,
   maxTraces_: Automatic, includeTraceIdentitySeeds_: True,
   progressCallback_: None] := Module[{structures, groups},
  structures = BFSSFiniteNTraceStructures[level, maxTraces,
    includeTraceIdentitySeeds, progressCallback];
  finiteProgressNotify[progressCallback, "hermiticity", 0,
    Length[structures], "Generating finite-N Hermiticity equations"];
  groups = Table[
    With[{equations = finiteHermiticityForStructure[structures[[index]]]},
      finiteProgressNotify[progressCallback, "hermiticity", index,
        Length[structures], "Generated finite-N Hermiticity equation group",
        <|"TraceStructureIndex" -> index|>];
      equations],
    {index, Length[structures]}];
  DeleteDuplicates@Flatten[groups]
];

alignedFiniteMomentTensor[structure_List, labels_List] :=
  permuteToLabelOrder[finiteMomentTensor[structure], labels];

finiteGL2TraceIdentityForStructure[structure_List] := Module[
  {a, b, c, positions, la, lb, lc, fields, tensor, coefficients},
  If[Length[structure] =!= 3, Return[{}]];
  fields = Flatten[structure];
  (* Equation (2.4) assumes commuting matrix coefficients.  In BFSS this is
     valid for coordinate-only or momentum-only sectors, but not for mixed
     X/P/Psi words. *)
  If[!MatchQ[DeleteDuplicates[fields], {"X"} | {"P"}], Return[{}]];
  {a, b, c} = structure;
  positions = globalTracePositions[structure];
  {la, lb, lc} = positions;
  tensor = alignedFiniteMomentTensor[structure, Join[la, lb, lc]]
    - 1/2 alignedFiniteMomentTensor[{Join[a, b], c}, Join[la, lb, lc]]
    - 1/2 alignedFiniteMomentTensor[{a, Join[b, c]}, Join[la, lb, lc]]
    - 1/2 alignedFiniteMomentTensor[{Join[a, c], b}, Join[la, lc, lb]]
    + 1/4 alignedFiniteMomentTensor[{Join[a, b, c]}, Join[la, lb, lc]]
    + 1/4 alignedFiniteMomentTensor[{Join[c, b, a]}, Join[lc, lb, la]];
  coefficients = projectInvariantTensor[tensor, fields];
  DeleteCases[Thread[Together[coefficients] == 0], True]
];

BFSSFiniteNTraceIdentityEquations[2, level_?NumericQ,
  maxTraces_: Automatic] := DeleteDuplicates@Flatten[
  finiteGL2TraceIdentityForStructure /@
    BFSSFiniteNTraceStructures[level, maxTraces]];
BFSSFiniteNTraceIdentityEquations[nColor_Integer?Positive, level_?NumericQ,
  maxTraces_: Automatic] /; nColor =!= 2 := {};

toFiniteSingleTrace[expr_] := expr /. HoldPattern[
  BFSSGroundStateBootstrap`Private`bfssMoment[word_List, channel_Integer]] :>
    bfssFiniteMoment[{word}, channel];

finiteGaugeEquations[nColor_Integer?Positive, level_?NumericQ,
   progressCallback_: None] := Module[
  {bases, rows, raw, lhs, correction},
  If[level < 3, Return[{}]];
  bases = BFSSGroundStateBootstrap`BFSSWords[level - 3];
  finiteProgressNotify[progressCallback, "gauge", 0, Length[bases],
    "Generating finite-N Gauss-law equations"];
  rows = Flatten@Table[
    With[{equations = If[
       BFSSGroundStateBootstrap`BFSSInvariantMultiplicity[base] == 0,
       {},
       raw = BFSSGroundStateBootstrap`Private`gaugeEquationForBase[base];
       lhs = Together[Subtract @@@ raw /. HoldPattern[
         BFSSGroundStateBootstrap`Private`bfssMoment[word_List,
           channel_Integer]] :> bfssFiniteMoment[{word}, channel]];
       (* In normalized BFSS variables the adjacent SU(N) color contraction
          is 1-1/N^2, whereas the planar compiler used one.  Restoring the
          missing join term adds m(base)/N^2 channel by channel. *)
       correction = finiteMomentVector[{base}]/nColor^2;
       Thread[Together[lhs + correction] == 0]
       ]},
      finiteProgressNotify[progressCallback, "gauge", baseIndex,
        Length[bases], "Generated finite-N Gauss-law equation group",
        <|"BaseWordIndex" -> baseIndex|>];
      equations],
    {baseIndex, Length[bases]}, {base, {bases[[baseIndex]]}}];
  DeleteCases[DeleteDuplicates[rows], True]
];

finiteSuperchargeEquations[level_?NumericQ, progressCallback_: None] := Module[
  {checkpoint, resultFile, cached, generationResult, cacheReadyQ,
   equations},
  checkpoint = Switch[level,
    6, FileNameJoin[{$finiteNPackageDirectory,
        "q-level6-checkpoint-v2.wl"}],
    7, FileNameJoin[{$finiteNPackageDirectory,
        "q-level7-checkpoint.wl"}],
    _, None];
  resultFile = Switch[level,
    7, FileNameJoin[{$finiteNPackageDirectory,
        "q-level7-generation-result.wl"}],
    _, None];
  finiteProgressNotify[progressCallback, "q-ward", 0, 1,
    "Loading or generating Q-Ward equations"];
  cached = If[StringQ[checkpoint] && FileExistsQ[checkpoint],
    Quiet@Check[Get[checkpoint], <||>], <||>];
  generationResult = If[StringQ[resultFile] && FileExistsQ[resultFile],
    Quiet@Check[Get[resultFile], <||>], <||>];
  cacheReadyQ = AssociationQ[cached] && Length[cached] > 0 &&
    (level =!= 7 ||
      (AssociationQ[generationResult] &&
       Lookup[generationResult, "Completed", 0] ==
        Lookup[generationResult, "Words", -1]));
  equations = If[cacheReadyQ,
    Flatten[Lookup[Values[cached], "Equations", {}]],
    BFSSGroundStateBootstrap`BFSSSuperchargeEquations[level]
  ];
  If[cacheReadyQ,
    finiteProgressNotify[progressCallback, "q-ward", 1, 1,
      "Loaded cached Q-Ward equations",
      <|"CachedWordCount" -> Length[cached],
        "QWardEquationCount" -> Length[equations]|>]];
  finiteProgressNotify[progressCallback, "q-ward", 1, 1,
    "Q-Ward equations are available"];
  DeleteCases[DeleteDuplicates[toFiniteSingleTrace /@ equations], True]
];

BFSSFiniteNSingleTraceEquations[nColor_Integer?Positive, level_?NumericQ,
   progressCallback_: None] :=
 Module[{kinematic, gauge, ward},
  finiteProgressNotify[progressCallback, "kinematic", 0, 1,
    "Lifting zero-energy and Yukawa equations"];
  kinematic = toFiniteSingleTrace /@
    {BFSSGroundStateBootstrap`BFSSZeroEnergyEquation[],
      BFSSGroundStateBootstrap`BFSSYukawaEquation[]};
  finiteProgressNotify[progressCallback, "kinematic", 1, 1,
    "Lifted zero-energy and Yukawa equations"];
  gauge = finiteGaugeEquations[nColor, level, progressCallback];
  ward = If[level >= 3/2,
    finiteSuperchargeEquations[level, progressCallback], {}];
  DeleteCases[DeleteDuplicates@Join[kinematic, gauge, ward], True]
];

mapPositivityEntry[expr_, structure_List] := Module[{normalized},
  normalized = normalizeStructure[structure];
  If[tracelessZeroQ[normalized], Return[0]];
  expr /. HoldPattern[
    BFSSGroundStateBootstrap`Private`bfssMoment[_, channel_Integer]] :>
      bfssFiniteMoment[normalized, channel]
];

finiteColorBlock[nColor_Integer?Positive, group_Association] := Module[
  {operators, baseMatrix, dim, adjointMatrix, singletMatrix,
   leftWord, rightWord, combined, double},
  operators = group["Operators"];
  baseMatrix = group["Matrix"];
  dim = Length[operators];
  adjointMatrix = Table[
    leftWord = operators[[i, "Word"]];
    rightWord = operators[[j, "Word"]];
    combined = {Join[Reverse[leftWord], rightWord]};
    mapPositivityEntry[baseMatrix[[i, j]], combined],
    {i, dim}, {j, dim}];
  singletMatrix = Table[
    leftWord = operators[[i, "Word"]];
    rightWord = operators[[j, "Word"]];
    double = {Reverse[leftWord], rightWord};
    mapPositivityEntry[baseMatrix[[i, j]], double],
    {i, dim}, {j, dim}];
  <|
    "Operators" -> operators,
    "SingletMatrix" -> Together[singletMatrix],
    "AdjointMatrix" -> Together[adjointMatrix - singletMatrix],
    "FullTraceMatrix" -> Together[adjointMatrix],
    "N" -> nColor
  |>
];

BFSSFiniteNPositivityBlocks[nColor_Integer?Positive, level_?NumericQ,
  progressCallback_: None] /;
  nColor >= 2 :=
 Module[{largeNBlocks, keys, entries, cacheKey, cacheFile, cachedBlocks},
  cacheKey = {nColor, level};
  If[KeyExistsQ[$finiteNPositivityBlockCache, cacheKey],
    finiteProgressNotify[progressCallback, "positivity-cache", 1, 1,
      "Reused cached finite-N PSD blocks"];
    Return[$finiteNPositivityBlockCache[cacheKey]]];
  cacheFile = FileNameJoin[{$finiteNPackageDirectory,
      "psd-level" <> ToString[level] <> "-checkpoint.wl"}];
  cachedBlocks = If[FileExistsQ[cacheFile],
    Quiet@Check[Get[cacheFile], <||>], <||>];
  largeNBlocks = If[AssociationQ[cachedBlocks] && Length[cachedBlocks] > 0,
    cachedBlocks,
    BFSSGroundStateBootstrap`BFSSPositivityBlocks[level]];
  keys = Keys[largeNBlocks];
  finiteProgressNotify[progressCallback, "positivity-blocks", 0,
    Length[keys], "Constructing color-resolved PSD blocks"];
  entries = Table[
    With[{key = keys[[index]], block = finiteColorBlock[nColor,
        largeNBlocks[keys[[index]]]]},
      finiteProgressNotify[progressCallback, "positivity-blocks", index,
        Length[keys], "Constructed color-resolved PSD block",
        <|"PSDGroup" -> ToString[key, InputForm]|>];
      key -> block],
    {index, Length[keys]}];
  AssociateTo[$finiteNPositivityBlockCache, cacheKey -> Association[entries]];
  $finiteNPositivityBlockCache[cacheKey]
];

(* The trace structures, Hermiticity equations and SO(9)/color Gram
   matrices do not depend on N (finiteColorBlock only records N as
   metadata).  Cache them once per level so a multi-N scan only rebuilds
   the genuinely N-dependent cyclic and Gauss/split-join equations. *)
finiteNCommonKinematicData[level_?NumericQ,
   includeTraceIdentitySeeds_: True, progressCallback_: None] := Module[
  {maxTraces, structures, hermiticity, blocks, cacheKey, cacheFile,
   diskCachedCommon, common},
  cacheKey = {level, TrueQ[includeTraceIdentitySeeds]};
  If[KeyExistsQ[$finiteNCommonKinematicCache, cacheKey],
    finiteProgressNotify[progressCallback, "common-cache", 1, 1,
      "Reused cached trace structures, Hermiticity equations, and PSD blocks"];
    Return[$finiteNCommonKinematicCache[cacheKey]]];
  cacheFile = finiteCommonKinematicDiskCacheFile[level,
    includeTraceIdentitySeeds];
  diskCachedCommon = If[FileExistsQ[cacheFile],
    Quiet@Check[Get[cacheFile], $Failed], $Failed];
  If[finiteCommonKinematicDiskCacheValidQ[diskCachedCommon, level,
    includeTraceIdentitySeeds],
    AssociateTo[$finiteNCommonKinematicCache, cacheKey -> diskCachedCommon];
    finiteProgressNotify[progressCallback, "common-disk-cache", 1, 1,
      "Loaded shared finite-N trace structures, Hermiticity equations, and PSD blocks"];
    Return[$finiteNCommonKinematicCache[cacheKey]]
  ];
  maxTraces = Max[1, Floor[level/2]];
  finiteProgressNotify[progressCallback, "trace-structures", 0, 1,
    "Constructing finite-N multi-trace structures"];
  structures = BFSSFiniteNTraceStructures[level, maxTraces,
    includeTraceIdentitySeeds, progressCallback];
  finiteProgressNotify[progressCallback, "trace-structures", 1, 1,
    "Constructed finite-N multi-trace structures",
    <|"TraceStructureCount" -> Length[structures]|>];
  hermiticity = BFSSFiniteNHermiticityEquations[level, maxTraces,
    includeTraceIdentitySeeds, progressCallback];
  blocks = BFSSFiniteNPositivityBlocks[2, level, progressCallback];
  common = <|"Level" -> level,
      "IncludeTraceIdentitySeeds" -> TrueQ[includeTraceIdentitySeeds],
      "MaxTraces" -> maxTraces,
      "TraceStructures" -> structures,
      "HermiticityEquations" -> hermiticity,
      "PositivityBlocks" -> blocks|>;
  AssociateTo[$finiteNCommonKinematicCache,
    cacheKey -> common];
  Quiet@Check[Put[common, cacheFile], Null];
  finiteProgressNotify[progressCallback, "common-disk-cache", 1, 1,
    "Persisted shared finite-N trace structures, Hermiticity equations, and PSD blocks"];
  $finiteNCommonKinematicCache[cacheKey]
];

BFSSFiniteNBootstrapData[nColor_Integer?Positive, level_?NumericQ] /;
  nColor >= 2 :=
 Module[{maxTraces, structures, cyclicity, hermiticity, dynamics, blocks,
   variables},
  maxTraces = Max[1, Floor[level/2]];
  structures = BFSSFiniteNTraceStructures[level, maxTraces];
  cyclicity = BFSSFiniteNCyclicityEquations[nColor, level, maxTraces];
  hermiticity = BFSSFiniteNHermiticityEquations[level, maxTraces];
  dynamics = BFSSFiniteNSingleTraceEquations[nColor, level];
  blocks = BFSSFiniteNPositivityBlocks[nColor, level];
  variables = DeleteDuplicates@Cases[
    {cyclicity, hermiticity, dynamics, blocks}, _bfssFiniteMoment, Infinity];
  <|
    "N" -> nColor,
    "Level" -> level,
    "Normalization" -> "tr=Tr/N and fields rescaled by 1/Sqrt[N]",
    "MaxTraces" -> maxTraces,
    "TraceStructures" -> structures,
    "Variables" -> variables,
    "CyclicityEquations" -> cyclicity,
    "HermiticityEquations" -> hermiticity,
    "SingleTraceDynamics" -> dynamics,
    "PositivityBlocks" -> blocks,
    "Limitations" -> {
      "Multi-trace Q-descendant equations are not yet generated",
      "The finite-N Q/Gauss insertion system is certified only through the requested cutoff",
      "GL(2) trace identities are imposed only in commuting pure-X or pure-P sectors",
      "Reflection positivity is not applicable without Euclidean-time lattice nodes"
    }
  |>
];

finiteZeroMatrixQ[m_] := And @@ Flatten[
  Map[TrueQ[Together[#] === 0] &, Normal[m], {2}]];

Options[BFSSFiniteNKinematicData] = {"IncludeTraceIdentities" -> True,
   "ProgressCallback" -> None};

BFSSFiniteNKinematicData[nColor_Integer?Positive, level_?NumericQ,
   OptionsPattern[]] /; nColor >= 2 := Module[
 {common, maxTraces, structures, cyclicity, hermiticity, traceIdentities,
   dynamics, blocks, variables, includeTraceIdentities, progressCallback,
   result},
  includeTraceIdentities = TrueQ[OptionValue["IncludeTraceIdentities"]];
  progressCallback = OptionValue["ProgressCallback"];
  finiteProgressNotify[progressCallback, "kinematic-data", 0, 1,
    "Building finite-N kinematic data"];
  common = finiteNCommonKinematicData[level, includeTraceIdentities,
    progressCallback];
  maxTraces = common["MaxTraces"];
  structures = common["TraceStructures"];
  cyclicity = BFSSFiniteNCyclicityEquations[nColor, level, maxTraces,
    includeTraceIdentities, progressCallback];
  hermiticity = common["HermiticityEquations"];
  finiteProgressNotify[progressCallback, "trace-identities", 0,
    If[includeTraceIdentities, 1, 0],
    If[includeTraceIdentities, "Generating GL(2) trace identities",
      "GL(2) trace identities are omitted for this relaxation"]];
  traceIdentities = If[includeTraceIdentities,
    BFSSFiniteNTraceIdentityEquations[nColor, level, maxTraces], {}];
  finiteProgressNotify[progressCallback, "trace-identities",
    If[includeTraceIdentities, 1, 0], If[includeTraceIdentities, 1, 0],
    If[includeTraceIdentities, "Generated GL(2) trace identities",
      "GL(2) trace identities are omitted for this relaxation"]];
  dynamics = BFSSFiniteNSingleTraceEquations[nColor, level,
    progressCallback];
  blocks = common["PositivityBlocks"];
  variables = DeleteDuplicates@Cases[
    {cyclicity, hermiticity, traceIdentities, dynamics, blocks},
    _bfssFiniteMoment, Infinity];
  result = <|"N" -> nColor, "Level" -> level, "MaxTraces" -> maxTraces,
    "TraceIdentityMode" -> If[includeTraceIdentities,
      "GL2CommutingPureXP", "OmittedWithIdentityOnlySeedsRemoved"],
    "TraceStructures" -> structures, "Variables" -> variables,
    "CyclicityEquations" -> cyclicity,
    "HermiticityEquations" -> hermiticity,
    "TraceIdentityEquations" -> traceIdentities,
    "KinematicEquations" -> dynamics,
    "PositivityBlocks" -> blocks|>;
  finiteProgressNotify[progressCallback, "kinematic-data", 1, 1,
    "Built finite-N kinematic data",
    <|"TraceStructureCount" -> Length[structures],
      "OriginalVariableCount" -> Length[variables],
      "CyclicityEquationCount" -> Length[cyclicity],
      "HermiticityEquationCount" -> Length[hermiticity],
      "TraceIdentityEquationCount" -> Length[traceIdentities],
      "KinematicEquationCount" -> Length[dynamics]|>];
  result
];

(* Numerical affine reduction for the finite-N equality system.  The exact
   equations are used only to extract a coefficient matrix; all elimination
   and substitutions below are machine-precision SVD data. *)
ClearAll[finiteNumericSVDReductionData];
finiteNumericSVDReductionData[nColor_Integer?Positive, level_?NumericQ,
   includeTraceIdentities_, equations_List, vars_List, xvar_,
   relativeTolerance_?NumericQ, progressCallback_: None] :=
 Module[{cacheKey, expressions, coefficientArrays, constant, coefficient,
   xIndex, baseMatrix, rowNorms, nonzeroRows, zeroRows, rowScales,
   scaledMatrix, singularValues, scale, cutoff, nullRows, transfer,
   pseudoInverse, rank, rankFromSingularValues, rankSamples, nullResidual,
   cache, validEquations, nonEqualEntries, coefficientDimensions,
   coordinateSymbols},
  cacheKey = {nColor, level, TrueQ[includeTraceIdentities],
    N[relativeTolerance, MachinePrecision]};
  If[KeyExistsQ[$finiteNNumericSVDReductionCache, cacheKey],
    finiteProgressNotify[progressCallback, "numeric-svd-cache", 1, 1,
      "Reused cached numeric SVD equality reduction"];
    Return[$finiteNNumericSVDReductionCache[cacheKey]]];
  finiteProgressNotify[progressCallback, "numeric-svd-assembly", 0, 3,
    "Extracting floating-point finite-N equality coefficients"];
  validEquations = Select[equations, MatchQ[#, _Equal] &];
  nonEqualEntries = Select[equations, !MatchQ[#, _Equal] &];
  If[nonEqualEntries =!= {},
    finiteProgressNotify[progressCallback, "numeric-svd-failed", 1, 1,
      "Finite-N equality list contains non-equality entries",
      <|"NonEqualityEntryCount" -> Length[nonEqualEntries]|>];
    Return[<|"Succeeded" -> False,
      "FailureReason" -> "NonEqualityEntries",
      "OriginalEquationCount" -> Length[equations],
      "NonEqualityEntryCount" -> Length[nonEqualEntries]|>]];
  (* N applied directly to bfssFiniteMoment[..., channel] also converts the
     integer channel label to a machine real, so it no longer matches vars.
     Replace moment expressions by coordinate symbols first; only numerical
     scalar coefficients are then passed to CoefficientArrays and the SVD. *)
  coordinateSymbols = Table[Unique["bfssFiniteSVDCoefficient$"],
    {Length[vars]}];
  expressions = Quiet@Check[
    N[(Subtract @@@ validEquations) /.
      Thread[vars -> coordinateSymbols], MachinePrecision], $Failed];
  If[expressions === $Failed,
    finiteProgressNotify[progressCallback, "numeric-svd-failed", 1, 1,
      "Could not convert finite-N equalities to floating-point expressions"];
    Return[<|"Succeeded" -> False,
      "FailureReason" -> "ExpressionConversionFailed",
      "OriginalEquationCount" -> Length[equations]|>]];
  coefficientArrays = Quiet@Check[
    CoefficientArrays[expressions, coordinateSymbols], $Failed];
  If[coefficientArrays === $Failed,
    finiteProgressNotify[progressCallback, "numeric-svd-failed", 1, 1,
      "CoefficientArrays failed for the finite-N equality system"];
    Return[<|"Succeeded" -> False,
      "FailureReason" -> "CoefficientExtractionFailed",
      "OriginalEquationCount" -> Length[equations],
      "OriginalVariableCount" -> Length[vars]|>]];
  If[Length[coefficientArrays] =!= 2,
    finiteProgressNotify[progressCallback, "numeric-svd-failed", 1, 1,
      "Finite-N equality system is not affine in the selected variables",
      <|"PolynomialDegree" -> Length[coefficientArrays] - 1|>];
    Return[<|"Succeeded" -> False,
      "FailureReason" -> "NonAffineEqualitySystem",
      "PolynomialDegree" -> Length[coefficientArrays] - 1,
      "OriginalEquationCount" -> Length[equations],
      "OriginalVariableCount" -> Length[vars]|>]];
  constant = N[Normal[coefficientArrays[[1]]], MachinePrecision];
  coefficient = N[Normal[coefficientArrays[[2]]], MachinePrecision];
  coefficientDimensions = Quiet@Check[Dimensions[coefficient], $Failed];
  If[!VectorQ[constant, NumericQ] || !MatrixQ[coefficient, NumericQ] ||
     coefficientDimensions =!= {Length[constant], Length[vars]},
    finiteProgressNotify[progressCallback, "numeric-svd-failed", 1, 1,
      "Finite-N coefficient matrix is nonnumeric or has an unexpected shape",
      <|"CoefficientDimensions" -> coefficientDimensions,
        "ConstantLength" -> Length[constant],
        "VariableCount" -> Length[vars]|>];
    Return[<|"Succeeded" -> False,
      "FailureReason" -> "CoefficientMatrixShapeOrNumericFailure",
      "CoefficientDimensions" -> coefficientDimensions,
      "ConstantLength" -> Length[constant],
      "VariableCount" -> Length[vars],
      "OriginalEquationCount" -> Length[equations]|>]];
  xIndex = FirstPosition[vars, xvar, Missing["X2VariableNotFound"]];
  If[MissingQ[xIndex],
    finiteProgressNotify[progressCallback, "numeric-svd-failed", 1, 1,
      "Could not locate the X2 variable in the finite-N moment basis"];
    Return[<|"Succeeded" -> False,
      "FailureReason" -> "X2VariableNotFound",
      "OriginalVariableCount" -> Length[vars]|>]];
  xIndex = First[xIndex];
  baseMatrix = Join[coefficient, {UnitVector[Length[vars], xIndex]}];
  rowNorms = Max[Abs[#]] & /@ baseMatrix;
  nonzeroRows = Flatten@Position[rowNorms,
    value_ /; NumericQ[value] && value > 0.];
  zeroRows = Complement[Range[Length[rowNorms]], nonzeroRows];
  rowScales = 1./rowNorms[[nonzeroRows]];
  scaledMatrix = MapThread[#1 #2 &, {rowScales,
    baseMatrix[[nonzeroRows]]}];
  finiteProgressNotify[progressCallback, "numeric-svd-assembly", 1, 3,
    "Row-normalized floating-point equality matrix"];
  singularValues = N[SingularValueList[scaledMatrix], MachinePrecision];
  scale = Max[1., Max[Abs[singularValues]]];
  cutoff = N[relativeTolerance scale, MachinePrecision];
  finiteProgressNotify[progressCallback, "numeric-svd", 0, 1,
    "Computing numerical SVD null space"];
  nullRows = N[NullSpace[scaledMatrix, Tolerance -> cutoff],
    MachinePrecision];
  pseudoInverse = N[PseudoInverse[scaledMatrix, Tolerance -> cutoff],
    MachinePrecision];
  transfer = If[nullRows === {},
    ConstantArray[0., {Length[vars], 0}], Transpose[nullRows]];
  nullResidual = If[Length[nullRows] == 0, 0.,
    Max[Abs[Flatten[scaledMatrix . transfer]]]];
  rank = Length[vars] - Length[nullRows];
  rankFromSingularValues = Count[singularValues,
    value_ /; Abs[value] > cutoff];
  rankSamples = Association@Table[
    ToString[tolerance, InputForm] -> Count[singularValues,
      value_ /; Abs[value] > tolerance scale],
    {tolerance, {10^-12, 10^-11, 10^-10, 10^-9}}];
  If[rank =!= rankFromSingularValues,
    finiteProgressNotify[progressCallback, "numeric-svd-failed", 1, 1,
      "Numerical SVD rank does not match the singular-value count",
      <|"NullSpaceRank" -> rank,
        "SingularValueRank" -> rankFromSingularValues|>];
    Return[<|"Succeeded" -> False,
      "FailureReason" -> "RankConventionMismatch",
      "NullSpaceRank" -> rank,
      "SingularValueRank" -> rankFromSingularValues,
      "RankCutoff" -> cutoff|>]];
  cache = <|
    "Succeeded" -> True,
    "Method" -> "NumericSVD",
    "RelativeTolerance" -> N[relativeTolerance, MachinePrecision],
    "CoefficientConstant" -> constant,
    "RowIndices" -> nonzeroRows,
    "ZeroRows" -> zeroRows,
    "RowScales" -> rowScales,
    "ScaledMatrix" -> scaledMatrix,
    "PseudoInverse" -> pseudoInverse,
    "Transfer" -> transfer,
    "SingularValues" -> singularValues,
    "Scale" -> scale,
    "RankCutoff" -> cutoff,
    "Rank" -> rank,
    "RankSamples" -> rankSamples,
    "NullResidual" -> nullResidual,
    "OriginalEquationCount" -> Length[equations],
    "OriginalVariableCount" -> Length[vars]|>;
  AssociateTo[$finiteNNumericSVDReductionCache, cacheKey -> cache];
  finiteProgressNotify[progressCallback, "numeric-svd", 1, 1,
    "Computed cached numerical SVD equality reduction",
    <|"EqualityRank" -> rank, "FreeVariableCount" -> Length[nullRows],
      "RankCutoff" -> cutoff|>];
  cache
];

ClearAll[BFSSFiniteNKinematicAtX2];
Options[BFSSFiniteNKinematicAtX2] = {Method -> "MOSEK",
   "ReturnPreparedModel" -> False,
   "ParameterizeX2Reduction" -> False,
   "IncludeTraceIdentities" -> True,
   "LinearReductionMethod" -> "NumericSVD",
   "NumericSVDRelativeTolerance" -> 10^-10,
   "ProgressCallback" -> None};

BFSSFiniteNKinematicAtX2[nColor_Integer?Positive, level_?NumericQ,
  x2_?NumericQ, OptionsPattern[]] /; nColor >= 2 := Module[
  {data, vars, equations, blocks, matrices, xvar, pvar, objective0,
   rulesList, rules, free, reducedMatrices, reducedObjective, classify,
   classes, realVariableGroups, realVariables, phases, phaseRules, hermitianMatrices,
   realMatrices, hermitianResiduals, linearRealityConstraints,
   realityRulesList, realityRules, objective, rawConstraints, constraints,
   allCoefficientMatrices, blockScales, blockScaled,
   variableCoefficientSizes, scaledVars, variableRules, scaledMatrices,
   scaledObjective, affineZeroQ, makePSDConstraint, method, lowerRules, upperRules,
   lower, upper, lowerStatus, upperStatus, lowerMessages, upperMessages,
   buildSeconds, linearReductionSeconds, linearReduction, solveSeconds,
    returnPreparedModel, x2Parameter, parameterizeX2Reduction,
    includeTraceIdentities, progressCallback, result, linearReductionMethod,
    numericSVDRelativeTolerance, numericReductionData, numericRHS,
    numericScaledRHS, numericOffset, numericCoordinates, numericResidual,
    numericNullResidual, numericZeroRowResidual, numericReductionQ,
    matrixZeroQ, kinematicDiskCacheFile, diskCachedData,
    numericSVDFailureDiagnostics},
  method = OptionValue[Method];
  returnPreparedModel = TrueQ[OptionValue["ReturnPreparedModel"]];
  parameterizeX2Reduction =
    TrueQ[OptionValue["ParameterizeX2Reduction"]];
  includeTraceIdentities =
    TrueQ[OptionValue["IncludeTraceIdentities"]];
  linearReductionMethod = OptionValue["LinearReductionMethod"];
  numericSVDRelativeTolerance =
    N[OptionValue["NumericSVDRelativeTolerance"], MachinePrecision];
  numericReductionQ = linearReductionMethod === "NumericSVD";
  If[!MemberQ[{"NumericSVD", "Exact"}, linearReductionMethod] ||
     !NumericQ[numericSVDRelativeTolerance] ||
     numericSVDRelativeTolerance <= 0.,
    Return[<|"N" -> nColor, "Level" -> level, "X2" -> x2,
      "Status" -> "InvalidLinearReductionMethod"|>]];
  progressCallback = OptionValue["ProgressCallback"];
  finiteProgressNotify[progressCallback, "point", 0, 1,
    "Started fixed-X2 finite-N SDP point",
    <|"N" -> nColor, "Level" -> level, "X2" -> N[x2]|>];
  kinematicDiskCacheFile = finiteKinematicDiskCacheFile[nColor, level,
    includeTraceIdentities];
  (* Building invariant tensors, Ward equations and color-resolved PSD
     blocks dominates a scan.  They depend on {N,level}, not on x2, so
     retain them across all x2 points in the same kernel session. *)
  If[KeyExistsQ[$finiteNKinematicDataCache,
    {nColor, level, includeTraceIdentities}],
    buildSeconds = 0.;
    data = $finiteNKinematicDataCache[{nColor, level,
      includeTraceIdentities}];
    finiteProgressNotify[progressCallback, "kinematic-data-cache", 1, 1,
      "Reused cached finite-N kinematic data"],
    diskCachedData = If[FileExistsQ[kinematicDiskCacheFile],
      Quiet@Check[Get[kinematicDiskCacheFile], $Failed], $Failed];
    If[finiteKinematicDiskCacheValidQ[diskCachedData, nColor, level,
       includeTraceIdentities],
      buildSeconds = 0.;
      data = diskCachedData;
      finiteProgressNotify[progressCallback, "kinematic-data-disk-cache", 1,
        1, "Loaded persisted finite-N kinematic data"],
      finiteProgressNotify[progressCallback, "kinematic-data", 0, 1,
        "Building finite-N kinematic data"];
      {buildSeconds, data} = AbsoluteTiming[
        BFSSFiniteNKinematicData[nColor, level,
         "IncludeTraceIdentities" -> includeTraceIdentities,
         "ProgressCallback" -> progressCallback]];
      Quiet@Check[Put[data, kinematicDiskCacheFile], Null];
      finiteProgressNotify[progressCallback, "kinematic-data-disk-cache", 1,
        1, "Persisted finite-N kinematic data for retry"]
    ];
    AssociateTo[$finiteNKinematicDataCache,
      {nColor, level, includeTraceIdentities} -> data];
    finiteProgressNotify[progressCallback, "kinematic-data", 1, 1,
      "Cached finite-N kinematic data"]
  ];
  vars = data["Variables"];
  equations = Join[data["CyclicityEquations"],
    data["HermiticityEquations"], data["TraceIdentityEquations"],
    data["KinematicEquations"]];
  blocks = Values[data["PositivityBlocks"]];
  matrices = Join[blocks[[All, "SingletMatrix"]],
    blocks[[All, "AdjointMatrix"]]];
  xvar = First@Cases[vars,
    v_ /; !FreeQ[v, {{"X", "X"}}] && Last[List @@ v] == 1];
  pvar = First@Cases[vars,
    v_ /; !FreeQ[v, {{"P", "P"}}] && Last[List @@ v] == 1];
  objective0 = -pvar/2;
  (* The parameterized reduction is useful for experiments, but the current
     partial finite-N hierarchy drops anti-Hermitian residuals in one channel.
     That outer relaxation is coordinate sensitive, so the proven fixed-X2
     path remains the default until the Gram basis is conjugation adapted. *)
  If[numericReductionQ,
    finiteProgressNotify[progressCallback, "linear-reduction", 0, 1,
      "Preparing numerical SVD finite-N linear reduction"];
    {linearReductionSeconds, numericReductionData} = AbsoluteTiming[
      finiteNumericSVDReductionData[nColor, level, includeTraceIdentities,
        equations, vars, xvar, numericSVDRelativeTolerance,
        progressCallback]];
    If[!AssociationQ[numericReductionData] ||
       !TrueQ[Lookup[numericReductionData, "Succeeded", False]],
      numericSVDFailureDiagnostics = If[AssociationQ[numericReductionData],
        KeyTake[numericReductionData,
          {"FailureReason", "OriginalEquationCount",
           "OriginalVariableCount", "NonEqualityEntryCount",
           "PolynomialDegree", "CoefficientDimensions", "ConstantLength",
           "VariableCount", "NullSpaceRank", "SingularValueRank",
           "RankCutoff"}],
        <|"FailureReason" -> "UnexpectedNumericSVDReturn"|>];
      Return[<|"N" -> nColor, "Level" -> level, "X2" -> x2,
        "Status" -> "NumericSVDAssemblyFailed",
        "BuildSeconds" -> buildSeconds,
        "LinearReductionSeconds" -> linearReductionSeconds,
        "NumericSVDFailureReason" ->
          Lookup[numericSVDFailureDiagnostics, "FailureReason",
            "Unknown"],
        "NumericSVDAssemblyDiagnostics" ->
          numericSVDFailureDiagnostics|>]];
    numericRHS = Join[-numericReductionData["CoefficientConstant"],
      {N[x2, MachinePrecision]}];
    numericZeroRowResidual = If[numericReductionData["ZeroRows"] === {},
      0., Max[Abs[numericRHS[[numericReductionData["ZeroRows"]]]]]];
    numericScaledRHS = MapThread[#1 #2 &, {
      numericReductionData["RowScales"],
      numericRHS[[numericReductionData["RowIndices"]]]}];
    numericOffset = N[numericReductionData["PseudoInverse"] .
      numericScaledRHS, MachinePrecision];
    numericResidual = Max[Abs[Flatten[
      numericReductionData["ScaledMatrix"] . numericOffset -
       numericScaledRHS]]];
    numericNullResidual = numericReductionData["NullResidual"];
    If[numericZeroRowResidual > 10^-8 || numericResidual > 10^-7 ||
       numericNullResidual > 10^-7,
      Return[<|"N" -> nColor, "Level" -> level, "X2" -> x2,
        "Status" -> "NumericSVDLinearSystemResidualTooLarge",
        "BuildSeconds" -> buildSeconds,
        "LinearReductionSeconds" -> linearReductionSeconds,
        "NumericSVDRank" -> numericReductionData["Rank"],
        "NumericSVDOffsetResidual" -> numericResidual,
        "NumericSVDNullResidual" -> numericNullResidual,
        "NumericSVDZeroRowResidual" -> numericZeroRowResidual|>]];
    free = Table[Unique["bfssFiniteNumericSVD$"],
      {Dimensions[numericReductionData["Transfer"]][[2]]}];
    numericCoordinates = If[Length[free] == 0, numericOffset,
      numericOffset + numericReductionData["Transfer"] . free];
    rules = Thread[vars -> numericCoordinates];
    reducedMatrices = N[(# /. rules), MachinePrecision] & /@ matrices;
    reducedObjective = N[objective0 /. rules, MachinePrecision];
    linearReduction = <|"Method" -> "NumericSVD",
      "Rank" -> numericReductionData["Rank"],
      "RankCutoff" -> numericReductionData["RankCutoff"],
      "RankSamples" -> numericReductionData["RankSamples"],
      "OffsetResidual" -> numericResidual,
      "NullResidual" -> numericNullResidual,
      "FreeVariableCount" -> Length[free]|>;
    finiteProgressNotify[progressCallback, "linear-reduction", 1, 1,
      "Solved fixed-X2 finite-N equalities with numeric SVD",
      <|"EqualityRank" -> numericReductionData["Rank"],
        "FreeVariableCount" -> Length[free],
        "OffsetResidual" -> numericResidual|>],
    If[parameterizeX2Reduction,
    If[KeyExistsQ[$finiteNLinearReductionCache,
      {nColor, level, includeTraceIdentities}],
      linearReductionSeconds = 0.;
      linearReduction = $finiteNLinearReductionCache[{nColor, level,
        includeTraceIdentities}];
      finiteProgressNotify[progressCallback, "linear-reduction-cache", 1, 1,
        "Reused cached parameterized linear reduction"],
      x2Parameter = Unique["bfssFiniteX2Parameter$"];
      finiteProgressNotify[progressCallback, "linear-reduction", 0, 1,
        "Solving parameterized finite-N linear equalities"];
      {linearReductionSeconds, rulesList} = AbsoluteTiming[
        Quiet@Solve[Join[equations, {xvar == x2Parameter}], vars]];
      If[!ListQ[rulesList] || rulesList === {},
        Return[<|"N" -> nColor, "Level" -> level, "X2" -> x2,
          "Status" -> "LinearSystemInconsistent",
          "BuildSeconds" -> buildSeconds,
          "LinearReductionSeconds" -> linearReductionSeconds|>]];
      linearReduction = <|"Rules" -> First[rulesList],
        "BaseFreeVariables" -> Complement[vars, First /@ First[rulesList]],
        "X2Parameter" -> x2Parameter|>;
      AssociateTo[$finiteNLinearReductionCache,
        {nColor, level, includeTraceIdentities} -> linearReduction];
      finiteProgressNotify[progressCallback, "linear-reduction", 1, 1,
        "Solved parameterized finite-N linear equalities"]
    ];
    rules = linearReduction["Rules"];
    x2Parameter = linearReduction["X2Parameter"];
    free = linearReduction["BaseFreeVariables"];
    reducedMatrices = Together[(# /. rules /. x2Parameter -> x2)] & /@ matrices;
    reducedObjective = Together[objective0 /. rules /. x2Parameter -> x2],
    finiteProgressNotify[progressCallback, "linear-reduction", 0, 1,
      "Solving fixed-X2 finite-N linear equalities"];
    {linearReductionSeconds, rulesList} = AbsoluteTiming[
      Quiet@Solve[Join[equations, {xvar == x2}], vars]];
    If[!ListQ[rulesList] || rulesList === {},
      Return[<|"N" -> nColor, "Level" -> level, "X2" -> x2,
        "Status" -> "LinearSystemInconsistent",
        "BuildSeconds" -> buildSeconds,
        "LinearReductionSeconds" -> linearReductionSeconds|>]];
    rules = First[rulesList];
    free = Complement[vars, First /@ rules];
    reducedMatrices = Together[# /. rules] & /@ matrices;
    reducedObjective = Together[objective0 /. rules];
    finiteProgressNotify[progressCallback, "linear-reduction", 1, 1,
      "Solved fixed-X2 finite-N linear equalities"]
    ]
  ];
  (* Trace identities may solve auxiliary multi-trace moments that never
     enter a retained PSD block.  Remove such inactive coordinates before
     realification; leaving them free worsens MOSEK scaling and can produce
     spurious non-monotonic changes at the 10^-4 level. *)
  free = Select[free,
    !FreeQ[{reducedMatrices, reducedObjective}, #] &];
  finiteProgressNotify[progressCallback, "realification", 0, 1,
    "Realifying reduced finite-N PSD blocks"];
  matrixZeroQ[m_] := finiteZeroMatrixQ[
    If[numericReductionQ, Chop[m, 10^-9], m]];
  classify[var_] := Module[{coefficients, symmetricQ, antisymmetricQ},
    coefficients = D[#, var] & /@ reducedMatrices;
    symmetricQ = And @@ (matrixZeroQ[ComplexExpand[
        # - ConjugateTranspose[#]]] & /@ coefficients);
    antisymmetricQ = And @@ (matrixZeroQ[ComplexExpand[
        # + ConjugateTranspose[#]]] & /@ coefficients);
    Which[symmetricQ, "Real", antisymmetricQ, "Imaginary", True, "Mixed"]];
  classes = classify /@ free;
  (* A free moment can be genuinely complex after linear elimination.  Such
     a variable needs two real coordinates; rejecting it discarded valid
     Hermitian PSD systems from Level 5 onward. *)
  realVariableGroups = Map[
    If[# === "Mixed", {Unique["bfssFiniteRe$"], Unique["bfssFiniteIm$"]},
      {Unique["bfssFiniteReal$"]}] &, classes];
  realVariables = Flatten[realVariableGroups];
  phases = classes /. {"Real" -> 1, "Imaginary" -> I, "Mixed" -> 1};
  phaseRules = MapThread[
    #1 -> Switch[#2, "Real", First[#3], "Imaginary", I First[#3],
      "Mixed", First[#3] + I Last[#3]] &,
    {free, classes, realVariableGroups}];
  hermitianMatrices = If[numericReductionQ,
    N[Chop[# /. phaseRules, 10^-9], MachinePrecision] & /@ reducedMatrices,
    Together[# /. phaseRules] & /@ reducedMatrices];
  (* If Solve selected a genuinely complex coordinate basis, Hermiticity can
     remain as linear relations among its real and imaginary parts.  Keep
     those relations explicitly, then impose PSD on the Hermitian part. *)
  If[numericReductionQ,
    hermitianResiduals = {};
    linearRealityConstraints = {},
    hermitianResiduals = Flatten[
      ComplexExpand[# - ConjugateTranspose[#]] & /@ hermitianMatrices];
    linearRealityConstraints = DeleteCases[DeleteDuplicates@Join[
        Thread[ComplexExpand[Re[hermitianResiduals]] == 0],
        Thread[ComplexExpand[Im[hermitianResiduals]] == 0]], True]
  ];
  (* The finite-N invariant basis is not yet conjugation adapted in the
     X.Psi.Psi channel.  Enforcing the raw anti-Hermitian residual would
     incorrectly set the Yukawa moment, and hence P^2, to zero.  Retain both
     real components and impose positivity on the Hermitian Gram part; this
     is a conservative outer relaxation. *)
  realityRules = {};
  hermitianMatrices = If[numericReductionQ,
    N[Chop[(# + ConjugateTranspose[#])/2, 10^-9], MachinePrecision] & /@
      hermitianMatrices,
    Together[(# + ConjugateTranspose[#])/2] & /@ hermitianMatrices];
  realMatrices = Map[Function[h,
      re = ComplexExpand[Re[h]]; im = ComplexExpand[Im[h]];
      If[numericReductionQ, re = Chop[re, 10^-9]; im = Chop[im, 10^-9]];
      If[matrixZeroQ[im], re,
        ArrayFlatten[{{re, -im}, {im, re}}]]], hermitianMatrices];
  objective = If[numericReductionQ,
    N[Chop[ComplexExpand[Re[reducedObjective /. phaseRules]] /.
       realityRules, 10^-9], MachinePrecision],
    Together[ComplexExpand[Re[reducedObjective /. phaseRules]] /.
      realityRules]];
  (* Scale blocks and real coordinates before passing the algebraic SO(9)
     coefficients to the MOSEK bridge.  This is the same stable path used by
     the verified planar Level-6 scan. *)
  realMatrices = If[numericReductionQ,
    N[#, MachinePrecision] & /@ realMatrices,
    N[Together[#], 16] & /@ realMatrices];
  objective = If[numericReductionQ, N[objective, MachinePrecision],
    N[Together[objective], 16]];
  allCoefficientMatrices[m_] := Join[{m /. Thread[realVariables -> 0]},
    (D[m, #] &) /@ realVariables];
  blockScales = Map[Function[m, With[
      {size = Max[Abs@Flatten[allCoefficientMatrices[m]]]},
      If[size == 0, 1., 1./size]]], realMatrices];
  blockScaled = MapThread[#1 #2 &, {blockScales, realMatrices}];
  variableCoefficientSizes = Table[
    Max[1., Max[Abs@Flatten[(D[#, realVariables[[j]]] &) /@ blockScaled]]],
    {j, Length[realVariables]}];
  scaledVars = Table[Unique["bfssFiniteScaled$"], {Length[realVariables]}];
  variableRules = MapThread[#1 -> #2/#3 &,
    {realVariables, scaledVars, variableCoefficientSizes}];
  scaledMatrices = If[numericReductionQ,
    N[# /. variableRules, MachinePrecision] & /@ blockScaled,
    N[Together[# /. variableRules], 16] & /@ blockScaled];
  scaledMatrices = N[(# + Transpose[#])/2, 16] & /@ scaledMatrices;
  scaledObjective = If[numericReductionQ,
    N[objective /. variableRules, MachinePrecision],
    N[Together[objective /. variableRules], 16]];
  finiteProgressNotify[progressCallback, "realification", 1, 1,
    "Realified and scaled finite-N PSD blocks",
    <|"FreeVariableCount" -> Length[free],
      "RealVariableCount" -> Length[realVariables]|>];
  affineZeroQ[expr_] := Max[Abs@N@Join[
      {expr /. Thread[scaledVars -> 0]},
      (D[expr, #] & /@ scaledVars)]] < 10^-10;
  makePSDConstraint[m_] := Module[{cone, entry},
    entry = m[[1, 1]];
    If[And @@ (affineZeroQ[# - entry] & /@ Flatten[m]),
      Return[entry >= 0]];
    cone = VectorGreaterEqual[{m, 0},
      {"SemidefiniteCone", Length[m]}];
    If[cone =!= False, Return[cone]];
    (* Mathematica simplifies a symbolic rank-one constant-pattern PSD block
       to False before MOSEK sees it.  Such a block is exactly equivalent to
       the nonnegativity of its common entry. *)
    VectorGreaterEqual[{m + 10.^-12 IdentityMatrix[Length[m]], 0},
      {"SemidefiniteCone", Length[m]}]
  ];
  finiteProgressNotify[progressCallback, "constraint-assembly", 0, 1,
    "Constructing SDP cone constraints"];
  rawConstraints = makePSDConstraint /@ scaledMatrices;
  constraints = DeleteCases[rawConstraints, True];
  finiteProgressNotify[progressCallback, "constraint-assembly", 1, 1,
    "Constructed SDP cone constraints",
    <|"ConstraintCount" -> Length[constraints]|>];
  If[MemberQ[rawConstraints, False],
    Return[<|"N" -> nColor, "Level" -> level, "X2" -> x2,
      "Status" -> "InfeasibleBeforeSolver", "BuildSeconds" -> buildSeconds,
      "OriginalVariableCount" -> Length[vars],
      "FreeVariableCount" -> Length[free],
      "FreeVariables" -> free, "RealityClasses" -> classes,
      "PhaseRules" -> phaseRules, "HermiticityRules" -> realityRules,
      "FalseBlockIndices" -> Flatten@Position[rawConstraints, False],
      "FalseMatrices" -> Extract[scaledMatrices,
        Position[rawConstraints, False]]|>]];
  If[level == 6,
    Put[<|"N" -> nColor, "Level" -> level, "X2" -> x2,
      "Variables" -> scaledVars, "Matrices" -> scaledMatrices,
      "Objective" -> scaledObjective, "Constraints" -> constraints,
      "BlockDimensions" -> (Length /@ scaledMatrices)|>,
      "C:\\Users\\HUAWEI\\Documents\\Codex\\2026-07-26\\jie\\output\\bfss\\finite-n-level6-prepared-sdp.wl"]];
  (* Expose the reduced affine SDP when requested.  This is useful for a
     phase-I feasibility scan: at fixed {X2,K}, maximize a common PSD
     margin without rebuilding the invariant tensors or eliminating the
     Ward identities at every K value. *)
  If[returnPreparedModel,
     Return[<|"N" -> nColor, "Level" -> level, "X2" -> x2,
       "Status" -> "Prepared", "Variables" -> scaledVars,
       "TraceIdentityMode" -> data["TraceIdentityMode"],
       "Matrices" -> scaledMatrices, "Objective" -> scaledObjective,
      "UnscaledVariables" -> realVariables,
      "UnscaledMatrices" -> realMatrices,
      "UnscaledObjective" -> objective,
      "Constraints" -> constraints,
      "BlockDimensions" -> (Length /@ scaledMatrices),
      "BuildSeconds" -> buildSeconds,
      "LinearReductionSeconds" -> linearReductionSeconds,
      "X2Reduction" -> If[numericReductionQ, "NumericSVD",
        If[parameterizeX2Reduction, "ExperimentalParameterized",
          "FixedX2Exact"]],
      "LinearReductionMethod" -> linearReductionMethod,
      "NumericSVDReduction" -> If[numericReductionQ, linearReduction,
        Missing["NotUsed"]],
      "OriginalVariableCount" -> Length[vars],
      "FreeVariableCount" -> Length[free],
      "EqualityCount" -> Length[equations]|>]];
  {solveSeconds, {lowerRules, upperRules}} = AbsoluteTiming[{
    (finiteProgressNotify[progressCallback, "lower-sdp", 0, 1,
       "Starting lower-bound MOSEK solve"];
      result = Block[{$MessageList = {}},
        lowerRules = Quiet@SemidefiniteOptimization[scaledObjective,
          constraints, scaledVars, Method -> {method, Tolerance -> 10^-8}];
        lowerMessages = $MessageList; lowerRules];
      finiteProgressNotify[progressCallback, "lower-sdp", 1, 1,
        "Finished lower-bound MOSEK solve"];
      result),
    (finiteProgressNotify[progressCallback, "upper-sdp", 0, 1,
       "Starting upper-bound MOSEK solve"];
      result = Block[{$MessageList = {}},
        upperRules = Quiet@SemidefiniteOptimization[-scaledObjective,
          constraints, scaledVars, Method -> {method, Tolerance -> 10^-8}];
        upperMessages = $MessageList; upperRules];
      finiteProgressNotify[progressCallback, "upper-sdp", 1, 1,
        "Finished upper-bound MOSEK solve"];
      result)}];
  lower = If[ListQ[lowerRules], System`N[scaledObjective /. lowerRules],
    Missing["UnboundedOrSolverFailed"]];
  upper = If[ListQ[upperRules], System`N[scaledObjective /. upperRules],
    Missing["UnboundedOrSolverFailed"]];
  lowerStatus = If[ListQ[lowerRules], "Solved",
    If[AtomQ[lowerRules], ToString[lowerRules, InputForm],
      ToString[Head[lowerRules]]]];
  upperStatus = If[ListQ[upperRules], "Solved",
    If[AtomQ[upperRules], ToString[upperRules, InputForm],
      ToString[Head[upperRules]]]];
  result = <|"N" -> nColor, "Level" -> level, "X2" -> x2,
     "ConstraintSet" -> "Finite-N kinematic hierarchy",
     "TraceIdentityMode" -> data["TraceIdentityMode"],
     "LowerBound" -> lower, "UpperBound" -> upper,
    "TraceStructureCount" -> Length[data["TraceStructures"]],
    "OriginalVariableCount" -> Length[vars],
    "FreeVariableCount" -> Length[free],
    "EqualityCount" -> Length[equations],
    "SO9BlockCount" -> Length[blocks],
    "ColorPSDBlockCount" -> 2 Length[blocks],
    "RealBlockDimensions" -> (Length /@ realMatrices),
    "BuildSeconds" -> buildSeconds,
    "LinearReductionSeconds" -> linearReductionSeconds,
    "X2Reduction" -> If[numericReductionQ, "NumericSVD",
      If[parameterizeX2Reduction, "ExperimentalParameterized",
        "FixedX2Exact"]],
    "LinearReductionMethod" -> linearReductionMethod,
    "NumericSVDReduction" -> If[numericReductionQ, linearReduction,
      Missing["NotUsed"]],
    "SolveSeconds" -> solveSeconds,
    "LowerSolverStatus" -> lowerStatus, "UpperSolverStatus" -> upperStatus,
    "LowerMessages" -> (ToString[#, InputForm] & /@ lowerMessages),
    "UpperMessages" -> (ToString[#, InputForm] & /@ upperMessages),
    "ConstraintsContainComplexUnit" -> !FreeQ[constraints, Complex[0, _]],
    "ConstraintsContainConjugate" -> !FreeQ[constraints, _Conjugate],
    "DroppedAntiHermitianEquationCount" -> Length[linearRealityConstraints],
    "ResidualMomentCount" -> Length@DeleteDuplicates@Cases[
      Normal /@ reducedMatrices, _bfssFiniteMoment, Infinity],
    "PostPhaseResidualMomentCount" -> Length@DeleteDuplicates@Cases[
      Normal /@ scaledMatrices, _bfssFiniteMoment, Infinity],
    "NonPolynomialMatrixEntryCount" -> Count[Flatten[scaledMatrices],
      entry_ /; !PolynomialQ[entry, scaledVars]],
    "ObjectivePolynomial" -> PolynomialQ[scaledObjective, scaledVars],
    "Method" -> method|>;
  finiteProgressNotify[progressCallback, "point", 1, 1,
    "Finished fixed-X2 finite-N SDP point",
    <|"N" -> nColor, "Level" -> level, "X2" -> N[x2],
      "LowerSolverStatus" -> lowerStatus,
      "UpperSolverStatus" -> upperStatus|>];
  result
];

Options[BFSSFiniteNLevel4AtX2] = {Method -> "MOSEK"};

BFSSFiniteNLevel4AtX2[nColor_Integer?Positive, x2_?NumericQ,
  OptionsPattern[]] /; nColor >= 2 := Module[
  {data, vars, equations, blocks, matrices, xvar, pvar, objective0,
   rules, free, reducedMatrices, reducedObjective, classify, classes,
   realVariables, phases, phaseRules, hermitianMatrices, realMatrices,
   objective, constraints, method, lowerRules, upperRules, lower, upper},
  method = OptionValue[Method];
  data = BFSSFiniteNBootstrapData[nColor, 4];
  vars = data["Variables"];
  (* This is the finite-N analogue of the paper's analytic Level-4 baseline.
     It deliberately uses only the two kinematic dynamical equations. *)
  equations = Join[data["CyclicityEquations"],
    data["HermiticityEquations"], Take[data["SingleTraceDynamics"], 2]];
  blocks = Values[data["PositivityBlocks"]];
  matrices = Join[blocks[[All, "SingletMatrix"]],
    blocks[[All, "AdjointMatrix"]]];
  xvar = First@Cases[vars,
    v_ /; !FreeQ[v, {{"X", "X"}}] && Last[List @@ v] == 1];
  pvar = First@Cases[vars,
    v_ /; !FreeQ[v, {{"P", "P"}}] && Last[List @@ v] == 1];
  objective0 = -pvar/2;
  rules = First@Solve[Join[equations, {xvar == x2}], vars];
  free = Complement[vars, First /@ rules];
  reducedMatrices = Together[# /. rules] & /@ matrices;
  reducedObjective = Together[objective0 /. rules];
  free = Select[free,
    !FreeQ[{reducedMatrices, reducedObjective}, #] &];
  classify[var_] := Module[{coefficients, symmetricQ, antisymmetricQ},
    coefficients = D[#, var] & /@ reducedMatrices;
    symmetricQ = And @@ (finiteZeroMatrixQ[ComplexExpand[
        # - ConjugateTranspose[#]]] & /@ coefficients);
    antisymmetricQ = And @@ (finiteZeroMatrixQ[ComplexExpand[
        # + ConjugateTranspose[#]]] & /@ coefficients);
    Which[symmetricQ, "Real", antisymmetricQ, "Imaginary", True, "Mixed"]];
  classes = classify /@ free;
  If[MemberQ[classes, "Mixed"],
    Return[<|"N" -> nColor, "Level" -> 4, "X2" -> x2,
      "Status" -> "RealificationFailed", "RealityClasses" -> classes|>]];
  realVariables = Table[Unique["bfssFiniteReal$"], {Length[free]}];
  phases = classes /. {"Real" -> 1, "Imaginary" -> I};
  phaseRules = MapThread[#1 -> #2 #3 &,
    {free, phases, realVariables}];
  hermitianMatrices = Together[# /. phaseRules] & /@ reducedMatrices;
  If[!And @@ (finiteZeroMatrixQ[ComplexExpand[
        # - ConjugateTranspose[#]]] & /@ hermitianMatrices),
    Return[<|"N" -> nColor, "Level" -> 4, "X2" -> x2,
      "Status" -> "NonHermitianAfterReduction"|>]];
  realMatrices = Map[Function[h,
      re = ComplexExpand[Re[h]]; im = ComplexExpand[Im[h]];
      If[finiteZeroMatrixQ[im], re,
        ArrayFlatten[{{re, -im}, {im, re}}]]], hermitianMatrices];
  objective = ComplexExpand[Re[reducedObjective /. phaseRules]];
  constraints = DeleteCases[
    (VectorGreaterEqual[{#, 0},
        {"SemidefiniteCone", Length[#]}] & /@ realMatrices), True];
  If[MemberQ[constraints, False],
    Return[<|"N" -> nColor, "Level" -> 4, "X2" -> x2,
      "Status" -> "InfeasibleBeforeSolver"|>]];
  lowerRules = Quiet@Check[SemidefiniteOptimization[objective, constraints,
      realVariables, Method -> method], $Failed];
  upperRules = Quiet@Check[SemidefiniteOptimization[-objective, constraints,
      realVariables, Method -> method], $Failed];
  lower = If[ListQ[lowerRules], System`N[objective /. lowerRules],
    Missing["UnboundedOrSolverFailed"]];
  upper = If[ListQ[upperRules], System`N[objective /. upperRules],
    Missing["UnboundedOrSolverFailed"]];
  <|"N" -> nColor, "Level" -> 4, "X2" -> x2,
    "ConstraintSet" -> "Finite-N kinematic Level-4 baseline",
    "LowerBound" -> lower, "UpperBound" -> upper,
    "OriginalVariableCount" -> Length[vars],
    "FreeVariableCount" -> Length[free],
    "EqualityCount" -> Length[equations],
    "SO9BlockCount" -> Length[blocks],
    "ColorPSDBlockCount" -> 2 Length[blocks],
    "RealBlockDimensions" -> (Length /@ realMatrices),
    "Method" -> method|>
];

End[];
EndPackage[];
