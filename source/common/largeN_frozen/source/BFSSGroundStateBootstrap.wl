(* ::Package:: *)

BeginPackage["BFSSGroundStateBootstrap`"];

BFSSFieldLevel::usage = "BFSSFieldLevel[field] gives the hierarchy level l(X)=1, l(P)=2, l(Psi)=3/2.";
BFSSSO9Decompose::usage = "BFSSSO9Decompose[fields] decomposes the SO(9) tensor product carried by X, P and Psi fields.";
BFSSInvariantMultiplicity::usage = "BFSSInvariantMultiplicity[fields] returns the SO(9)-singlet multiplicity.";
BFSSWords::usage = "BFSSWords[level] enumerates abstract BFSS field words of level at most level and with an even fermion number.";
BFSSBootstrapData::usage = "BFSSBootstrapData[level] returns the word and invariant-channel inventory at a cutoff.";
BFSSInvariantTensorBasis::usage = "BFSSInvariantTensorBasis[fields] gives a normalized sparse SO(9)-invariant tensor basis for a field sequence.";
BFSSCrossingMatrix::usage = "BFSSCrossingMatrix[fields,perm] gives the exact change-of-basis matrix induced by permuting the open SO(9) indices.";
BFSSValidateInventory::usage = "BFSSValidateInventory[] checks the level 4--9 variable counts against Table 1 of the paper.";
BFSSMomentVariables::usage = "BFSSMomentVariables[level] lists the invariant-channel moment variables through a cutoff.";
BFSSCyclicityEquations::usage = "BFSSCyclicityEquations[level] generates exact large-N graded cyclicity equations, including canonical double-trace terms.";
BFSSHermiticityEquations::usage = "BFSSHermiticityEquations[level] generates word-reversal equations in the real Ptilde=-i P convention.";
BFSSZeroEnergyEquation::usage = "BFSSZeroEnergyEquation[] gives the exact supersymmetric zero-energy/virial relation between P^2 and [X,X]^2.";
BFSSYukawaEquation::usage = "BFSSYukawaEquation[] relates the fermion-boson Yukawa moment to the kinetic moment as in Eq. (42).";
BFSSOperatorWords::usage = "BFSSOperatorWords[halfLevel] lists matrix-valued words used on one side of the moment matrix, including odd-fermion words.";
BFSSPositivityBlocks::usage = "BFSSPositivityBlocks[level] constructs the exact SO(9)-irrep PSD blocks for all operators through half the cutoff.";
BFSSLevel4AtX2::usage = "BFSSLevel4AtX2[x2] solves the complete level-4 BFSS SDP at fixed <tr X^2>.";
BFSSGaugeEquations::usage = "BFSSGaugeEquations[level] generates the Gauss-law insertion equations <tr O C>=0 through the cutoff.";
BFSSSuperchargeEquations::usage = "BFSSSuperchargeEquations[level] generates all spinor Ward identities <{Q_alpha,O_alpha}>=0 through the cutoff.";
BFSSFourFermionBootstrap::usage = "BFSSFourFermionBootstrap[] solves the four-fermion SO(9)/Fierz SDP of Sec. 2.6 and returns 1 <= <tr OO> <= 2.";
BFSSFourFermionChannelBounds::usage = "BFSSFourFermionChannelBounds[] returns SDP bounds for all positive SO(9) projector combinations in the four-fermion sector.";
ToyGroundStateBootstrap::usage = "ToyGroundStateBootstrap[cutoff] implements Eqs. (55), (59), (60) for the toy supermembrane Hamiltonian using PBW moments and SDP.";
ToyGroundStateAtX2::usage = "ToyGroundStateAtX2[cutoff,x2] returns SDP lower and upper bounds on the ground-state energy at fixed <x^2>=x2.";

Begin["`Private`"];

Block[{Print = Function[Null]}, Needs["GroupMath`"]];

(* ---------- SO(9) representation layer ---------- *)

$SO9Vector = {1, 0, 0, 0};
$SO9Spinor = {0, 0, 0, 1};
$SO9Singlet = {0, 0, 0, 0};

BFSSFieldLevel["X"] = 1;
BFSSFieldLevel["P"] = 2;
BFSSFieldLevel["Psi"] = 3/2;
BFSSFieldLevel[_] = Missing["UnknownField"];

fieldRep["X" | "P"] := $SO9Vector;
fieldRep["Psi"] := $SO9Spinor;

BFSSSO9Decompose[fields_List] := Module[{reps, dec},
  reps = fieldRep /@ fields;
  If[AnyTrue[reps, MissingQ], Return[$Failed]];
  dec = ReduceRepProduct[SO9, reps];
  Map[
    <|"Dynkin" -> #[[1]], "Dimension" -> DimR[SO9, #[[1]]],
      "Multiplicity" -> #[[2]]|> &,
    dec
  ]
];

BFSSInvariantMultiplicity[{}] := 1;
BFSSInvariantMultiplicity[fields_List] := Module[{dec},
  dec = ReduceRepProduct[SO9, fieldRep /@ fields];
  Total@Cases[dec, {$SO9Singlet, n_} :> n]
];

BFSSWords[level_?NumericQ] := Module[{alphabet = {"X", "P", "Psi"}, maxLength},
  maxLength = Floor[level];
  Select[
    Join[{{}}, Flatten[Table[Tuples[alphabet, n], {n, 1, maxLength}], 1]],
    Total[BFSSFieldLevel /@ #] <= level && EvenQ[Count[#, "Psi"]] &
  ]
];

BFSSBootstrapData[level_?NumericQ] := Module[{words, rows},
  words = BFSSWords[level];
  rows = Map[
    Function[w,
      <|"Word" -> w, "Level" -> Total[BFSSFieldLevel /@ w],
        "InvariantMultiplicity" -> BFSSInvariantMultiplicity[w]|>
    ],
    words
  ];
  <|
    "Cutoff" -> level,
    "Words" -> rows,
    "NonzeroInvariantWords" -> Select[rows, #InvariantMultiplicity > 0 &],
    "NumberOfInvariantVariables" -> Total[rows[[All, "InvariantMultiplicity"]]]
  |>
];

(* GroupMath returns {sparse invariant tensor, formal field vectors}.  The
   first tensor axis enumerates invariant channels.  Keeping this layer in a
   basis-independent form is what makes higher-point Fierz/crossing matrices
   generated data rather than hand-written tables. *)
ClearAll[invariantTensorBasisCached];
invariantTensorBasisCached[fields_List] := invariantTensorBasisCached[fields] =
  Module[{reps, raw},
    reps = fieldRep /@ fields;
    If[AnyTrue[reps, MissingQ], Return[$Failed]];
    raw = GroupMath`Invariants[GroupMath`SO9, reps,
      GroupMath`TensorForm -> True,
      GroupMath`NormalizeAndSymmetrize -> False];
    First[raw]
  ];

BFSSInvariantTensorBasis[fields_List] := invariantTensorBasisCached[fields];

ClearAll[crossingMatrixCached];
permuteTensorAxes[tensor_, outputOrder_List] :=
  Transpose[tensor, Ordering[outputOrder]];

crossingMatrixCached[fields_List, perm_List] :=
  crossingMatrixCached[fields, perm] = Module[
    {n, source, targetFields, target, order, sourceRows, targetRows, gram},
    n = Length[fields];
    If[Sort[perm] =!= Range[n], Return[$Failed]];
    source = BFSSInvariantTensorBasis[fields];
    targetFields = fields[[perm]];
    target = BFSSInvariantTensorBasis[targetFields];
    order = Prepend[perm + 1, 1];
    sourceRows = ArrayReshape[permuteTensorAxes[source, order],
      {First@Dimensions[source], Times @@ Rest@Dimensions[source]}];
    targetRows = ArrayReshape[target,
      {First@Dimensions[target], Times @@ Rest@Dimensions[target]}];
    gram = targetRows . ConjugateTranspose[targetRows];
    Together[sourceRows . ConjugateTranspose[targetRows] . Inverse[gram]]
  ];

BFSSCrossingMatrix[fields_List, perm_List] :=
  crossingMatrixCached[fields, perm];

BFSSValidateInventory[] := Module[{paper, generated},
  paper = AssociationThread[Range[4, 9], {11, 38, 140, 569, 2528, 12077}];
  generated = Association@Table[
    level -> (BFSSBootstrapData[level]["NumberOfInvariantVariables"] - 1),
    {level, 4, 9}
  ];
  <|"Paper" -> paper, "Generated" -> generated,
    "MatchesTable1" -> (paper === generated)|>
];

(* ---------- invariant-channel moment and kinematic compiler ---------- *)

ClearAll[bfssMoment];

momentVector[{}] := {1};
momentVector[word_List] := Table[bfssMoment[word, channel],
  {channel, BFSSInvariantMultiplicity[word]}];

BFSSMomentVariables[level_?NumericQ] := DeleteDuplicates@Flatten[
  momentVector /@ Rest[BFSSWords[level]]
];

momentTensor[{}] := 1;
momentTensor[word_List] /; BFSSInvariantMultiplicity[word] == 0 := 0;
momentTensor[word_List] := Module[{basis, vars},
  basis = BFSSInvariantTensorBasis[word];
  vars = momentVector[word];
  Total[MapThread[#1 #2 &, {vars, basis}]]
];

tensorCoefficientVector[tensor_, fields_List] := Module[
  {basis, rows, row, gram},
  If[fields === {}, Return[{tensor}]];
  basis = BFSSInvariantTensorBasis[fields];
  rows = ArrayReshape[basis,
    {First@Dimensions[basis], Times @@ Rest@Dimensions[basis]}];
  row = ArrayReshape[tensor, {1, Times @@ Rest@Dimensions[basis]}];
  gram = rows . ConjugateTranspose[rows];
  Flatten@Together[row . ConjugateTranspose[rows] . Inverse[gram]]
];

fermionParity[field_] := Boole[field === "Psi"];

canonicalBracket["X", "P"] := {1, "X"};
canonicalBracket["P", "X"] := {-1, "X"};
canonicalBracket["Psi", "Psi"] := {1, "Psi"};
canonicalBracket[_, _] := {0, None};

invariantMetric["X"] := First@BFSSInvariantTensorBasis[{"X", "X"}];
invariantMetric["Psi"] := First@BFSSInvariantTensorBasis[{"Psi", "Psi"}];
invariantMetric["P"] := invariantMetric["X"];

(* These matrices occur in every Ward-identity contraction.  Memoizing the
   inverse avoids repeating exact symbolic inversions hundreds of times. *)
ClearAll[inverseInvariantMetricCached, invariantBasisRowsCached];
inverseInvariantMetricCached[field_] := inverseInvariantMetricCached[field] =
  Inverse[invariantMetric[field]];
invariantBasisRowsCached[fields_List] := invariantBasisRowsCached[fields] =
  Module[{basis = BFSSInvariantTensorBasis[fields]},
    ArrayReshape[basis,
      {First@Dimensions[basis], Times @@ Rest@Dimensions[basis]}]
  ];

cyclicCorrectionTensor[word_List] := Module[
  {n, first, pFirst, total = 0, bracket, coefficient, metricType,
   leftWord, rightWord, leftTensor, rightTensor, grouped, groupedPositions,
   toOriginal, sign},
  n = Length[word];
  If[n < 2, Return[0]];
  first = First[word]; pFirst = fermionParity[first];
  Do[
    bracket = canonicalBracket[first, word[[j]]];
    coefficient = First[bracket]; metricType = Last[bracket];
    If[coefficient =!= 0,
      leftWord = Take[word, {2, j - 1}];
      rightWord = If[j < n, Take[word, {j + 1, n}], {}];
      If[BFSSInvariantMultiplicity[leftWord] > 0 &&
         BFSSInvariantMultiplicity[rightWord] > 0,
        leftTensor = momentTensor[leftWord];
        rightTensor = momentTensor[rightWord];
        sign = (-1)^(pFirst Count[leftWord, "Psi"]);
        grouped = TensorProduct[invariantMetric[metricType],
          leftTensor, rightTensor];
        groupedPositions = Join[{1, j}, Range[2, j - 1],
          If[j < n, Range[j + 1, n], {}]];
        toOriginal = Ordering[groupedPositions];
        total = total + coefficient sign
          permuteTensorAxes[grouped, toOriginal]
      ]
    ],
    {j, 2, n}
  ];
  total
];

cyclicityEquationForWord[word_List] := Module[
  {n, perm, rotated, crossing, cyclicSign, correction, correctionRotated,
   correctionCoefficients},
  n = Length[word];
  If[n < 2 || BFSSInvariantMultiplicity[word] == 0, Return[{}]];
  perm = Join[Range[2, n], {1}];
  rotated = word[[perm]];
  crossing = BFSSCrossingMatrix[word, perm];
  cyclicSign = (-1)^(fermionParity[First[word]] *
    Count[Rest[word], "Psi"]);
  correction = cyclicCorrectionTensor[word];
  correctionCoefficients = If[correction === 0,
    ConstantArray[0, BFSSInvariantMultiplicity[rotated]],
    correctionRotated = permuteTensorAxes[correction, perm];
    tensorCoefficientVector[correctionRotated, rotated]
  ];
  Thread[Transpose[crossing] . momentVector[word] -
    cyclicSign momentVector[rotated] - correctionCoefficients == 0]
];

BFSSCyclicityEquations[level_?NumericQ] := DeleteCases[
  DeleteDuplicates@Flatten[
    cyclicityEquationForWord /@ Rest[BFSSWords[level]]], True];

hermiticityEquationForWord[word_List] := Module[
  {n, perm, reversed, crossing, daggerSign},
  n = Length[word];
  If[n < 2 || BFSSInvariantMultiplicity[word] == 0, Return[{}]];
  perm = Reverse@Range[n];
  reversed = Reverse[word];
  crossing = BFSSCrossingMatrix[word, perm];
  daggerSign = (-1)^Count[word, "P"];
  Thread[Transpose[crossing] . momentVector[word] -
    daggerSign momentVector[reversed] == 0]
];

BFSSHermiticityEquations[level_?NumericQ] := DeleteCases[
  DeleteDuplicates@Flatten[
    hermiticityEquationForWord /@ Rest[BFSSWords[level]]], True];

invariantContractionCoefficients[fields_List, contractionTensor_,
  raiseIndices_: False] := Module[
  {basis, rows, c, raised},
  basis = BFSSInvariantTensorBasis[fields];
  rows = invariantBasisRowsCached[fields];
  c = Flatten[contractionTensor];
  (* GroupMath uses a weight basis.  Contracting two covariant invariant
     tensors therefore requires raising every index with the invariant
     metric; a naive Euclidean dot product incorrectly identifies distinct
     delta pairings. *)
  raised = If[TrueQ[raiseIndices],
    KroneckerProduct @@ (invariantMetric /@ fields) . c,
    c
  ];
  Together[rows . raised]
];

BFSSZeroEnergyEquation[] := Module[
  {g, contraction13x24, contraction14x23, coefficientsA, coefficientsB,
   quartic, ppContracted, commutatorSquared},
  g = invariantMetric["X"];
  contraction13x24 = SparseArray@Table[
    g[[i, k]] g[[j, l]], {i, 9}, {j, 9}, {k, 9}, {l, 9}];
  contraction14x23 = SparseArray@Table[
    g[[i, l]] g[[j, k]], {i, 9}, {j, 9}, {k, 9}, {l, 9}];
  coefficientsA = invariantContractionCoefficients[
    {"X", "X", "X", "X"}, contraction13x24, True];
  coefficientsB = invariantContractionCoefficients[
    {"X", "X", "X", "X"}, contraction14x23, True];
  quartic = momentVector[{"X", "X", "X", "X"}];
  commutatorSquared = 2 (coefficientsA - coefficientsB) . quartic;
  ppContracted = GroupMath`DimR[GroupMath`SO9, $SO9Vector]
    First[momentVector[{"P", "P"}]];
  Together[commutatorSquared - 2 ppContracted] == 0
];

BFSSYukawaEquation[] := Module[
  {fields, gammaTensor, gammaCoefficients, yukawa, ppContracted},
  fields = {"X", "Psi", "Psi"};
  gammaTensor = First@BFSSInvariantTensorBasis[fields];
  gammaCoefficients = invariantContractionCoefficients[fields, gammaTensor,
    True];
  yukawa = gammaCoefficients . momentVector[fields];
  ppContracted = GroupMath`DimR[GroupMath`SO9, $SO9Vector]
    First[momentVector[{"P", "P"}]];
  (* GroupMath's covariant spinor tensor differs by a phase from the real
     physical SO(9) gamma matrix used in susyReplacementTerms.  Keeping this
     phase is essential: the result must agree with the lowest Ward identity
     delta_Q tr(P Psi)=0 after graded cyclicity. *)
  Together[I yukawa + ppContracted] == 0
];

contractLastPair[tensor_, baseFields_List, pairType_] := Module[
  {d, baseDimensions, productBase, rows, inverseMetric, contracted},
  d = If[pairType === "Psi", 16, 9];
  baseDimensions = (If[# === "Psi", 16, 9] &) /@ baseFields;
  productBase = Times @@ baseDimensions;
  rows = ArrayReshape[tensor, {productBase, d d}];
  inverseMetric = Normal[inverseInvariantMetricCached[pairType]];
  contracted = rows . Flatten[inverseMetric];
  If[baseFields === {}, First[contracted],
    ArrayReshape[contracted, baseDimensions]]
];

ClearAll[contractLastPairMapCached];
contractLastPairMapCached[baseFields_List, pairFields_List] :=
  contractLastPairMapCached[baseFields, pairFields] = Module[
    {combined, basis, pairType, columns},
    combined = Join[baseFields, pairFields];
    basis = BFSSInvariantTensorBasis[combined];
    pairType = If[First[pairFields] === "Psi", "Psi", "X"];
    columns = Table[
      With[{contracted = contractLastPair[basis[[k]], baseFields, pairType]},
        If[baseFields === {}, {contracted},
          tensorCoefficientVector[contracted, baseFields]]
      ],
      {k, First@Dimensions[basis]}
    ];
    Transpose[columns]
  ];

gaugeEquationForBase[baseFields_List] := Module[
  {mapXP, mapPX, mapPsi, value},
  If[BFSSInvariantMultiplicity[baseFields] == 0, Return[{}]];
  mapXP = contractLastPairMapCached[baseFields, {"X", "P"}];
  mapPX = contractLastPairMapCached[baseFields, {"P", "X"}];
  mapPsi = contractLastPairMapCached[baseFields, {"Psi", "Psi"}];
  value = mapXP . momentVector[Join[baseFields, {"X", "P"}]] -
    mapPX . momentVector[Join[baseFields, {"P", "X"}]] -
    mapPsi . momentVector[Join[baseFields, {"Psi", "Psi"}]] -
    momentVector[baseFields];
  Thread[Together[value] == 0]
];

BFSSGaugeEquations[level_?NumericQ] := DeleteCases[
  DeleteDuplicates@Flatten[
    gaugeEquationForBase /@ BFSSWords[level - 3]], True];

ClearAll[physicalGammaOneCached, physicalGammaTwoCached];
physicalGammaOneCached[] := physicalGammaOneCached[] = Module[{lower},
  lower = I First@BFSSInvariantTensorBasis[{"X", "Psi", "Psi"}];
  (* axes: supercharge spinor, vector, output/input spinor *)
  permuteTensorAxes[lower, {2, 1, 3}]
];

physicalGammaTwoCached[] := physicalGammaTwoCached[] = Module[
  {lower, spinMetricInverse, spinMetric, matrices, commutators},
  lower = I First@BFSSInvariantTensorBasis[{"X", "Psi", "Psi"}];
  spinMetric = invariantMetric["Psi"];
  spinMetricInverse = Inverse[spinMetric];
  matrices = Table[Together[lower[[i]] . spinMetricInverse], {i, 9}];
  commutators = Table[
    Together[((matrices[[i]] . matrices[[j]] -
      matrices[[j]] . matrices[[i]]) . spinMetric)/2],
    {i, 9}, {j, 9}
  ];
  (* axes: supercharge spinor, input spinor, vector I, vector J *)
  permuteTensorAxes[commutators, {3, 4, 1, 2}]
];

susyReplacementTerms["X"] := {
  {-1, {"Psi"}, physicalGammaOneCached[]}
};
susyReplacementTerms["Psi"] := Module[{g1, g2},
  g1 = physicalGammaOneCached[];
  g2 = physicalGammaTwoCached[];
  {
    {1, {"P"}, permuteTensorAxes[g1, {1, 3, 2}]},
    {-1/2, {"X", "X"}, g2},
    {1/2, {"X", "X"}, permuteTensorAxes[g2, {1, 2, 4, 3}]}
  }
];
susyReplacementTerms["P"] := Module[{g2},
  g2 = physicalGammaTwoCached[];
  {
    (* physicalGammaTwoCached has axes {Q spinor, input spinor, I, J}.
       contractSpinorVariation expects {Q spinor, old P index I,
       replacement X index J, replacement spinor}. *)
    {-1, {"X", "Psi"}, permuteTensorAxes[g2, {1, 3, 4, 2}]},
    {1, {"Psi", "X"}, permuteTensorAxes[g2, {1, 3, 2, 4}]}
  }
];

contractSpinorVariation[cg_, word_List, position_Integer,
  replacement_List, localTensor_] := Module[
  {n, oldField, oldDimension, otherPositions, otherDimensions,
   newDimensions, cgOrder, cgRows, localRows, contractionMetric,
   resultRows, currentTags, finalTags, outputOrder, resultTensor},
  n = Length[word]; oldField = word[[position]];
  oldDimension = If[oldField === "Psi", 16, 9];
  otherPositions = DeleteCases[Range[n], position];
  otherDimensions = (If[word[[#]] === "Psi", 16, 9] &) /@
    otherPositions;
  newDimensions = (If[# === "Psi", 16, 9] &) /@ replacement;
  cgOrder = Join[{1, position + 1},
    DeleteCases[Range[2, n + 1], position + 1]];
  cgRows = ArrayReshape[permuteTensorAxes[cg, cgOrder],
    {16 oldDimension, Times @@ otherDimensions}];
  localRows = ArrayReshape[localTensor,
    {16 oldDimension, Times @@ newDimensions}];
   contractionMetric = KroneckerProduct[
     inverseInvariantMetricCached["Psi"],
     inverseInvariantMetricCached[oldField]
   ];
  resultRows = Transpose[cgRows] . contractionMetric . localRows;
  If[Join[otherDimensions, newDimensions] === {}, Return[First@Flatten[resultRows]]];
  resultTensor = ArrayReshape[resultRows,
    Join[otherDimensions, newDimensions]];
  currentTags = Join[("old" -> #) & /@ otherPositions,
    ("new" -> #) & /@ Range[Length[replacement]]];
  finalTags = Join[("old" -> #) & /@ Range[position - 1],
    ("new" -> #) & /@ Range[Length[replacement]],
    ("old" -> #) & /@ Range[position + 1, n]];
  outputOrder = Flatten[FirstPosition[currentTags, #] & /@ finalTags];
  If[Length[outputOrder] > 1,
    permuteTensorAxes[resultTensor, outputOrder], resultTensor]
];

(* Direct invariant-channel contraction.

   The former implementation first formed

       R = Transpose[cgRows].metric.localRows

   as a full tensor on all output field indices and only then projected R on
   the invariant basis.  At level 6 that intermediate tensor is exponentially
   larger than the final channel vector.  For an invariant-basis tensor B,

       <B,R> = Tr[Transpose[cgRows.B].(metric.localRows)],

   so the projection can be performed before the large tensor is materialized.
   All matrices in the trace have at most 16 dim(oldField) rows and
   Times@@newDimensions columns. *)
ClearAll[contractSpinorVariationCoefficients];
contractSpinorVariationCoefficients[cg_, word_List, position_Integer,
  replacement_List, localTensor_] := Module[
  {n, oldField, oldDimension, otherPositions, otherDimensions,
   newDimensions, cgOrder, cgRows, localRows, contractionMetric, leftRows,
   currentTags, finalTags, outputOrder, outputWord, basis, basisCurrent,
   basisMatrices, otherProduct, newProduct},
  n = Length[word];
  oldField = word[[position]];
  oldDimension = If[oldField === "Psi", 16, 9];
  otherPositions = DeleteCases[Range[n], position];
  otherDimensions = (If[word[[#]] === "Psi", 16, 9] &) /@
    otherPositions;
  newDimensions = (If[# === "Psi", 16, 9] &) /@ replacement;
  otherProduct = Times @@ otherDimensions;
  newProduct = Times @@ newDimensions;

  cgOrder = Join[{1, position + 1},
    DeleteCases[Range[2, n + 1], position + 1]];
  cgRows = ArrayReshape[permuteTensorAxes[cg, cgOrder],
    {16 oldDimension, otherProduct}];
  localRows = ArrayReshape[localTensor,
    {16 oldDimension, newProduct}];
  contractionMetric = KroneckerProduct[
    inverseInvariantMetricCached["Psi"],
    inverseInvariantMetricCached[oldField]];
  leftRows = contractionMetric . localRows;

  currentTags = Join[("old" -> #) & /@ otherPositions,
    ("new" -> #) & /@ Range[Length[replacement]]];
  finalTags = Join[("old" -> #) & /@ Range[position - 1],
    ("new" -> #) & /@ Range[Length[replacement]],
    ("old" -> #) & /@ Range[position + 1, n]];
  outputOrder = Flatten[FirstPosition[currentTags, #] & /@ finalTags];
  outputWord = Join[Take[word, position - 1], replacement,
    Drop[word, position]];

  basis = BFSSInvariantTensorBasis[outputWord];
  basisCurrent = If[Length[outputOrder] > 1,
    Transpose[basis, Prepend[outputOrder + 1, 1]], basis];
  basisMatrices = ArrayReshape[basisCurrent,
    {First@Dimensions[basisCurrent], otherProduct, newProduct}];
  Together@Table[
    Total[Flatten[(cgRows . basisMatrices[[channel]]) leftRows]],
    {channel, First@Dimensions[basisMatrices]}]
];

spinorWardEquation[word_List, occurrence_Integer] := Module[
  {cg, total = 0, gradedSign, terms, coefficient, replacement,
   localTensor, outputWord, contractionTensor, contractionCoefficients},
  cg = irrepCGCached[word, $SO9Spinor][[occurrence]];
  Do[
    gradedSign = (-1)^Count[Take[word, position - 1], "Psi"];
    terms = susyReplacementTerms[word[[position]]];
    Do[
      {coefficient, replacement, localTensor} = term;
      outputWord = Join[Take[word, position - 1], replacement,
        Drop[word, position]];
      If[BFSSInvariantMultiplicity[outputWord] > 0,
        contractionCoefficients = contractSpinorVariationCoefficients[
          cg, word, position, replacement, localTensor];
        total = total + gradedSign coefficient
          contractionCoefficients . momentVector[outputWord]
      ],
      {term, terms}
    ],
    {position, Length[word]}
  ];
  Together[total] == 0
];

BFSSSuperchargeEquations[level_?NumericQ] := Module[
  {words, rows},
  words = Select[BFSSOperatorWords[level - 1/2],
    OddQ[Count[#, "Psi"]] &];
  rows = Flatten@Table[
    With[{mult = Total@Cases[wordDecompositionCached[word],
        {$SO9Spinor, n_} :> n]},
      Table[spinorWardEquation[word, occurrence],
        {occurrence, mult}]
    ],
    {word, words}
  ];
  DeleteCases[DeleteDuplicates[rows], True]
];

(* ---------- SO(9)-reduced positivity compiler ---------- *)

BFSSOperatorWords[halfLevel_?NumericQ] := Module[
  {alphabet = {"X", "P", "Psi"}, maxLength},
  maxLength = Floor[halfLevel];
  Select[
    Join[{{}}, Flatten[Table[Tuples[alphabet, n],
      {n, 1, maxLength}], 1]],
    Total[BFSSFieldLevel /@ #] <= halfLevel &
  ]
];

ClearAll[wordDecompositionCached];
wordDecompositionCached[{}] := {{$SO9Singlet, 1}};
wordDecompositionCached[word_List] := wordDecompositionCached[word] =
  GroupMath`ReduceRepProduct[GroupMath`SO9, fieldRep /@ word];

ClearAll[irrepMetricCached];
irrepMetricCached[rep_List] := irrepMetricCached[rep] = Module[{raw},
  raw = GroupMath`Invariants[GroupMath`SO9, {rep, rep},
    GroupMath`TensorForm -> True,
    GroupMath`NormalizeAndSymmetrize -> False];
  First[First[raw]]
];

ClearAll[irrepCGCached];
irrepCGCached[{}, rep_List] /; rep === $SO9Singlet :=
  SparseArray[{{1, 1} -> 1}, {1, 1}];
irrepCGCached[word_List, rep_List] := irrepCGCached[word, rep] = Module[
  {raw},
  raw = GroupMath`Invariants[GroupMath`SO9,
    Prepend[fieldRep /@ word, rep],
    GroupMath`TensorForm -> True,
    GroupMath`NormalizeAndSymmetrize -> False];
  First[raw]
];

operatorOccurrences[halfLevel_?NumericQ] := Flatten[
  Table[
    Flatten@Table[
      Table[<|"Word" -> word, "Irrep" -> item[[1]],
        "Occurrence" -> occurrence|>,
        {occurrence, item[[2]]}],
      {item, wordDecompositionCached[word]}
    ],
    {word, BFSSOperatorWords[halfLevel]}
  ], 2
];

(* Retained as an exact low-level reference implementation for regression
   tests.  The production path below avoids its large outer-product tensor. *)
positivityEntryDense[left_Association, right_Association] := Module[
  {wordL, wordR, rep, cgL, cgR, cgLRows, cgRRows, nL, nR,
   dimR, dimsL, dimsR, leftConjugation, contractedRows, contracted,
   outputOrder, combinedWord, coefficients, daggerSign},
  wordL = left["Word"]; wordR = right["Word"];
  rep = left["Irrep"];
  If[rep =!= right["Irrep"], Return[0]];
  cgL = irrepCGCached[wordL, rep][[left["Occurrence"]]];
  cgR = irrepCGCached[wordR, rep][[right["Occurrence"]]];
  nL = Length[wordL]; nR = Length[wordR];
  dimR = First@Dimensions[cgL];
  dimsL = Rest@Dimensions[cgL]; dimsR = Rest@Dimensions[cgR];
  cgLRows = ArrayReshape[cgL, {dimR, Times @@ dimsL}];
  cgRRows = ArrayReshape[cgR, {dimR, Times @@ dimsR}];
  (* Positivity uses the Hermitian inner product on the compact SO(9)
     irrep, hence the r index is contracted with the identity after complex
     conjugation.  The invariant bilinear metric is not the positive metric
     and would give the wrong sign in antisymmetric channels. *)
  contractedRows = ConjugateTranspose[cgLRows] . cgRRows;
  If[nL > 0,
    leftConjugation = If[nL == 1, invariantMetric[First[wordL]],
      KroneckerProduct @@ (invariantMetric /@ wordL)];
    contractedRows = leftConjugation . contractedRows
  ];
  contracted = ArrayReshape[contractedRows, Join[dimsL, dimsR]];
  If[nL + nR > 1,
    outputOrder = Join[Reverse@Range[nL], Range[nL + 1, nL + nR]];
    contracted = permuteTensorAxes[contracted, outputOrder]
  ];
  combinedWord = Join[Reverse[wordL], wordR];
  daggerSign = (-1)^Count[wordL, "P"];
  If[combinedWord === {}, Return[daggerSign First@Flatten@{contracted}]];
  coefficients = invariantContractionCoefficients[combinedWord, contracted];
  Together[daggerSign coefficients . momentVector[combinedWord]]
];

positivityEntry[left_Association, right_Association] := Module[
  {wordL, wordR, rep, cgL, cgR, cgLRows, cgRRows, nL, nR, dimR,
   dimsL, dimsR, productL, productR, leftConjugation, outputOrder,
   combinedWord, basis, basisCurrent, basisMatrices, coefficients,
   projected, daggerSign},
  wordL = left["Word"];
  wordR = right["Word"];
  rep = left["Irrep"];
  If[rep =!= right["Irrep"], Return[0]];
  cgL = irrepCGCached[wordL, rep][[left["Occurrence"]]];
  cgR = irrepCGCached[wordR, rep][[right["Occurrence"]]];
  nL = Length[wordL]; nR = Length[wordR];
  dimR = First@Dimensions[cgL];
  dimsL = Rest@Dimensions[cgL]; dimsR = Rest@Dimensions[cgR];
  productL = Times @@ dimsL; productR = Times @@ dimsR;
  cgLRows = ArrayReshape[cgL, {dimR, productL}];
  cgRRows = ArrayReshape[cgR, {dimR, productR}];
  combinedWord = Join[Reverse[wordL], wordR];
  daggerSign = (-1)^Count[wordL, "P"];
  If[combinedWord === {},
    Return[daggerSign First@Flatten[
      ConjugateTranspose[cgLRows] . cgRRows]]];

  (* Re-express the invariant tensors in the un-reversed index order used by
     the two CG matrices. *)
  basis = BFSSInvariantTensorBasis[combinedWord];
  outputOrder = Join[Reverse@Range[nL], Range[nL + 1, nL + nR]];
  basisCurrent = If[nL + nR > 1,
    Transpose[basis, Prepend[outputOrder + 1, 1]], basis];
  basisMatrices = ArrayReshape[basisCurrent,
    {First@Dimensions[basisCurrent], productL, productR}];

  leftConjugation = Which[
    nL == 0, SparseArray[{{1, 1} -> 1}, {1, 1}],
    nL == 1, invariantMetric[First[wordL]],
    True, KroneckerProduct @@ (invariantMetric /@ wordL)];

  (* For each invariant channel B, compute

       sum B (leftMetric . ConjugateTranspose[cgL] . cgR)
       = sum (Conjugate[cgL] . Transpose[leftMetric] . B) cgR.

     This keeps the intermediate shape dim(rep) x productR rather than
     productL x productR. *)
  coefficients = Together@Table[
    projected = Conjugate[cgLRows] .
      (Transpose[leftConjugation] . basisMatrices[[channel]]);
    Total[Flatten[projected cgRRows]],
    {channel, First@Dimensions[basisMatrices]}];
  Together[daggerSign coefficients . momentVector[combinedWord]]
];

ClearAll[positivityBlocksCached];
BFSSPositivityBlocks[level_?NumericQ] := positivityBlocksCached[level] = Module[
  {occurrences, grouped},
  occurrences = operatorOccurrences[level/2];
  grouped = GatherBy[occurrences, #Irrep &];
  Association@Table[
    group[[1, "Irrep"]] -> <|
      "Operators" -> group,
      "Matrix" -> Table[positivityEntry[group[[i]], group[[j]]],
        {i, Length[group]}, {j, Length[group]}]
    |>,
    {group, grouped}
  ]
];

Options[BFSSLevel4AtX2] = {Method -> "MOSEK"};

BFSSLevel4AtX2[x2_?NumericQ, OptionsPattern[]] := Module[
  {vars, equations, rules, free, blocks, matrices, constraints, xMoment,
   kMoment, objective, lo, hi, method},
  method = OptionValue[Method];
  vars = BFSSMomentVariables[4];
  equations = Join[BFSSCyclicityEquations[4], BFSSHermiticityEquations[4],
    {BFSSZeroEnergyEquation[], BFSSYukawaEquation[]}];
  rules = First@Solve[equations, vars];
  free = Complement[vars, First /@ rules];
  blocks = BFSSPositivityBlocks[4];
  matrices = (#["Matrix"] /. rules) & /@ Values[blocks];
  xMoment = First[momentVector[{"X", "X"}]] /. rules;
  kMoment = -First[momentVector[{"P", "P"}]]/2 /. rules;
  constraints = Join[
    {xMoment == x2},
    (VectorGreaterEqual[{#, 0}, {"SemidefiniteCone", Length[#]}] & /@
      matrices)
  ];
  objective = kMoment;
  lo = Quiet@Check[
    SemidefiniteOptimization[objective, constraints, free, Method -> method],
    $Failed];
  hi = Quiet@Check[
    SemidefiniteOptimization[-objective, constraints, free, Method -> method],
    $Failed];
  <|"X2" -> x2,
    "LowerBound" -> If[lo === $Failed, Missing["SolverFailed"],
      N[objective /. lo]],
    "UpperBound" -> If[hi === $Failed, Missing["UnboundedOrFailed"],
      N[objective /. hi]],
    "NumberOfBlocks" -> Length[matrices],
    "BlockDimensions" -> Length /@ matrices,
    "FreeVariables" -> free|>
];

(* ---------- Exact four-fermion BFSS regression problem ---------- *)

Options[BFSSFourFermionBootstrap] = {Method -> "MOSEK"};

BFSSFourFermionBootstrap[OptionsPattern[]] := Module[
  {a1, a9, constraints, vars, loRules, hiRules, observable, method},
  method = OptionValue[Method];
  vars = {a1, a9};
  observable = 4 a1;
  constraints = {
    -2 a1 - 2 a9 + 1 >= 0,
    10 a1 - 18 a9 - 5 <= 0,
    2 a1 + 6 a9 - 1 <= 0,
    a9 >= 0,
    VectorGreaterEqual[{{{1, 8}, {8, 256 a1}}, 0},
      {"SemidefiniteCone", 2}]
  };
  loRules = SemidefiniteOptimization[observable, constraints, vars, Method -> method];
  hiRules = SemidefiniteOptimization[-observable, constraints, vars, Method -> method];
  <|
    "Observable" -> HoldForm[4 a1],
    "LowerBound" -> N[observable /. loRules],
    "UpperBound" -> N[observable /. hiRules],
    "LowerSolution" -> loRules,
    "UpperSolution" -> hiRules,
    "Constraints" -> constraints
  |>
];

Options[BFSSFourFermionChannelBounds] = {Method -> "MOSEK"};

BFSSFourFermionChannelBounds[OptionsPattern[]] := Module[
  {a1, a9, constraints, vars, observables, method, solveBounds},
  method = OptionValue[Method];
  vars = {a1, a9};
  constraints = {
    -2 a1 - 2 a9 + 1 >= 0,
    10 a1 - 18 a9 - 5 <= 0,
    2 a1 + 6 a9 - 1 <= 0,
    a9 >= 0,
    VectorGreaterEqual[{{{1, 8}, {8, 256 a1}}, 0},
      {"SemidefiniteCone", 2}]
  };
  (* The last four entries are the normalized nonnegative projector norms
     appearing in Eqs. (36)-(39). *)
  observables = <|
    "a1" -> a1,
    "a9" -> a9,
    "trOO" -> 4 a1,
    "P126" -> (1 - 2 a1 - 2 a9)/672,
    "P84" -> (5 - 10 a1 + 18 a9)/1008,
    "P36" -> (1 - 2 a1 - 6 a9)/48,
    "P9" -> 9 a9
  |>;
  solveBounds[obj_] := Module[{lo, hi},
    lo = SemidefiniteOptimization[obj, constraints, vars, Method -> method];
    hi = SemidefiniteOptimization[-obj, constraints, vars, Method -> method];
    <|"LowerBound" -> N[obj /. lo], "UpperBound" -> N[obj /. hi]|>
  ];
  Association@KeyValueMap[#1 -> solveBounds[#2] &, observables]
];

(* ---------- PBW algebra for the toy Hamiltonian ---------- *)
(* A monomial {a,b,c,d} denotes x^a y^b px^c py^d.                 *)
(* An operator is a list {{coefficient, monomial}, ...}.           *)

ClearAll[realMoment];

canonicalTerms[terms_List] := Module[{g, out},
  g = GatherBy[terms, Last];
  out = ({Total[#[[All, 1]]], #[[1, 2]]} &) /@ g;
  DeleteCases[out, {0, _}]
];

mono[t_List] := {{1, t}};
opScale[c_, a_List] := canonicalTerms[({c #[[1]], #[[2]]} &) /@ a];
opAdd[ops__List] := canonicalTerms[Join[ops]];

pbwMonoProduct[u_List, v_List] := Module[
  {a, b, c, d, e, f, g, h},
  {a, b, c, d} = u; {e, f, g, h} = v;
  Flatten[
    Table[
      {{Binomial[c, k] e!/(e-k)! (-I)^k Binomial[d, l] f!/(f-l)! (-I)^l,
        {a+e-k, b+f-l, c+g-k, d+h-l}}},
      {k, 0, Min[c, e]}, {l, 0, Min[d, f]}
    ],
    2
  ] // canonicalTerms
];

opMultiply[a_List, b_List] := canonicalTerms@Flatten[
  Table[
    opScale[a[[i, 1]] b[[j, 1]],
      pbwMonoProduct[a[[i, 2]], b[[j, 2]]]],
    {i, Length[a]}, {j, Length[b]}
  ],
  2
];

opCommutator[a_List, b_List] := opAdd[
  opMultiply[a, b], opScale[-1, opMultiply[b, a]]
];

daggerMonomial[{a_, b_, c_, d_}] := Fold[
  opMultiply,
  mono[{0, 0, 0, 0}],
  {mono[{0, 0, 0, d}], mono[{0, 0, c, 0}],
   mono[{0, b, 0, 0}], mono[{a, 0, 0, 0}]}
];

opDagger[a_List] := canonicalTerms@Flatten[
  opScale[Conjugate[#[[1]]], daggerMonomial[#[[2]]]] & /@ a,
  1
];

(* Time reversal implies that a moment with nP momenta is i^nP times
   a real number.  Keeping realMoment as the SDP variable is essential. *)
momentExpression[a_List] := Total[
  (#[[1]] I^(#[[2, 3]] + #[[2, 4]]) realMoment @@ #[[2]]) & /@ a
];
tupleLevel[{a_, b_, c_, d_}] := a + b + 2 c + 2 d;

pbwTuples[max_?NumericQ] := Select[
  Tuples[Range[0, Floor[max]], 4],
  tupleLevel[#] <= max &
];

realEquationList[exprs_List] := DeleteDuplicates@DeleteCases[
  Flatten[({ComplexExpand[Re[#]], ComplexExpand[Im[#]]} &) /@ exprs],
  0
];

realifyHermitian[matrix_, vars_List] := Module[{h, re, im},
  h = Expand[(matrix + ConjugateTranspose[matrix])/2];
  (* ComplexExpand treats symbols as real unless they are supplied in its
     second argument.  realMoment variables must therefore not be listed. *)
  re = ComplexExpand[Re[h]];
  im = ComplexExpand[Im[h]];
  ArrayFlatten[{{re, -im}, {im, re}}]
];

psdConstraint[m_] := VectorGreaterEqual[
  {m, 0}, {"SemidefiniteCone", Length[m]}
];

Options[ToyGroundStateBootstrap] = {Method -> "MOSEK", "ReturnMatrices" -> False,
  "Solve" -> True};

ToyGroundStateBootstrap[cutoff_Integer?EvenQ, OptionsPattern[]] := Module[
  {h, opBasis, stationarityBasis, momentMatrix, groundMatrix,
   rawExpressions, vars, equations, symmetryEquations, hermitianEquations,
   stationarityEquations, realMomentMatrix, realGroundMatrix, constraints,
   energy, loRules, method, result},

  method = OptionValue[Method];
  h = opAdd[
    opScale[1/2, mono[{0, 0, 2, 0}]],
    opScale[1/2, mono[{0, 0, 0, 2}]],
    opScale[1/2, mono[{2, 2, 0, 0}]]
  ];

  opBasis = pbwTuples[cutoff/2];
  stationarityBasis = pbwTuples[cutoff - 1];

  momentMatrix = Table[
    momentExpression@opMultiply[opDagger@mono[opBasis[[i]]], mono[opBasis[[j]]]],
    {i, Length[opBasis]}, {j, Length[opBasis]}
  ];

  groundMatrix = Table[
    momentExpression@opMultiply[
      opDagger@mono[opBasis[[i]]], opCommutator[h, mono[opBasis[[j]]]]],
    {i, Length[opBasis]}, {j, Length[opBasis]}
  ];

  stationarityEquations = realEquationList[
    momentExpression[opCommutator[h, mono[#]]] & /@ stationarityBasis
  ];

  rawExpressions = Flatten[{momentMatrix, groundMatrix, stationarityEquations,
      momentExpression[h]}];
  vars = DeleteDuplicates@Cases[rawExpressions, _realMoment, Infinity];

  symmetryEquations = DeleteCases[
    Flatten@Table[
      With[{t = List @@ v},
        {
          If[OddQ[t[[1]] + t[[3]]], v, 0],
          If[OddQ[t[[2]] + t[[4]]], v, 0],
          v - realMoment[t[[2]], t[[1]], t[[4]], t[[3]]]
        }
      ],
      {v, vars}
    ],
    0
  ];

  hermitianEquations = realEquationList@Table[
    momentExpression[opDagger@mono[List @@ v]] -
      Conjugate[momentExpression[mono[List @@ v]]],
    {v, vars}
  ];

  equations = DeleteDuplicates@DeleteCases[
    Join[{realMoment[0, 0, 0, 0] - 1}, symmetryEquations,
      hermitianEquations, stationarityEquations],
    0
  ];

  vars = DeleteDuplicates@Cases[{rawExpressions, equations}, _realMoment, Infinity];
  realMomentMatrix = realifyHermitian[momentMatrix, vars];
  realGroundMatrix = realifyHermitian[groundMatrix, vars];
  constraints = Join[Thread[equations == 0],
    {psdConstraint[realMomentMatrix], psdConstraint[realGroundMatrix]}];

  energy = momentExpression[h];
  If[!TrueQ[OptionValue["Solve"]],
    Return[<|"Cutoff" -> cutoff, "Variables" -> vars,
      "Equations" -> equations, "MomentMatrix" -> realMomentMatrix,
      "GroundMatrix" -> realGroundMatrix, "EnergyExpression" -> energy|>]
  ];
  loRules = SemidefiniteOptimization[energy, constraints, vars, Method -> method];

  result = <|
    "Cutoff" -> cutoff,
    "OperatorBasisSize" -> Length[opBasis],
    "MomentVariableCount" -> Length[vars],
    "EqualityCount" -> Length[equations],
    "MomentPSDDimension" -> Length[realMomentMatrix],
    "GroundPSDDimension" -> Length[realGroundMatrix],
    "EnergyLowerBound" -> N[energy /. loRules],
    "EnergyExpression" -> energy,
    "Solution" -> loRules
  |>;
  If[TrueQ[OptionValue["ReturnMatrices"]],
    AssociateTo[result, "MomentMatrix" -> realMomentMatrix,
      "GroundMatrix" -> realGroundMatrix, "Constraints" -> constraints]
  ];
  result
];

Options[ToyGroundStateAtX2] = {Method -> "MOSEK"};

ToyGroundStateAtX2[cutoff_Integer?EvenQ, x2_?NumericQ, OptionsPattern[]] := Module[
  {d, vars, eq, pm, pg, constraints, energy, x2expr, lo, hi, method,
   lower, upper},
  method = OptionValue[Method];
  d = ToyGroundStateBootstrap[cutoff, "Solve" -> False];
  vars = d["Variables"];
  eq = Thread[d["Equations"] == 0];
  pm = psdConstraint[d["MomentMatrix"]];
  pg = psdConstraint[d["GroundMatrix"]];
  energy = d["EnergyExpression"];
  x2expr = realMoment[2, 0, 0, 0];
  constraints = Join[eq, {x2expr == x2, pm, pg}];
  lo = Quiet@SemidefiniteOptimization[energy, constraints, vars, Method -> method];
  hi = Quiet@SemidefiniteOptimization[-energy, constraints, vars, Method -> method];
  lower = Quiet@Check[N[energy /. lo], Indeterminate];
  upper = Quiet@Check[N[energy /. hi], Indeterminate];
  <|"Cutoff" -> cutoff, "X2" -> x2, "EnergyLowerBound" -> lower,
    "EnergyUpperBound" -> upper, "LowerSolution" -> lo,
    "UpperSolution" -> hi|>
];

End[];
EndPackage[];
