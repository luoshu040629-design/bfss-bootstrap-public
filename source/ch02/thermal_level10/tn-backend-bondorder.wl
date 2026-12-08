(* Exact fusion-tree backend. Load after the frozen parallel.wl and qward-shared.wl. *)
$TNBackendRoot = DirectoryName[$InputFileName];
$TNBackendID = FileHash[$InputFileName, "SHA256", "HexString"];
$TNIntermediateLimit = 2^20;
$TNCache = <||>;
$TNProgress = Function[Null];
$TNCaptureInstalled = False;
$TNTensorPool = <||>;
$TNLibraryRoot = DirectoryName[$TNBackendRoot] <> "/largeN-level10-fusion-local-library-20261124-v1";
$TNShardPlan = Missing["NotLoaded"];
$TNLegacyNumericReuse = False;
$TNLegacyCacheRoots = {
  {DirectoryName[$TNBackendRoot] <> "/largeN-level10-fusion-invariant-closed-proof-20261125-v1", "391c00be8bcd959c6bdfac7310c95f000bbdb134fe5cef3445cc432d32ec1b88"},
  {DirectoryName[$TNBackendRoot] <> "/largeN-level10-fusion-invariant-overlap-proof-20261125-v1", "b3dccd4fe29fef5918653d27c877bfed67c2ead1821adeef7de6fe545d48412a"},
  {DirectoryName[$TNBackendRoot] <> "/largeN-level10-fusion-invariant-choicefix-proof-20261125-v1", "ebf8893183121aafadceb1bac7fc3ddeae0d496170e04384043076da4c47b463"},
  {DirectoryName[$TNBackendRoot] <> "/largeN-level10-fusion-invariant-production-20261125-v1", "36051ce7213b4ced1749a906da6def3a90c8e3a4f7c5b6e0b667c77ff2d03b5b"},
  {DirectoryName[$TNBackendRoot] <> "/largeN-level10-fusion-production-20261125-v12", "bcff58c0a7e119bb750315e5dddc14346fd6d2e9998900164c3ee1b329b3e05b"},
  {DirectoryName[$TNBackendRoot] <> "/largeN-level10-fusion-production-20261124-v11", "97d471caea80a38f6fecb9f253f5e405efa0f7015b0f50a928dd44173a9104fe"},
  {DirectoryName[$TNBackendRoot] <> "/largeN-level10-fusion-production-20261124-v10", "e842810a7e1f55f25c352dd83d9d8782edbe32cc6eee63df4e92650945e46600"},
  {DirectoryName[$TNBackendRoot] <> "/largeN-level10-fusion-production-20261124-v9", "8d55a5cd2cb9946f4ba2b33c6fb184cd5c6fb217e0d4bc3e4f818a43f763947b"},
  {DirectoryName[$TNBackendRoot] <> "/largeN-level10-fusion-production-20261124-v7", "1ccc41d0f6a54bcb9967903e9192b622c35beb7411f7f060f8b66b9a96786d51"},
  {DirectoryName[$TNBackendRoot] <> "/largeN-level10-fusion-production-20261124-v5", "fd2b9c99037d62283e335e54c3d892353c71e93fa0fc02dee2290e2120f6c2fc"},
  {DirectoryName[$TNBackendRoot] <> "/largeN-level10-fusion-production-20261124-v4", "1aca0f424379f6acdf79944deef0c7bc4df2271a0833461b33fe5e69973d04db"}
};

tnAssert[condition_, message_] := If[!TrueQ[condition],
  Throw[<|"Status" -> "tn-failed", "Reason" -> message|>, tnFailure]];

tnExact[value_] := FreeQ[value, _Real | $Failed | $Aborted | _Failure | _Missing | Indeterminate | _DirectedInfinity];

tnTensorReference[data_tnTensorRef] := data;
tnTensorReference[data_] := Module[{key, path, shape},
  key = l9Key[data]; shape = Dimensions[data];
  If[!DirectoryQ[$TNLibraryRoot], Quiet[CreateDirectory[$TNLibraryRoot, CreateIntermediateDirectories -> True]]];
  path = $TNLibraryRoot <> "/" <> key <> ".wxf";
  If[!FileExistsQ[path],
    tnAssert[tnExact[data], "exact shared local tensor"];
    tnAssert[StringQ[l9Atomic[path, <|"SourceID" -> l9SourceID, "Hash" -> key, "Dimensions" -> shape, "Data" -> data, "CreatedByBackendID" -> $TNBackendID|>, "WXF"]], "shared tensor commit"]
  ];
  tnTensorRef[key, shape]
];
tnResolveData[tnTensorRef[key_String, shape_List]] := Module[{record, data},
  If[KeyExistsQ[$TNTensorPool, key], Return[$TNTensorPool[key]]];
  record = Import[$TNLibraryRoot <> "/" <> key <> ".wxf", "WXF"];
  tnAssert[AssociationQ[record] && record["SourceID"] === l9SourceID && record["Hash"] === key && record["Dimensions"] === shape && Dimensions[record["Data"]] === shape && l9Key[record["Data"]] === key && tnExact[record["Data"]], "shared local tensor identity"];
  data = record["Data"]; AssociateTo[$TNTensorPool, key -> data]; data
];
tnResolveData[data_] := data;
tnPackNetworks[networks_] := Map[<|"Data" -> tnTensorReference[#["Data"]], "Labels" -> #["Labels"]|> &, networks, {2}];
tnShardFamily[representations_] := Module[{familyID, family},
  If[MissingQ[$TNShardPlan], $TNShardPlan = Import[DirectoryName[$TNBackendRoot] <> "/largeN-level10-fusion-production-20261124-v7/family-plan.json", "RawJSON"]];
  tnAssert[TrueQ[$TNShardPlan["Passed"]] && $TNShardPlan["SourceID"] === l9SourceID && $TNShardPlan["BackendID"] === "1ccc41d0f6a54bcb9967903e9192b622c35beb7411f7f060f8b66b9a96786d51", "packed prefix plan identity"];
  familyID = l9Key[representations];
  If[!KeyExistsQ[$TNShardPlan["Families"], familyID], Return[Missing["NoShards"]]];
  family = $TNShardPlan["Families"][familyID];
  If[!AllTrue[Range[family["TotalParts"]], FileExistsQ[DirectoryName[$TNBackendRoot] <> "/largeN-level10-fusion-production-20261124-v7/family-parts/" <> familyID <> "/p" <> IntegerString[#, 10, 5] <> ".wxf"] &], Return[Missing["IncompleteShards"]]];
  family
];
tnPackShardFamily[family_] := Module[{networks = {}, record, path, partIndex},
  Do[
    path = DirectoryName[$TNBackendRoot] <> "/largeN-level10-fusion-production-20261124-v7/family-parts/" <> family["ID"] <> "/p" <> IntegerString[partIndex, 10, 5] <> ".wxf";
    record = Import[path, "WXF"];
    tnAssert[AssociationQ[record] && record["SourceID"] === l9SourceID && record["BackendID"] === $TNShardPlan["BackendID"] && record["Representations"] === family["Representations"] && record["PartIndex"] === partIndex && record["Prefix"] === family["Prefixes"][[partIndex]] && record["Hash"] === l9Key[record["Value"]] && tnExact[record["Value"]], "packed prefix identity"];
    networks = Join[networks, tnPackNetworks[record["Value"]]],
    {partIndex, family["TotalParts"]}];
  tnAssert[Length[networks] === family["Channels"], "packed complete native channels"]; networks
];

SetAttributes[tnCached, HoldRest];
tnCached[category_, specification_, build_] := Module[{key, directory, path, record, value, legacy, legacyKey, legacyPath},
  key = l9Key[{$TNBackendID, category, specification}];
  If[KeyExistsQ[$TNCache, key], Return[$TNCache[key]]];
  directory = $TNBackendRoot <> "/cache/" <> category;
  If[!DirectoryQ[directory], Quiet[CreateDirectory[directory, CreateIntermediateDirectories -> True]]];
  path = directory <> "/" <> key <> ".wxf";
  If[!FileExistsQ[path] && (MemberQ[{"family", "family-rows", "local", "native-cg", "native-three", "representation-product"}, category] || (TrueQ[$TNLegacyNumericReuse] && MemberQ[{"overlap", "overlap-row", "crossing", "crossing-overlap-row", "coefficient", "coefficient-row", "gram-coefficients"}, category])),
    Do[
      If[category === "family" && legacy[[2]] =!= "391c00be8bcd959c6bdfac7310c95f000bbdb134fe5cef3445cc432d32ec1b88" && !MissingQ[tnShardFamily[specification]], Break[]];
      legacyKey = l9Key[{legacy[[2]], category, specification}];
      legacyPath = legacy[[1]] <> "/cache/" <> category <> "/" <> legacyKey <> ".wxf";
      If[FileExistsQ[legacyPath],
        record = Import[legacyPath, "WXF"];
        tnAssert[AssociationQ[record] && record["SourceID"] === l9SourceID && record["BackendID"] === legacy[[2]] && record["Specification"] === specification && record["Hash"] === l9Key[record["Value"]] && tnExact[record["Value"]], "verified compatible legacy cache"];
        If[MemberQ[{"family", "family-rows"}, category], record = Join[record, <|"Value" -> tnPackNetworks[record["Value"]]|>]; record = Join[record, <|"Hash" -> l9Key[record["Value"]]|>]];
        record = Join[record, <|"BackendID" -> $TNBackendID, "MigratedFromBackendID" -> legacy[[2]]|>];
        tnAssert[StringQ[l9Atomic[path, record, "WXF"]], "compatible cache import"];
        Break[]
      ],
      {legacy, $TNLegacyCacheRoots}]
  ];
  If[FileExistsQ[path],
    record = Import[path, "WXF"];
    tnAssert[AssociationQ[record] && record["SourceID"] === l9SourceID && record["BackendID"] === $TNBackendID && record["Specification"] === specification && record["Hash"] === l9Key[record["Value"]], "fusion cache identity and hash"];
    If[MemberQ[{"family", "family-rows"}, category] && !FreeQ[record["Value"], _SparseArray],
      value = tnPackNetworks[record["Value"]];
      record = Join[record, <|"Value" -> value, "Hash" -> l9Key[value]|>];
      tnAssert[StringQ[l9Atomic[path, record, "WXF"]], "packed cache upgrade"]
    ];
    value = record["Value"],
    $TNProgress[<|"Phase" -> category, "Key" -> key|>];
    value = build;
    tnAssert[tnExact[value], "exact fusion cache value"];
    record = <|"SourceID" -> l9SourceID, "BackendID" -> $TNBackendID, "Specification" -> specification, "Value" -> value, "Hash" -> l9Key[value]|>;
    tnAssert[StringQ[l9Atomic[path, record, "WXF"]], "fusion cache commit"]
  ];
  AssociateTo[$TNCache, key -> value];
  value
];

tnLocalTensor[polys_, group_, localReps_, heads_] := Module[
  {dims, normalized, standardHeads, variables, offsets, rules, coefficients, selected, exponents},
  dims = GroupMath`DimR[group, #] & /@ localReps;
  standardHeads = ToExpression[FromCharacterCode[#]] & /@ Range[97, 96 + Length[heads]];
  normalized = polys /. Thread[heads -> standardHeads];
  tnCached["local", {group, localReps, normalized},
    variables = Flatten[MapThread[Array, {standardHeads, dims}]];
    offsets = Prepend[Most[Accumulate[dims]], 0];
    rules = Flatten[Table[
      coefficients = CoefficientRules[normalized[[k]], variables];
      Table[
        exponents = First[r]; selected = Flatten[Position[exponents, 1]];
        tnAssert[Total[exponents] == Length[dims] && Length[selected] == Length[dims], "local multilinearity"];
        tnAssert[And @@ Table[offsets[[j]] < selected[[j]] <= offsets[[j]] + dims[[j]], {j, Length[dims]}], "local field order"];
        Prepend[selected - offsets, k] -> Last[r],
        {r, coefficients}],
      {k, Length[normalized]}], 1];
    SparseArray[rules, Prepend[dims, Length[normalized]]]
  ]
];

tnNativeCG[group_, representations_, options___] := tnCached["native-cg", {group, representations, {options}},
  GroupMath`Private`IrrepInProductOLD[group, representations, options]];
tnNativeThree[group_, representations_, conjugations_] := tnCached["native-three", {group, representations, conjugations},
  GroupMath`Private`Invariants3Mod[group, representations, conjugations]];
tnNativeReduce[group_, representations_] := tnCached["representation-product", {group, representations},
  GroupMath`ReduceRepProduct[group, representations]];

tnInstallCapture[] := Module[{source, oldBase, newBase, oldRecursion, newRecursion},
  If[TrueQ[$TNCaptureInstalled], Return[Null]];
  source = Import[parallelRoot <> "/branch-invariants.wl", "Text"];
  oldBase = "aux2=otherStuff[[1]];\nDo[\naux2=Flatten[Expand[otherStuff[[i1]] /.aux2],1];\n,{i1,2,Length[otherStuff]}];\n\naux2=Flatten[Expand[aux1/.aux2]];\nAppendTo[result,aux2];";
  newBase = "AppendTo[Global`tnCaptured, <|\"Path\" -> Global`tnPath, \"FinalReps\" -> reps, \"Group\" -> cm, \"FinalPolys\" -> aux1|>];";
  oldRecursion = "InvariantsAux[Append[otherStuff,aux2],cm,Prepend[reps[[3;;-1]],aux1[[i1]]],Prepend[conjs[[3;;-1]],True]];";
  newRecursion = "Block[{Global`tnPath = Append[Global`tnPath, <|\"InputReps\" -> reps[[1;;2]], \"OutputRep\" -> aux1[[i1]], \"Rules\" -> aux2, \"Group\" -> cm|>]}, " <> oldRecursion <> "];";
  tnAssert[StringCount[source, oldBase] == 1 && StringCount[source, oldRecursion] == 1, "frozen fusion builder structure"];
  tnAssert[StringCount[source, "IrrepInProductOLD["] == 1 && StringCount[source, "aux1=Invariants3Mod[cm,reps,conjs];"] == 1, "native local builder cache hooks"];
  ToExpression[StringReplace[source, {oldBase -> newBase, oldRecursion -> newRecursion, "bfssBranchInvariants" -> "tnNativeFusionCapture",
    "IrrepInProductOLD[" -> "Global`tnNativeCG[", "aux1=Invariants3Mod[cm,reps,conjs];" -> "aux1=Global`tnNativeThree[cm,reps,conjs];",
    "ReduceRepProduct[" -> "Global`tnNativeReduce["}]];
  $TNCaptureInstalled = True
];

tnBuildPrefix[representations_, branchPrefix_] := Module[
  {capture, path, combinations, networks = {}, nodes, legs, step, data, out, heads, depth, choices, final, counts},
  tnInstallCapture[];
  Global`tnCaptured = {};
  Block[{$BFSSBranchPrefix = branchPrefix, Global`tnPath = {}},
    GroupMath`Private`tnNativeFusionCapture[GroupMath`SO9, representations, GroupMath`TensorForm -> False, GroupMath`NormalizeAndSymmetrize -> False]];
  Do[
    path = capture["Path"]; depth = Length[path];
    counts = Join[Length[#["Rules"]] & /@ path, {Length[capture["FinalPolys"]]}];
    combinations = Tuples[Range /@ counts];
    Do[
      nodes = {}; legs = Table["p" <> ToString[i], {i, Length[representations]}];
      Do[
        step = path[[k]];
        heads = ToExpression[FromCharacterCode[#]] & /@ {96 + k, 97 + k};
        data = tnLocalTensor[Last /@ step["Rules"][[choices[[k]]]], step["Group"], step["InputReps"], heads];
        tnAssert[First[Dimensions[data]] == GroupMath`DimR[step["Group"], step["OutputRep"]], "fusion output dimension"];
        out = "z" <> ToString[k];
        AppendTo[nodes, <|"Data" -> data, "Labels" -> Join[{out}, Take[legs, 2]]|>];
        legs = Prepend[Drop[legs, 2], out],
        {k, depth}];
      heads = ToExpression[FromCharacterCode[#]] & /@ Range[97 + depth, 99 + depth];
      final = {capture["FinalPolys"][[Last[choices]]]};
      data = tnLocalTensor[final, capture["Group"], capture["FinalReps"], heads];
      AppendTo[nodes, <|"Data" -> data[[1]], "Labels" -> legs|>];
      AppendTo[networks, nodes],
      {choices, combinations}],
    {capture, Global`tnCaptured}];
  networks
];

tnCanonicalFamily[representations_] := tnCached["family", representations,
  Module[{prefixes, networks, tensor, count, shard},
    If[representations === {}, Return[{{<|"Data" -> 1, "Labels" -> {}|>}}]];
    count = Total[Cases[GroupMath`ReduceRepProduct[GroupMath`SO9, representations], {{0, 0, 0, 0}, n_} :> n]];
    If[count == 0, Return[{}]];
    shard = tnShardFamily[representations];
    If[!MissingQ[shard], networks = tnPackShardFamily[shard],
    If[Length[representations] <= 3,
      tensor = First[GroupMath`Invariants[GroupMath`SO9, representations, GroupMath`TensorForm -> True, GroupMath`NormalizeAndSymmetrize -> False]];
      networks = Table[{<|"Data" -> tensor[[k]], "Labels" -> Table["p" <> ToString[i], {i, Length[representations]}]|>}, {k, Length[tensor]}],
      prefixes = paths[representations, Length[representations] - 3];
      networks = Flatten[tnPackNetworks[tnBuildPrefix[representations, #]] & /@ prefixes, 1]
    ]];
    tnAssert[Length[networks] == count, "complete native channel count"];
    tnPackNetworks[networks]
  ]
];

tnFamily[representations_] := Module[{order, networks, mapping},
  order = Ordering[Table[{-GroupMath`DimR[GroupMath`SO9, representations[[i]]], representations[[i]], False, i}, {i, Length[representations]}]];
  networks = tnCanonicalFamily[representations[[order]]];
  mapping = Thread[Table["p" <> ToString[i], {i, Length[order]}] -> ("p" <> ToString[#] & /@ order)];
  tnPackNetworks[Map[<|"Data" -> #["Data"], "Labels" -> (#["Labels"] /. mapping)|> &, networks, {2}]]
];

tnFamilyRows[representations_, rows_List] := tnCached["family-rows", {representations, rows}, Module[
  {order, sorted, mapping, legacyRoot, plan, familyID, family, networks, record, path, rowIndex},
  order = Ordering[Table[{-GroupMath`DimR[GroupMath`SO9, representations[[i]]], representations[[i]], False, i}, {i, Length[representations]}]];
  sorted = representations[[order]];
  legacyRoot = DirectoryName[$TNBackendRoot] <> "/largeN-level10-fusion-production-20261124-v7";
  plan = Import[legacyRoot <> "/family-plan.json", "RawJSON"]; familyID = l9Key[sorted];
  tnAssert[TrueQ[plan["Passed"]] && plan["SourceID"] === l9SourceID && plan["BackendID"] === "1ccc41d0f6a54bcb9967903e9192b622c35beb7411f7f060f8b66b9a96786d51", "validated selected prefix plan"];
  If[!KeyExistsQ[plan["Families"], familyID], Return[tnFamily[representations][[rows]]]];
  family = plan["Families"][familyID];
  If[family["Channels"] =!= family["TotalParts"], Return[tnFamily[representations][[rows]]]];
  tnAssert[family["Representations"] === sorted && AllTrue[rows, IntegerQ[#] && 1 <= # <= family["Channels"] &], "selected native channel indices"];
  If[!AllTrue[rows, FileExistsQ[legacyRoot <> "/family-parts/" <> familyID <> "/p" <> IntegerString[#, 10, 5] <> ".wxf"] &], Return[tnFamily[representations][[rows]]]];
  networks = Table[
    path = legacyRoot <> "/family-parts/" <> familyID <> "/p" <> IntegerString[rowIndex, 10, 5] <> ".wxf";
    record = Import[path, "WXF"];
    tnAssert[AssociationQ[record] && record["SourceID"] === l9SourceID && record["BackendID"] === plan["BackendID"] && record["FamilyID"] === familyID && record["Representations"] === sorted && record["PartIndex"] === rowIndex && record["Prefix"] === family["Prefixes"][[rowIndex]] && record["Hash"] === l9Key[record["Value"]] && Length[record["Value"]] === 1 && tnExact[record["Value"]], "selected native prefix identity"];
    First[record["Value"]],
    {rowIndex, rows}];
  mapping = Thread[Table["p" <> ToString[i], {i, Length[order]}] -> ("p" <> ToString[#] & /@ order)];
  tnPackNetworks[Map[<|"Data" -> #["Data"], "Labels" -> (#["Labels"] /. mapping)|> &, networks, {2}]]
]];

tnBasis[word_] := tnFamily[BFSSGroundStateBootstrap`Private`fieldRep /@ word];
tnCG[word_, representation_] := tnFamily[Prepend[BFSSGroundStateBootstrap`Private`fieldRep /@ word, representation]];

(* Stable native sorting removes interleavings of inequivalent representations.
   Source channel order is unchanged; ranks within each representation determine
   the local insertion. Physical signs and moment-word labels remain outside. *)
tnWordCounts[word_] := {Count[word, "Psi"], Length[word] - Count[word, "Psi"]};
tnStandardWord[word_] := Join[ConstantArray["Psi", Count[word, "Psi"]], ConstantArray["X", Length[word] - Count[word, "Psi"]]];
tnWordOrder[word_] := Ordering[MapIndexed[{If[#1 === "Psi", 0, 1], First[#2]} &, word]];
tnCrossingKey[word_, permutation_] := {tnWordCounts[word], Ordering[tnWordOrder[word]][[permutation[[tnWordOrder[word[[permutation]]]]]]]};
tnCoefficientKey[word_, position_, replacement_, localTensor_, requestedRows_] := {
  tnWordCounts[word], tnWordCounts[Take[word, position - 1]], word[[position]], replacement, localTensor, requestedRows
};

tnPriorCoefficient[word_, position_, replacement_, localTensor_, requestedRows_] := Module[{specification, key, path, record},
  If[!TrueQ[$TNLegacyNumericReuse], Return[Missing["Absent"]]];
  specification = {l9RepWord[word], position, word[[position]], replacement, localTensor, requestedRows};
  key = l9Key[{"8d55a5cd2cb9946f4ba2b33c6fb184cd5c6fb217e0d4bc3e4f818a43f763947b", "coefficient", specification}];
  path = DirectoryName[$TNBackendRoot] <> "/largeN-level10-fusion-production-20261124-v9/cache/coefficient/" <> key <> ".wxf";
  If[!FileExistsQ[path], Return[Missing["Absent"]]];
  record = Import[path, "WXF"];
  tnAssert[AssociationQ[record] && record["SourceID"] === l9SourceID && record["BackendID"] === "8d55a5cd2cb9946f4ba2b33c6fb184cd5c6fb217e0d4bc3e4f818a43f763947b" && record["Specification"] === specification && record["Hash"] === l9Key[record["Value"]] && MatrixQ[record["Value"], NumericQ] && tnExact[record["Value"]], "prior physical-word coefficient identity"];
  record["Value"]
];

tnInstance[network_, external_, namespace_, conjugate_: False] := Map[
  <|"Data" -> If[TrueQ[conjugate], Conjugate[tnResolveData[#["Data"]]], tnResolveData[#["Data"]]],
    "Labels" -> (If[StringStartsQ[#, "p"], external[[ToExpression[StringDrop[#, 1]]]], namespace <> #] & /@ #["Labels"])|> &,
  network
];

tnSliceNodes[nodes_, label_, index_] := Map[
  Function[node, Module[{position, selector},
    position = FirstPosition[node["Labels"], label];
    If[MissingQ[position], node,
      selector = ConstantArray[All, Length[node["Labels"]]];
      selector[[First[position]]] = index;
      <|"Data" -> Part[node["Data"], Sequence @@ selector], "Labels" -> Delete[node["Labels"], position]|>
    ]
  ]], nodes
];

tnTraceLoops[node_] := Module[{data = node["Data"], labels = node["Labels"], repeated, positions, free, shape, order, matrix, diagonal},
  While[Length[DeleteDuplicates[labels]] < Length[labels],
    repeated = First[Select[Keys[Counts[labels]], Count[labels, #] == 2 &]];
    positions = Flatten[Position[labels, repeated]];
    shape = Dimensions[data];
    tnAssert[Length[positions] == 2 && shape[[First[positions]]] == shape[[Last[positions]]], "self trace dimensions"];
    free = Complement[Range[Length[labels]], positions];
    order = Join[free, positions];
    matrix = ArrayReshape[BFSSGroundStateBootstrap`Private`permuteTensorAxes[data, order], {Times @@ shape[[free]], shape[[First[positions]]]^2}];
    diagonal = ArrayReshape[IdentityMatrix[shape[[First[positions]]], SparseArray], {shape[[First[positions]]]^2, 1}];
    data = matrix . diagonal;
    labels = labels[[free]];
    data = If[labels === {}, data[[1, 1]], ArrayReshape[data, shape[[free]]]]
  ];
  <|"Data" -> data, "Labels" -> labels|>
];

tnIdentityFactor[node_] := Module[{shape, sparse, values, positions},
  If[Length[node["Labels"]] =!= 2, Return[Missing["NotIdentity"]]];
  shape = Dimensions[node["Data"]];
  If[shape[[1]] =!= shape[[2]], Return[Missing["NotIdentity"]]];
  sparse = SparseArray[node["Data"]];
  values = sparse["NonzeroValues"]; positions = sparse["NonzeroPositions"];
  If[Length[values] == First[shape] && AllTrue[positions, #[[1]] === #[[2]] &] && SameQ @@ values,
    First[values], Missing["NotIdentity"]]
];

tnLabelDimensions[node_, labels_] := Dimensions[node["Data"]][[Flatten[FirstPosition[node["Labels"], #] & /@ labels]]];

tnContract[originalNodes_] := Module[
  {nodes = originalNodes, dims = <||>, labels, shape, pairs, aFree, bFree, common, candidates, chosen,
   a, b, aLabels, bLabels, aOrder, bOrder, aMatrix, bMatrix, product, newLabels, scalar = 1,
   scalarNodes, item, incidence, sliceLabel, identityFactors, identityPosition, identityLabels, freeADimensions, freeBDimensions, commonDimensions, pairA, pairB, i, j, pair, unitLabel},
  Do[
    labels = item["Labels"]; shape = Dimensions[item["Data"]];
    tnAssert[Length[labels] == Length[shape], "network rank"];
    If[labels =!= {} && Head[item["Data"]] === SparseArray && Length[item["Data"]["NonzeroValues"]] == 0, Return[0]];
    Do[
      If[KeyExistsQ[dims, labels[[j]]], tnAssert[dims[labels[[j]]] == shape[[j]], "network bond dimension"], AssociateTo[dims, labels[[j]] -> shape[[j]]]],
      {j, Length[labels]}],
    {item, nodes}];
  incidence = Counts[Flatten[Lookup[nodes, "Labels"]]];
  tnAssert[AllTrue[Values[incidence], # == 2 &], "closed network incidence"];
  Do[While[AnyTrue[nodes, MemberQ[#["Labels"], unitLabel] &], nodes = tnSliceNodes[nodes, unitLabel, 1]], {unitLabel, Keys[Select[dims, # === 1 &]]}];
  While[Length[nodes] > 0,
    nodes = tnTraceLoops /@ nodes;
    If[AnyTrue[nodes, Head[#["Data"]] === SparseArray && Length[#["Data"]["NonzeroValues"]] == 0 &], Return[0]];
    scalarNodes = Select[nodes, #["Labels"] === {} &];
    If[scalarNodes =!= {}, scalar = scalar (Times @@ Lookup[scalarNodes, "Data"])];
    If[TrueQ[scalar == 0], Return[0]];
    nodes = Select[nodes, #["Labels"] =!= {} &];
    If[Length[nodes] == 0, Break[]];
    identityFactors = tnIdentityFactor /@ nodes;
    identityPosition = FirstPosition[identityFactors, _?NumericQ];
    If[!MissingQ[identityPosition],
      identityPosition = First[identityPosition];
      scalar *= identityFactors[[identityPosition]];
      identityLabels = nodes[[identityPosition, "Labels"]];
      nodes = Delete[nodes, identityPosition];
      nodes = Map[<|"Data" -> #["Data"], "Labels" -> (#["Labels"] /. Last[identityLabels] -> First[identityLabels])|> &, nodes];
      Continue[]
    ];
    pairs = Subsets[Range[Length[nodes]], {2}];
    candidates = Table[
      aLabels = nodes[[pair[[1]]]]["Labels"]; bLabels = nodes[[pair[[2]]]]["Labels"];
      common = Intersection[aLabels, bLabels];
      If[common === {}, Nothing,
        pairA = nodes[[pair[[1]]]]; pairB = nodes[[pair[[2]]]];
        freeADimensions = tnLabelDimensions[pairA, Complement[aLabels, common]];
        freeBDimensions = tnLabelDimensions[pairB, Complement[bLabels, common]];
        commonDimensions = tnLabelDimensions[pairA, common];
        {pair, Times @@ Join[freeADimensions, freeBDimensions], (Times @@ Join[freeADimensions, freeBDimensions]) (Times @@ commonDimensions)}],
      {pair, pairs}];
    tnAssert[candidates =!= {}, "closed graph has a contraction"];
    chosen = First[SortBy[candidates, {#[[2]], #[[3]]} &]];
    a = nodes[[chosen[[1, 1]]]]; b = nodes[[chosen[[1, 2]]]];
    aLabels = a["Labels"]; bLabels = b["Labels"];
    common = Intersection[aLabels, bLabels];
    commonDimensions = tnLabelDimensions[a, common];
    tnAssert[commonDimensions === tnLabelDimensions[b, common], "current contraction bond dimensions"];
    If[chosen[[2]] > $TNIntermediateLimit,
      sliceLabel = common[[First[Ordering[commonDimensions, -1]]]];
      Return[Together[scalar Total[Table[tnContract[tnSliceNodes[nodes, sliceLabel, i]], {i, First[tnLabelDimensions[a, {sliceLabel}]]}]]]]
    ];
    aFree = Select[aLabels, !MemberQ[common, #] &];
    bFree = Select[bLabels, !MemberQ[common, #] &];
    freeADimensions = tnLabelDimensions[a, aFree];
    freeBDimensions = tnLabelDimensions[b, bFree];
    aOrder = Flatten[FirstPosition[aLabels, #] & /@ Join[aFree, common]];
    bOrder = Flatten[FirstPosition[bLabels, #] & /@ Join[common, bFree]];
    aMatrix = ArrayReshape[BFSSGroundStateBootstrap`Private`permuteTensorAxes[a["Data"], aOrder], {Times @@ freeADimensions, Times @@ commonDimensions}];
    bMatrix = ArrayReshape[BFSSGroundStateBootstrap`Private`permuteTensorAxes[b["Data"], bOrder], {Times @@ commonDimensions, Times @@ freeBDimensions}];
    (* Canonicalize exact stored zeros after sparse multiplication. *)
    product = SparseArray[SparseArray[aMatrix] . SparseArray[bMatrix]];
    If[Head[product] === SparseArray && Length[product["NonzeroValues"]] == 0, Return[0]];
    newLabels = Join[aFree, bFree];
    product = If[newLabels === {}, product[[1, 1]], ArrayReshape[product, Join[freeADimensions, freeBDimensions]]];
    nodes = Delete[nodes, List /@ Sort[chosen[[1]], Greater]];
    AppendTo[nodes, <|"Data" -> product, "Labels" -> newLabels|>]
  ];
  tnAssert[NumericQ[scalar] && tnExact[scalar], "exact numeric closed contraction"];
  Together[scalar]
];

tnOverlap[left_, right_, permutation_] := tnInvariantContract[Join[
  tnInstance[left, Table["x" <> ToString[i], {i, Length[permutation]}], "A"],
  tnInstance[right, "x" <> ToString[#] & /@ permutation, "B", True]
]];

tnMetric[word_] := tnCached["overlap", tnWordCounts[word], Module[{basis, size, matrix, value, row, i, j},
  basis = tnBasis[tnStandardWord[word]]; size = Length[basis]; matrix = ConstantArray[0, {size, size}];
  Do[
    $TNProgress[<|"Phase" -> "basis-overlap", "Row" -> i, "TotalRows" -> size|>];
    row = tnCached["overlap-row", {tnWordCounts[word], i}, Table[tnOverlap[basis[[i]], basis[[j]], Range[Length[word]]], {j, i, size}]];
    Do[value = row[[j - i + 1]]; matrix[[i, j]] = value; matrix[[j, i]] = Conjugate[value], {j, i, size}],
    {i, size}];
  Together[matrix]
]];

tnCrossing[word_, permutation_] := tnCached["crossing", tnCrossingKey[word, permutation], Module[{source, target, overlap, metric, standardWord, canonicalPermutation, i, j},
  standardWord = tnStandardWord[word]; canonicalPermutation = Last[tnCrossingKey[word, permutation]];
  source = tnBasis[standardWord]; target = source;
  If[canonicalPermutation === Range[Length[word]], Return[IdentityMatrix[Length[source]]]];
  metric = tnMetric[standardWord];
  overlap = Table[
    $TNProgress[<|"Phase" -> "crossing", "Row" -> i, "TotalRows" -> Length[source]|>];
    tnCached["crossing-overlap-row", {tnWordCounts[word], canonicalPermutation, i}, Table[tnOverlap[source[[i]], target[[j]], canonicalPermutation], {j, Length[target]}]],
    {i, Length[source]}];
  Together[Transpose[LinearSolve[Transpose[metric], Transpose[overlap]]]]
]];

(* This helper is only for closed SO(9) intertwiner networks built by the Ward, overlap,
   Gram and cyclicity coefficient code. Every bond is an irreducible representation and every
   node is an intertwiner. Cutting one bond gives a commuting endomorphism;
   its trace is dimension times any one diagonal entry. Generic tnContract
   remains unchanged and must be used for arbitrary tensor networks. *)
$TNInvariantOriginalBudget = 1/20;
tnInvariantContract[originalNodes_] := Catch[Module[
  {value, dims=<||>, counts, labels, shape, candidates, pair},
  If[$TNInvariantOriginalBudget>0,
    value=TimeConstrained[tnContract[originalNodes],$TNInvariantOriginalBudget,Missing["InvariantProbeBudget"]];
    If[!MissingQ[value],Return[value]]
  ];
  Do[
    labels=node["Labels"];shape=Dimensions[node["Data"]];
    Do[AssociateTo[dims,labels[[i]]->shape[[i]]],{i,Length[labels]}],
    {node,originalNodes}];
  counts=Counts[Flatten[Lookup[originalNodes,"Labels"]]];
  tnAssert[AllTrue[Values[counts],#===2&],"closed invariant network incidence"];
  candidates=SortBy[Select[Normal[dims],Last[#]>1&],{-Last[#],First[#]}&];
  If[candidates==={},Return[tnContract[originalNodes]]];
  Do[
    value=TimeConstrained[Last[pair] tnContract[tnSliceNodes[originalNodes,First[pair],1]],1/2,Missing["InvariantProbeBudget"]];
    If[!MissingQ[value],tnAssert[NumericQ[value]&&tnExact[value],"exact invariant trace"];Throw[value,tnInvariantWinner]],
    {pair,Take[candidates,UpTo[4]]}];
  Do[
    value=TimeConstrained[Last[pair] tnContract[tnSliceNodes[originalNodes,First[pair],1]],2,Missing["InvariantProbeBudget"]];
    If[!MissingQ[value],tnAssert[NumericQ[value]&&tnExact[value],"exact invariant trace retry"];Throw[value,tnInvariantWinner]],
    {pair,Take[candidates,UpTo[8]]}];
  pair=First[candidates];
  Last[pair] tnContract[tnSliceNodes[originalNodes,First[pair],1]]
],tnInvariantWinner];

tnCoefficient[word_, position_, replacement_, localTensor_] := tnCoefficientRows[word, position, replacement, localTensor, All];

tnCoefficientRows[word_, position_, replacement_, localTensor_, requestedRows_] := tnCached["coefficient", tnCoefficientKey[word, position, replacement, localTensor, requestedRows], tnCoefficientUncached[word, position, replacement, localTensor, requestedRows]];
tnCoefficientUncached[word_, position_, replacement_, localTensor_, requestedRows_] := Module[
  {source, outputWord, target, metric, local, sourceLabels, targetLabels, localLabels, replacementDims, selectedRows, sourcePosition, i, j, prior},
  prior = tnPriorCoefficient[word, position, replacement, localTensor, requestedRows];
  If[!MissingQ[prior], Return[prior]];
  If[requestedRows === All,
    source = tnCG[l9RepWord[word], {0, 0, 0, 1}]; selectedRows = Range[Length[source]],
    selectedRows = requestedRows; source = tnFamilyRows[Prepend[BFSSGroundStateBootstrap`Private`fieldRep /@ l9RepWord[word], {0, 0, 0, 1}], selectedRows]
  ];
  outputWord = Join[Take[word, position - 1], replacement, Drop[word, position]];
  target = tnBasis[l9RepWord[outputWord]];
  metric = KroneckerProduct[BFSSGroundStateBootstrap`Private`inverseInvariantMetricCached["Psi"], BFSSGroundStateBootstrap`Private`inverseInvariantMetricCached[word[[position]]]];
  replacementDims = GroupMath`DimR[GroupMath`SO9, BFSSGroundStateBootstrap`Private`fieldRep[#]] & /@ replacement;
  local = ArrayReshape[metric . ArrayReshape[localTensor, {Length[metric], Times @@ replacementDims}], Join[{16, If[word[[position]] === "Psi", 16, 9]}, replacementDims]];
  sourceLabels = Prepend[Table["old" <> ToString[i], {i, Length[word]}], "supercharge"];
  targetLabels = Join[Take[Rest[sourceLabels], position - 1], Table["new" <> ToString[i], {i, Length[replacement]}], Drop[Rest[sourceLabels], position]];
  localLabels = Join[{"supercharge", "old" <> ToString[position]}, Table["new" <> ToString[i], {i, Length[replacement]}]];
  Table[
    i = selectedRows[[sourcePosition]];
    $TNProgress[<|"Phase" -> "ward-coefficient", "Row" -> i, "TotalRows" -> Length[source]|>];
    Table[tnInvariantContract[Join[tnInstance[source[[sourcePosition]], sourceLabels, "S"], tnInstance[target[[j]], targetLabels, "T"], {<|"Data" -> local, "Labels" -> localLabels|>}]], {j, Length[target]}],
    {sourcePosition, Length[selectedRows]}]
];

tnSharedWardRows[word_, rows_] := Module[{total, old, sign, replacement, localTensor, outputWord, coefficients, terms},
  total = ConstantArray[0, Length[rows]];
  Do[
    old = word[[position]];
    sign = (-1)^Count[Take[word, position - 1], "Psi"];
    terms = l9SharedTerms[old];
    Do[
      {replacement, localTensor} = term;
      outputWord = Join[Take[word, position - 1], replacement, Drop[word, position]];
      If[l9RepMultiplicity[l9RepWord[outputWord]] > 0,
        coefficients = tnCoefficientRows[word, position, replacement, localTensor, rows];
        total += sign coefficients . BFSSGroundStateBootstrap`Private`momentVector[outputWord]],
      {term, terms}],
    {position, Length[word]}];
  Thread[Together[total] == 0]
];

tnGramCoefficients[left_, right_] := tnCached["gram-coefficients", {tnWordCounts[left["Word"]], tnWordCounts[right["Word"]], left["Irrep"], left["Occurrence"], right["Occurrence"]}, Module[
  {wordL, wordR, representation, leftBasis, rightBasis, basis, combined, labelsL, labelsR, leftInput, metrics, coefficients, nL, i, b},
  representation = left["Irrep"];
  If[representation =!= right["Irrep"], Return[0]];
  wordL = tnStandardWord[left["Word"]]; wordR = tnStandardWord[right["Word"]]; nL = Length[wordL];
  combined = Join[Reverse[wordL], wordR];
  leftBasis = tnCG[wordL, representation][[left["Occurrence"]]];
  rightBasis = tnCG[wordR, representation][[right["Occurrence"]]];
  labelsL = Table["left" <> ToString[i], {i, nL}];
  labelsR = Table["right" <> ToString[i], {i, Length[wordR]}];
  leftInput = Table["dual" <> ToString[i], {i, nL}];
  metrics = Table[<|"Data" -> BFSSGroundStateBootstrap`Private`invariantMetric[wordL[[i]]], "Labels" -> {labelsL[[i]], leftInput[[i]]}|>, {i, nL}];
  basis = tnBasis[combined];
  coefficients = Table[tnInvariantContract[Join[
    tnInstance[leftBasis, Prepend[leftInput, "irrep"], "L", True],
    tnInstance[rightBasis, Prepend[labelsR, "irrep"], "R"],
    tnInstance[b, Join[Reverse[labelsL], labelsR], "O"], metrics]], {b, basis}];
  Together[coefficients]
]];

tnPositivity[left_, right_] := If[left["Irrep"] =!= right["Irrep"], 0,
  Together[(-1)^Count[left["Word"], "P"] tnGramCoefficients[left, right] . BFSSGroundStateBootstrap`Private`momentVector[Join[Reverse[left["Word"]], right["Word"]]]]
];

tnLastPairMap[base_, pair_] := tnCached["last-pair", {l9RepWord[base], l9RepWord[pair]}, Module[
  {source, target, labels, pairLabels, metric, overlap, coefficients},
  source = tnBasis[Join[base, pair]]; target = tnBasis[base];
  labels = Table["base" <> ToString[i], {i, Length[base]}]; pairLabels = {"pair1", "pair2"};
  metric = BFSSGroundStateBootstrap`Private`inverseInvariantMetricCached[If[First[pair] === "Psi", "Psi", "X"]];
  overlap = Table[tnInvariantContract[Join[tnInstance[s, Join[labels, pairLabels], "S"], tnInstance[t, labels, "T", True], {<|"Data" -> metric, "Labels" -> pairLabels|>}]], {s, source}, {t, target}];
  coefficients = Transpose[LinearSolve[Transpose[tnMetric[base]], Transpose[overlap]]];
  Transpose[Together[coefficients]]
]];

tnCyclicCorrection[word_] := Module[
  {n = Length[word], permutation, rotated, metric, total, bracket, coefficient, type, leftWord, rightWord, leftBasis, rightBasis,
   outputBasis, labels, leftLabels, rightLabels, overlap, sign, leftMoments, rightMoments},
  permutation = Join[Range[2, n], {1}]; rotated = word[[permutation]];
  outputBasis = tnBasis[rotated]; total = ConstantArray[0, Length[outputBasis]];
  labels = Table["p" <> ToString[i], {i, n}];
  Do[
    bracket = BFSSGroundStateBootstrap`Private`canonicalBracket[First[word], word[[j]]];
    coefficient = First[bracket]; type = Last[bracket];
    If[coefficient == 0, Continue[]];
    leftWord = Take[word, {2, j - 1}]; rightWord = If[j < n, Take[word, {j + 1, n}], {}];
    If[BFSSGroundStateBootstrap`BFSSInvariantMultiplicity[leftWord] == 0 || BFSSGroundStateBootstrap`BFSSInvariantMultiplicity[rightWord] == 0, Continue[]];
    metric = BFSSGroundStateBootstrap`Private`invariantMetric[type];
    leftBasis = tnBasis[leftWord]; rightBasis = tnBasis[rightWord];
    leftLabels = Take[labels, {2, j - 1}]; rightLabels = If[j < n, Take[labels, {j + 1, n}], {}];
    leftMoments = BFSSGroundStateBootstrap`Private`momentVector[leftWord]; rightMoments = BFSSGroundStateBootstrap`Private`momentVector[rightWord];
    sign = (-1)^(BFSSGroundStateBootstrap`Private`fermionParity[First[word]] Count[leftWord, "Psi"]);
    Do[
      overlap = Table[tnInvariantContract[Join[
        {<|"Data" -> metric, "Labels" -> labels[[{1, j}]]|>},
        tnInstance[leftBasis[[a]], leftLabels, "L"], tnInstance[rightBasis[[b]], rightLabels, "R"],
        tnInstance[target, labels[[permutation]], "T", True]]], {target, outputBasis}];
      total += coefficient sign leftMoments[[a]] rightMoments[[b]] overlap,
      {a, Length[leftBasis]}, {b, Length[rightBasis]}],
    {j, 2, n}];
  Together[LinearSolve[Transpose[tnMetric[rotated]], total]]
];

tnCyclicity[word_] := Module[{n, permutation, rotated, sign},
  n = Length[word];
  If[n < 2 || BFSSGroundStateBootstrap`BFSSInvariantMultiplicity[word] == 0, Return[{}]];
  permutation = Join[Range[2, n], {1}]; rotated = word[[permutation]];
  sign = (-1)^(BFSSGroundStateBootstrap`Private`fermionParity[First[word]] Count[Rest[word], "Psi"]);
  Thread[Transpose[tnCrossing[word, permutation]] . BFSSGroundStateBootstrap`Private`momentVector[word] - sign BFSSGroundStateBootstrap`Private`momentVector[rotated] - tnCyclicCorrection[word] == 0]
];

tnInstallBackend[] := (
  Clear[l9CachedCoefficient];
  l9CachedCoefficient[word_List, position_Integer, replacement_List, tensor_] := tnCoefficient[word, position, replacement, tensor];
  Clear[BFSSGroundStateBootstrap`Private`crossingMatrixCached];
  BFSSGroundStateBootstrap`Private`crossingMatrixCached[word_List, permutation_List] := tnCrossing[word, permutation];
  Clear[BFSSGroundStateBootstrap`Private`positivityEntry];
  BFSSGroundStateBootstrap`Private`positivityEntry[left_Association, right_Association] := tnPositivity[left, right];
  Clear[BFSSGroundStateBootstrap`Private`contractLastPairMapCached];
  BFSSGroundStateBootstrap`Private`contractLastPairMapCached[base_List, pair_List] := tnLastPairMap[base, pair];
  Clear[BFSSGroundStateBootstrap`Private`cyclicityEquationForWord];
  BFSSGroundStateBootstrap`Private`cyclicityEquationForWord[word_List] := tnCyclicity[word]
);
